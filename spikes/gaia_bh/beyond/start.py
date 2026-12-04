"""Stage 0: the start set (2,618 sources) and the control set (the 126 BH-table rows), one row each.

Start set: every DR4 source with an ``nss_masses`` row (main or supp table) whose companion lower
mass ``m2_lower`` (16th percentile) exceeds 3 Msun and that is NOT in the BH table
(``count_massive.py`` gives 2,618). Control set: the 126 BH-table sources, taken through the same
code with their ``nss_masses`` and ``nss_two_body_orbit`` rows (not the BH table's own fit), so
the funnel sees exactly the kind of input it sees for the start set.

Per source this picks ONE mass combination to test (``PRIORITY``; the most informative kind of
orbit wins) and attaches the orbit row(s) it came from, plus every other solution DR4 has for the
source. A source fails stage 0 when DR4's own solutions say the companion is luminous by
construction:

* a double-lined solution (SB2, AstroSpectroSB2, EclipsingSpectroSB2, ORBITAL_SB2): two sets of
  spectral lines means two stars give light;
* an eclipsing-binary solution (EclipsingBinary, EclipsingSpectroSB1, ECLIPSING*_M1): the
  companion blocks light, so it has a size; the BH paper refutes eclipsing rows too (note: the
  DR4 eclipsing model also fits pure ellipsoidal variation, so this rule may remove a few
  tidally distorted stars with dark companions; counted separately);
* a resolved pair (PAIR_M1) or a variability-induced mover (VIMO): both components are seen;
* no combination of a kind that can describe a dark companion (``DARKABLE``).

Inputs: ``<data>/gaia_dr4/ns_search/{NssMasses,NssMassesSupp,NssTwoBodyOrbit,NssTwoBodyOrbitSupp}
.parquet`` (``ns_search/fetch_nss.py``). Output: ``<data>/gaia_dr4/beyond/stage0.parquet``.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/beyond/start.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd
from bcommon import NS, bey, bh_table

M2_START = 3.0
# most informative first: joint astrometric + RV, astrometric with an RV orbit of the same
# period, astrometric only, RV only
PRIORITY = ["ASTROSPECTROSB1_M1", "ORBITAL_SB1_M1", "ORBITAL_LIA_M1", "ORBITAL_M1", "SB1_M1"]
DARKABLE = set(PRIORITY)
LUMINOUS_TYPES = {"SB2", "AstroSpectroSB2", "EclipsingSpectroSB2"}
ECLIPSING_TYPES = {"EclipsingBinary", "EclipsingSpectroSB1", "EclipsingSpectroSB2"}
WANT = {"ASTROSPECTROSB1_M1": "AstroSpectroSB1", "ORBITAL_SB1_M1": "Orbital",
        "ORBITAL_LIA_M1": "Orbital", "ORBITAL_M1": "Orbital", "SB1_M1": "SB1"}  # fmt: skip
ORBIT_KEEP = ["source_id", "solution_type", "flags", "significance", "gof", "obj_func_value",
              "efficiency", "astrometric_n_good_obs_al", "ra", "dec", "parallax",
              "parallax_error", "pmra", "pmdec", "period", "period_error", "t_periastron",
              "t_periastron_error", "eccentricity", "eccentricity_error", "inclination",
              "inclination_error", "arg_periastron", "arg_periastron_error",
              "pos_ascending_node", "semi_major_axis", "semi_major_axis_error",
              "astrometric_jitter", "tuwe", "tuwe_uncertainty_rescaled",
              "rv_n_good_obs_primary", "center_of_mass_velocity", "semi_amplitude_primary",
              "semi_amplitude_primary_error", "mass_function", "largest_gap_in_phase",
              "conf_spectro_period", "f_statistics", "bootstrap_probability",
              "n_significant_periods", "highest_peaks_ratio", "origin_table"]  # fmt: skip


def load_rows(ids) -> tuple[pd.DataFrame, pd.DataFrame]:
    ids = sorted({int(i) for i in ids})
    m = pd.concat([pd.read_parquet(NS / f, filters=[("source_id", "in", ids)])
                   for f in ("NssMasses.parquet", "NssMassesSupp.parquet")], ignore_index=True)  # fmt: skip
    o = pd.concat([pd.read_parquet(NS / f, filters=[("source_id", "in", ids)])
                   for f in ("NssTwoBodyOrbit.parquet", "NssTwoBodyOrbitSupp.parquet")],
                  ignore_index=True)  # fmt: skip
    return m, o


def pick_combination(rows: pd.DataFrame, need_m2: float | None) -> pd.Series | None:
    """The mass row to test: highest-priority dark-able method (with m2_lower > need_m2 if given);
    ties broken by the larger m2_lower."""
    r = rows[rows.combination_method.isin(DARKABLE)]
    if need_m2 is not None:
        r = r[r.m2_lower > need_m2]
    if not len(r):
        return None
    pr = r.combination_method.map({k: i for i, k in enumerate(PRIORITY)})
    return r.assign(_p=pr, _m=-r.m2_lower).sort_values(["_p", "_m"]).iloc[0]


def orbit_for(orbits: pd.DataFrame, comb: str, flag: str) -> tuple[pd.Series | None, str]:
    """Orbit row behind a mass combination; returns (row, how it was found)."""
    want = WANT[comb]
    if want == "Orbital" and "A" in str(flag):
        want = "OrbitalAlternative"
    for typ, how in ((want, "exact"), ("OrbitalPoorlyConstrained", "fallback_poorly_constrained"),
                     ("Orbital", "fallback_orbital"), ("SB1ScanAngleK1", "fallback_sb1_scanangle")):  # fmt: skip
        if how == "fallback_sb1_scanangle" and want != "SB1":
            continue
        if how != "exact" and want == "SB1" and typ != "SB1ScanAngleK1":
            continue
        hit = orbits[orbits.solution_type.str.startswith(typ)]
        if len(hit):
            return hit.iloc[0], how
    return None, "none"


def bh_mass_rows(bh: pd.DataFrame) -> pd.DataFrame:
    """Mass rows built from the BH table's own m1/m2, used only for control sources that have no
    dark-able ``nss_masses`` row (10 of 126; e.g. Gaia BH6 and BH10, whose m1 is "assumed")."""
    meth = {"Orbital": "ORBITAL_M1", "AstroSpectroSB1": "ASTROSPECTROSB1_M1", "SB1": "SB1_M1"}
    r = bh[["source_id", "m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper", "fluxratio",
            "fluxratio_lower", "fluxratio_upper", "m1_ref"]].copy()  # fmt: skip
    r["combination_method"] = bh.solution_type.map(meth)
    r["flag"] = "B"  # marks "mass from the BH table", not an nss_masses flag
    r["m1_ref"] = r.m1_ref.fillna("bh_table")
    return r


def build(ids, set_name: str, need_m2: float | None,
          fallback: pd.DataFrame | None = None) -> tuple[pd.DataFrame, dict]:  # fmt: skip
    m, o = load_rows(ids)
    if fallback is not None:
        have = set(m.source_id[m.combination_method.isin(DARKABLE)])
        m = pd.concat([m, fallback[~fallback.source_id.isin(have)]], ignore_index=True)
    mg, og = dict(tuple(m.groupby("source_id"))), dict(tuple(o.groupby("source_id")))
    rows, counts = [], {}
    for sid in ids:
        mr = mg.get(sid, m.iloc[:0])
        orr = og.get(sid, o.iloc[:0])
        types = set(orr.solution_type)
        methods = set(mr.combination_method)
        rec = {"source_id": int(sid), "set": set_name,
               "all_solution_types": "+".join(sorted(types)),
               "all_mass_methods": "+".join(sorted(methods)),
               "n_mass_rows": len(mr)}  # fmt: skip
        lum = sorted(types & LUMINOUS_TYPES | {x for x in methods if "SB2" in x})
        ecl = sorted(types & ECLIPSING_TYPES | {x for x in methods if x.startswith("ECLIPSING")})
        pair = sorted({x for x in methods if x.startswith(("PAIR", "VIMO"))} | (types & {"VIMO"}))
        comb = pick_combination(mr, need_m2)
        reason = ""
        if lum:
            reason = "double-lined solution: companion gives light (" + ",".join(lum) + ")"
        elif ecl:
            reason = "eclipsing solution (" + ",".join(ecl) + ")"
        elif pair:
            reason = "resolved pair / VIMO: both components seen (" + ",".join(pair) + ")"
        elif comb is None:
            reason = "no mass row of a dark-able kind" + (f" with m2_lower > {need_m2}"
                                                          if need_m2 else "")  # fmt: skip
        if comb is not None:
            orb, how = orbit_for(orr, comb.combination_method, comb.flag)
            rec.update({k: comb[k] for k in ("m1", "m1_lower", "m1_upper", "m2", "m2_lower",
                                              "m2_upper", "fluxratio", "fluxratio_lower",
                                              "fluxratio_upper", "combination_method", "m1_ref",
                                              "flag")})  # fmt: skip
            rec["orbit_found"] = how
            if orb is None:
                reason = reason or "no orbit row for the mass combination"
            else:
                rec.update({k: orb[k] for k in ORBIT_KEEP if k != "source_id"})
            # the SB1 orbit paired with an ORBITAL_SB1 combination (independent RV orbit)
            sb1 = orr[orr.solution_type == "SB1"]
            if len(sb1) and comb.combination_method != "SB1_M1":
                s = sb1.iloc[0]
                rec.update({"sb1_period": s.period, "sb1_period_error": s.period_error,
                            "sb1_ecc": s.eccentricity, "sb1_k": s.semi_amplitude_primary,
                            "sb1_k_error": s.semi_amplitude_primary_error,
                            "sb1_significance": s.significance, "sb1_flags": s["flags"]})  # fmt: skip
        rec["s0_pass"] = reason == ""
        rec["s0_reason"] = reason or "pass"
        key = reason.split(" (")[0] or "pass"
        counts[key] = counts.get(key, 0) + 1
        rows.append(rec)
    return pd.DataFrame(rows), counts


def main():
    bh = bh_table()
    bh_ids = set(bh.source_id.astype("int64"))
    mm = pd.concat([pd.read_parquet(NS / f, columns=["source_id", "m2_lower"])
                    for f in ("NssMasses.parquet", "NssMassesSupp.parquet")])  # fmt: skip
    start_ids = sorted(set(mm.source_id[mm.m2_lower > M2_START]) - bh_ids)
    print(f"start set: {len(start_ids)} sources (m2_lower > {M2_START}, not in BH table)")
    s, cs = build(start_ids, "start", M2_START)
    c, cc = build(sorted(bh_ids), "control", None, fallback=bh_mass_rows(bh))
    c = c.merge(bh[["source_id", "label", "confidence_level", "refute_reason"]], on="source_id",
                how="left")  # fmt: skip
    c["enters_start_criterion"] = c.source_id.isin(mm.source_id[mm.m2_lower > M2_START])
    d = pd.concat([s, c], ignore_index=True)
    d.to_parquet(bey("stage0.parquet"), index=False)
    out = {"start": cs, "control": cc,
           "start_by_method": s[s.s0_pass].combination_method.value_counts().to_dict(),
           "orbit_found": s.orbit_found.value_counts().to_dict()}  # fmt: skip
    bey("stage0.json").write_text(json.dumps(out, indent=1, default=int))
    print(json.dumps(out, indent=1, default=int))
    print("control grade x s0:", c.groupby(["confidence_level", "s0_pass"]).size().to_dict())
    print("control masses from the BH table (no dark-able nss_masses row):",
          int((c.flag == "B").sum()))


if __name__ == "__main__":
    main()
