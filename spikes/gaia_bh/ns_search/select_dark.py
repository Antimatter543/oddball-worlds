"""Stage 1 of the neutron-star search: heavy dark companions from the DR4 NSS tables alone.

Input (``fetch_nss.py``): ``nss_two_body_orbit`` (+supp) and ``nss_masses`` (+supp).

Steps (counts go to ``outputs/gaia_bh/ns_search/funnel_stage1.json``):

 0. nss_masses rows whose method has an astrometric orbit with an inclination (ORBITAL_M1,
    ASTROSPECTROSB1_M1, ORBITAL_SB1_M1, ORBITAL_LIA_M1), paired with that orbit
    (``solution_id`` is a processing id, not a key). SB1_M1 (no inclination; m2 only a minimum
    with sin i = 1) is counted and not taken further.
 1. point dark-companion mass from the light-centre orbit (a0, parallax, P, DR4's m1) > 1.0
    (a cheap prefilter; the real cut is step 2).
 2. Monte Carlo dark-companion mass, 16th percentile > ``--m2-min`` (1.4). Parallax gets the DR4
    tentative bias correction (``--plx-bias``, -0.058 mas, the median of the BH table's values;
    stage 2 replaces it with each source's own) and 7 uas systematic, as in the DR4 BH paper.
 3. AMRF class III at a0 - 1 sigma: not even a companion made of two main-sequence stars can
    make this light-centre orbit (``amrf.py``).
 4. visible star from isochrones on the main sequence: ``m1_ref`` IsocLum*, no 'M' (giant, or
    parallax error > 20 %) in ``flag`` (4a); then a low-mass visible star (m1 <= 1.2) outweighed
    by its companion (m2 16th percentile > m1) (4b).
 5. orbit quality (``QUALITY``), each counted alone on step 4's survivors, then all together.

DR4's own light test (``fluxratio_upper == 0``: no main-sequence companion fits) is recorded as
a column, not used as a cut: for the combined astrometric + RV methods DR4 derives the flux ratio
from the RVs and quotes a two-sided range around zero even for dark companions (it drops all 15
of El-Badry et al.'s 2024 neutron-star candidates that have combined solutions).

BH-table sources and the literature lists are carried along with tags, so the recovery tests
see where each drops out.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/ns_search/select_dark.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import numpy as np
import pandas as pd
from amrf import amrf, amrf_class, m2_dark, m2_dark_samples, mass_function, thresholds
from common import DR4, OUT, RESULTS, bh_table

NS = DR4 / "ns_search"
OUTD = OUT / "ns_search"
ASTRO_METHODS = ["ORBITAL_M1", "ASTROSPECTROSB1_M1", "ORBITAL_SB1_M1", "ORBITAL_LIA_M1"]
ASTRO_TYPES = ["Orbital", "AstroSpectroSB1", "OrbitalAlternative", "OrbitalPoorlyConstrained"]
ORBIT_COLS = ["source_id", "solution_type", "bit_index", "significance", "gof",
              "obj_func_value", "flags", "astrometric_n_obs_al", "astrometric_n_good_obs_al", "ra",
              "dec", "parallax", "parallax_error", "pmra", "pmdec", "period", "period_error",
              "t_periastron", "eccentricity", "eccentricity_error", "inclination",
              "inclination_error", "arg_periastron", "pos_ascending_node", "semi_major_axis",
              "semi_major_axis_error", "astrometric_jitter", "tuwe", "rv_n_good_obs_primary",
              "semi_amplitude_primary", "semi_amplitude_primary_error", "center_of_mass_velocity",
              "mass_function", "origin_table"]  # fmt: skip
PREC_D = 63.12  # Gaia spin-axis precession period (days)
PLX_SYS = 0.007  # mas, added in quadrature (DR4 BH paper)


def scan_law_periods() -> np.ndarray:
    """Periods (d) where Gaia's scanning law can fake an astrometric signal: the precession period
    (and its first harmonic) beating with the year and its harmonics, and fractions of a year."""
    fy = 1 / 365.25
    out = [1 / abs(k / PREC_D + s * j * fy) for k in (1, 2) for s in (-1, 1) for j in range(5)
           if abs(k / PREC_D + s * j * fy) > 1e-6]  # fmt: skip
    out += [365.25 / j for j in range(1, 7)]
    return np.array(sorted(out))


def near_scan_law(period, tol=0.03) -> np.ndarray:
    sl = scan_law_periods()
    p = np.asarray(period, float)[:, None]
    return np.any(np.abs(p / sl[None, :] - 1) < tol, axis=1)


QUALITY = {
    # On the BH table's Orbital rows, significance >= 8 keeps 94% of solid and 88% of uncertain
    # rows but also 46% of "bad bootstrap" and 56% of "inconsistent with RV" ones; >= 15 keeps
    # 89% / 82% and only 22% / 12%. The loose cut is used here (BHOI-099 has 9.6); the strict one
    # is a column (``sig_strict``) used for the tiers.
    "sig_ge_8": ("significance a0/sigma_a0 >= 8", lambda x: x.significance >= 8),
    "plx_over_err_ge_10": ("parallax / error >= 10", lambda x: x.parallax / x.parallax_error >= 10),
    # e < 0.8 and P < 1500 d were tried first: they removed solid BHs (BH16 e = 0.90, BH23 e = 0.85;
    # BH7/12/18/24/26 at 1800-2100 d with significance 45-986), so the limits are looser
    "ecc_lt_0p9": ("eccentricity < 0.9", lambda x: x.eccentricity < 0.9),
    "period_10_2000": ("10 d < P < 2000 d (DR4 epoch data span ~2000 d)",
                       lambda x: (x.period > 10) & (x.period < 2000)),
    "no_orbit_flags": ("flags bits 0-2 clear (LARGE_GOF, LARGE_ECCENTRICITY, LARGE_ANGLE)",
                       lambda x: (x["flags"].fillna(0).astype(np.int64) & 0b111) == 0),
}  # fmt: skip


def load() -> tuple[pd.DataFrame, dict]:
    m = pd.concat([pd.read_parquet(NS / f) for f in ("NssMasses.parquet", "NssMassesSupp.parquet")],
                  ignore_index=True)  # fmt: skip
    f = {"nss_masses_rows": len(m), "nss_masses_sources": int(m.source_id.nunique())}
    sb1 = m[m.combination_method == "SB1_M1"]
    f["sb1_only_sources_m2min_gt_1.4"] = int(sb1[sb1.m2_lower > 1.4].source_id.nunique())
    m = m[m.combination_method.isin(ASTRO_METHODS)]
    o = pd.concat([pd.read_parquet(NS / fn, columns=ORBIT_COLS,
                                   filters=[("solution_type", "in", ASTRO_TYPES)])
                   for fn in ("NssTwoBodyOrbit.parquet", "NssTwoBodyOrbitSupp.parquet")],
                  ignore_index=True)  # fmt: skip
    f["nss_two_body_orbit_astrometric_rows"] = len(o)
    m = m.drop(columns=["origin_table", "solution_id"]).assign(want=[
        "AstroSpectroSB1" if c == "ASTROSPECTROSB1_M1" else
        ("OrbitalAlternative" if "A" in str(fl) else "Orbital")
        for c, fl in zip(m.combination_method, m.flag, strict=True)])  # fmt: skip
    d = m.merge(o, left_on=["source_id", "want"], right_on=["source_id", "solution_type"],
                how="left")  # fmt: skip
    # No orbit of the wanted type: fall back to a poorly constrained orbit, then to an Orbital
    # one (11,153 rows are flagged A, "OrbitalAlternative", with no such row published; e.g.
    # El-Badry's J0003-5604). Rows with none of these are counted, not silently dropped.
    miss = d.solution_type.isna()
    f["s0_rows_without_wanted_orbit"] = int(miss.sum())
    left = m[m.source_id.isin(d.source_id[miss])]
    alts = []
    for typ in ("OrbitalPoorlyConstrained", "Orbital"):
        a = left.merge(o[o.solution_type == typ], on="source_id", how="inner")
        alts.append(a)
        left = left[~left.source_id.isin(a.source_id)]
        f[f"s0_fallback_to_{typ}"] = len(a)
    f["s0_rows_without_matching_orbit"] = len(left)
    d = pd.concat([d[~miss], *alts], ignore_index=True)
    f["s0_solution_types"] = d.solution_type.value_counts().to_dict()
    return d, f


def mc_masses(
    d: pd.DataFrame, plx_bias: float, n: int = 3000, seed: int = 20261203
) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for r in d.itertuples():
        bias = r.plx_bias if hasattr(r, "plx_bias") and np.isfinite(r.plx_bias) else plx_bias
        m2, fm, _ = m2_dark_samples(r.semi_major_axis, r.semi_major_axis_error, r.parallax - bias,
                                    r.parallax_error, r.period, r.period_error, r.m1, r.m1_lower,
                                    r.m1_upper, n=n, rng=rng, plx_sys=PLX_SYS)  # fmt: skip
        if len(m2) < n // 2:
            rows.append({"mc_ok": False})
            continue
        plx_c = r.parallax - bias
        a = amrf(r.semi_major_axis, plx_c, r.period, r.m1)
        a16 = amrf(max(r.semi_major_axis - r.semi_major_axis_error, 0), plx_c, r.period, r.m1)
        rows.append({"mc_ok": True, "m2_mc_p02": np.percentile(m2, 2.3),
                     "m2_mc_p16": np.percentile(m2, 16), "m2_mc_p50": np.median(m2),
                     "m2_mc_p84": np.percentile(m2, 84), "fm_mc_p50": np.median(fm),
                     "frac_m2_lt_1p4": float(np.mean(m2 < 1.4)),
                     "frac_m2_lt_2p5": float(np.mean(m2 < 2.5)), "amrf": a, "amrf_p16": a16})  # fmt: skip
    return pd.concat([d.reset_index(drop=True), pd.DataFrame(rows)], axis=1)


def tag_lists(d: pd.DataFrame) -> pd.DataFrame:
    lit = pd.read_csv(RESULTS / "ns_literature_lists.csv", dtype={"dr4_source_id": "Int64"})
    lit = lit[lit.dr4_source_id.notna()]
    tags = lit.groupby("dr4_source_id").list.apply(lambda s: "+".join(sorted(set(s))))
    tags.index = tags.index.astype("int64")
    bh = bh_table()
    d = d.merge(
        bh[["source_id", "label", "confidence_level"]].rename(
            columns={"label": "bh_label", "confidence_level": "bh_grade"}
        ),
        on="source_id",
        how="left",
    )
    d["in_bh_table"] = d.bh_grade.notna()
    d["lit_lists"] = d.source_id.map(tags)
    return d


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--m2-min", type=float, default=1.4)
    ap.add_argument("--m2-near", type=float, default=1.2, help="near-miss tier kept for recovery")
    ap.add_argument("--plx-bias", type=float, default=-0.058)
    ap.add_argument("--reuse-mc", action="store_true", help="reuse stage1_mc.parquet")
    ap.add_argument("--m1-max", type=float, default=1.2)
    a = ap.parse_args(argv)
    OUTD.mkdir(parents=True, exist_ok=True)
    d, funnel = load()
    d = tag_lists(d)
    track = {"BHOI-099": [5476577876477650944]}
    lit = pd.read_csv(RESULTS / "ns_literature_lists.csv", dtype={"dr4_source_id": "Int64"})
    for name in ("ElBadry24_NS21", "Bashi26_LIA_dark41", "Andrews22", "Shahaf23_classIII"):
        track[name] = (
            lit[(lit.list == name) & lit.dr4_source_id.notna()]
            .dr4_source_id.astype("int64")
            .unique()
            .tolist()
        )
    track["BH_solid"] = bh_table().query("confidence_level == 1").source_id.tolist()

    def count(tag, x):
        rec = {
            "sources": int(x.source_id.nunique()),
            "not_in_bh_table": int(x[~x.in_bh_table].source_id.nunique()),
        }
        rec.update({f"has_{k}": int(x.source_id.isin(v).sum()) for k, v in track.items()})
        funnel[tag] = rec
        print(tag, rec, flush=True)

    count("s0_astrometric_methods", d)
    d["m2_dark_pt"] = m2_dark(mass_function(d.semi_major_axis, d.parallax - a.plx_bias, d.period),
                              d.m1)  # fmt: skip
    x = d[d.m2_dark_pt > 1.0]
    count("s1_point_dark_m2_gt_1.0", x)
    if a.reuse_mc and (OUTD / "stage1_mc.parquet").exists():
        # reuse the cached draws; run the Monte Carlo only for rows the cache lacks
        old = pd.read_parquet(OUTD / "stage1_mc.parquet")
        k_old = set(zip(old.source_id, old.solution_type))
        new = x[[(s, t) not in k_old for s, t in zip(x.source_id, x.solution_type, strict=True)]]
        funnel["s1_rows_added_to_mc_cache"] = len(new)
        if len(new):
            new = mc_masses(new, a.plx_bias, seed=20261204)
            new["dr4_fluxratio_upper_eq_0"] = new.fluxratio_upper == 0
            old = pd.concat([old, new], ignore_index=True)
            old.to_parquet(OUTD / "stage1_mc.parquet", index=False)
        k_now = set(zip(x.source_id, x.solution_type, strict=True))
        x = old[[(s, t) in k_now for s, t in zip(old.source_id, old.solution_type, strict=True)]]
    else:
        x = mc_masses(x, a.plx_bias)
        x["dr4_fluxratio_upper_eq_0"] = x.fluxratio_upper == 0
        x.to_parquet(OUTD / "stage1_mc.parquet", index=False)
    near = x[(x.m2_mc_p16 > a.m2_near) & (x.m2_mc_p16 <= a.m2_min)]
    count(f"near_miss_mc_m2_p16_{a.m2_near}_to_{a.m2_min}", near)
    x2 = x[x.m2_mc_p16 > a.m2_min]
    count(f"s2_mc_m2_p16_gt_{a.m2_min}", x2)
    x3 = x2.assign(amrf_class_p16=amrf_class(x2.amrf_p16.to_numpy(), x2.m1.to_numpy()))
    x3 = x3[x3.amrf_class_p16 == 3]
    count("s3_amrf_class3_at_a0_minus_1sigma", x3)
    ms = x3.m1_ref.fillna("").str.startswith("IsocLum") & ~x3.flag.fillna("").str.contains("M")
    x4 = x3[ms]
    count("s4a_isochrone_m1_no_M_flag", x4)
    # the clean regime: a low-mass visible star outweighed by its companion, so that any normal
    # star of the companion's mass would outshine it
    x4 = x4[(x4.m1 <= a.m1_max) & (x4.m2_mc_p16 > x4.m1)]
    count(f"s4b_m1_le_{a.m1_max}_and_m2_p16_gt_m1", x4)
    # P within 3% of a scan-law period is recorded, not cut: as a cut it removed 42% of the
    # sample, including Gaia BH1 (185.3 d, 1.5% from half a year)
    x4 = x4.assign(sig_strict=x4.significance >= 15, near_scan_law=near_scan_law(x4.period))
    funnel["s4_dr4_fluxratio_upper_eq_0"] = int(x4.dr4_fluxratio_upper_eq_0.sum())
    funnel["quality_each_on_s4"] = {}
    ok = np.ones(len(x4), bool)
    for k, (desc, fn) in QUALITY.items():
        mk = np.asarray(fn(x4), bool)
        ok &= mk
        funnel["quality_each_on_s4"][k] = {"desc": desc, "pass": int(mk.sum()),
                                           "pass_not_bh": int((mk & ~x4.in_bh_table).sum())}  # fmt: skip
    print(json.dumps(funnel["quality_each_on_s4"], indent=1))
    x5 = x4[ok]
    count("s5_all_quality", x5)
    count("s5_and_significance_ge_15", x5[x5.sig_strict])
    x4.assign(pass_quality=ok).to_parquet(OUTD / "stage1_s4.parquet", index=False)
    funnel["amrf_thresholds_example"] = {str(m1): thresholds(m1) for m1 in (0.2, 0.5, 0.8, 1.0)}
    funnel["tracked_ids"] = {k: len(v) for k, v in track.items()}
    (OUTD / "funnel_stage1.json").write_text(json.dumps(funnel, indent=1, default=float))
    cols = ["source_id", "bh_label", "lit_lists", "solution_type", "period", "eccentricity",
            "significance", "parallax", "m1", "m2_lower", "m2_mc_p16", "m2_mc_p50", "amrf_p16",
            "flag"]  # fmt: skip
    print(x5.sort_values("m2_mc_p16", ascending=False)[cols].head(40).to_string())


if __name__ == "__main__":
    main()
