"""Stages 1-3 of the funnel, catalogue data only, for the start set and the BH-table controls.

Inputs: ``stage0.parquet`` (``start.py``) and the DR3 rows (``dr3_fetch.py``).

* **S1 orbit credibility** (``rules.astro_credibility`` / ``rules.sb1_credibility``, applied to
  every orbit the chosen mass row rests on) plus "is it really a pulsation?"
  (``rules.pulsation_checks``: DR3 variability class and a Roche-lobe size test).
* **S2 primary mass.** Classify the visible star on the colour-magnitude diagram; trust DR4's m1
  only for a main-sequence star (``rules.m1_reliable``). Monte Carlo the mass function f and m2.
  The conservative companion mass ``m2_cons`` is the 16th percentile of m2 if m1 is trusted, and
  otherwise the 16th percentile of f itself (m2 >= f for ANY m1: the guard against LB-1-style
  mis-massed primaries). Cut: m2_cons > 3 Msun.
* **S3 darkness.** Conservative system brightness (far parallax, upper extinction). Light test
  (one star of m2_cons, or two of half; both must outshine the system), photocentre test for
  astrometry-only orbits (AMRF class III with the observed luminosity), RV-vs-astrometry size
  ratio for joint orbits, and the "astrometry too quiet" test for RV-only orbits.

Output: ``<data>/gaia_dr4/beyond/funnel.parquet`` (one row per source, all numbers and reasons)
and ``funnel_counts.json``.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/beyond/funnel.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
import rules as R
from amrf import _mg_of_mass, amrf, m1_draws, m2_dark
from bcommon import bey
from photometry import ms_by_colour

N_MC = 2000
PLX_BIAS_DR4 = -0.058  # median DR4 tentative bias (BH table); per-source value not fetched
PLX_BIAS_DR3 = -0.017  # Lindegren et al. 2021 global zero point
PLX_SYS = 0.007
PLX_BIAS_SPREAD = 0.015  # source-to-source spread of the bias, added in quadrature
M2_CUT = 3.0
ASTRO_TYPES = ("Orbital", "AstroSpectroSB1", "OrbitalAlternative", "OrbitalPoorlyConstrained")
MG_OF_MASS = _mg_of_mass()


def load() -> pd.DataFrame:
    d = pd.read_parquet(bey("stage0.parquet"))

    def dr3(t, prefix):
        x = pd.read_parquet(bey(f"dr3_{t}.parquet"))
        return x.drop_duplicates("source_id").add_prefix(prefix).rename(
            columns={f"{prefix}source_id": "source_id"})  # fmt: skip

    d = d.merge(dr3("gaia_source", "g3_"), on="source_id", how="left")
    d = d.merge(dr3("astrophysical_parameters", "ap3_"), on="source_id", how="left")
    d = d.merge(dr3("vari_classifier_result", "v3_"), on="source_id", how="left")
    n3 = pd.read_parquet(bey("dr3_nss_two_body_orbit.parquet"))
    n3 = n3.sort_values("significance", ascending=False).drop_duplicates("source_id")
    d = d.merge(n3.add_prefix("n3_").rename(columns={"n3_source_id": "source_id"}),
                on="source_id", how="left")  # fmt: skip
    return d


def kind(r) -> str:
    if r.solution_type == "AstroSpectroSB1":
        return "astrospectro"
    if r.solution_type in ASTRO_TYPES:
        return "astro"
    return "sb1"


def distance_terms(r) -> dict:
    """Corrected parallax, its total error, and which release it comes from."""
    if kind(r) != "sb1" and np.isfinite(r.parallax):
        plx, err, src = r.parallax - PLX_BIAS_DR4, np.hypot(r.parallax_error, PLX_SYS), "DR4 orbit"
    else:
        # RV-only orbit: DR3 single-star parallax; its error is scaled by RUWE because the
        # orbit disturbs the single-star fit
        ruwe = r.g3_ruwe if np.isfinite(r.g3_ruwe) else 1.0
        plx = r.g3_parallax - PLX_BIAS_DR3
        err, src = r.g3_parallax_error * max(ruwe, 1.0), "DR3 5p x RUWE"
    return {"plx": plx, "plx_err": np.hypot(err, PLX_BIAS_SPREAD), "plx_src": src}


def photometry(r, plx, plx_err) -> dict:
    g, bprp = r.g3_phot_g_mean_mag, r.g3_bp_rp
    ag, ebr = r.g3_ag_gspphot, r.g3_ebpminrp_gspphot
    have_ext = np.isfinite(ag) and np.isfinite(ebr)
    # an upper bound on extinction that holds whatever the star: its intrinsic BP-RP cannot be
    # bluer than ~-0.35 (O stars), and A_G ~ 2 E(BP-RP)
    ag_colour_max = max(2.0 * (bprp + 0.35), 0.0) if np.isfinite(bprp) else np.nan
    ag_up = r.ap3_ag_gspphot_upper if np.isfinite(r.ap3_ag_gspphot_upper) else ag
    if not np.isfinite(ag_up):
        ag_up = ag_colour_max
    bprp0 = bprp - (ebr if have_ext else 0.0)
    abs_g0 = g + 5 * np.log10(plx) - 10 - (ag if have_ext else 0.0) if plx > 0 else np.nan
    far = plx - plx_err
    abs_g_cons = g + 5 * np.log10(far) - 10 - ag_up if far > 0 and np.isfinite(ag_up) else np.nan
    ms = ms_by_colour(bprp0)
    dg = abs_g0 - ms["MG"] if np.isfinite(abs_g0) else np.nan
    return {"G": g, "bp_rp": bprp, "ext_from_gspphot": have_ext, "ag": ag, "ag_upper_used": ag_up,
            "bp_rp0": bprp0, "abs_g0": abs_g0, "abs_g_cons": abs_g_cons, "dG_ms": dg,
            "pclass": R.primary_class(bprp0, dg)}  # fmt: skip


def masses(r, plx, plx_err, rng) -> dict:
    """Mass-function and m2 draws for the chosen orbit; see module docstring."""
    k = kind(r)
    n = N_MC
    m1s = (m1_draws(r.m1, r.m1_lower, r.m1_upper, n, rng) if np.isfinite(r.m1)
           else np.full(n, np.nan))  # fmt: skip
    out = {"kind": k}
    per = R.lognorm_draws(r.period, r.period_error, n, rng)
    f_ast = f_spec = None
    if k in ("astro", "astrospectro"):
        a0 = rng.normal(r.semi_major_axis, r.semi_major_axis_error, n)
        p = rng.normal(plx, plx_err, n)
        ok = (a0 > 0) & (p > 0)
        f_ast = np.where(ok, (np.abs(a0) / np.where(p > 0, p, np.nan)) ** 3 / (per / 365.25) ** 2,
                         np.nan)  # fmt: skip
        out["f_ast_p16"], out["f_ast_p50"] = np.nanpercentile(f_ast, [16, 50])
    if k in ("sb1", "astrospectro"):
        kk = R.lognorm_draws(r.semi_amplitude_primary, r.semi_amplitude_primary_error, n, rng)
        ee = np.clip(rng.normal(r.eccentricity, np.nan_to_num(r.eccentricity_error), n), 0, 0.99)
        f_spec = R.f_sb1(kk, per, ee)
        out["f_spec_p16"], out["f_spec_p50"] = np.percentile(f_spec, [16, 50])
        if k == "astrospectro":
            inc = rng.normal(r.inclination, np.nan_to_num(r.inclination_error), n)
            s3 = np.abs(np.sin(np.radians(inc))) ** 3
            f_spec = f_spec / np.maximum(s3, 1e-3)  # parallax-free, light-independent
            # size of the star's orbit (from RVs) over the light centre's (astrometry): 1 for a
            # dark companion, > 1 if the companion adds light
            a1 = R.a1sini_au(kk, per, ee) / np.maximum(np.abs(np.sin(np.radians(inc))), 1e-3)
            ratio = a1 * p / np.abs(a0)
            out["rv_ast_ratio_p16"], out["rv_ast_ratio_p50"], out["rv_ast_ratio_p84"] = (
                np.nanpercentile(ratio, [16, 50, 84]))  # fmt: skip
            out["f_spec_true_p16"], out["f_spec_true_p50"] = np.nanpercentile(f_spec, [16, 50])
    f = f_spec if k in ("sb1", "astrospectro") else f_ast
    out["f_used"] = "spectroscopic" + (" / sin^3 i" if k == "astrospectro" else " (sin i = 1)") \
        if k != "astro" else "astrometric (dark)"
    out["f_p16"], out["f_p50"] = np.nanpercentile(f, [16, 50])
    m2 = m2_dark(f, m1s)
    if np.isfinite(m2).sum() > n // 2:
        out["m2_p16"], out["m2_p50"], out["m2_p84"] = np.nanpercentile(m2, [16, 50, 84])
    else:
        out["m2_p16"] = out["m2_p50"] = out["m2_p84"] = np.nan
    if k == "astro" and np.isfinite(getattr(r, "sb1_k", np.nan)) and \
            abs(r.sb1_period / r.period - 1) < 0.05:
        # astrometric orbit with an SB1 orbit of the same period (ORBITAL_SB1): the RV swing
        # gives the star's own orbit size, as for a joint solution
        kk = R.lognorm_draws(r.sb1_k, r.sb1_k_error, n, rng)
        sini = np.maximum(np.abs(np.sin(np.radians(
            rng.normal(r.inclination, np.nan_to_num(r.inclination_error), n)))), 1e-3)
        a1 = R.a1sini_au(kk, per, np.clip(r.eccentricity, 0, 0.99)) / sini
        ratio = a1 * p / np.abs(a0)
        out["rv_ast_ratio_p16"], out["rv_ast_ratio_p50"], out["rv_ast_ratio_p84"] = (
            np.nanpercentile(ratio, [16, 50, 84]))  # fmt: skip
    if k == "astro":
        a = amrf(max(r.semi_major_axis - r.semi_major_axis_error, 0), plx, r.period, r.m1)
        out["amrf_obs_p16"] = float(a)
    if k == "sb1":
        kk16 = max(r.semi_amplitude_primary - r.semi_amplitude_primary_error, 0)
        out["alpha_min_mas"] = float(R.a1sini_au(kk16, r.period, r.eccentricity) * plx)
    return out


def evaluate(r, rng) -> dict:
    rec = {"source_id": r.source_id}
    fails, doubts = {1: [], 2: [], 3: []}, []
    if not r.s0_pass:
        return rec | {"stage_out": 0, "reasons": r.s0_reason, "doubts": ""}
    dist = distance_terms(r)
    ph = photometry(r, dist["plx"], dist["plx_err"])
    rec |= dist | ph
    k = kind(r)
    near = bool(R.near_scan_law(np.array([r.period]))[0])
    # S1: every orbit the mass rests on
    if k in ("astro", "astrospectro"):
        f_, d_ = R.astro_credibility(r.significance, r.parallax, r.parallax_error, r.period,
                                     r.eccentricity, r.flags, near)  # fmt: skip
        fails[1] += f_
        doubts += d_
    if k == "sb1":
        f_, d_ = R.sb1_credibility(r.significance, r.rv_n_good_obs_primary, r.period,
                                   r.eccentricity, r.flags, r.largest_gap_in_phase,
                                   r.conf_spectro_period)  # fmt: skip
        fails[1] += f_
        doubts += d_
    if k == "astrospectro":
        n_rv = r.rv_n_good_obs_primary
        if np.isfinite(n_rv) and n_rv < 10:
            fails[1].append(("S_n", f"joint orbit uses only {n_rv} RV epochs"))
    if r.orbit_found != "exact":
        doubts.append(("O_fallback", f"mass row paired with a {r.orbit_found} orbit"))
    # mass draws are needed for the Roche test, so compute them here
    mm = masses(r, dist["plx"], dist["plx_err"], rng)
    rec |= mm
    r1 = r.ap3_radius_gspphot if np.isfinite(r.ap3_radius_gspphot) else r.ap3_radius_flame
    m2_mid = mm.get("m2_p50", np.nan)
    m2_mid = m2_mid if np.isfinite(m2_mid) else mm["f_p50"]
    m1_mid = r.m1 if np.isfinite(r.m1) else 1.0
    fill = float(R.roche_fill(r1, m1_mid, m2_mid, r.period, r.eccentricity)) \
        if np.isfinite(r1) and np.isfinite(m2_mid) else np.nan
    rec["radius_used"], rec["roche_fill"] = r1, fill
    f_, d_ = R.pulsation_checks(r.v3_best_class_name, fill)
    fails[1] += f_
    doubts += d_
    # S2
    rel = R.m1_reliable(r.m1_ref, r.flag, ph["pclass"], dist["plx"] / dist["plx_err"])
    rec["m1_reliable"] = rel
    rec["m2_cons"] = mm["m2_p16"] if rel else mm["f_p16"]
    rec["m2_cons_basis"] = "m2 16th pct (isochrone m1 trusted)" if rel else "mass-function floor"
    if not np.isfinite(rec["m2_cons"]) or rec["m2_cons"] <= M2_CUT:
        fails[2].append(("M_cons", (f"conservative m2 {rec['m2_cons']:.2f} <= {M2_CUT} "
                                   f"({rec['m2_cons_basis']}; primary '{ph['pclass']}')")))  # fmt: skip
    if not rel:
        doubts.append(("M_m1", (f"m1 not trusted (primary '{ph['pclass']}', m1_ref {r.m1_ref}, "
                               f"flag '{r.flag}')")))  # fmt: skip
    # S3
    agc = ph["abs_g_cons"]
    m2c = rec["m2_cons"]
    if not np.isfinite(agc):
        fails[3].append(("D_nophot", "no usable distance or photometry for the light test"))
    elif np.isfinite(m2c):
        l1 = float(R.light_fraction(m2c, agc, MG_OF_MASS, 1))
        l2 = float(R.light_fraction(m2c, agc, MG_OF_MASS, 2))
        rec["ms1_light_frac"], rec["ms2_light_frac"] = l1, l2
        r16, r84 = mm.get("rv_ast_ratio_p16", np.nan), mm.get("rv_ast_ratio_p84", np.nan)
        # the RV-to-light-centre size ratio caps the companion's share of the light:
        # share <= 1 - 1/R (taking q/(1+q) -> 1, the most permissive case)
        allowed = 1 - 1 / max(r84, 1.0) if np.isfinite(r84) else np.nan
        rec["companion_light_share_allowed"] = allowed
        rec["dark_by"] = "light test" if min(l1, l2) > 1 else ""
        if min(l1, l2) <= 1:
            if np.isfinite(allowed) and r16 <= 1.25 and min(l1, l2) > allowed:
                rec["dark_by"] = "orbit-size ratio"
            else:
                fails[3].append(("D_light", f"a normal companion could hide: one star gives "
                                            f"{l1:.2f}, two give {l2:.2f} of the system light"
                                            + (f" (orbit ratio allows {allowed:.2f})"
                                               if np.isfinite(allowed) else "")))  # fmt: skip
        if k == "astro" and rel and np.isfinite(mm.get("amrf_obs_p16", np.nan)):
            t1 = R.amrf_max_observed(r.m1, agc, MG_OF_MASS, 1)
            t2 = R.amrf_max_observed(r.m1, agc, MG_OF_MASS, 2)
            rec["amrf_max1"], rec["amrf_max2"] = t1, t2
            if mm["amrf_obs_p16"] <= max(t1, t2):
                fails[3].append(("D_amrf", (f"light-centre orbit (AMRF {mm['amrf_obs_p16']:.3f} at "
                                           f"a0-1sig) reachable by main-sequence companion(s) "
                                           f"(max {max(t1, t2):.3f})")))  # fmt: skip
    if np.isfinite(mm.get("rv_ast_ratio_p16", np.nan)):
        if mm["rv_ast_ratio_p16"] > 1.25:
            fails[3].append(("D_ratio", (f"star's orbit {mm['rv_ast_ratio_p50']:.2f}x the light "
                                        "centre's: the companion adds light")))  # fmt: skip
        elif mm["rv_ast_ratio_p84"] < 0.8:
            fails[3].append(("D_ratio_low", (f"star's orbit {mm['rv_ast_ratio_p50']:.2f}x the light "
                                            "centre's: RVs and astrometry disagree")))  # fmt: skip
    if k == "sb1" and "Orbital" not in str(r.all_solution_types):
        f_, d_ = R.astrometry_quiet(mm.get("alpha_min_mas", np.nan), r.period, r.g3_ruwe)
        fails[3] += f_
        doubts += d_
    # DR3 orbit, recorded only (DR3's epochs are a subset of DR4's: not independent)
    if np.isfinite(r.n3_period):
        rec["dr3_period_ratio"] = r.n3_period / r.period
    stage = next((s for s in (1, 2, 3) if fails[s]), 4)
    rec["stage_out"] = stage
    allf = [t for s in (1, 2, 3) for _, t in fails[s]]
    rec["reasons"] = "; ".join(allf) if allf else "pass"
    rec["fail_codes"] = ",".join(c for s in (1, 2, 3) for c, _ in fails[s])
    rec["s1_fail"], rec["s2_fail"], rec["s3_fail"] = (bool(fails[s]) for s in (1, 2, 3))
    rec["doubts"] = "; ".join(t for _, t in doubts)
    rec["doubt_codes"] = ",".join(c for c, _ in doubts)
    return rec


def counts(f: pd.DataFrame) -> dict:
    out = {}
    for name, g in (("start", f[f.set == "start"]), ("control", f[f.set == "control"])):
        c = {"in": len(g)}
        for s, lab in ((0, "after_s0"), (1, "after_s1"), (2, "after_s2"), (3, "after_s3")):
            c[lab] = int((g.stage_out > s).sum())
        c["by_method_survivors"] = g[g.stage_out == 4].combination_method.value_counts().to_dict()
        out[name] = c
    cg = f[f.set == "control"]
    out["control_by_grade"] = {
        int(gr): {lab: int((g.stage_out > s).sum()) for s, lab in
                  ((-1, "in"), (0, "after_s0"), (1, "after_s1"), (2, "after_s2"), (3, "after_s3"))}
        for gr, g in cg.groupby("confidence_level")}  # fmt: skip
    return out


def main():
    d = load()
    rng = np.random.default_rng(20261204)
    ev = pd.DataFrame([evaluate(r, rng) for r in d.itertuples(index=False)])
    f = d.merge(ev, on="source_id", how="left", suffixes=("", "_ev"))
    f.to_parquet(bey("funnel.parquet"), index=False)
    c = counts(f)
    bey("funnel_counts.json").write_text(json.dumps(c, indent=1, default=int))
    print(json.dumps(c, indent=1, default=int))
    st = f[(f.set == "start") & (f.stage_out > 0)]
    codes = st.fail_codes.fillna("").str.split(",").explode()
    print("start fail codes (any stage):", codes[codes != ""].value_counts().to_dict())
    first = st[st.stage_out < 4].fail_codes.str.split(",").str[0].value_counts()
    print("start first fail code:", first.to_dict())


if __name__ == "__main__":
    main()
