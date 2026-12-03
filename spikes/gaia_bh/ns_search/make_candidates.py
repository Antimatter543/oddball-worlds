"""Assemble ``results/gaia_bh/gaia_ns_candidates.csv``: every stage-2 survivor with key numbers,
a tier and the reason for it.

Rows: all 104 non-BH-table sources that pass step 5 (orbit quality). Stage-2 hard exclusions
(dark mass 16th pct <= 1.4 with each source's own parallax bias; off the main sequence;
scan-angle failure; image flags) put a row in tier X. Tiers are set by rules, written out here so they can be
argued with:

* ``A``  refit from the per-visit astrometry passes every test (published chi2 reproduced,
  global period search returns the published period, bootstrap meets the DR4 BH paper's
  criterion with >= 80% of resamples at the period, scan-angle-only injections never land there,
  white-noise searches never reach the observed improvement, toy blend models fit far worse),
  refit dark mass 16th pct >= 1.4, significance >= 15, no scan-angle warning, period < 1500 d
  (well inside the ~1900-day data span), and no earlier publication as a candidate.
* ``B``  refit passes, but one of: refit mass 16th pct < 1.4, a scan-angle warning, P >= 1500 d,
  significance < 15, or already published as a neutron-star candidate (known, not new).
* ``C``  refit run and at least one refit test fails.
* ``D``  long-period (>= 130 d), away from scan-law and pile-up periods, passed the catalogue
  vetting, not refit (cap of ten refits).
* ``X``  removed by a stage-2 hard exclusion (listed so the cut is visible).

Added in the verification pass (2026-12-04), see ``dr4_mass_verdict``: DR4's own published
companion mass (``nss_masses``; for joint astrometric + RV solutions it is driven by the RV
amplitude) is checked too. A median at or below 1.4 sends a refit source to C; a 16th
percentile at or below 1.4 is a B doubt. Before this rule 1850894135919411840 was B with
an astrometry-only mass of 1.50-1.56-1.62, while DR4's own mass for it is 1.20-1.39-1.59.
Also added then: a catalogue mass with log-width (ln p84 - ln p16)/2 above ``upscatter.S_MAX``
(0.12) is a B doubt, because at that precision the number of sources above the 1.4 cut is no
larger than the number expected from lighter companions measured high (``upscatter.py``).

Mass columns (all for a dark companion, Msun, percentiles 16-50-84):

* ``m2_cat_*``     catalogue Monte Carlo (``select_dark.mc_masses``): DR4's published a0,
                   parallax (own bias + 7 uas) and P drawn independently, m1 split-normal.
                   The primary mass of the write-up.
* ``dr4_m2_*``     DR4's own ``nss_masses`` (m2_lower, m2, m2_upper; method in
                   ``dr4_mass_method``).
* ``m2_cov_*``     12-parameter linearised covariance of the per-visit fit
                   (``mass_cov.py``), draws in Thiele-Innes space (refit sources only).
* ``refit_boot_m2_*`` bootstrap of the per-visit refit (``refit.py``; a stability check: its
                   centre sits a few % high because resampled a0 is biased upwards).
* ``rvs_li_*``     DR4's line-integral RV orbit (``rvs_two_body_orbit``), where it exists; K
                   over the dark-companion prediction in ``rvs_li_k_over_pred``.
* ``rv_k_m2_*``    from the Gaia epoch-RV amplitude K, P, e, the astrometric inclination and
                   m1, without the parallax or a0 (``rv_standout.py``; where run).

Before the refit rules: a source whose Gaia epoch RVs (independent of an ``Orbital`` solution;
``rv_epochs.py``) move > 3 sigma less than a dark companion needs goes to C (E if short-period),
whatever else it passes. Agreement (within 2 sigma, error < 30% of the prediction) is noted in
the reason. DR3 orbits (``dr3_nss.py``), Gaia light-curve statistics (``lc_gaia.py``) and DR4
neighbours (``neighbours.py``) are added as columns.
* ``E``  short period (< 130 d), within 3% of a scan-law period or in a period pile-up
  (> 2x the smooth expectation): the regime where DR4 orbits of this kind are mostly spurious.
  Kept for completeness, not recommended.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/make_candidates.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "deepdive_099"))

import numpy as np
import pandas as pd
from common import OUT, RESULTS, SUB
from pileup import excess
from upscatter import S_MAX, log_width

OUTD = OUT / "ns_search"
REFIT = OUTD / "refit"


def chi2_no_jitter(sid: int, solution_type: str) -> tuple[float, float]:
    """chi2 of the published orbit with the formal per-visit errors, and obj_func_value."""
    import refit as rf
    from model import model_w, published_params

    tr, _, _, b, row = rf.load(sid, solution_type)
    p5, ti = published_params(row, tr.ra0.iloc[0], tr.dec0.iloc[0])
    r = b.w - model_w(b, p5, ti, row.period, row.eccentricity, row.t_periastron)
    return float(np.sum((r / b.sig) ** 2)), float(row.obj_func_value)


def dr4_mass_verdict(m2_p50, m2_p16, limit: float = 1.4) -> str:
    """DR4's own companion mass against the limit: "fail" if its median is at or below it,
    "doubt" if only its 16th percentile is, else "ok" (also "ok" when DR4 gives no mass)."""
    if pd.notna(m2_p50) and m2_p50 <= limit:
        return "fail"
    if pd.notna(m2_p16) and m2_p16 <= limit:
        return "doubt"
    return "ok"


def refit_summary(sid: int, period: float, solution_type: str) -> dict:
    f = REFIT / f"{sid}.json"
    if not f.exists():
        return {}
    r = json.loads(f.read_text())
    bl = r["blend_model"]
    blend_dchi = min(bl["background"]["chi2_best_blend"], bl["companion"]["chi2_best_blend"]) \
        - bl["chi2_orbit"]  # fmt: skip
    nul = r["null_white_noise"]
    m = r.get("masses", {})
    q = m.get("m2_p02_16_50_84_98", [np.nan] * 5)
    out = {
        "refit_n_transits": r["data"]["binned_transits"],
        "refit_chi2_pub_jitter": r["reproduce"]["chi2_at_published"],
        "refit_dchi2_vs_single_star": r["global"]["delta_chi2_best"],
        "refit_best_period": r["global"]["best"]["period"],
        "refit_best_matches": r["global"]["best_matches_published"],
        "refit_null_max_dchi2": nul["dchi2_q50_95_99_max"][3],
        "refit_inj_frac_at_P": r["injection_scan_angle"]["frac_within_3pct"],
        "refit_boot_frac_at_P": r["bootstrap"]["frac_within_3pct"],
        "refit_boot_paper_pass": r["bootstrap"]["paper_criterion_pass"],
        "refit_blend_dchi2": blend_dchi,
        "refit_boot_m2_p16": q[1], "refit_boot_m2_p50": q[2], "refit_boot_m2_p84": q[3],
        "refit_boot_m2_frac_lt_1p4": m.get("frac_m2_lt_1p4", np.nan),
    }  # fmt: skip
    # the jackknife: every drop-one-year search must still find the same peak, i.e. within half
    # a frequency resolution element (0.5 / span) of P. (A 3% window is too tight for P ~ 1000 d:
    # dropping a year of a 3-year orbit moves the best period by ~5% without changing the peak.)
    span = r["data"]["span_days"]
    jk = [abs(1 / j["period"] - 1 / period) * span for j in r["drop_one_year"]]
    out["refit_jackknife_max_df_span"] = max(jk)
    out["refit_jackknife_ok"] = bool(max(jk) < 0.5)
    # the published chi2 must be reproduced; joint astrometric + RV solutions also fit RVs,
    # so their obj_func_value is larger than the astrometric chi2 alone
    out["refit_chi2_pub"], out["refit_obj_func"] = chi2_no_jitter(sid, solution_type)
    joint = "SB1" in solution_type
    ratio = out["refit_chi2_pub"] / out["refit_obj_func"]
    out["refit_reproduced"] = bool(abs(ratio - 1) < 0.01 or (joint and ratio < 1))
    out["refit_pass"] = bool(out["refit_reproduced"] and out["refit_best_matches"]
                             and out["refit_boot_paper_pass"] and out["refit_boot_frac_at_P"] >= 0.8
                             and out["refit_inj_frac_at_P"] < 0.05
                             and out["refit_null_max_dchi2"] < out["refit_dchi2_vs_single_star"]
                             and out["refit_blend_dchi2"] > 25 and out["refit_jackknife_ok"])  # fmt: skip
    return out


def main():
    v = pd.read_parquet(OUTD / "stage2_vetted_s5.parquet")
    lit = pd.read_parquet(OUTD / "lit_check_s5.parquet")
    mc = pd.read_parquet(OUTD / "stage1_mc.parquet", columns=["period", "m1", "m2_mc_p16"])
    ref = mc[(mc.m2_mc_p16 > 1.4) & (mc.m1 <= 1.2)].period.to_numpy()
    lc = json.loads((OUTD / "lc_gaia.json").read_text())["sources"] if (
        OUTD / "lc_gaia.json").exists() else {}  # fmt: skip
    v = v[~v.in_bh_table].copy()
    v["pileup_excess"] = excess(v.period.to_numpy(), ref)
    v["hard_exclusion"] = [
        "; ".join(k for k, bad in (
            (f"mass 16th pct {m:.2f} <= 1.4 with own parallax bias", m <= 1.4),
            (f"{c} (dG_ms {g:+.2f})", c != "main sequence"),
            (f"scan-angle fail (ampl35/err {a:.1f} > 5, P < 1 yr)", bool(sf)),
            ("image flags (ipd)", bool(iw) if pd.notna(iw) else False)) if bad)
        for m, c, g, a, sf, iw in zip(v.m2_mc_p16, v.cmd_class, v.dG_ms,
                                      v.ss_astro_scanangle_ampl35_over_error, v.scan_fail,
                                      v.ipd_warn, strict=True)]  # fmt: skip
    v = v.merge(lit, on="source_id", how="left")
    d3 = pd.read_parquet(OUTD / "dr3_nss_s5.parquet")
    d3 = d3.rename(columns={"nss_solution_type": "dr3_solution_type", "period": "dr3_period_d"})
    v = v.merge(d3[["source_id", "dr3_solution_type", "dr3_period_d", "dr3_a0_mas", "dr3_k1_kms"]],
                on="source_id", how="left")  # fmt: skip
    rows = []
    for r in v.itertuples():
        rec = {"source_id": r.source_id, "ra": r.ra, "dec": r.dec,
               "distance_pc": 1000 / (r.parallax - r.plx_bias), "G": r.gs_phot_g_mean_mag,
               "bp_rp0": r.bp_rp0, "abs_g0": r.abs_g0, "dG_ms": r.dG_ms,
               "solution_type": r.solution_type, "period_d": r.period,
               "period_err_d": r.period_error, "ecc": r.eccentricity,
               "a0_mas": r.semi_major_axis, "significance": r.significance,
               "m1": r.m1, "m1_lo": r.m1_lower, "m1_hi": r.m1_upper,
               "m2_cat_p16": r.m2_mc_p16, "m2_cat_p50": r.m2_mc_p50, "m2_cat_p84": r.m2_mc_p84,
               "m2_cat_frac_lt_1p4": r.frac_m2_lt_1p4,
               "dr4_mass_method": r.combination_method, "dr4_m2_p16": r.m2_lower,
               "dr4_m2_p50": r.m2, "dr4_m2_p84": r.m2_upper,
               "near_scan_law": r.near_scan_law, "pileup_excess": r.pileup_excess,
               "scan_ampl35_over_err": r.ss_astro_scanangle_ampl35_over_error,
               "rv_n_transits": r.gs_rv_nb_transits, "rv_scatter_ratio": r.rv_scatter_ratio,
               "k_spec_over_pred": r.k_spec_over_pred, "phot_variable_flag": r.gs_phot_variable_flag,
               "lit_lists": r.lit_lists, "simbad_status": r.simbad_status,
               "simbad_main_id": getattr(r, "simbad_main_id", None),
               "in_shahaf24_table": r.in_shahaf24_wd_table,
               "dr3_solution_type": r.dr3_solution_type, "dr3_period_d": r.dr3_period_d,
               "dr3_a0_mas": r.dr3_a0_mas, "dr3_k1_kms": r.dr3_k1_kms,
               "k1_pred_dark": r.k1_pred, "hard_exclusion": r.hard_exclusion}  # fmt: skip
        rec.update(refit_summary(r.source_id, r.period, r.solution_type))
        s = lc.get(str(r.source_id))
        if s:
            rec["lc_robust_std_mmag"] = 1000 * s["robust_std_mag"]
            rec["lc_median_err_mmag"] = 1000 * s["median_err_mag"]
        rows.append(rec)
    c = pd.DataFrame(rows)
    rv = pd.read_parquet(OUTD / "rv_epochs_test.parquet")
    rv = rv.rename(columns={"independent": "rv_epochs_independent", "n_rv": "rv_epochs_n",
                            "A_over_kpred": "rv_epochs_A_over_kpred",
                            "A_over_kpred_err": "rv_epochs_A_over_kpred_err",
                            "sigma_below_pred": "rv_epochs_sigma_below_pred"})  # fmt: skip
    c = c.merge(rv[["source_id", "rv_epochs_n", "rv_epochs_independent", "rv_epochs_A_over_kpred",
                    "rv_epochs_A_over_kpred_err", "rv_epochs_sigma_below_pred"]],
                on="source_id", how="left")  # fmt: skip
    nb_f = OUTD / "neighbours_summary.parquet"
    if nb_f.exists():
        nb = pd.read_parquet(nb_f).rename(columns={"target": "source_id"})
        c = c.merge(nb[["source_id", "n_neighbours_5as", "closest_sep", "closest_dG"]]
                    .rename(columns={"closest_sep": "neighbour_sep_arcsec",
                                     "closest_dG": "neighbour_dG"}), on="source_id", how="left")  # fmt: skip
    cov_f = OUTD / "mass_cov.parquet"
    if cov_f.exists():
        cv = pd.read_parquet(cov_f)
        cv = cv.rename(columns={"m2cov_p16": "m2_cov_p16", "m2cov_p50": "m2_cov_p50",
                                "m2cov_p84": "m2_cov_p84", "m2cov_frac_lt_1p4": "m2_cov_frac_lt_1p4"})  # fmt: skip
        c = c.merge(cv[["source_id", "m2_cov_p16", "m2_cov_p50", "m2_cov_p84",
                        "m2_cov_frac_lt_1p4"]], on="source_id", how="left")  # fmt: skip
    # DR4's line-integral RV orbits (rvs_two_body_orbit, Bashi et al. arXiv:2612.02782): K from
    # the RVS cross-correlation functions summed along the orbit; same spectra as the epoch RVs,
    # different method. Fetched with bucket.cached_rows(..., tag="ns_s5") (verification pass).
    li_f = SUB / "RvsTwoBodyOrbit__ns_s5.parquet"
    if li_f.exists():
        li = pd.read_parquet(li_f).rename(columns={
            "semi_amplitude_primary": "rvs_li_k", "semi_amplitude_primary_error": "rvs_li_k_err",
            "period": "rvs_li_period", "eccentricity": "rvs_li_ecc"})  # fmt: skip
        c = c.merge(li[["source_id", "rvs_li_k", "rvs_li_k_err", "rvs_li_period", "rvs_li_ecc"]],
                    on="source_id", how="left")  # fmt: skip
        c["rvs_li_k_over_pred"] = c.rvs_li_k / c.k1_pred_dark
    rvk = []
    for f in sorted(OUTD.glob("rv_standout_*.json")):
        j = json.loads(f.read_text())["mass_from_K"]
        rvk.append({"source_id": int(f.stem.rsplit("_", 1)[1]), "rv_k_m2_p16": j["m2_p16_50_84"][0],
                    "rv_k_m2_p50": j["m2_p16_50_84"][1], "rv_k_m2_p84": j["m2_p16_50_84"][2],
                    "rv_k_m2_frac_lt_1p4": j["frac_lt_1p4"]})  # fmt: skip
    if rvk:
        c = c.merge(pd.DataFrame(rvk), on="source_id", how="left")
    # an independent RV test (Orbital solution, Gaia epoch RVs) that the star moves > 3 sigma less
    # than a dark companion needs refutes the dark-companion reading
    indep = c.rv_epochs_independent.astype("boolean").fillna(False).astype(bool)
    rv_bad = indep & (c.rv_epochs_sigma_below_pred > 3)
    rv_ok = indep & (c.rv_epochs_sigma_below_pred.abs() < 2) & (c.rv_epochs_A_over_kpred_err < 0.3)
    known = c.lit_lists.notna()
    short = (c.period_d < 130) | c.near_scan_law | (c.pileup_excess > 2)
    has_refit = c.get("refit_pass", pd.Series(np.nan, index=c.index)).notna()
    tier, why = [], []
    for i, x in c.iterrows():
        rv_note = (f"Gaia epoch RVs: amplitude {x.rv_epochs_A_over_kpred:.2f} +- "
                   f"{x.rv_epochs_A_over_kpred_err:.2f} of the dark-companion prediction")  # fmt: skip
        if x.hard_exclusion:
            tier.append("X")
            why.append("excluded at stage 2: " + x.hard_exclusion)
        elif rv_bad[i]:
            tier.append("E" if short[i] else "C")
            why.append(f"refuted: {rv_note} ({x.rv_epochs_sigma_below_pred:.0f} sigma below)")
        elif has_refit[i] and dr4_mass_verdict(x.dr4_m2_p50, x.dr4_m2_p16) == "fail":
            tier.append("C")
            why.append(f"DR4's own mass ({x.dr4_mass_method}) {x.dr4_m2_p16:.2f}-{x.dr4_m2_p50:.2f}-"
                       f"{x.dr4_m2_p84:.2f}: median <= 1.4 (astrometry-only "
                       f"{x.m2_cat_p16:.2f}-{x.m2_cat_p50:.2f}-{x.m2_cat_p84:.2f})"
                       + ("" if x.refit_pass else "; refit also fails"))  # fmt: skip
        elif has_refit[i] and not x.refit_pass:
            fails = [k for k, ok in (("published chi2 not reproduced", x.refit_reproduced),
                                     ("global search prefers another period", x.refit_best_matches),
                                     ("bootstrap", x.refit_boot_paper_pass and x.refit_boot_frac_at_P >= 0.8),
                                     ("scan-angle injections land at P", x.refit_inj_frac_at_P < 0.05),
                                     ("white-noise searches reach the signal", x.refit_null_max_dchi2 < x.refit_dchi2_vs_single_star),
                                     ("blend model competitive", x.refit_blend_dchi2 > 25),
                                     ("drop-one-year jackknife loses P", x.refit_jackknife_ok)) if not ok]  # fmt: skip
            tier.append("C")
            why.append("refit fails: " + "; ".join(fails))
        elif has_refit[i]:
            doubts = []
            if x.refit_boot_m2_p16 < 1.4:
                doubts.append(f"refit mass 16th pct {x.refit_boot_m2_p16:.2f} < 1.4")
            s_m = float(log_width(x.m2_cat_p16, x.m2_cat_p84))
            if s_m > S_MAX:
                doubts.append(f"mass too uncertain (log-width {s_m:.2f} > {S_MAX}): lighter "
                              "companions measured high could explain it")  # fmt: skip
            if dr4_mass_verdict(x.dr4_m2_p50, x.dr4_m2_p16) == "doubt":
                doubts.append(f"DR4's own mass 16th pct {x.dr4_m2_p16:.2f} <= 1.4")
            if x.scan_ampl35_over_err > 5:
                doubts.append(f"scan-angle amplitude {x.scan_ampl35_over_err:.1f} sigma (> 5)")
            if x.get("neighbour_sep_arcsec", np.nan) < 2 and x.get("neighbour_dG", np.nan) < 5:
                doubts.append(f"DR4 neighbour {x.neighbour_sep_arcsec:.2f}\" away, "
                              f"{x.neighbour_dG:.1f} mag fainter")  # fmt: skip
            if x.period_d >= 1500:
                doubts.append(f"P {x.period_d:.0f} d close to the data span")
            if x.significance < 15:
                doubts.append(f"significance {x.significance:.1f} < 15")
            if known[i]:
                doubts.append(f"already published ({x.lit_lists})")
            tier.append("B" if doubts else "A")
            why.append("refit passes" + (f"; {rv_note} (independent)" if rv_ok[i] else "")
                       + ("; " + "; ".join(doubts) if doubts else ""))  # fmt: skip
        elif short[i]:
            tier.append("E")
            why.append(f"P {x.period_d:.0f} d" + (" near scan law" if x.near_scan_law else "")
                       + (f", pile-up x{x.pileup_excess:.1f}" if x.pileup_excess > 2 else ""))  # fmt: skip
        else:
            tier.append("D")
            why.append(
                "catalogue vetting only (not refit)"
                + (f"; {rv_note} (independent)" if rv_ok[i] else "")
                + (f"; known: {x.lit_lists}" if known[i] else "")
            )
    c.insert(1, "tier", tier)
    c.insert(2, "reason", why)
    c = c.drop(columns="hard_exclusion").sort_values(
        ["tier", "significance"], ascending=[True, False]
    )
    c.to_csv(RESULTS / "gaia_ns_candidates.csv", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    print(c.tier.value_counts().sort_index().to_string())
    cols = ["source_id", "tier", "reason", "distance_pc", "G", "period_d", "m1", "m2_cat_p16",
            "dr4_m2_p16", "dr4_m2_p50", "refit_boot_m2_p16", "significance"]  # fmt: skip
    print(c[c.tier <= "C"][[k for k in cols if k in c]].to_string())


if __name__ == "__main__":
    main()
