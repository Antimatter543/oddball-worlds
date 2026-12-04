"""Stage 4 verdicts, tiers and the two result tables.

Per start-set survivor of stages 1-3 (and, identically, per control that reached stage 4), each
check is recorded as ``pass`` / ``fail`` / ``doubt`` / ``not checked (<why>)``:

* ``rv_epochs`` (Gaia epoch RVs, the data behind an SB1 orbit, so NOT independent): the
  scrambled-epoch false-alarm rate of the period search, including the look-elsewhere effect
  (fail above 5%, doubt between 1% and 5%), and robustness of K to dropping the two most extreme epochs (fail if K falls
  below 70%). From ``sb1_epochs.py``.
* ``refit`` (astrometric orbits): per-visit refit with bootstrap (``ns_search/refit.py``), the
  DR4 paper's credibility test; fail if the paper criterion fails. Not independent.
* ``astrometry`` (Gaia per-visit astrometry, independent of the RVs): joint fit
  (``joint_run.py``). Pass if the light-centre orbit has the size and orientation a dark
  companion needs (``jointfit.agrees``); fail if R = a1 plx / a0 > 1.4 at 84% confidence while
  injections of the dark-companion version of the same RV orbit at the real epochs agree in at
  least half the cases (so the astrometry would have shown a dark companion), or if R < 0.7 at
  84% while the RVs show a clear orbit; doubt if the astrometric residuals are > 5x the errors
  (blend or systematics); otherwise doubt.
* ``ground_rv`` (APOGEE / LAMOST / GALAH / RAVE): amplitude of the predicted RV curve fitted to
  the survey epochs with one offset per survey (``evidence.multi_fit``). Pass if the amplitude is
  > 3 sigma and within 0.5-1.5 K; fail if it is < 0.5 K at 3 sigma with a predicted spread
  > 3x the errors; one epoch only is "not checked" (it fixes only its own offset).
* ``light_curve`` (Gaia G epoch photometry, ZTF): the smallest ellipsoidal signal the orbit
  allows (sin i = 1, m2 at its 16th percentile, radius from luminosity and Teff) against the 95%
  upper limit at P/2; fail if the limit is below half the minimum prediction; an eclipse-like
  dip (dip_z > 5 at P) or a detected P/2 signal larger than 3x the prediction is a doubt
  (luminous companion or a different system).
* ``uv`` (GALEX NUV): NUV - G against a blackbody at the star's Teff; excess > 1 mag is a doubt
  (hot companion).
* ``xray_radio``: any detection within the match radius is recorded (a detached BH binary is
  normally X-ray quiet, so it is never a cut), with the footprint used.

Tier (only for sources with no ``fail``): A = passes in at least three independent data types
(astrometry, ground RVs, light curve count; Gaia epoch RVs do not), B = two, C = one or none.

Outputs: ``results/gaia_bh/gaia_bh_beyond_candidates.csv`` (every stage-4 target, start and
control), ``results/gaia_bh/gaia_bh_beyond_funnel.csv`` (counts per stage), figures in
``docs/img/``.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/beyond/assess.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import bcommon  # noqa: F401  (import path)
import numpy as np
import pandas as pd
from bcommon import GAIA_BH123, RESULTS, bey

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lightcurves"))

FAR_FAIL = 0.05  # scrambled-null false-alarm rate above which a check fails
FAR_PASS = 0.01  # ... and below which it passes outright (between: doubt)
K_DROP_MIN = 0.7
# longest period ns_search/refit.py searches (1 / F_LO). Not imported: refit pulls in
# deepdive_099/analyse.py, which would shadow lightcurves/analyse.py here.
REFIT_PMAX = 3000.0
AST_CHI2_MAX = 5.0  # astrometric residuals per transit (chi2/n) above which the fit is not trusted
XRAY = {"erass1": "eROSITA eRASS1 (western Galactic half only)",
        "rosat": "ROSAT 2RXS (all sky, shallow)", "xmm": "4XMM-DR13 (pointed)",
        "chandra": "CSC 2.0 (pointed)", "swift": "2SXPS (pointed)",
        "vlass": "VLASS epoch 1 (dec > -40)"}  # fmt: skip
INDEPENDENT = ("astrometry", "ground_rv", "light_curve")


# ------------------------------------------------------------------ individual checks
def check_rv_epochs(s) -> tuple[str, str]:
    if s is None or s.get("status") != "ok":
        return "not checked", (s or {}).get("status", "no epoch RVs")
    why = (f"FAR {s['far']:.3f} ({int(s['null_n'])} shuffles), best period "
           f"{s['search_best_period']:.3g} d, K without 2 extreme epochs "
           f"{s['K_drop2_over_K']:.2f} K")  # fmt: skip
    if s["far"] > FAR_FAIL or s["K_drop2_over_K"] < K_DROP_MIN:
        return "fail", why
    if s["far"] > FAR_PASS:
        return "doubt", why + f"; FAR between {FAR_PASS} and {FAR_FAIL}"
    if not s["search_finds_published"]:
        return "doubt", why + "; search prefers another period"
    return "pass", why


def check_refit(sid: int, kind: str, period: float) -> tuple[str, str]:
    """Per-visit refit with a 100-draw bootstrap (``ns_search/refit.py --flags-tag beyond``), the
    DR4 paper's credibility test for astrometric orbits. Same data as the orbit: not independent."""
    if kind == "sb1":
        return "not checked", "RV-only orbit"
    fp = bey("refit") / f"{sid}.json"
    if not fp.exists():
        return "not checked", "not run"
    b = json.loads(fp.read_text()).get("bootstrap")
    if not b:
        return "not checked", "refit did not finish"
    if period > 0.95 * REFIT_PMAX:
        # the refit's period search stops at 1/F_LO: a longer period cannot be recovered, so
        # the bootstrap says nothing (Gaia BH3, 4143 d, would otherwise "fail")
        return "not checked", (f"period {period:.0f} d beyond the refit's search range "
                               f"({REFIT_PMAX:.0f} d)")  # fmt: skip
    why = (f"bootstrap period p16-84 {b['period_p16_50_84'][0]:.1f}-{b['period_p16_50_84'][2]:.1f} d, "
           f"{b['frac_within_3pct']:.0%} within 3% of the published period")  # fmt: skip
    return ("pass" if b["paper_criterion_pass"] else "fail"), why


def check_astrometry(j) -> tuple[str, str]:
    if j is None or j.get("status") != "ok":
        return "not checked", (j or {}).get("status", "no joint fit (no per-visit astrometry)")
    why = (f"R = {j['ratio_p50']:.2f} [{j['ratio_p16']:.2f}, {j['ratio_p84']:.2f}], astrometric "
           f"orbit dchi2 {j['ast_orbit_dchi2']:.0f}, RV-orbit FAR {j['null_far']:.3f}")  # fmt: skip
    inj = j.get("inject_frac_agree", np.nan)
    red = j["chi2_ast"] / j["n_ast"]
    if red > AST_CHI2_MAX:
        return "doubt", why + f"; astrometric residuals chi2/n = {red:.0f}: fit not trusted"
    if j.get("null_agrees") and j["null_far"] <= FAR_FAIL:
        return "pass", why
    if j["ratio_p16"] > 1.4 and np.isfinite(inj) and inj >= 0.5:
        return "fail", why + f"; a dark companion would have agreed in {inj:.0%} of injections"
    if j["ratio_p84"] < 0.7 and j["rv_dchi2"] >= 25:
        return "fail", why + "; the RVs show a smaller orbit than the light centre needs"
    return "doubt", why + (f"; injections agree {inj:.0%}" if np.isfinite(inj) else "")


def check_ground_rv(ext: pd.DataFrame, r) -> tuple[str, str, dict]:
    from evidence import multi_fit

    if ext is None or not len(ext):
        return "not checked", "no survey RV epochs within the match radius", {}
    if len(ext) < 2:
        return "not checked", f"one {ext.survey.iloc[0]} epoch only (fixes its own offset)", {}
    m = multi_fit(ext.t.to_numpy(), ext.rv.to_numpy(), ext.err.to_numpy(), ext.survey, r)
    k = r.semi_amplitude_primary
    if not np.isfinite(k):  # astrometric orbit: the K a dark companion implies
        from orbit import k1_from_astrometry

        k = float(k1_from_astrometry(r.semi_major_axis, r.plx, r.period, r.inclination,
                                     r.eccentricity))  # fmt: skip
    why = (f"{m['n']} epochs ({','.join(sorted(set(ext.survey)))}): amplitude "
           f"{m['A']:.1f} +- {m['A_err']:.1f} for K {k:.1f} km/s")  # fmt: skip
    if m["spread"] == 0 or m["A_err"] > k:
        return "not checked", why + " (the epochs do not constrain the amplitude)", m
    if m["A"] > 3 * m["A_err"] and 0.5 <= m["A"] / k <= 1.5:
        return "pass", why, m
    if m["A"] + 3 * m["A_err"] < 0.5 * k:
        return "fail", why, m
    return "doubt", why, m


def predicted_ellipsoidal(r) -> float:
    import physics as ph

    teff = r.teff if np.isfinite(r.teff) else r.g3_teff_gspphot
    r1 = float(ph.radius_from_lum(r.abs_g0, teff)) if np.isfinite(r.abs_g0) else np.nan
    m2 = r.m2_p16 if np.isfinite(r.m2_p16) else r.m2_cons
    if not (np.isfinite(r1) and np.isfinite(m2) and np.isfinite(r.m1) and 0.1 < r1 < 300):
        return np.nan
    base, _, _ = ph.ellipsoidal_amp(r.m1, m2, r1, r.period, 90.0, 0.0)
    return float(ph.frac_to_mag(base))


def check_light_curve(r) -> tuple[str, str, list]:
    import series
    from analyse import analyse_series

    pred = predicted_ellipsoidal(r)
    recs = []
    for s in series.gaia(r.source_id) + series.ztf(r.source_id):
        if s.band not in ("G", "zg", "zr"):
            continue
        try:
            a = analyse_series(s, r.period)
        except Exception as e:  # noqa: BLE001
            a = {"survey": s.survey, "band": s.band, "error": repr(e)[:120]}
        recs.append(a)
    if not recs:
        return "not checked", "no Gaia epoch photometry or ZTF light curve", recs
    ok = [a for a in recs if a.get("testable_P2")]
    if not ok:
        return "not checked", "light curves too short or sparse to test P/2", recs
    best = min(ok, key=lambda a: a["ul95_P2"])
    why = (f"min. predicted ellipsoidal {pred * 1e3:.1f} mmag; {best['survey']} {best['band']} "
           f"P/2 amplitude {best['amp_P2'] * 1e3:.1f} mmag (95% limit {best['ul95_P2'] * 1e3:.1f})")  # fmt: skip
    dips = [a for a in recs if a.get("dip_z", 0) > 5]
    if not np.isfinite(pred):
        return "not checked", why + " (no radius for a prediction)", recs
    if best["ul95_P2"] < 0.5 * pred:
        return "fail", why + ": the star does not stretch as the orbit requires", recs
    big = [a for a in ok if a.get("det_P2") and a["amp_P2"] > 3 * pred]
    if dips or big:
        return "doubt", why + ("; eclipse-like dip" if dips else "") + (
            "; P/2 signal 3x the prediction" if big else ""), recs  # fmt: skip
    seen = [a for a in ok if a.get("det_P2") and pred / 3 <= a["amp_P2"] <= 3 * pred]
    if seen:
        return "pass", why + ": ellipsoidal signal of the predicted size seen", recs
    # the limit is above the prediction: consistent, but no evidence either way
    return "consistent", why, recs


def check_uv(galex: pd.DataFrame | None, r) -> tuple[str, str]:
    from photometry import bb_nuv_minus_g

    if galex is None:
        return "not checked", "GALEX not queried"
    g = galex[(galex.source_id == r.source_id) & (galex.sep_arcsec <= 3.0)]
    teff = r.teff if np.isfinite(r.teff) else r.g3_teff_gspphot
    pred = bb_nuv_minus_g(teff) if np.isfinite(teff) else np.nan
    if not len(g):
        return "not checked", "no GALEX AIS detection within 3\" (coverage not separated)"
    nuv = pd.to_numeric(g.sort_values("sep_arcsec").iloc[0].get("NUVmag", np.nan), errors="coerce")
    if not (np.isfinite(nuv) and np.isfinite(pred)):
        return "not checked", "no NUV magnitude or Teff"
    ex = (r.G + pred) - nuv - r.ag * 1.6  # A_NUV ~ 2.6 A_G - A_G
    why = f"NUV {nuv:.2f}, excess {ex:+.2f} mag over a {teff:.0f} K blackbody"
    return ("doubt" if ex > 1.0 else "consistent"), why


def xray_radio(load, sid) -> str:
    from xmatch import XCATS

    out = []
    for k in XRAY:
        d = load(k)
        if d is None:
            out.append(f"{k}: not queried")
            continue
        m = d[(d.source_id == sid) & (d.sep_arcsec <= XCATS[k][3])]
        out.append(f"{k}: {'DETECTED' if len(m) else 'none'}")
    return "; ".join(out)


# ------------------------------------------------------------------ assembly
def tier(checks: dict) -> str:
    if any(v[0] == "fail" for v in checks.values()):
        return "rejected"
    n = sum(checks[k][0] == "pass" for k in INDEPENDENT if k in checks)
    return {0: "C", 1: "C", 2: "B"}.get(n, "A")


def build():
    import evidence as E
    import evidence_fetch as EF

    E.load = EF.load  # survey RVs from this search's cache
    f = pd.read_parquet(bey("funnel.parquet"))
    gs = pd.read_parquet(bey("../subsets/GaiaSource__beyond.parquet"),
                         columns=["source_id", "teff", "logg", "mh", "fraction_double_lined",
                                  "ruwe", "vbroad"]).rename(columns={"ruwe": "ruwe_dr4"})  # fmt: skip
    t = pd.read_parquet(bey("stage4_targets.parquet"))
    d = f[f.source_id.isin(t.source_id)].merge(gs, on="source_id", how="left")
    d["teff"] = d.teff.astype(float)
    sb1 = pd.read_parquet(bey("sb1_epochs.parquet")).set_index("source_id") \
        if bey("sb1_epochs.parquet").exists() else pd.DataFrame()  # fmt: skip
    if bey("sb1_precise.json").exists() and len(sb1):
        # longer scrambled nulls (``sb1_epochs.py --precise``) replace the 200-shuffle values
        for k, v in json.loads(bey("sb1_precise.json").read_text()).items():
            if int(k) in sb1.index:
                sb1.loc[int(k), ["far", "null_n"]] = [v["far"], v["null_n"]]
    jt = pd.read_parquet(bey("joint.parquet")).set_index("source_id") \
        if bey("joint.parquet").exists() else pd.DataFrame()  # fmt: skip
    lit = pd.read_parquet(bey("literature.parquet")).set_index("source_id") \
        if bey("literature.parquet").exists() else pd.DataFrame()  # fmt: skip
    try:
        ext = E.external_rvs()
    except Exception:  # noqa: BLE001
        ext = pd.DataFrame(columns=["source_id"])
    galex = EF.load("galex")
    import xmatch as X

    E.load = X.load  # controls: the first look's caches
    try:
        ext_ctl = E.external_rvs()
    except Exception:  # noqa: BLE001
        ext_ctl = pd.DataFrame(columns=["source_id"])
    E.load = EF.load
    galex_ctl = X.load("galex")
    rows, lcs = [], {}
    for r in d.itertuples():
        sid = int(r.source_id)
        start = r.set == "start"
        c = {}
        s = sb1.loc[sid].to_dict() if sid in sb1.index else None
        c["rv_epochs"] = check_rv_epochs(s) if r.kind == "sb1" else (
            "not checked", "astrometric orbit: epoch RVs enter the joint fit instead")  # fmt: skip
        c["refit"] = check_refit(sid, r.kind, r.period)
        c["astrometry"] = check_astrometry(jt.loc[sid].to_dict() if sid in jt.index else None)
        # identical checks for start and control; only the catalogue cache differs
        ex_, gx_, ld_ = (ext, galex, EF.load) if start else (ext_ctl, galex_ctl, X.load)
        e = ex_[ex_.source_id == sid] if len(ex_) else ex_
        st, why, _ = check_ground_rv(e, r)
        c["ground_rv"] = (st, why)
        st, why, recs = check_light_curve(r)
        c["light_curve"] = (st, why)
        lcs[sid] = recs
        c["uv"] = check_uv(gx_, r)
        xr = xray_radio(ld_, sid)
        tr = tier(c)
        lr = lit.loc[sid].to_dict() if sid in lit.index else {}
        o = {"source_id": sid, "set": r.set, "label": r.label, "grade": r.confidence_level,
             "refute_reason": r.refute_reason, "combination_method": r.combination_method,
             "kind": r.kind, "G": r.G, "teff": r.teff if np.isfinite(r.teff) else r.g3_teff_gspphot,
             "mh": r.mh, "period_d": r.period, "ecc": r.eccentricity,
             "K_kms": r.semi_amplitude_primary, "K_sig": r.semi_amplitude_primary / r.semi_amplitude_primary_error
             if r.kind == "sb1" else np.nan, "m1": r.m1, "m2_cons_msun": r.m2_cons,
             "m2_p16": r.m2_p16, "m2_p50": r.m2_p50, "alpha_min_mas": r.alpha_min_mas,
             "fraction_double_lined": r.fraction_double_lined, "ruwe_dr3": r.g3_ruwe,
             "funnel_doubts": r.doubts, "stage4_verdict": tr,
             "fail_reasons": " | ".join(f"{k}: {v[1]}" for k, v in c.items() if v[0] == "fail"),
             "n_independent_pass": sum(c[k][0] == "pass" for k in INDEPENDENT),
             "simbad": f"{lr.get('simbad_main_id', '')} {lr.get('simbad_otype', '')} "
                       f"({lr.get('simbad_nbref', '')} refs)" if lr.get("simbad_main_id") else
                       lr.get("simbad_status", "not checked"),
             "in_lit_lists": ",".join(k[3:] for k, v in lr.items() if k.startswith("in_") and v is True),
             "xray_radio": xr}  # fmt: skip
        for k, (st, why) in c.items():
            o[f"{k}_status"], o[f"{k}_detail"] = st, why
        o["cheapest_next"] = cheapest(o)
        rows.append(o)
    out = pd.DataFrame(rows)
    out["metallicity_rank"] = out.groupby("set").mh.rank(method="min")  # low [M/H] first
    return out, lcs, ext


def cheapest(o) -> str:
    if o["stage4_verdict"] == "rejected":
        return "none needed (rejected)"
    if o["kind"] == "sb1":
        return ("2-3 medium-resolution spectra (R~5000) at predicted RV extremes: a swing of "
                f"~{2 * o['K_kms']:.0f} km/s confirms the orbit, none kills it")  # fmt: skip
    return "2-3 RV epochs at predicted extremes; compare with K from astrometry"


def funnel_table(out: pd.DataFrame) -> pd.DataFrame:
    f = pd.read_parquet(bey("funnel.parquet"))
    rows = []

    def add(name, sel):
        for setname, grp in (("start", f.set == "start"), ("control all", f.set == "control"),
                             ("control grade 1", (f.set == "control") & (f.confidence_level == 1)),
                             ("control grade 2", (f.set == "control") & (f.confidence_level == 2)),
                             ("control grade 3", (f.set == "control") & (f.confidence_level == 3)),
                             ("Gaia BH1-3", f.source_id.isin(GAIA_BH123.values()))):  # fmt: skip
            rows.append({"stage": name, "set": setname, "n": int((sel & grp).sum())})

    add("0 in (m2_lower > 3 / BH table)", f.stage_out >= 0)
    add("0 usable single-lined orbit", f.stage_out >= 1)
    add("1 orbit credible (incl. pulsation, Roche)", f.stage_out >= 2)
    add("2 m2 > 3 Msun at 84% with a trusted m1 (else mass-function floor)", f.stage_out >= 3)
    add("3 dark (light test / orbit-size ratio / AMRF / astrometry quiet)", f.stage_out >= 4)
    # stage 4 counts only sources that passed stages 1-3 (calibrators that did not are in the
    # candidates table but not counted here)
    reached = f.stage_out >= 4
    s4 = f.source_id.isin(out[out.stage4_verdict != "rejected"].source_id)
    add("4 no stage-4 fail", reached & s4)
    for t_ in ("A", "B", "C"):
        add(f"4 tier {t_}", reached & f.source_id.isin(out[out.stage4_verdict == t_].source_id))
    return pd.DataFrame(rows)


def main():
    out, lcs, ext = build()
    RESULTS.mkdir(parents=True, exist_ok=True)
    out.to_csv(RESULTS / "gaia_bh_beyond_candidates.csv", index=False)
    ft = funnel_table(out)
    up = json.loads(bey("upscatter_bh.json").read_text())["total"]
    ft = pd.concat([ft, pd.DataFrame([{"stage": "expected false survivors of stages 1-3 "
                                       "(mass up-scatter)", "set": "start",
                                       "n": round(up["expected_false_survivors"], 2)}])])  # fmt: skip
    ft.to_csv(RESULTS / "gaia_bh_beyond_funnel.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 120)
    print(ft.pivot_table(index="stage", columns="set", values="n", sort=False).to_string())
    for k in ("rv_epochs", "refit", "astrometry", "ground_rv", "light_curve", "uv"):
        print(k, out.groupby("set")[f"{k}_status"].value_counts().to_dict())
    print(out[["source_id", "set", "label", "G", "period_d", "K_kms", "stage4_verdict",
               "rv_epochs_status", "astrometry_status", "ground_rv_status",
               "light_curve_status"]].to_string())  # fmt: skip
    bey("assess_lightcurves.json").write_text(json.dumps({str(k): v for k, v in lcs.items()},
                                                         default=str, indent=1))  # fmt: skip
    import figures

    figures.make(out, ext)


if __name__ == "__main__":
    main()
