"""Refit one candidate's DR4 astrometric orbit from its per-visit data and stress-test it.

The ``deepdive_099/analyse.py`` recipe, for any source (reusing its ``epochs`` and ``model``
modules), with smaller default resampling counts so ~10 sources fit in an afternoon:

  1. rebuild the NSS input (binned transits, ``nss_epoch_flags``) and evaluate the published
     orbit. ``obj_func_value`` is reproduced by the chi2 with the formal per-visit errors (no
     jitter; checked on sources with and without ``astrometric_jitter``; ``make_candidates.py``
     recomputes it). For joint astrometric + RV solutions it also contains the RV chi2, so it is
     larger. Every search below uses the more conservative errors with ``astrometric_jitter``
     added in quadrature (and TUWE scaling where ``tuwe_uncertainty_rescaled``);
  2. single star vs global period search (10 d .. 3000 d), refined best orbit, rival peaks;
  3. scan-angle harmonic models (k = 3,5 and 2-5), alone and on top of the orbit;
  4. injections of pure scan-angle signals and of white noise through the same search;
  5. drop-one-year jackknife, and a bootstrap with the DR4 BH paper's criterion (16th and 84th
     percentiles of P and a0 within 3.5 sigma of the published values);
  6. companion mass from the bootstrap orbits near the published period (m1 from nss_masses,
     parallax with its own tentative bias and 7 uas);
  7. toy blend model (``deepdive_099/blend_test.py``): a neighbour drifting in and out of the
     measurement window (coarse grid).

Output: ``outputs/gaia_bh/ns_search/refit/<source_id>.json``.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/ns_search/refit.py <source_id> [--nboot 200 --ninj 100]
"""

from __future__ import annotations

import datetime as dt
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
DD = HERE.parent / "deepdive_099"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(DD))

import blend_test as bt
import epochs as ep
import model as m
import numpy as np
import pandas as pd
from amrf import m2_dark
from analyse import harmonics, local_peaks, summ
from common import DR4, OUT, SUB
from epochs_fetch import votable_path

OUTD = OUT / "ns_search" / "refit"
NS = DR4 / "ns_search"
F_LO, F_HI = 1 / 3000.0, 1 / 10.0
FINE = {"df": 2.0e-5, "eccs": (0.0, 0.2, 0.4, 0.6, 0.8), "n_tp": 12}
COARSE = {"df": 4.0e-5, "eccs": (0.0, 0.3, 0.6), "n_tp": 8}
PLX_SYS = 0.007


def periods_grid(df):
    return 1.0 / np.arange(F_LO, F_HI + df, df)


def search(d, grid=COARSE, refine_top=True, n_start=3, steps=3):
    """Grid search, then non-linear refinement from the ``n_start`` deepest grid minima, each
    within +-``steps`` grid steps in frequency; the best refined orbit wins. (One start with a
    fixed +-10% window let refinements stop at the window edge for P ~ 1700-2000 d, where one
    coarse step is ~120 d and the coarse grid's best point can sit two steps from the minimum.)"""
    per = periods_grid(grid["df"])
    chi, arg = m.chi2_profile_fast(d, per, grid["eccs"], grid["n_tp"])
    k = int(np.argmin(chi))
    out = {"period_grid": float(per[k]), "chi2_grid": float(chi[k])}
    if refine_top:
        best = None
        for i in dict.fromkeys([k, *local_peaks(per, chi, n=n_start)]):
            f0 = 1.0 / per[i]
            lo = 1.0 / (f0 + steps * grid["df"])
            hi = 1.0 / max(f0 - steps * grid["df"], 0.5 * F_LO)
            r = m.refine(d, per[i], *arg[i], bounds_p=(lo, hi))
            r["at_bound"] = bool(min(r["period"] - lo, hi - r["period"]) < 1e-3 * r["period"])
            if best is None or r["chi2"] < best["chi2"]:
                best = r
        out.update(summ(best))
        out["refine_at_bound"] = best["at_bound"]
    return out, per, chi


def orbit_row(sid: int, solution_type: str) -> pd.Series:
    o = pd.concat([pd.read_parquet(NS / f, filters=[("source_id", "=", sid)])
                   for f in ("NssTwoBodyOrbit.parquet", "NssTwoBodyOrbitSupp.parquet")])  # fmt: skip
    o = o[o.solution_type == solution_type]
    if len(o) != 1:
        raise SystemExit(f"{sid}: {len(o)} {solution_type} rows")
    return o.iloc[0]


FLAGS = SUB / "NssEpochFlags__ns_refit.parquet"


def load(sid: int, solution_type: str):
    xml = votable_path(sid)
    if xml is None:
        raise SystemExit(f"{sid}: no epoch astrometry on disk (run epochs_fetch.py)")
    tr = ep.read_votable(xml)
    ccd = ep.per_ccd(tr)
    fl = pd.read_parquet(FLAGS)
    fl = fl[(fl.source_id == sid) & (fl.solution_type == solution_type)]
    row = orbit_row(sid, solution_type)
    b = ep.bin_transits(ccd, fl)
    return tr, ccd, fl, b, row


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("source_id", type=int)
    ap.add_argument("--solution-type", default="Orbital")
    ap.add_argument("--nboot", type=int, default=200)
    ap.add_argument("--ninj", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--flags-tag", default="ns_refit",
                    help="NssEpochFlags__<tag>.parquet holding this source's epoch flags")
    ap.add_argument("--outdir", default=None, help="output folder (default outputs/.../refit)")
    a = ap.parse_args(argv)
    global FLAGS, OUTD
    FLAGS = SUB / f"NssEpochFlags__{a.flags_tag}.parquet"
    if a.outdir:
        OUTD = Path(a.outdir)
    sid = a.source_id
    OUTD.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    t0 = time.time()
    res = {"utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"), "source_id": sid}
    tr, _ccd, fl, b0, row = load(sid, a.solution_type)
    jit = float(row.astrometric_jitter) if np.isfinite(row.astrometric_jitter) else 0.0
    scale = float(row.tuwe) if bool(row.tuwe_uncertainty_rescaled) else 1.0
    # fold the published error model into the data so every search below uses it
    b = b0.assign(sig=np.hypot(b0.sig * scale, jit))
    n = len(b)
    ra0, dec0 = tr.ra0.iloc[0], tr.dec0.iloc[0]
    res["data"] = {"transits_in_file": len(tr), "binned_transits": n,
                   "transits_flagged_used": int(fl.al_used.sum()) if len(fl) else None,
                   "ccd_obs_used": int(b.n_ccd.sum()),
                   "astrometric_n_good_obs_al": int(row.astrometric_n_good_obs_al),
                   "span_days": float(b.t_jd.max() - b.t_jd.min()),
                   "median_sigma_mas": float(b.sig.median()), "jitter_mas": jit,
                   "tuwe_scale": scale}  # fmt: skip

    # 1. reproduce
    p5, ti = m.published_params(row, ra0, dec0)
    r_pub = b.w - m.model_w(b, p5, ti, row.period, row.eccentricity, row.t_periastron)
    chi_pub = float(np.sum((r_pub / b.sig) ** 2))
    loc = m.refine(b, row.period, row.eccentricity, row.t_periastron)
    res["reproduce"] = {"chi2_at_published": chi_pub, "obj_func_value": float(row.obj_func_value),
                        "local_refit": summ(loc),
                        "published": {k: float(row[k]) for k in
                                      ["period", "period_error", "eccentricity", "t_periastron",
                                       "semi_major_axis", "semi_major_axis_error", "inclination",
                                       "parallax", "significance"]}}  # fmt: skip
    print("reproduce", json.dumps(res["reproduce"])[:500], flush=True)

    # 2. global search
    q5, _, chi5 = m.fit_5p(b)
    best, per, chi = search(b, FINE)
    pk = local_peaks(per, chi)
    res["global"] = {"best": best, "chi2_5p": chi5, "dof_5p": n - 5,
                     "delta_chi2_best": chi5 - best["chi2"],
                     "best_matches_published": bool(abs(best["period"] / row.period - 1) < 0.03),
                     "peaks": [{"period": float(per[i]), "chi2": float(chi[i]),
                                "dchi2_vs_best": float(chi[i] - chi[pk[0]])} for i in pk]}  # fmt: skip
    print("global", json.dumps(res["global"])[:600], flush=True)

    # 3. scan-angle models
    psi, sig, w = b.psi.to_numpy(), b.sig.to_numpy(), b.w.to_numpy()
    base5 = m.basis_5p(b.t_jd, psi, b.fw)
    orb = m.basis_orbit(b.t_jd.to_numpy(), psi, loc["period"], loc["ecc"], loc["t_peri"])
    sa = {"chi2_orbit": loc["chi2"]}
    for name, ks in {"K35": (3, 5), "K2345": (2, 3, 4, 5)}.items():
        h = harmonics(psi, ks)
        _, _, c_h = m.wls(np.column_stack([base5, h]), w, sig)
        _, _, c_oh = m.wls(np.column_stack([base5, orb, h]), w, sig)
        sa[name] = {"chi2_5p_plus_harm": c_h, "chi2_orbit_plus_harm": c_oh, "nharm": h.shape[1]}
    res["scan_angle_models"] = sa

    # 4. injections
    sd_orbit = float(np.std(orb @ loc["ti"]))
    inj, nul = [], []
    for _ in range(a.ninj):
        sig_h = harmonics(psi, (2, 3, 4, 5)) @ rng.normal(size=8)
        sig_h *= sd_orbit / np.std(sig_h)
        o, _, _ = search(b.assign(w=base5 @ q5 + sig_h + rng.normal(0, sig)), COARSE, False)
        inj.append(o["period_grid"])
        wi = base5 @ q5 + rng.normal(0, sig)
        o, _, _ = search(b.assign(w=wi), COARSE, False)
        _, _, c0 = m.wls(base5, wi, sig)
        nul.append(c0 - o["chi2_grid"])
    inj, nul = np.array(inj), np.array(nul)
    res["injection_scan_angle"] = {"n": len(inj), "signal_rms_mas": sd_orbit,
                                   "frac_within_3pct": float(np.mean(np.abs(inj / row.period - 1) < 0.03)),
                                   "top_periods": pd.Series(np.round(inj)).value_counts().head(6).to_dict()}  # fmt: skip
    res["null_white_noise"] = {"n": len(nul), "dchi2_q50_95_99_max":
                               np.quantile(nul, [0.5, 0.95, 0.99, 1.0]).tolist(),
                               "observed": chi5 - best["chi2"]}  # fmt: skip
    print("inj", res["injection_scan_angle"], res["null_white_noise"], flush=True)

    # 5. jackknife (drop one year) and bootstrap
    years = np.floor((b.t_jd - b.t_jd.min()) / 365.25).astype(int)
    res["drop_one_year"] = [{"year": int(y), "n_dropped": int((years == y).sum()),
                             "period": search(b[years != y].reset_index(drop=True), COARSE)[0]["period"]}
                            for y in sorted(set(years))]  # fmt: skip
    boots = [search(b.iloc[rng.integers(0, n, n)].reset_index(drop=True), COARSE)[0]
             for _ in range(a.nboot)]  # fmt: skip
    bo = pd.DataFrame(boots)
    bo.to_parquet(OUTD / f"{sid}_bootstrap.parquet", index=False)
    pP = np.percentile(bo.period, [16, 50, 84])
    pa = np.percentile(bo.a0, [16, 50, 84])
    tol_p, tol_a = 3.5 * row.period_error, 3.5 * row.semi_major_axis_error
    ok = bool(abs(pP[0] - row.period) < tol_p and abs(pP[2] - row.period) < tol_p
              and abs(pa[0] - row.semi_major_axis) < tol_a and abs(pa[2] - row.semi_major_axis) < tol_a)  # fmt: skip
    res["bootstrap"] = {"n": a.nboot, "period_p16_50_84": pP.tolist(), "a0_p16_50_84": pa.tolist(),
                        "period_dev_sigma_p16_p84": [float((pP[0] - row.period) / row.period_error),
                                                     float((pP[2] - row.period) / row.period_error)],
                        "frac_within_3pct": float(np.mean(np.abs(bo.period / row.period - 1) < 0.03)),
                        "paper_criterion_pass": ok}  # fmt: skip
    print("boot", res["bootstrap"], flush=True)

    # 6. masses from the bootstrap orbits near the published period
    mm = pd.concat([pd.read_parquet(NS / f, filters=[("source_id", "=", sid)])
                    for f in ("NssMasses.parquet", "NssMassesSupp.parquet")])  # fmt: skip
    mm = mm.iloc[0] if len(mm) else None  # some BH-table rows have no nss_masses row
    bias = -0.058  # BH-table median, used only if the source's own value is not on disk
    gfp = SUB / "GaiaSource__ns_s5.parquet"
    if gfp.exists():
        gs = pd.read_parquet(gfp)
        v = gs.loc[gs.source_id == sid, "tentative_parallax_bias"]
        if len(v) and np.isfinite(v.iloc[0]):
            bias = float(v.iloc[0])
    sel = bo[np.abs(bo.period / row.period - 1) < 0.03]
    k = len(sel) if mm is not None else 0
    if k:
        plx = sel.parallax.to_numpy() - bias + rng.normal(0, PLX_SYS, k)
        lo, hi = mm.m1 - mm.m1_lower, mm.m1_upper - mm.m1
        z = rng.standard_normal(k)
        m1 = np.maximum(mm.m1 + np.where(z < 0, z * lo, z * hi), 0.05)
        fm = (sel.a0.to_numpy() / plx) ** 3 / (sel.period.to_numpy() / 365.25) ** 2
        m2 = m2_dark(fm, m1)
        res["masses"] = {"n": k, "m1": float(mm.m1), "plx_bias": bias,
                         "m2_p02_16_50_84_98": np.percentile(m2, [2.3, 16, 50, 84, 97.7]).tolist(),
                         "frac_m2_lt_1p4": float(np.mean(m2 < 1.4)),
                         "frac_m2_lt_2p5": float(np.mean(m2 < 2.5))}  # fmt: skip
        print("masses", res["masses"], flush=True)

    # 7. toy blend model, coarse grid (window sizes of the G > 16 windows; see blend_test.py)
    bt.PMRA, bt.PMDEC = float(row.pmra), float(row.pmdec)
    seps, pas = np.arange(0.03, 2.5, 0.02), np.arange(0, 360, 3.0)
    bl = {}
    for name, moving in (("background", True), ("companion", False)):
        c5, (cb, par) = bt.best_blend(b, seps, pas, moving)
        bl[name] = {"chi2_5p": c5, "chi2_best_blend": cb, **(par or {})}
    bl["chi2_orbit"] = loc["chi2"]
    res["blend_model"] = bl
    print("blend", bl, flush=True)
    res["seconds"] = round(time.time() - t0)
    (OUTD / f"{sid}.json").write_text(json.dumps(res, indent=1, default=float))
    print("done", res["seconds"], "s")


if __name__ == "__main__":
    main()
