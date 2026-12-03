"""Refit Gaia-BHOI-099's astrometric orbit from its DR4 epoch astrometry and stress-test it.

Steps (numbers go to ``outputs/gaia_bh/deepdive_099/orbit_checks.json``):
  1. rebuild the exact NSS input (65 binned transits) and evaluate the published solution;
  2. single-star (5-parameter) fit, then global period search (circular and Keplerian);
  3. scan-angle models: does a signal that depends only on scan direction explain the data?
  4. injection test: where would a pure scan-angle signal land in a period search, given this
     star's own scan pattern?
  5. jackknife (drop one transit, drop one year, halves) and bootstrap (as in the paper, App. A);
  6. companion mass range from the resampled orbits.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/deepdive_099/analyse.py [--nboot 300]
"""

from __future__ import annotations

import datetime as dt
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2] / "src"))

import epochs as ep
import model as m
import numpy as np
import pandas as pd

from oddball.common.paths import data_root

SID = 5476577876477650944
OUT = HERE.parents[2] / "outputs" / "gaia_bh" / "deepdive_099"
F_LO, F_HI = 1 / 2000.0, 1 / 10.0  # d^-1; the NSS and spurious_signal searches stop at 10 d
FINE = {"df": 2.5e-5, "eccs": (0.0, 0.2, 0.4, 0.6, 0.8), "n_tp": 12}
COARSE = {"df": 5e-5, "eccs": (0.0, 0.3, 0.6), "n_tp": 8}
M1, M1_ERR = 0.169, 0.009  # BH table m1 (16-84th: 0.161-0.179)
PLX_BIAS = -0.056773  # gaia_source.tentative_parallax_bias; corrected plx = plx - bias
PREC_D = 63.12  # Gaia spin-axis precession period (days)


def load():
    d4 = data_root() / "gaia_dr4"
    xml = next((d4 / "bhoi099" / "datalink" / "unz").glob("EPOCH_ASTROMETRY_*.xml"))
    tr = ep.read_votable(xml)
    ccd = ep.per_ccd(tr)
    fl = pd.read_parquet(d4 / "subsets" / "NssEpochFlags__bhoi099.parquet")
    fl = fl[fl.solution_type == "Orbital"]
    b = ep.bin_transits(ccd, fl)
    row = pd.read_parquet(d4 / "subsets" / "NssTwoBodyOrbit__bhoi099.parquet").iloc[0]
    return tr, ccd, fl, b, row


def periods_grid(df):
    return 1.0 / np.arange(F_LO, F_HI + df, df)


def search(d, grid=COARSE, refine_top=True):
    """Global search; returns best refined fit and the chi2 profile."""
    per = periods_grid(grid["df"])
    chi, arg = m.chi2_profile_fast(d, per, grid["eccs"], grid["n_tp"])
    k = int(np.argmin(chi))
    out = {"period_grid": float(per[k]), "chi2_grid": float(chi[k])}
    if refine_top:
        r = m.refine(d, per[k], *arg[k])
        out.update(summ(r))
    return out, per, chi


def summ(r):
    a0, om, Om, inc = m.campbell(*r["ti"])
    return {"period": float(r["period"]), "ecc": float(r["ecc"]), "t_peri": float(r["t_peri"]),
            "a0": float(a0), "omega": float(om), "Omega": float(Om), "inc": float(inc),
            "parallax": float(r["p5"][2]), "chi2": float(r["chi2"])}  # fmt: skip


def m2_from(a0, plx, period, m1):
    """Dark-companion mass from the astrometric mass function (Msun), vectorised."""
    fm = (np.asarray(a0) / np.asarray(plx)) ** 3 / (np.asarray(period) / 365.25) ** 2
    m2 = np.full(np.shape(fm), 3.0)
    for _ in range(200):  # fixed point: m2 = (fm (m1+m2)^2)^(1/3)
        m2 = (fm * (m1 + m2) ** 2) ** (1 / 3)
    return fm, m2


def local_peaks(per, chi, n=8, min_sep=0.03):
    """Lowest chi2 local minima, at least min_sep apart in log period."""
    idx = [i for i in range(1, len(chi) - 1) if chi[i] <= chi[i - 1] and chi[i] <= chi[i + 1]]
    idx = sorted(idx, key=lambda i: chi[i])
    keep = []
    for i in idx:
        if all(abs(np.log(per[i] / per[j])) > min_sep for j in keep):
            keep.append(i)
        if len(keep) == n:
            break
    return keep


def harmonics(psi, ks):
    return np.column_stack([f(k * psi) for k in ks for f in (np.cos, np.sin)])


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--nboot", type=int, default=300)
    ap.add_argument("--ninj", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261203)
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    t_start = time.time()
    res = {"utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"), "source_id": SID}

    tr, ccd, fl, b, row = load()
    ra0, dec0 = tr.ra0.iloc[0], tr.dec0.iloc[0]
    b.to_parquet(OUT / "binned_transits.parquet", index=False)
    n = len(b)
    res["data"] = {"transits_in_file": len(tr), "transits_with_af_data": int(ccd.transit_id.nunique()),
                   "transits_used_by_nss": int(fl.al_used.sum()), "binned_transits": n,
                   "ccd_obs_used": int(b.n_ccd.sum()),
                   "span_days": float(b.t_jd.max() - b.t_jd.min()),
                   "median_transit_sigma_mas": float(b.sig.median()),
                   "tuwe": ep.tuwe(ccd[ccd.transit_id.isin(b.transit_id)], b)}  # fmt: skip

    # 1. published solution on the rebuilt input
    p5, ti = m.published_params(row, ra0, dec0)
    r_pub = b.w - m.model_w(b, p5, ti, row.period, row.eccentricity, row.t_periastron)
    chi_pub = float(np.sum((r_pub / b.sig) ** 2))
    loc = m.refine(b, row.period, row.eccentricity, row.t_periastron)
    res["reproduce"] = {"chi2_at_published": chi_pub, "published_obj_func_value": float(row.obj_func_value),
                        "published_gof": float(row.gof), "f2_ours": float(m.f2(chi_pub, n - 12)),
                        "local_refit": summ(loc),
                        "published": {k: float(row[k]) for k in ["period", "eccentricity", "t_periastron",
                                      "semi_major_axis", "inclination", "arg_periastron",
                                      "pos_ascending_node", "parallax", "significance"]}}  # fmt: skip
    print("reproduce", json.dumps(res["reproduce"], indent=None)[:600], flush=True)

    # 2. single star and global period search on all data
    q5, _, chi5 = m.fit_5p(b)
    res["single_star"] = {"chi2": chi5, "dof": n - 5, "params": q5.tolist()}
    best, per, chi = search(b, FINE)
    np.save(OUT / "profile_fine.npy", np.vstack([per, chi]))
    circ, _ = m.chi2_profile_fast(b, per, eccs=(0.0,), n_tp=1)
    np.save(OUT / "profile_circ.npy", np.vstack([per, circ]))
    pk = local_peaks(per, chi)
    pkc = local_peaks(per, circ)
    res["global"] = {"best": best, "chi2_5p": chi5, "delta_chi2_best": chi5 - best["chi2"],
                     "keplerian_peaks": [{"period": float(per[i]), "chi2": float(chi[i]),
                                          "dchi2_vs_best": float(chi[i] - chi[pk[0]])} for i in pk],
                     "circular_peaks": [{"period": float(per[i]), "chi2": float(circ[i]),
                                         "dchi2_vs_best": float(circ[i] - circ[pkc[0]])} for i in pkc]}  # fmt: skip
    print("global", json.dumps(res["global"])[:900], flush=True)

    # scan-law reference periods near the answer
    fy = 1 / 365.25
    refs = {
        f"prec{sgn:+d}x{j}yr": 1 / abs(1 / PREC_D + sgn * j * fy)
        for sgn in (-1, 1)
        for j in range(4)
        if abs(1 / PREC_D + sgn * j * fy) > 1e-6
    }
    refs.update({f"yr/{j}": 365.25 / j for j in range(1, 7)})
    res["scan_law_periods"] = {k: round(v, 2) for k, v in sorted(refs.items(), key=lambda x: x[1])}

    # 3. scan-angle models (Holl et al. 2023 style harmonics of the scan angle)
    psi = b.psi.to_numpy()
    base5 = m.basis_5p(b.t_jd, psi, b.fw)
    orb = m.basis_orbit(b.t_jd.to_numpy(), psi, loc["period"], loc["ecc"], loc["t_peri"])
    sig, w = b.sig.to_numpy(), b.w.to_numpy()
    sa = {}
    for name, ks in {"K35": (3, 5), "K2345": (2, 3, 4, 5)}.items():
        h = harmonics(psi, ks)
        _, _, c_h = m.wls(np.column_stack([base5, h]), w, sig)
        _, _, c_oh = m.wls(np.column_stack([base5, orb, h]), w, sig)
        sa[name] = {"chi2_5p_plus_harm": c_h, "npar": 5 + h.shape[1],
                    "chi2_orbit_plus_harm": c_oh, "npar_orbit_plus_harm": 12 + h.shape[1]}  # fmt: skip
    sa["chi2_orbit"] = loc["chi2"]
    res["scan_angle_models"] = sa
    print("scan-angle", sa, flush=True)

    # 4. injections: pure scan-angle signal (k = 2..5, random phases) through the same search
    inj = []
    sd_orbit = float(np.std(orb @ loc["ti"]))
    for _ in range(a.ninj):
        amp = rng.normal(size=8)
        sig_h = harmonics(psi, (2, 3, 4, 5)) @ amp
        sig_h *= sd_orbit / np.std(sig_h)
        wi = base5 @ q5 + sig_h + rng.normal(0, sig)
        o, _, _ = search(b.assign(w=wi), COARSE, refine_top=False)
        inj.append(o["period_grid"])
    inj = np.array(inj)
    np.save(OUT / "inj_scanangle_periods.npy", inj)
    res["injection_scan_angle"] = {"n": len(inj), "signal_rms_mas": sd_orbit,
                                   "frac_within_3pct_of_101d": float(np.mean(np.abs(inj / 101.18 - 1) < 0.03)),
                                   "period_quantiles": np.quantile(inj, [0.05, 0.25, 0.5, 0.75, 0.95]).tolist(),
                                   "most_common_bins": pd.Series(np.round(inj, -0)).value_counts().head(8).to_dict()}  # fmt: skip
    # null: white noise only, how big a peak does the search find?
    nul = []
    for _ in range(a.ninj):
        wi = base5 @ q5 + rng.normal(0, sig)
        o, _, _ = search(b.assign(w=wi), COARSE, refine_top=False)
        _, _, c0 = m.wls(base5, wi, sig)
        nul.append(c0 - o["chi2_grid"])
    nul = np.array(nul)
    res["null_white_noise"] = {"n": len(nul), "dchi2_quantiles": np.quantile(nul, [0.5, 0.95, 0.99, 1.0]).tolist(),
                               "observed_dchi2": chi5 - best["chi2"]}  # fmt: skip
    print("inj", res["injection_scan_angle"], res["null_white_noise"], flush=True)

    # 5. jackknife and bootstrap
    def run_sub(dsub):
        o, _, _ = search(dsub.reset_index(drop=True), COARSE)
        return o

    jk1 = []
    for i in range(n):
        o = run_sub(b.drop(index=i))
        lr = m.refine(
            b.drop(index=i).reset_index(drop=True), loc["period"], loc["ecc"], loc["t_peri"]
        )
        jk1.append({"dropped": int(b.transit_id[i]), "global_period": o["period"], "global_a0": o["a0"],
                    "local": summ(lr)})  # fmt: skip
    res["jackknife_one"] = {
        "global_period_range": [min(j["global_period"] for j in jk1), max(j["global_period"] for j in jk1)],
        "n_global_not_101": int(sum(abs(j["global_period"] / 101.18 - 1) > 0.03 for j in jk1)),
        "local_a0_range": [min(j["local"]["a0"] for j in jk1), max(j["local"]["a0"] for j in jk1)],
        "local_ecc_range": [min(j["local"]["ecc"] for j in jk1), max(j["local"]["ecc"] for j in jk1)],
        "local_inc_range": [min(j["local"]["inc"] for j in jk1), max(j["local"]["inc"] for j in jk1)],
        "rows": jk1}  # fmt: skip
    print("jk1", {k: v for k, v in res["jackknife_one"].items() if k != "rows"}, flush=True)

    years = np.floor((b.t_jd - b.t_jd.min()) / 365.25).astype(int)
    blocks = []
    for y in sorted(set(years)):
        o = run_sub(b[years != y])
        blocks.append({"dropped_year_index": int(y), "n_dropped": int((years == y).sum()), **o})
    half_t = b.t_jd < np.median(b.t_jd)
    fov = 1 + ((b.transit_id.to_numpy().astype(np.int64) >> 15) & 3)
    halves = {}
    for name, mask in {"first_half_time": half_t, "second_half_time": ~half_t,
                       "fov1_only": fov == 1, "fov2_only": fov == 2,
                       "odd_transits": np.arange(n) % 2 == 1, "even_transits": np.arange(n) % 2 == 0}.items():  # fmt: skip
        dsub = b[mask].reset_index(drop=True)
        o, per_h, chi_h = search(dsub, FINE)
        # chi2 at 101 d inside this half vs its own best
        near = np.abs(per_h / 101.18 - 1) < 0.02
        o["dchi2_101_vs_best"] = float(chi_h[near].min() - chi_h.min())
        _, _, c5h = m.fit_5p(dsub)
        o["dchi2_5p_vs_best"] = float(c5h - chi_h.min())
        o["n"] = int(mask.sum())
        halves[name] = o
    res["jackknife_blocks"] = {"drop_one_year": blocks, "subsets": halves}
    print("blocks", json.dumps(res["jackknife_blocks"])[:1500], flush=True)

    boots = []
    for _ in range(a.nboot):
        idx = rng.integers(0, n, n)
        boots.append(run_sub(b.iloc[idx]))
    bo = pd.DataFrame(boots)
    bo.to_parquet(OUT / "bootstrap.parquet", index=False)
    pP = np.percentile(bo.period, [16, 50, 84])
    pa = np.percentile(bo.a0, [16, 50, 84])
    ok = (abs(pP[0] - row.period) < 3.5 * row.period_error and abs(pP[2] - row.period) < 3.5 * row.period_error
          and abs(pa[0] - row.semi_major_axis) < 3.5 * row.semi_major_axis_error
          and abs(pa[2] - row.semi_major_axis) < 3.5 * row.semi_major_axis_error)  # fmt: skip
    res["bootstrap"] = {"n": a.nboot, "period_p16_50_84": pP.tolist(), "a0_p16_50_84": pa.tolist(),
                        "frac_period_within_3pct": float(np.mean(np.abs(bo.period / 101.18 - 1) < 0.03)),
                        "other_periods": bo.period[np.abs(bo.period / 101.18 - 1) >= 0.03].round(1).tolist(),
                        "paper_criterion_pass": bool(ok)}  # fmt: skip
    print("boot", {k: v for k, v in res["bootstrap"].items() if k != "other_periods"}, flush=True)

    # 6. masses: bootstrap orbits (101 d mode only) x parallax bias noise x m1 spread
    sel = bo[np.abs(bo.period / 101.18 - 1) < 0.03]
    k = len(sel)
    plx = sel.parallax.to_numpy() - PLX_BIAS + rng.normal(0, 0.007, k)
    m1 = rng.normal(M1, M1_ERR, k)
    fm, m2 = m2_from(sel.a0.to_numpy(), plx, sel.period.to_numpy(), m1)
    sl = summ(loc)
    fm_loc, m2_loc = m2_from(sl["a0"], sl["parallax"] - PLX_BIAS, sl["period"], M1)
    res["masses"] = {"m2_bootstrap_p2_16_50_84_98": np.percentile(m2, [2.3, 16, 50, 84, 97.7]).tolist(),
                     "fm_bootstrap_p16_50_84": np.percentile(fm, [16, 50, 84]).tolist(),
                     "m2_best_fit": float(m2_loc), "fm_best_fit": float(fm_loc),
                     "frac_m2_below_2_5": float(np.mean(m2 < 2.5)), "frac_m2_below_2": float(np.mean(m2 < 2.0)),
                     "n": int(k)}  # fmt: skip
    print("masses", res["masses"], flush=True)

    # 7. the three AGIS-used transits the NSS fit left out
    extra = ep.bin_transits(ccd[ccd.bary_ok])
    extra = extra[~extra.transit_id.isin(b.transit_id)]
    ball = pd.concat([b, extra]).sort_values("t_jd").reset_index(drop=True)
    o_all, _, _ = search(ball, FINE)
    res["with_excluded_transits"] = {"n_added": len(extra), "added_transit_ids": extra.transit_id.tolist(),
                                     **o_all}  # fmt: skip
    # residual vs scan angle after the orbit fit
    r_orb = w - m.model_w(b, loc["p5"], loc["ti"], loc["period"], loc["ecc"], loc["t_peri"])
    h = harmonics(psi, (2, 3, 4, 5))
    _, _, c_h = m.wls(h, r_orb, sig)
    res["residual_scan_angle"] = {
        "chi2_resid": float(np.sum((r_orb / sig) ** 2)),
        "chi2_after_K2345": c_h,
    }
    res["seconds"] = round(time.time() - t_start)
    (OUT / "orbit_checks.json").write_text(json.dumps(res, indent=1, default=float))
    print("done", res["seconds"], "s")


if __name__ == "__main__":
    main()
