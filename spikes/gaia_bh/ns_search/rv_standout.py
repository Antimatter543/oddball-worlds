"""Independent re-check of the Gaia epoch RVs of one source against its astrometric orbit.

Written for the verification pass (2026-12-04) on 6687541573416724608, the only tier-A source
with Gaia epoch RVs. ``rv_epochs.py`` fitted only the amplitude with the orbit's shape fixed. A
sceptical reader wants more:

  1. **Shape, not just amplitude.** The predicted RV curve with *nothing* free except the
     systemic velocity (P, e, omega, T_peri from the astrometry; K from a0, parallax and
     inclination for a dark companion): chi2 and reduced chi2 for both node choices.
  2. **RVs alone.** A full Keplerian fit to the RVs with no astrometric input (grid over P, e,
     T_peri, linear in gamma, K cos omega, K sin omega; then a non-linear refinement), and a
     bootstrap of that fit. Does the RV-only orbit land on the astrometric P, e and omega?
  3. **A mass that does not use the parallax or a0.** The spectroscopic mass function from the
     fitted K with P and e, combined with the astrometric inclination and DR4's m1. This checks
     the parallax / a0 scale behind the astrometric mass.
  4. **The DR3 orbit's mass**, from DR3's own a0, parallax and period (same m1).

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/rv_standout.py [source_id]

Output: ``outputs/gaia_bh/ns_search/rv_standout_<id>.json`` and a figure
``docs/img/gaia_ns_rv_<id>.png``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pandas as pd
from amrf import m2_dark
from common import OUT, ROOT, SUB, T_PERI_ORIGIN_GAIA
from orbit import k1_from_astrometry, rv_shape

OUTD = OUT / "ns_search"
NS_DIR = None  # set in main (data root)
FLOOR = 0.5  # km/s, as in rv_epochs.py
G_K = 2 * np.pi * 1.32712440018e20 / 86400 / 1e9  # 2 pi G Msun / (1 day), km^3/s^3


def rv_basis(t, period, t_peri, ecc):
    """Columns (1, cos nu + e, -sin nu): v = gamma + K cos(w) (cos nu + e) - K sin(w) sin nu."""
    from orbit import eccentric_anomaly

    ma = 2 * np.pi * (np.asarray(t, float) - t_peri) / period
    ea = eccentric_anomaly(ma, ecc)
    nu = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(ea / 2), np.sqrt(1 - ecc) * np.cos(ea / 2))
    return np.column_stack([np.ones_like(nu), np.cos(nu) + ecc, -np.sin(nu)])


def lin_fit(t, v, s, period, t_peri, ecc):
    x = rv_basis(t, period, t_peri, ecc) / s[:, None]
    q, *_ = np.linalg.lstsq(x, v / s, rcond=None)
    r = v / s - x @ q
    return q, float(r @ r)


def keplerian_fit(t, v, s, p_lo=100.0, p_hi=5000.0):
    """Global RV-only Keplerian: grid in (P, e, T_peri), then least squares on all six."""
    from scipy.optimize import least_squares

    span = np.ptp(t)
    freqs = np.arange(1 / p_hi, 1 / p_lo, 0.05 / span)
    best = (np.inf, None)
    for f in freqs:
        p = 1 / f
        for e in (0.0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.92):
            for tp in np.arange(16) * p / 16 if e > 0 else [0.0]:
                q, c = lin_fit(t, v, s, p, tp, e)
                if c < best[0]:
                    best = (c, (p, e, tp, q))
    _, (p, e, tp, q) = best

    def resid(x):
        pp, ee, tt = x
        qq, _ = lin_fit(t, v, s, pp, tt, ee)
        return (v - rv_basis(t, pp, tt, ee) @ qq) / s

    r = least_squares(resid, [p, min(e, 0.9), tp],
                      bounds=([p_lo, 0.0, tp - 2 * p], [p_hi, 0.97, tp + 2 * p]),
                      x_scale=[p * 0.01, 0.05, p * 0.02])  # fmt: skip
    pp, ee, tt = r.x
    qq, chi = lin_fit(t, v, s, pp, tt, ee)
    k = float(np.hypot(qq[1], qq[2]))
    w = float(np.degrees(np.arctan2(qq[2], qq[1])) % 360)
    return {"period": float(pp), "ecc": float(ee), "t_peri": float(tt), "gamma": float(qq[0]),
            "K": k, "omega": w, "chi2": chi}  # fmt: skip


def spectroscopic_m2(k_kms, period_d, ecc, incl_deg, m1):
    """m2 from K1, P, e, the inclination and m1 (dark companion): solve
    m2^3 sin^3 i / (m1 + m2)^2 = P K^3 (1 - e^2)^1.5 / (2 pi G)."""
    fm = period_d * k_kms**3 * (1 - ecc**2) ** 1.5 / G_K
    s3 = np.sin(np.radians(incl_deg)) ** 3
    return m2_dark(fm / s3, m1)


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("source_id", type=int, nargs="?", default=6687541573416724608)
    ap.add_argument("--nboot", type=int, default=200)
    a = ap.parse_args(argv)
    sid = a.source_id
    from common import DR4

    ns = DR4 / "ns_search"
    row = pd.read_parquet(ns / "NssTwoBodyOrbit.parquet", filters=[("source_id", "=", sid)])
    row = row[row.solution_type.isin(["Orbital", "AstroSpectroSB1"])].iloc[0]
    mm = pd.read_parquet(ns / "NssMasses.parquet", filters=[("source_id", "=", sid)]).iloc[0]
    gs = pd.read_parquet(SUB / "GaiaSource__ns_s5.parquet")
    gs = gs[gs.source_id == sid].iloc[0]
    ep = pd.read_parquet(SUB / "RvsEpochParametersSingle__ns_rv.parquet")
    ep = ep[(ep.source_id == sid) & ep.rv_validity_flag.fillna(False).astype(bool)
            & ep.radial_velocity.notna()].sort_values("obs_time_rv")  # fmt: skip
    t = ep.obs_time_rv.to_numpy()
    v = ep.radial_velocity.to_numpy()
    s = np.hypot(ep.radial_velocity_error.to_numpy(), FLOOR)
    n = len(t)
    tp_g = row.t_periastron + T_PERI_ORIGIN_GAIA
    plx_c = row.parallax - gs.tentative_parallax_bias
    k_pred = float(k1_from_astrometry(row.semi_major_axis, plx_c, row.period, row.inclination,
                                      row.eccentricity))  # fmt: skip
    res = {"source_id": sid, "n_rv": n, "rv_span_d": float(np.ptp(t)),
           "rv_err_median": float(np.median(ep.radial_velocity_error)),
           "solution_type": row.solution_type, "rv_used_flag": int(row.rv_used),
           "k_pred_dark": k_pred, "gaia_source": {k: (None if pd.isna(gs[k]) else float(gs[k]))
           for k in ("radial_velocity", "radial_velocity_error", "rv_nb_transits",
                     "rv_renormalised_gof", "rv_expected_sig_to_noise",
                     "fraction_double_lined", "vbroad", "teff", "logg", "mh")}}  # fmt: skip

    # 1. the predicted curve, nothing free but gamma, both node choices
    pred = {}
    for name, sign in (("omega_as_published", 1), ("omega_plus_180", -1)):
        shape = sign * k_pred * rv_shape(t, row.period, tp_g, row.eccentricity, row.arg_periastron)
        wts = 1 / s**2
        gam = float(np.sum(wts * (v - shape)) / np.sum(wts))
        chi = float(np.sum(wts * (v - gam - shape) ** 2))
        pred[name] = {"gamma": gam, "chi2": chi, "dof": n - 1, "chi2_red": chi / (n - 1)}
    g0 = float(np.sum(v / s**2) / np.sum(1 / s**2))
    pred["constant"] = {"chi2": float(np.sum(((v - g0) / s) ** 2)), "dof": n - 1}
    best_node = min(("omega_as_published", "omega_plus_180"), key=lambda k: pred[k]["chi2"])
    pred["better_node"] = best_node
    from scipy.stats import chi2 as chi2d

    pred["p_value_better_node"] = float(chi2d.sf(pred[best_node]["chi2"], n - 1))
    # residual runs: are the residuals of the fixed curve random in time order?
    sign = 1 if best_node == "omega_as_published" else -1
    shape = sign * k_pred * rv_shape(t, row.period, tp_g, row.eccentricity, row.arg_periastron)
    resid = v - pred[best_node]["gamma"] - shape
    signs = np.sign(resid)
    runs = int(1 + np.sum(signs[1:] != signs[:-1]))
    n_pos, n_neg = int(np.sum(signs > 0)), int(np.sum(signs < 0))
    mu = 1 + 2 * n_pos * n_neg / n
    var = (mu - 1) * (mu - 2) / (n - 1)
    pred["residual_runs"] = {"runs": runs, "expected": mu, "z": (runs - mu) / np.sqrt(var)}
    res["predicted_curve"] = pred

    # 2. RVs alone
    kep = keplerian_fit(t, v, s)
    res["rv_only_fit"] = kep
    rng = np.random.default_rng(20261204)
    boots = []
    for _ in range(a.nboot):
        i = rng.integers(0, n, n)
        try:
            boots.append(keplerian_fit(t[i], v[i], s[i]))
        except Exception as exc:  # noqa: BLE001 - a failed resample is counted, not fatal
            boots.append({"error": repr(exc)})
    bo = pd.DataFrame([b for b in boots if "error" not in b])
    res["rv_only_bootstrap"] = {
        "n_ok": len(bo), "n_failed": len(boots) - len(bo),
        **{f"{k}_p16_50_84": np.percentile(bo[k], [16, 50, 84]).tolist()
           for k in ("period", "ecc", "K", "omega")},
        "frac_period_within_10pct_of_astrometric": float(np.mean(np.abs(bo.period / row.period - 1) < 0.1)),
    }  # fmt: skip
    # chi2 of the RVs at the astrometric P, e, T_peri with K, omega, gamma free, vs RV-only best
    q, c_ast = lin_fit(t, v, s, row.period, tp_g, row.eccentricity)
    res["astrometric_shape_free_K_omega"] = {
        "chi2": c_ast, "K": float(np.hypot(q[1], q[2])),
        "omega": float(np.degrees(np.arctan2(q[2], q[1])) % 360),
        "dchi2_vs_rv_only_best": c_ast - kep["chi2"],
        "omega_astrometric": float(row.arg_periastron)}  # fmt: skip

    # 3. mass from K (no parallax, no a0): K from the fixed-shape amplitude fit
    from orbit import fit_amplitude

    fa = fit_amplitude(t, v, s, row.period, tp_g, row.eccentricity, row.arg_periastron)
    fa["A_err"] *= max(1.0, np.sqrt(fa["chi2_orbit"] / max(n - 2, 1)))
    kk = np.abs(rng.normal(fa["A"], fa["A_err"], 20000))
    inc = rng.normal(row.inclination, row.inclination_error, 20000)
    z = rng.standard_normal(20000)
    m1 = np.maximum(
        mm.m1 + np.where(z < 0, z * (mm.m1 - mm.m1_lower), z * (mm.m1_upper - mm.m1)), 0.05
    )
    ecc = np.clip(rng.normal(row.eccentricity, row.eccentricity_error, 20000), 0, 0.99)
    per = rng.normal(row.period, row.period_error, 20000)
    m2k = spectroscopic_m2(kk, per, ecc, inc, m1)
    res["mass_from_K"] = {"K_fit": fa["A"], "K_err": fa["A_err"],
                          "m2_p16_50_84": np.percentile(m2k, [16, 50, 84]).tolist(),
                          "frac_lt_1p4": float(np.mean(m2k < 1.4)),
                          "note": "uses K, P, e, inclination and m1; not the parallax or a0"}  # fmt: skip

    # robustness of the amplitude: leave one epoch out, drop the epochs near periastron (where a
    # few points could carry the swing), and fit each half of the time series alone
    def amp(mask):
        f = fit_amplitude(t[mask], v[mask], s[mask], row.period, tp_g, row.eccentricity,
                          row.arg_periastron)  # fmt: skip
        return {"n": int(mask.sum()), "A": f["A"], "A_err": f["A_err"]}

    loo = [amp(np.arange(n) != i)["A"] for i in range(n)]
    ph = np.mod((t - tp_g) / row.period, 1)
    res["amplitude_robustness"] = {
        "leave_one_out_A_min_max": [float(min(loo)), float(max(loo))],
        "without_phase_within_0p1_of_periastron": amp((ph > 0.1) & (ph < 0.9)),
        "first_half": amp(t < np.median(t)), "second_half": amp(t >= np.median(t))}  # fmt: skip

    # 4. the DR3 orbit's mass (DR3 a0, parallax, P; DR4 m1; DR3 parallax zero-point ~ -0.02 mas
    # not applied, which errs low)
    d3f = OUTD / "dr3_nss_s5.parquet"
    if d3f.exists():
        d3 = pd.read_parquet(d3f)
        d3 = d3[d3.source_id == sid]
        if len(d3):
            r3 = d3.iloc[0]
            fm3 = (r3.dr3_a0_mas / r3.parallax) ** 3 / (r3.period / 365.25) ** 2
            res["dr3_orbit"] = {"solution_type": r3.nss_solution_type, "period": r3.period,
                                "period_error": r3.period_error, "ecc": r3.eccentricity,
                                "a0": r3.dr3_a0_mas, "parallax": r3.parallax,
                                "K1": r3.dr3_k1_kms, "m2_dark_point": float(m2_dark(fm3, mm.m1))}  # fmt: skip
    OUTD.mkdir(parents=True, exist_ok=True)
    (OUTD / f"rv_standout_{sid}.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))
    figure(sid, t, v, s, row, tp_g, k_pred, pred, kep)


def figure(sid, t, v, s, row, tp_g, k_pred, pred, kep):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sign = 1 if pred["better_node"] == "omega_as_published" else -1
    gam = pred[pred["better_node"]]["gamma"]
    ph = np.mod((t - tp_g) / row.period, 1)
    pg = np.linspace(0, 1, 800)
    curve = gam + sign * k_pred * rv_shape(tp_g + pg * row.period, row.period, tp_g,
                                           row.eccentricity, row.arg_periastron)  # fmt: skip
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    ax[0].errorbar(t, v, s, fmt="o", ms=3, color="k", lw=0.8)
    tg = np.linspace(t.min() - 50, t.max() + 50, 2000)
    ax[0].plot(tg, gam + sign * k_pred * rv_shape(tg, row.period, tp_g, row.eccentricity,
                                                   row.arg_periastron), color="C0", lw=1)  # fmt: skip
    ax[0].set_xlabel("Gaia time (BJD - 2455197.5)")
    ax[0].set_ylabel("RV (km/s)")
    ax[1].errorbar(ph, v, s, fmt="o", ms=3, color="k", lw=0.8)
    ax[1].plot(
        pg,
        curve,
        color="C0",
        lw=1,
        label=f"astrometric orbit, dark companion (K {k_pred:.1f}), only gamma fitted",
    )
    ax[1].set_xlabel("orbital phase (from astrometric P, T_peri)")
    ax[1].legend(fontsize=7, loc="lower left")
    c = pred[pred["better_node"]]
    fig.suptitle(f"Gaia DR4 {sid}: 39 epoch RVs vs prediction (chi2 {c['chi2']:.1f} / "
                 f"{c['dof']} dof)", fontsize=9)  # fmt: skip
    fig.tight_layout()
    out = ROOT / "docs" / "img" / f"gaia_ns_rv_{sid}.png"
    fig.savefig(out, dpi=110)
    print("figure", out)


if __name__ == "__main__":
    main()
