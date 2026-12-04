"""Joint fit of Gaia DR4 per-visit astrometry and Gaia epoch RVs: one orbit, two kinds of data.

What it does, in plain words. The astrometry measures how the *light centre* moves on the sky
(``a0`` in mas, plus the orientation). The RVs measure how fast the *visible star* moves towards
us. Both share one period, eccentricity and periastron time. The fit keeps the size of the two
motions independent:

* astrometry: w = 5 single-star parameters + Thiele-Innes constants A, B, F, G (mas)
  (``deepdive_099/model.py``, the DR4 NSS convention);
* RVs: v = gamma + n / (1 - e cos E) * (-C sin E + H sqrt(1 - e^2) cos E) * (AU per day in km/s),
  with C = a1 sin(omega) sin(i), H = a1 cos(omega) sin(i) in AU (the third pair of Thiele-Innes
  constants, as in DR3's joint solutions).

For fixed (P, e, T_peri) both models are linear, so the 12 linear parameters are solved exactly
and only 3 numbers are searched (the same trick as the astrometric refit). Then:

* **size ratio** R = a1 parallax / a0: the star's orbit (from RVs and the astrometric
  inclination) over the light centre's. R = 1 for a dark companion; R > 1 if the companion
  adds light (the light centre is pulled towards it); R < 1 is unphysical for one visible star
  (wrong RVs, wrong parallax, or a fake astrometric orbit).
* **orientation check**: omega from the RVs against omega from the astrometry (mod 180 deg,
  because astrometry alone cannot tell which node is ascending).
* **masses**: m2 from the RV size a1 and the astrometric inclination (parallax-free and valid
  whatever the companion's light), and m2 from a0 / parallax (dark companion). Uncertainties by a
  Laplace approximation: the full 15-parameter covariance from the Jacobian at the best fit
  (scaled up by sqrt(reduced chi2) when > 1), sampled 4000 times, with m1 drawn split-normal.

``scramble_null`` and ``inject`` give the false-alarm rate and the coverage of this test.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import bcommon  # noqa: F401
import model as m
import numpy as np
from amrf import m1_draws, m2_dark
from scipy.optimize import least_squares

AU_KM = 1.495978707e8
DAY_S = 86400.0
KV = AU_KM / DAY_S  # km/s per (AU/day)


def rv_basis(t_jd, period, e, t_peri):
    """(n, 3) design matrix for (gamma, C, H) in km/s; t_peri in days from J2017.5 (DR4)."""
    ea = m.kepler_E(2 * np.pi * (np.asarray(t_jd, float) - m.T_REF_JD - t_peri) / period, e)
    k = 2 * np.pi / period / (1 - e * np.cos(ea)) * KV
    return np.column_stack([np.ones_like(ea), -k * np.sin(ea), k * np.sqrt(1 - e * e) * np.cos(ea)])


def _blocks(ast, rv, x):
    p, e, tp = x
    a_ast = np.column_stack([m.basis_5p(ast.t_jd, ast.psi, ast.fw),
                             m.basis_orbit(ast.t_jd.to_numpy(), ast.psi.to_numpy(), p, e, tp)])  # fmt: skip
    a_rv = rv_basis(rv.t_jd, p, e, tp)
    return a_ast, a_rv


def profiled(ast, rv, x):
    """Best linear parameters and residual vectors (scaled by errors) for (P, e, T_peri)."""
    a_ast, a_rv = _blocks(ast, rv, x)
    sa, sr = ast.sig.to_numpy(), rv.sig.to_numpy()
    qa, *_ = np.linalg.lstsq(a_ast / sa[:, None], ast.w.to_numpy() / sa, rcond=None)
    qr, *_ = np.linalg.lstsq(a_rv / sr[:, None], rv.v.to_numpy() / sr, rcond=None)
    ra = (ast.w.to_numpy() - a_ast @ qa) / sa
    rr = (rv.v.to_numpy() - a_rv @ qr) / sr
    return qa, qr, ra, rr


def fit(ast, rv, p0, e0, tp0, p_bounds=None):
    """Joint fit started at (p0, e0, tp0). Returns a dict with all parameters and chi2s."""

    def res(x):
        _, _, ra, rr = profiled(ast, rv, x)
        return np.concatenate([ra, rr])

    lo, hi = p_bounds or (0.8 * p0, 1.2 * p0)
    sol = least_squares(res, [p0, min(max(e0, 0.0), 0.95), tp0],
                        bounds=([lo, 0.0, tp0 - 2 * p0], [hi, 0.97, tp0 + 2 * p0]),
                        x_scale=[p0 * 0.01, 0.05, p0 * 0.05])  # fmt: skip
    qa, qr, ra, rr = profiled(ast, rv, sol.x)
    return {"x": sol.x, "qa": qa, "qr": qr, "chi2_ast": float(ra @ ra), "chi2_rv": float(rr @ rr),
            "n_ast": len(ra), "n_rv": len(rr)}  # fmt: skip


def _full_residuals(ast, rv, theta):
    """Residuals for the full 15-vector (P, e, Tp, 9 astrometric, gamma, C, H)."""
    x, qa, qr = theta[:3], theta[3:12], theta[12:]
    a_ast, a_rv = _blocks(ast, rv, x)
    return np.concatenate([(ast.w.to_numpy() - a_ast @ qa) / ast.sig.to_numpy(),
                           (rv.v.to_numpy() - a_rv @ qr) / rv.sig.to_numpy()])  # fmt: skip


def covariance(ast, rv, f):
    theta = np.concatenate([f["x"], f["qa"], f["qr"]])
    r0 = _full_residuals(ast, rv, theta)
    steps = np.maximum(np.abs(theta) * 1e-6, 1e-8)
    steps[0] = max(theta[0] * 1e-7, 1e-6)
    jac = np.empty((len(r0), len(theta)))
    for j in range(len(theta)):
        tp, tm = theta.copy(), theta.copy()
        tp[j] += steps[j]
        tm[j] -= steps[j]
        jac[:, j] = (_full_residuals(ast, rv, tp) - _full_residuals(ast, rv, tm)) / (2 * steps[j])
    cov = np.linalg.pinv(jac.T @ jac)
    dof = len(r0) - len(theta)
    scale = max(1.0, float(r0 @ r0) / dof)
    return theta, cov * scale, scale


def derived(theta):
    """(a0 mas, omega_ast, Omega, inc, parallax, a1 AU, omega_rv, P, e) for each row of theta."""
    th = np.atleast_2d(theta)
    a0, om, Om, inc = m.campbell(th[:, 8], th[:, 9], th[:, 10], th[:, 11])
    plx = th[:, 5]
    c, h = th[:, 13], th[:, 14]
    sini = np.abs(np.sin(np.radians(inc)))
    a1 = np.hypot(c, h) / np.maximum(sini, 1e-3)
    om_rv = np.degrees(np.arctan2(c, h)) % 360
    return {"a0": a0, "omega_ast": om, "Omega": Om, "inc": inc, "plx": plx, "a1": a1,
            "omega_rv": om_rv, "P": th[:, 0], "e": th[:, 1]}  # fmt: skip


def omega_diff_mod180(a, b):
    """Smallest difference between two angles (deg) modulo 180 deg."""
    d = (np.asarray(a, float) - np.asarray(b, float)) % 180.0
    return np.minimum(d, 180.0 - d)


def summarise(ast, rv, f, m1, m1_lo, m1_hi, plx_bias=-0.058, plx_sys=0.007, n=4000, seed=1):
    rng = np.random.default_rng(seed)
    theta, cov, scale = covariance(ast, rv, f)
    draws = rng.multivariate_normal(theta, cov, size=n, method="eigh")
    draws[:, 1] = np.clip(draws[:, 1], 0, 0.99)
    dv = derived(draws)
    best = {k: float(v[0]) for k, v in derived(theta).items()}
    plx = dv["plx"] - plx_bias + rng.normal(0, plx_sys, n)
    ratio = dv["a1"] * plx / dv["a0"]
    m1s = m1_draws(m1, m1_lo, m1_hi, n, rng)
    pyr = dv["P"] / 365.25
    m2_rv = m2_dark(dv["a1"] ** 3 / pyr**2, m1s)  # parallax-free, any companion light
    m2_ast = m2_dark(np.where(plx > 0, (dv["a0"] / np.where(plx > 0, plx, 1)) ** 3 / pyr**2,
                              np.nan), m1s)  # fmt: skip

    def pct(x):
        return [float(v) for v in np.nanpercentile(x, [16, 50, 84])]

    a_flat = np.linalg.lstsq(np.ones((len(rv), 1)) / rv.sig.to_numpy()[:, None],
                             rv.v.to_numpy() / rv.sig.to_numpy(), rcond=None)[0][0]  # fmt: skip
    chi2_rv_flat = float((((rv.v - a_flat) / rv.sig) ** 2).sum())
    return {"best": best, "chi2_ast": f["chi2_ast"], "chi2_rv": f["chi2_rv"], "n_ast": f["n_ast"],
            "n_rv": f["n_rv"], "chi2_rv_flat": chi2_rv_flat, "cov_scale": scale,
            "ratio_p16_50_84": pct(ratio), "m2_rv_p16_50_84": pct(m2_rv),
            "m2_ast_p16_50_84": pct(m2_ast), "a1_p16_50_84": pct(dv["a1"]),
            "omega_diff_mod180": float(omega_diff_mod180(best["omega_ast"], best["omega_rv"])),
            "omega_diff_sd": float(np.nanstd(omega_diff_mod180(dv["omega_ast"], dv["omega_rv"]))),
            "frac_m2_rv_lt_3": float(np.nanmean(m2_rv < 3)),
            "frac_m2_ast_lt_3": float(np.nanmean(m2_ast < 3))}  # fmt: skip


def rv_stat(ast, rv, x, plx_bias=-0.058):
    """Cheap agreement statistic with (P, e, T_peri) held: fit gamma, C, H to these RVs and the
    astrometry linearly; return (delta chi2 of the RV orbit vs a flat line, size ratio R,
    omega difference mod 180)."""
    a_ast, a_rv = _blocks(ast, rv, x)
    sa, sr = ast.sig.to_numpy(), rv.sig.to_numpy()
    qa, *_ = np.linalg.lstsq(a_ast / sa[:, None], ast.w.to_numpy() / sa, rcond=None)
    qr, *_ = np.linalg.lstsq(a_rv / sr[:, None], rv.v.to_numpy() / sr, rcond=None)
    chi_o = float((((rv.v.to_numpy() - a_rv @ qr) / sr) ** 2).sum())
    g = np.sum(rv.v / sr**2) / np.sum(1 / sr**2)
    chi_f = float((((rv.v - g) / sr) ** 2).sum())
    d = derived(np.concatenate([x, qa, qr]))
    ratio = float(d["a1"][0] * (d["plx"][0] - plx_bias) / d["a0"][0])
    return chi_f - chi_o, ratio, float(omega_diff_mod180(d["omega_ast"][0], d["omega_rv"][0]))


def agrees(dchi2, ratio, dom, dchi2_min=25.0, ratio_lo=0.7, ratio_hi=1.4, dom_max=25.0) -> bool:
    """The agreement criterion used for the false-alarm rate: the RVs show a clear orbital
    swing, of the size the light-centre orbit predicts for a dark companion, with the same
    orientation."""
    return bool(dchi2 >= dchi2_min and ratio_lo <= ratio <= ratio_hi and dom <= dom_max)


def scramble_null(ast, rv, x, n=2000, seed=7, plx_bias=-0.058, **kw) -> dict:
    """Permute the RV values among the RV epochs (times, errors and astrometry kept), refit with
    the orbit shape held, and count how often the scrambled RVs 'agree' (``agrees``)."""
    rng = np.random.default_rng(seed)
    obs = rv_stat(ast, rv, x, plx_bias)
    hits, dch = 0, []
    for _ in range(n):
        perm = rng.permutation(len(rv))
        r2 = rv.assign(v=rv.v.to_numpy()[perm], sig=rv.sig.to_numpy()[perm])
        s = rv_stat(ast, r2, x, plx_bias)
        dch.append(s[0])
        hits += agrees(*s, **kw)
    return {"observed": {"dchi2": obs[0], "ratio": obs[1], "omega_diff": obs[2],
                         "agrees": agrees(*obs, **kw)}, "n": n, "n_agree": int(hits),
            "far": hits / n, "far_upper95": (hits + 3.0) / n if hits == 0 else None,
            "dchi2_null_q99": float(np.quantile(dch, 0.99))}  # fmt: skip


def simulate(ast, rv, theta, rng, ratio=1.0):
    """Synthetic data at the real epochs: the model of ``theta`` plus Gaussian noise at the real
    errors. ``ratio`` > 1 shrinks the light-centre orbit (a luminous companion)."""
    th = np.array(theta, float)
    th[8:12] /= ratio
    a_ast, a_rv = _blocks(ast, rv, th[:3])
    w = a_ast @ th[3:12] + rng.normal(0, ast.sig.to_numpy())
    v = a_rv @ th[12:] + rng.normal(0, rv.sig.to_numpy())
    return ast.assign(w=w), rv.assign(v=v)


def dark_theta(theta, inc_deg=60.0, node_deg=120.0, plx_bias=-0.058):
    """The dark-companion version of a fitted system: keep the RV orbit (P, e, T_peri, gamma, C,
    H) and the 5 astrometric parameters, and replace the light-centre orbit by the one a dark
    companion would give (a0 = a1 plx) at inclination ``inc_deg`` (60 deg: the median of random
    orientations) and node ``node_deg``. Used to ask: had this RV orbit belonged to a dark
    companion, would the astrometry have shown it?"""
    th = np.array(theta, float)
    c, h = th[13], th[14]
    a1 = np.hypot(c, h) / np.sin(np.radians(inc_deg))
    om = np.degrees(np.arctan2(c, h))
    th[8:12] = m.thiele_innes(a1 * (th[5] - plx_bias), om, node_deg, inc_deg)
    return th


def inject(ast, rv, theta, m1, m1_lo, m1_hi, n=50, seed=11, ratio=1.0, plx_bias=-0.058):
    """Inject the best-fit system (or a luminous-companion version) at the real epochs, refit
    from a perturbed start, and record whether the 16-84% m2 interval covers the truth and
    whether the agreement test passes."""
    rng = np.random.default_rng(seed)
    d0 = derived(theta)
    plx_true = d0["plx"][0] - plx_bias
    m2_true = float(m2_dark(d0["a1"][0] ** 3 / (d0["P"][0] / 365.25) ** 2, m1))
    out = []
    for k in range(n):
        a2, r2 = simulate(ast, rv, theta, rng, ratio)
        x0 = theta[:3] * np.array([1 + rng.normal(0, 0.01), 1, 1]) + np.array(
            [0, rng.normal(0, 0.02), rng.normal(0, 0.02 * theta[0])])  # fmt: skip
        x0[1] = np.clip(x0[1], 0, 0.95)
        f = fit(a2, r2, *x0)
        s = summarise(a2, r2, f, m1, m1_lo, m1_hi, plx_bias=plx_bias, n=1500, seed=k)
        st = rv_stat(a2, r2, f["x"], plx_bias)
        lo, _, hi = s["m2_rv_p16_50_84"]
        out.append({"covered": lo <= m2_true <= hi, "agrees": agrees(*st),
                    "ratio": s["ratio_p16_50_84"][1], "m2_rv": s["m2_rv_p16_50_84"][1]})  # fmt: skip
    cov = np.mean([o["covered"] for o in out])
    agr = np.mean([o["agrees"] for o in out])
    return {"n": n, "ratio_injected": ratio, "m2_true": m2_true, "plx_true": float(plx_true),
            "coverage_16_84": float(cov), "frac_agree": float(agr),
            "ratio_median": float(np.median([o["ratio"] for o in out]))}  # fmt: skip
