"""Synthetic copies of real stars: nulls (no orbit) and injected dark companions.

All copies keep each real star's own transit times, scan angles, parallax factors and errors.

* ``null_white``: the star's single-star fit plus Gaussian noise at its error (incl. floor).
* ``null_permute``: the single-star fit plus the star's *own* residuals (in units of their
  errors) shuffled among its transits. Keeps outliers and non-Gaussian tails; destroys any
  time-coherent signal (a real orbit becomes noise).
* ``inject_dark``: adds the along-scan displacement of a dark companion's orbit
  (``forward.orbit_signal``) to the star's real measurements, with a0 from the masses, period
  and the star's own parallax (from its single-star fit).
"""

from __future__ import annotations

import numpy as np
from forward import YR, a0_dark, orbit_signal, random_orbits
from search import Backend, single_star


def fit5(p, floor):
    """Single-star model values (mas, (S, N)) and parallax (mas, (S,)) per star."""
    xp = Backend()
    Q, r, _chi5, _, _, A5, b = single_star(xp, p.t, p.w, p.sig, p.psi, p.fw, p.wt,
                                          np.asarray(floor, float) * np.ones(len(p)))  # fmt: skip
    a = p.wt / np.sqrt(p.sig**2 + np.asarray(floor)[..., None] ** 2 * np.ones_like(p.sig))
    model_white = b - r
    model = np.where(p.wt > 0, model_white / np.where(a > 0, a, 1.0), 0.0)
    # coefficients: solve R x = Q^T b per star (R = Q^T A5)
    R = np.einsum("snk,snj->skj", Q, A5)
    coef = np.linalg.solve(R, np.einsum("snk,sn->sk", Q, b)[..., None])[..., 0]
    return model, coef[:, 2], r, a


def null_white(p, floor, rng):
    model, _, _, _a = fit5(p, floor)
    se = np.sqrt(p.sig**2 + np.asarray(floor)[:, None] ** 2)
    return p.with_w(model + rng.normal(0, 1, p.w.shape) * se)


def null_permute(p, floor, rng):
    model, _, r, _a = fit5(p, floor)
    se = np.sqrt(p.sig**2 + np.asarray(floor)[:, None] ** 2)
    z = np.where(p.wt > 0, r, 0.0)  # whitened residuals
    out = np.zeros_like(p.w)
    for i in range(len(p)):
        n = np.flatnonzero(p.wt[i] > 0)
        out[i, n] = model[i, n] + rng.permutation(z[i, n]) * se[i, n]
    return p.with_w(out)


def draw_companions(n, rng, m2=(3.0, 30.0), p_yr=(1.0, 10.0), e_max=0.8):
    """Log-uniform m2 and P, isotropic orientation, uniform e and phase."""
    o = random_orbits(n, rng, e_max)
    o["m2"] = np.exp(rng.uniform(np.log(m2[0]), np.log(m2[1]), n))
    o["p_yr"] = np.exp(rng.uniform(np.log(p_yr[0]), np.log(p_yr[1]), n))
    return o


def inject_dark(p, m1, parallax, comp: dict):
    """Copy of ``p`` with one companion per star added (``comp`` from ``draw_companions``).
    Returns the new Packed and the injected a0 (mas) per star."""
    a0 = a0_dark(m1, comp["m2"], comp["p_yr"], parallax)
    w = p.w.copy()
    for i in range(len(p)):
        n = p.wt[i] > 0
        P = comp["p_yr"][i] * YR
        w[i, n] += orbit_signal(p.t[i][n], p.psi[i][n], P, comp["ecc"][i], comp["phase"][i] * P,
                                a0[i], comp["omega"][i], comp["Omega"][i], comp["inc"][i])  # fmt: skip
    return p.with_w(w), a0
