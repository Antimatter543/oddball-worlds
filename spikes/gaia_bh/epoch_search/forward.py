"""Forward model: what orbit size, excess noise and acceleration a dark companion would cause.

Terms.
* ``a0`` (mas): angular semi-major axis of the light centre's orbit. For a dark companion the
  light centre is the visible star, so a0 = a1 * parallax, with a1 (AU) the visible star's own
  orbit: a1 = a * m2 / (m1 + m2), a^3 = P_yr^2 (m1 + m2).
* **excess noise** (DR4 ``astrometric_excess_noise``, mas): the extra scatter per observation
  that the single-star fit needs. An orbit the single-star model cannot absorb leaves residuals
  of RMS ~ kappa(P) * a0, where kappa is measured here by simulation on real Gaia time and
  scan-angle sampling (``kappa_table``). For periods well beyond the ~4.6-5 yr data span most of
  the orbit is absorbed into position and proper motion, so kappa falls steeply.
* **acceleration** (DR4 ``nss_acceleration_astro``, mas/yr^2): for a circular orbit the light
  centre's acceleration has magnitude a0 (2 pi / P)^2, so a measured acceleration g implies
  a0 ~ g P^2 / (4 pi^2) at period P (a typical value, not a strict bound: eccentric orbits can
  accelerate harder near periastron, and projection makes it smaller).

``m2_dark`` turns (a0, parallax, P, m1) into the companion mass (``ns_search/amrf.py``).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "ns_search")]

YR = 365.25


def a1_au(m1, m2, p_yr):
    """The visible star's orbit around the centre of mass, AU."""
    mt = np.asarray(m1) + np.asarray(m2)
    return np.cbrt(np.asarray(p_yr) ** 2 * mt) * np.asarray(m2) / mt


def a0_dark(m1, m2, p_yr, parallax_mas):
    return a1_au(m1, m2, p_yr) * np.asarray(parallax_mas)


def m2_dark_vec(fm, m1, iters: int = 80):
    """Vectorised dark-companion mass from the mass function fm = m2^3 / (m1 + m2)^2
    (bisection in log m2 between 1e-4 and 1e4 Msun; NaN where fm <= 0 or not finite)."""
    fm, m1 = np.broadcast_arrays(np.asarray(fm, float), np.asarray(m1, float))
    lo, hi = np.full(fm.shape, -4.0), np.full(fm.shape, 4.0)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        m2 = 10**mid
        big = m2**3 / (m1 + m2) ** 2 > fm
        hi = np.where(big, mid, hi)
        lo = np.where(big, lo, mid)
    out = 10 ** (0.5 * (lo + hi))
    return np.where(np.isfinite(fm) & (fm > 0) & np.isfinite(m1), out, np.nan)


def m1_from_abs_g(abs_g):
    """Main-sequence mass for an absolute G magnitude (Mamajek's mean dwarf table, clipped to
    0.08-5 Msun). Wrong for giants and white dwarfs; callers flag those separately."""
    from photometry import _d

    d = _d().dropna(subset=["Msun", "MG"]).sort_values("MG")
    mg, ms = d.MG.to_numpy(), d.Msun.to_numpy()
    return np.clip(np.interp(np.asarray(abs_g, float), mg, ms), 0.08, 5.0)


def m2_from_excess_noise(eps_mas, parallax_mas, m1, p_yr, kappa):
    """Dark-companion mass whose orbit at period ``p_yr`` leaves residual RMS ``eps_mas`` after
    a single-star fit (kappa = residual RMS per unit a0 at that period)."""
    a0 = np.asarray(eps_mas) / kappa
    fm = (a0 / np.asarray(parallax_mas)) ** 3 / np.asarray(p_yr) ** 2
    return m2_dark_vec(fm, m1)


def m2_from_acceleration(g_mas_yr2, parallax_mas, m1, p_yr):
    """Dark-companion mass for a circular orbit of period ``p_yr`` with acceleration ``g``."""
    a0 = np.asarray(g_mas_yr2) * np.asarray(p_yr) ** 2 / (4 * np.pi**2)
    fm = (a0 / np.asarray(parallax_mas)) ** 3 / np.asarray(p_yr) ** 2
    return m2_dark_vec(fm, m1)


def random_orbits(n, rng, e_max=0.8):
    """Isotropic orientations, uniform e in [0, e_max], uniform periastron phase."""
    return {"inc": np.degrees(np.arccos(rng.uniform(-1, 1, n))),
            "omega": rng.uniform(0, 360, n), "Omega": rng.uniform(0, 180, n),
            "ecc": rng.uniform(0, e_max, n), "phase": rng.uniform(0, 1, n)}  # fmt: skip


def orbit_signal(t, psi, period, e, tp, a0, omega, Omega, inc):
    """Along-scan displacement (mas) of an orbit on given transit times (days from J2017.5)."""
    from search import kepler_E

    ph = (t - tp) / period
    E = kepler_E(np, 2 * np.pi * (ph - np.floor(ph)), e, iters=60)
    X, Y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    w, W, i = np.radians(omega), np.radians(Omega), np.radians(inc)
    A = a0 * (np.cos(w) * np.cos(W) - np.sin(w) * np.sin(W) * np.cos(i))
    B = a0 * (np.cos(w) * np.sin(W) + np.sin(w) * np.cos(W) * np.cos(i))
    F = a0 * (-np.sin(w) * np.cos(W) - np.cos(w) * np.sin(W) * np.cos(i))
    G = a0 * (-np.sin(w) * np.sin(W) + np.cos(w) * np.cos(W) * np.cos(i))
    return np.cos(psi) * (A * X + F * Y) + np.sin(psi) * (B * X + G * Y)


def kappa_table(p, periods_yr, n_draw: int = 400, seed: int = 1) -> dict:
    """Median (and 16/84th percentile) residual RMS per unit a0 after a 5-parameter fit, for
    orbits with random orientation/eccentricity/phase drawn on the real sampling of random stars
    in ``p`` (a ``golden.Packed``)."""
    rng = np.random.default_rng(seed)
    out = {"period_yr": np.asarray(periods_yr, float), "q16": [], "q50": [], "q84": []}
    for P in periods_yr:
        idx = rng.integers(0, len(p), n_draw)
        o = random_orbits(n_draw, rng)
        k = []
        for j, i in enumerate(idx):
            n = p.wt[i] > 0
            t, psi, fw = p.t[i][n], p.psi[i][n], p.fw[i][n]
            sig = orbit_signal(t, psi, P * YR, o["ecc"][j], o["phase"][j] * P * YR, 1.0,
                               o["omega"][j], o["Omega"][j], o["inc"][j])  # fmt: skip
            s, c = np.sin(psi), np.cos(psi)
            A = np.column_stack([s, c, fw, s * t / YR, c * t / YR])
            q, *_ = np.linalg.lstsq(A, sig, rcond=None)
            k.append(np.sqrt(np.mean((sig - A @ q) ** 2)))
        q16, q50, q84 = np.percentile(k, [16, 50, 84])
        out["q16"].append(q16)
        out["q50"].append(q50)
        out["q84"].append(q84)
    return {k: np.asarray(v) for k, v in out.items()}
