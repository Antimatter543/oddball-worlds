"""Dark-companion masses and the astrometric mass-ratio function (AMRF) triage.

Plain-language version. Gaia sees the light centre of a binary move on a small ellipse of
angular size ``a0`` (mas). Dividing by the parallax gives that size in AU. If all the light comes
from the visible star (mass m1) and the companion (m2) is dark, the light centre is the visible
star itself, and Kepler's law fixes the *mass function*

    f_M = (a0 / parallax)^3 / P_yr^2 = m2^3 / (m1 + m2)^2   (solar masses, AU, years).

Given m1, that gives m2. If the companion gives light, the light centre moves *less* than the
star, so the true m2 is larger than this "dark" value. The dark value is therefore the smallest
companion mass the orbit allows.

Shahaf et al. (2019, 2023) turn this into a triage. The AMRF is

    A = (a0 / parallax) / (m1^(1/3) P_yr^(2/3)),

which depends on the mass ratio q = m2/m1 and the companion's share of the light:

    A = (1 + q)^(1/3) * (q / (1 + q) - S / (1 + S)),   S = companion / visible-star flux.

For a dark companion S = 0. For a normal main-sequence companion S grows steeply with q, so A has
a maximum (class I/II boundary). A companion that is itself a close pair of two main-sequence
stars of q/2 each is fainter for its mass, so it reaches a higher maximum (class II/III
boundary). An A above that second maximum cannot be made by normal stars at all: class III, a
compact companion (white dwarf, neutron star or black hole), *if* m1 and the orbit are right.

The mass-luminosity relation used for S is Mamajek's mean dwarf sequence in Gaia G
(``photometry.ms_by_mass``), so it holds for main-sequence visible stars only.
"""

from __future__ import annotations

import sys
from functools import cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

YR_D = 365.25


def amrf(a0_mas, parallax_mas, period_d, m1):
    """Observed AMRF A (dimensionless)."""
    a_au = np.asarray(a0_mas, float) / np.asarray(parallax_mas, float)
    return a_au / (
        np.asarray(m1, float) ** (1 / 3) * (np.asarray(period_d, float) / YR_D) ** (2 / 3)
    )


def mass_function(a0_mas, parallax_mas, period_d):
    """Astrometric mass function (Msun) for a dark companion."""
    a_au = np.asarray(a0_mas, float) / np.asarray(parallax_mas, float)
    return a_au**3 / (np.asarray(period_d, float) / YR_D) ** 2


def m2_dark(fm, m1, iters: int = 60):
    """Solve m2^3 = fm (m1 + m2)^2 for m2 > 0 (vectorised Newton; fm, m1 > 0).

    The function g(m2) = m2^3 - fm (m1+m2)^2 has one positive root; starting above it Newton
    converges monotonically."""
    fm = np.asarray(fm, float)
    m1 = np.asarray(m1, float)
    m2 = np.maximum(fm, 0) + np.maximum(m1, 0) + 1.0  # above the root
    for _ in range(iters):
        g = m2**3 - fm * (m1 + m2) ** 2
        dg = 3 * m2**2 - 2 * fm * (m1 + m2)
        m2 = m2 - g / np.where(dg == 0, 1e-30, dg)
    bad = ~(np.isfinite(fm) & np.isfinite(m1) & (fm > 0) & (m1 > 0))
    return np.where(bad, np.nan, m2)


def amrf_of_q(q, s=0.0):
    """A as a function of mass ratio q and flux ratio S."""
    q = np.asarray(q, float)
    s = np.asarray(s, float)
    return (1 + q) ** (1 / 3) * (q / (1 + q) - s / (1 + s))


@cache
def _ml_arrays() -> tuple[np.ndarray, np.ndarray]:
    """log10 mass and M_G of Mamajek's mean dwarf sequence (as ``photometry.ms_by_mass``)."""
    from photometry import dwarfs

    d = dwarfs().dropna(subset=["Msun", "MG", "Teff"]).sort_values("Msun")
    return np.log10(d.Msun.to_numpy()), d.MG.to_numpy()


def _mg_of_mass():
    lm, mg = _ml_arrays()
    return lambda m: np.interp(np.log10(np.asarray(m, float)), lm, mg)


@cache
def thresholds(m1: float) -> tuple[float, float]:
    """(A_max single main-sequence companion, A_max companion = equal main-sequence pair) for a
    main-sequence visible star of mass m1 (Msun). Scans q from 0.01 to 10."""
    mg = _mg_of_mass()
    q = np.geomspace(0.01, 10, 600)
    mg1 = float(mg(m1))
    s1 = 10 ** (-0.4 * (mg(q * m1) - mg1))
    s2 = 2 * 10 ** (-0.4 * (mg(q * m1 / 2) - mg1))
    return float(np.nanmax(amrf_of_q(q, s1))), float(np.nanmax(amrf_of_q(q, s2)))


def amrf_class(a, m1):
    """1, 2 or 3 (Shahaf et al. classes) for observed A and m1; NaN where undefined."""
    a = np.atleast_1d(np.asarray(a, float))
    m1 = np.atleast_1d(np.asarray(m1, float))
    out = np.full(a.shape, np.nan)
    for i, (ai, mi) in enumerate(zip(a, m1, strict=True)):
        if not (np.isfinite(ai) and np.isfinite(mi) and 0.08 <= mi <= 2.5):
            continue
        t1, t2 = thresholds(round(float(mi), 3))
        out[i] = 1 if ai <= t1 else (2 if ai <= t2 else 3)
    return out


def m1_draws(m1, lo, hi, n, rng):
    """Split-normal draws from a (16th, 50th, 84th) percentile triple, floored at 0.05 Msun."""
    z = rng.standard_normal(n)
    lo = m1 - lo if np.isfinite(lo) and lo < m1 else 0.05 * m1
    hi = hi - m1 if np.isfinite(hi) and hi > m1 else 0.05 * m1
    return np.maximum(m1 + np.where(z < 0, z * lo, z * hi), 0.05)


def m2_dark_samples(a0, a0_err, plx, plx_err, period, period_err, m1, m1_lo, m1_hi, n=4000,
                    rng=None, plx_sys=0.007):  # fmt: skip
    """Monte Carlo of the dark-companion mass: independent normal a0, parallax (with an extra
    ``plx_sys`` mas systematic in quadrature, as the DR4 BH paper does), period, and split-normal
    m1. Ignores the a0-parallax correlation of the fit. Draws with parallax <= 0 are dropped."""
    rng = rng or np.random.default_rng(0)
    a = rng.normal(a0, a0_err, n)
    p = rng.normal(plx, np.hypot(plx_err, plx_sys), n)
    per = np.abs(rng.normal(period, period_err if np.isfinite(period_err) else 0.0, n))
    m1s = m1_draws(m1, m1_lo, m1_hi, n, rng)
    ok = (p > 0) & (a > 0)
    fm = mass_function(a[ok], p[ok], per[ok])
    return m2_dark(fm, m1s[ok]), fm, m1s[ok]
