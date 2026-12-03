"""Tests for the orbit helpers: run with ``uv run pytest spikes/gaia_bh/test_orbit.py``."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from orbit import (  # noqa: E402
    eccentric_anomaly,
    fit_amplitude,
    k1_from_astrometry,
    k1_from_masses,
    propagate,
    rv_shape,
)


def test_kepler_solves_equation():
    m = np.linspace(0, 2 * np.pi, 50)
    for e in (0.0, 0.3, 0.9, 0.99):
        ea = eccentric_anomaly(m, e)
        assert np.allclose(np.mod(ea - e * np.sin(ea), 2 * np.pi), np.mod(m, 2 * np.pi), atol=1e-9)


def test_k1_earth_sun():
    # Sun's reflex from the Earth: ~0.0894 m/s
    k = k1_from_masses(1.0, 3.003e-6, 365.25, 90.0, 0.0167)
    assert abs(k * 1000 - 0.0894) < 0.001


def test_k1_routes_agree_for_dark_companion():
    # Gaia BH1-like system: m1 0.93, m2 9.6, P 185.6 d, e 0.45, i 126.6 deg, K ~ 66.7 km/s
    m1, m2, p, e, inc = 0.93, 9.62, 185.59, 0.451, 126.6
    k_mass = k1_from_masses(m1, m2, p, inc, e)
    assert 60 < k_mass < 70
    # a1 from Kepler's third law: a = (G M P^2 / 4 pi^2)^(1/3), a1 = a m2 / M
    a_au = ((m1 + m2) * (p / 365.25) ** 2) ** (1 / 3)
    plx = 2.0
    a0 = a_au * m2 / (m1 + m2) * plx
    k_astro = k1_from_astrometry(a0, plx, p, inc, e)
    assert abs(k_astro - k_mass) / k_mass < 0.01


def test_rv_shape_zero_mean_and_range():
    t = np.linspace(0, 100, 20001)
    for e, w in ((0.0, 0.0), (0.5, 40.0), (0.9, 250.0)):
        s = rv_shape(t, 100.0, 13.0, e, w)
        # time average of the RV curve is gamma: mean of shape is 0
        assert abs(s.mean()) < 1e-3
        # extremes are 1 + e cos w and -1 + e cos w
        assert abs(s.max() - (1 + e * np.cos(np.radians(w)))) < 1e-3
        assert abs(s.min() - (-1 + e * np.cos(np.radians(w)))) < 1e-3


def test_fit_amplitude_recovers_signal_and_sign():
    rng = np.random.default_rng(1)
    t = rng.uniform(0, 1000, 15)
    true = 30.0 * rv_shape(t, 101.0, 5.0, 0.3, 60.0) + 12.0
    v = true + rng.normal(0, 1.0, t.size)
    r = fit_amplitude(t, v, np.ones_like(t), 101.0, 5.0, 0.3, 60.0)
    assert abs(r["A"] - 30) < 3 and r["chi2_orbit"] < r["chi2_flat"] / 50
    # same data, omega flipped by 180 deg: amplitude comes back negative
    r2 = fit_amplitude(t, v, np.ones_like(t), 101.0, 5.0, 0.3, 240.0)
    assert abs(r2["A"] + 30) < 3


def test_fit_amplitude_flat_star_and_same_phase_spread():
    t = np.array([0.0, 101.0, 202.0])  # same phase every time
    r = fit_amplitude(t, np.array([5.0, 5.2, 4.9]), np.ones(3), 101.0, 0.0, 0.2, 10.0)
    assert r["spread"] < 1e-6  # dates carry no information about the swing


def test_propagate_pm():
    # 1000 mas/yr east at dec 60 for 10 yr: 10" on sky = 20" in RA coordinate
    ra, dec = propagate(10.0, 60.0, 1000.0, 0.0, 2017.5, 2027.5)
    assert abs((ra - 10.0) * 3600 - 20.0) < 1e-6 and abs(dec - 60.0) < 1e-12
    ra, dec = propagate(10.0, -20.0, 0.0, -500.0, 2017.5, 2000.0)
    assert abs((dec + 20.0) * 3600 - 8.75) < 1e-6
