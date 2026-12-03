"""Tests for the epoch-astrometry model (synthetic data only; no downloads needed)."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import model as m
from epochs import bin_transits


def fake_epochs(n=65, seed=1, sig=0.6):
    rng = np.random.default_rng(seed)
    t = np.sort(rng.uniform(2456960, 2458820, n))
    psi = rng.uniform(-np.pi, np.pi, n)
    # parallax factor: projection of an annual ellipse on the scan direction (shape only)
    ph = 2 * np.pi * (t - 2457000) / 365.25
    fw = np.sin(psi) * np.cos(ph) + np.cos(psi) * 0.9 * np.sin(ph)
    return pd.DataFrame({"t_jd": t, "psi": psi, "fw": fw, "sig": np.full(n, sig)}), rng


TRUE = {"period": 101.18, "ecc": 0.28, "t_peri": 36.3, "a0": 2.69, "omega": 88.8,
        "Omega": 160.7, "inc": 145.3}  # fmt: skip
P5 = np.array([0.3, -0.2, 4.7, 36.8, 38.8])


def synth(d, rng, noise=True):
    ti = m.thiele_innes(TRUE["a0"], TRUE["omega"], TRUE["Omega"], TRUE["inc"])
    w = m.model_w(d, P5, ti, TRUE["period"], TRUE["ecc"], TRUE["t_peri"])
    if noise:
        w = w + rng.normal(0, d.sig.to_numpy())
    return d.assign(w=w)


def test_campbell_round_trip():
    rng = np.random.default_rng(0)
    for _ in range(200):
        a0, om, Om, inc = (
            rng.uniform(0.1, 5),
            rng.uniform(0, 360),
            rng.uniform(0, 180),
            rng.uniform(1, 179),
        )
        got = m.campbell(*m.thiele_innes(a0, om, Om, inc))
        assert np.allclose(got, (a0, om, Om, inc), atol=1e-8)


def test_campbell_matches_published_angles():
    a0, om, Om, inc = m.campbell(*m.thiele_innes(2.691101, 88.816686, 160.67824, 145.320531))
    assert np.allclose([a0, om, Om, inc], [2.691101, 88.816686, 160.67824, 145.320531])


def test_kepler_solves_equation():
    M = np.linspace(-10, 10, 500)
    for e in (0.0, 0.3, 0.9, 0.97):
        E = m.kepler_E(M, e)
        assert np.allclose(E - e * np.sin(E), np.mod(M, 2 * np.pi), atol=1e-10)


def test_noise_free_fit_recovers_truth():
    d, rng = fake_epochs()
    d = synth(d, rng, noise=False)
    q, _, chi2 = m.fit_orbit_fixed(d, TRUE["period"], TRUE["ecc"], TRUE["t_peri"])
    assert chi2 < 1e-12
    assert np.allclose(q[:5], P5, atol=1e-8)
    a0, om, Om, inc = m.campbell(*q[5:])
    assert np.allclose([a0, om, Om, inc], [TRUE[k] for k in ("a0", "omega", "Omega", "inc")],
                       atol=1e-6)  # fmt: skip


def test_global_search_finds_injected_period():
    d, rng = fake_epochs(seed=3)
    d = synth(d, rng)
    periods = 1 / np.linspace(1 / 1500, 1 / 12, 3000)
    chi, arg = m.chi2_profile(d, periods, eccs=(0.0, 0.3), n_tp=8)
    best = periods[np.argmin(chi)]
    assert abs(best - TRUE["period"]) < 2.0
    r = m.refine(d, best, *arg[np.argmin(chi)])
    assert abs(r["period"] - TRUE["period"]) < 1.0
    a0 = m.campbell(*r["ti"])[0]
    assert abs(a0 - TRUE["a0"]) < 0.5


def test_single_star_fit_is_unbiased_without_orbit():
    d, rng = fake_epochs(seed=5)
    d = d.assign(w=m.basis_5p(d.t_jd, d.psi, d.fw) @ P5 + rng.normal(0, d.sig.to_numpy()))
    p, _, chi2 = m.fit_5p(d)
    assert np.allclose(p, P5, atol=0.5)
    assert 30 < chi2 < 110  # ~60 dof


def test_bin_transits_weighted_mean_and_flags():
    ccd = pd.DataFrame({"transit_id": [1, 1, 1, 2, 2], "ccd": [1, 2, 3, 1, 2],
                        "t_jd": [10.0, 10.0, 10.0, 20.0, 20.0], "w": [1.0, 3.0, 100.0, 5.0, 7.0],
                        "sig": [1.0, 1.0, 1.0, 2.0, 2.0], "psi": [0.1, 0.1, 0.1, 3.1, -3.1],
                        "fw": [0.5, 0.5, 0.5, -0.2, -0.2]})  # fmt: skip
    flags = pd.DataFrame({"transit_id": [1, 2], "al_used": [True, False],
                          "al_ccd_used": [np.array([0, 1, 1, 0, 0, 0, 0, 0, 0, 0], bool),
                                          np.ones(10, bool)]})  # fmt: skip
    b = bin_transits(ccd, flags)
    assert list(b.transit_id) == [1]
    assert np.isclose(b.w[0], 2.0) and np.isclose(b.sig[0], np.sqrt(0.5))
    b2 = bin_transits(ccd)
    # circular mean of +3.1 and -3.1 rad is pi, not 0
    assert np.isclose(abs(b2.psi[1]), np.pi, atol=1e-9)


def test_f2_matches_published_gof():
    # BHOI-099: obj_func_value 41.140823, 65 transits - 12 parameters, gof -1.185616
    assert np.isclose(m.f2(41.140823, 65 - 12), -1.185616, atol=2e-3)


def test_fast_profile_equals_slow():
    d, rng = fake_epochs(seed=7)
    d = synth(d, rng)
    periods = np.array([20.0, 63.0, 101.18, 150.0, 700.0])
    slow, _ = m.chi2_profile(d, periods, eccs=(0.0, 0.5), n_tp=6)
    fast, _ = m.chi2_profile_fast(d, periods, eccs=(0.0, 0.5), n_tp=6)
    assert np.allclose(slow, fast, rtol=1e-6, atol=1e-6)


def test_blend_pull_window():
    from blend_test import pull_design

    t = np.full(4, m.T_REF_JD)
    # neighbour 0.2" due North; scans towards North (psi=0) and East (psi=pi/2)
    g = pull_design(t, np.array([0.0, np.pi / 2, np.pi, 0.0]), 0.0, 0.2, moving=False)
    assert np.isclose(g[0], 200.0)  # along scan, inside window: full pull (mas per unit q)
    assert np.isclose(g[1], 0.0)  # across scan, inside AC half-width: zero AL pull
    assert np.isclose(g[2], -200.0)  # reversed scan direction flips the AL sign
    far = pull_design(t[:1], np.array([0.0]), 0.0, 0.5, moving=False)
    assert far[0] == 0.0  # beyond the 0.354" AL half-window: no pull
