"""Tests for the light-curve helpers (synthetic data only; no network, no data files)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

_H = Path(__file__).resolve().parent
sys.path[:0] = [str(_H), str(_H.parent), str(_H.parents[2] / "src")]  # here, gaia_bh, src

import periodogram as pg
import physics as ph


def gaia_like_times(n=150, span=1900.0, seed=1):
    """Clumpy sampling: groups of transits a few hours apart, groups weeks apart."""
    rng = np.random.default_rng(seed)
    starts = np.sort(rng.uniform(0, span, n // 3))
    t = np.concatenate([s + np.array([0.0, 0.074, 0.25]) for s in starts])
    return np.sort(t)


def test_harmonic_fit_recovers_amplitudes_and_phase():
    t = np.linspace(0, 200, 800)
    P = 27.0
    y = 0.05 * np.cos(2 * np.pi * t / P - 1.0) + 0.02 * np.cos(4 * np.pi * t / P - 0.6)
    f = pg.harmonic_fit(t, y, P)
    assert f["amp"][0] == pytest.approx(0.05, abs=1e-6)
    assert f["amp"][1] == pytest.approx(0.02, abs=1e-6)
    # max magnitude of the first harmonic at phase 1.0 / (2 pi)
    assert f["phase_max_mag"][0] == pytest.approx(1.0 / (2 * np.pi), abs=1e-6)
    assert f["phase_max_mag"][1] == pytest.approx(0.6 / (4 * np.pi), abs=1e-6)


def test_orbital_test_detects_half_period_signal_and_limits_noise():
    rng = np.random.default_rng(3)
    t = gaia_like_times()
    P = 27.04
    y = 0.08 * np.cos(4 * np.pi * t / P) + rng.normal(0, 0.01, len(t))
    r = pg.orbital_test(t, y, P, n_trials=200, rng=np.random.default_rng(0))
    assert r["amp_P2"] == pytest.approx(0.08, abs=0.01)
    assert r["p_emp_P2"] < 0.01
    assert r["p_emp_P"] > 0.01  # nothing at P itself
    assert r["ul95_P"] < 0.01
    # pure noise: no detection, upper limit of order the noise / sqrt(N)
    y0 = rng.normal(0, 0.01, len(t))
    r0 = pg.orbital_test(t, y0, P, n_trials=200, rng=np.random.default_rng(0))
    assert r0["p_emp_P2"] > 0.01
    assert r0["ul95_P2"] < 0.006


def test_lomb_scargle_finds_injected_period_on_sparse_sampling():
    rng = np.random.default_rng(5)
    t = gaia_like_times()
    P = 13.52
    y = 0.05 * np.sin(2 * np.pi * t / P) + rng.normal(0, 0.01, len(t))
    freq = pg.freq_grid(t, fmax=2.0)
    _, power = pg.lomb_scargle(t, y, None, freq)
    best = 1 / pg.top_peaks(freq, power, 1)[0][0]
    assert pg.same_period(best, P, np.ptp(t))


def test_spectral_window_peaks_at_sampling_period():
    t = np.arange(0, 400, 1.0) + np.random.default_rng(0).normal(0, 0.02, 400)  # nightly
    freq = np.linspace(0.05, 1.5, 3000)
    w = pg.spectral_window(t, freq)
    f_best = freq[np.argmax(w)]
    assert f_best == pytest.approx(1.0, abs=0.01)
    assert "1 d" in pg.alias_names(1 / f_best, 400.0)


def test_clean_keeps_eclipses_and_drops_bright_spikes():
    rng = np.random.default_rng(2)
    y = rng.normal(0, 0.01, 500)
    y[:5] = 0.4  # eclipse points (fainter)
    y[5] = -0.5  # spurious brightening
    ok = pg.clean(np.arange(500.0), y)
    assert ok[:5].all()
    assert not ok[5]


def test_dedupe_averages_repeated_times():
    t, y, _ = pg.dedupe([1.0, 1.0, 2.0], [0.0, 0.2, 0.5])
    assert list(t) == [1.0, 2.0]
    assert y[0] == pytest.approx(0.1)


def test_dip_test_and_faint_tail_find_box_eclipse():
    rng = np.random.default_rng(4)
    t = np.sort(rng.uniform(0, 1000, 600))
    P = 71.6
    y = rng.normal(0, 0.01, len(t))
    ph_ = (t / P) % 1
    y[(ph_ > 0.30) & (ph_ < 0.33)] += 0.3
    d = pg.dip_test(t, y, P)
    assert d["dip_z"] > 10
    assert 0.28 < d["dip_phase"] < 0.35
    faint, bright = pg.faint_tail(y)
    assert faint > 0.01 and bright < 0.002


def test_same_period_and_trials_avoid_orbit():
    assert pg.same_period(27.04, 27.07, 2000)
    assert not pg.same_period(27.04, 13.52, 2000)
    tr = pg.trial_periods(100.0, 2000.0, n=100)
    assert len(tr) == 100
    assert not any(pg.same_period(p, 100.0, 2000.0) for p in tr)


def test_physics_sun_and_earth():
    assert ph.bc_g(5772) == pytest.approx(0.06, abs=1e-6)
    assert ph.radius_from_lum(4.67, 5772) == pytest.approx(1.0, rel=0.02)
    assert ph.radius_from_logg(1.0, 4.438) == pytest.approx(1.0)
    assert ph.semi_major_axis_rsun(1.0, 365.25) == pytest.approx(215.03, rel=1e-3)
    # Eggleton: equal masses -> 0.379
    assert ph.roche_lobe_frac(1.0) == pytest.approx(0.3789, abs=1e-3)


def test_ellipsoidal_scaling_and_inverse():
    a1, peri, _a = ph.ellipsoidal_amp(1.0, 8.0, 1.0, 1.8778, 90.0, 0.03)
    # (R/a)^3 scaling: doubling R gives 8x
    a2, _, _ = ph.ellipsoidal_amp(1.0, 8.0, 2.0, 1.8778, 90.0)
    assert a2 / a1 == pytest.approx(8.0)
    assert peri > a1
    m2 = ph.m2_from_ellipsoidal(float(a1), 1.0, 1.0, 1.8778, 90.0)
    assert m2 == pytest.approx(8.0, rel=1e-3)
    # a long, wide orbit predicts a negligible signal
    tiny, _, _ = ph.ellipsoidal_amp(1.0, 10.0, 1.0, 1000.0)
    assert tiny < 1e-6


def test_trials_exist_for_periods_near_the_baseline():
    tr = pg.trial_periods(745.0, 1950.0, n=100)
    assert len(tr) == 100
    assert not any(pg.same_period(p, 745.0, 1950.0, k=2.0) for p in tr)
