"""Tests for the dark-mass / AMRF helpers: ``uv run pytest spikes/gaia_bh/ns_search``."""

import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

from amrf import amrf, amrf_of_q, m1_draws, m2_dark, m2_dark_samples, mass_function


def test_m2_dark_inverts_mass_function():
    m1 = np.array([0.17, 0.5, 1.0, 1.0])
    m2 = np.array([2.67, 1.4, 1.4, 0.05])
    fm = m2**3 / (m1 + m2) ** 2
    assert np.allclose(m2_dark(fm, m1), m2, rtol=1e-9)


def test_m2_dark_bad_inputs_are_nan():
    out = m2_dark(np.array([-1.0, 0.5, np.nan]), np.array([0.5, 0.0, 0.5]))
    assert np.all(np.isnan(out))


def test_dark_amrf_matches_mass_ratio():
    # build a dark-companion orbit from masses, then recover A = q (1+q)^(-2/3)
    m1, m2, p_d, plx = 0.4, 1.6, 300.0, 5.0
    a_au = (m1 + m2) ** (1 / 3) * (p_d / 365.25) ** (2 / 3)
    a0 = a_au * m2 / (m1 + m2) * plx
    assert np.isclose(amrf(a0, plx, p_d, m1), amrf_of_q(m2 / m1), rtol=1e-12)
    assert np.isclose(m2_dark(mass_function(a0, plx, p_d), m1), m2, rtol=1e-9)


def test_bhoi099_table_mass():
    # BH table: a0 2.6911 mas, parallax 4.7016 (+0.0568 bias correction), P 101.18 d, m1 0.169
    fm = mass_function(2.691101, 4.701614 + 0.056773, 101.182659)
    assert m2_dark(fm, 0.169073) == pytest.approx(2.67, abs=0.02)


def test_luminous_companion_lowers_amrf():
    q = np.linspace(0.2, 3, 20)
    assert np.all(amrf_of_q(q, 0.3) < amrf_of_q(q, 0.0))


def test_thresholds_ordered_and_dark_ns_is_class3():
    pytest.importorskip("photometry")
    from amrf import amrf_class, thresholds

    try:
        t1, t2 = thresholds(0.5)
    except FileNotFoundError:
        pytest.skip("Mamajek table not downloaded")
    assert 0.1 < t1 < t2 < 1.0
    # a dark 1.4 Msun companion to a 0.5 Msun dwarf is far above the triple boundary
    assert amrf_class([amrf_of_q(1.4 / 0.5)], [0.5])[0] == 3
    # a twin main-sequence companion (S = 1) gives A = 0: class 1
    assert amrf_class([0.0], [0.5])[0] == 1


def test_m1_draws_split_normal_percentiles():
    rng = np.random.default_rng(1)
    d = m1_draws(0.5, 0.45, 0.6, 200000, rng)
    p16, p50, p84 = np.percentile(d, [15.87, 50, 84.13])
    assert p50 == pytest.approx(0.5, abs=0.002)
    assert p16 == pytest.approx(0.45, abs=0.003)
    assert p84 == pytest.approx(0.6, abs=0.003)


def test_mc_centres_on_point_value():
    m2, _fm, _ = m2_dark_samples(2.0, 0.05, 5.0, 0.02, 200.0, 0.5, 0.4, 0.39, 0.41,
                                n=20000, rng=np.random.default_rng(2))  # fmt: skip
    point = m2_dark(mass_function(2.0, 5.0, 200.0), 0.4)
    assert np.median(m2) == pytest.approx(point, rel=0.01)


def test_pileup_excess_flags_a_spike():
    from pileup import excess

    rng = np.random.default_rng(3)
    smooth = np.exp(rng.uniform(np.log(20), np.log(2000), 3000))
    spike = rng.normal(91.3, 0.5, 200)
    ref = np.concatenate([smooth, spike])
    e = excess([91.3, 500.0], ref)
    assert e[0] > 5
    assert 0.5 < e[1] < 2


def test_rv_rms_factor_circular_and_eccentric():
    from vet import rv_rms_factor

    f = rv_rms_factor([0.0, 0.8], [90.0, 90.0])
    assert f[0] == pytest.approx(1 / np.sqrt(2), rel=1e-3)
    assert f[1] < f[0]
