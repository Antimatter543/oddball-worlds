"""Synthetic checks of the FEROS RV / line helpers (no data, no network)."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import feros_lines as fl
import numpy as np
import pytest


def synthetic(w, lines, depth=0.5, sigma_a=0.08):
    f = np.ones_like(w)
    for c in lines:
        f *= 1 - depth * np.exp(-0.5 * ((w - c) / sigma_a) ** 2)
    return f


def test_vac_to_air_known_value():
    # standard: 5000 A in vacuum is 4998.60 A in air; Halpha 6564.61 (vac) -> 6562.80 (air)
    assert fl.vac_to_air(5000.0) == pytest.approx(4998.604, abs=0.003)
    assert fl.vac_to_air(6564.614) == pytest.approx(6562.801, abs=0.003)


def test_log_grid_step_is_velocity():
    g = fl.log_grid(5000.0, 5100.0, 0.5)
    dv = fl.C_KMS * (g[1:] / g[:-1] - 1)
    assert np.allclose(dv, 0.5, rtol=1e-9)


@pytest.mark.parametrize("v", [-37.3, 0.0, 12.65])
def test_window_rv_recovers_shift(v):
    rng = np.random.default_rng(1)
    lines = 5000 + np.sort(rng.uniform(2, 48, 25))
    wt = np.arange(4980.0, 5070.0, 0.005)
    ft = synthetic(wt, lines) * (1 + 1e-4 * (wt - 5000))  # tilted continuum
    wo = np.arange(4990.0, 5060.0, 0.03)
    fo = synthetic(wo / (1 + v / fl.C_KMS), lines) * (2 - 1e-3 * (wo - 5000))
    fo += rng.normal(0, 0.005, len(fo))
    r = fl.window_rv(wo, fo, wt, ft, 5000.0, 5050.0, v_lo=-80, v_hi=80)
    assert r["v"] == pytest.approx(v, abs=0.05)


def test_combine_windows_clips_outlier():
    v = np.array([10.0, 10.1, 9.9, 10.05, 9.95, 25.0])
    c = fl.combine_windows(v)
    assert c["n"] == 5 and c["n_rejected"] == 1
    assert c["rv"] == pytest.approx(10.0, abs=1e-9)
    assert c["err"] == pytest.approx(np.std(v[:5], ddof=1) / np.sqrt(5))


def test_undo_barycentric_round_trip():
    # telluric line at rest (v_topo = 0) appears at +bc after the correction
    bc = -16.63
    assert fl.undo_barycentric(bc, bc) == pytest.approx(0.0, abs=1e-9)
    assert fl.undo_barycentric(5.0, 0.0) == pytest.approx(5.0)


def test_equivalent_width_and_injection():
    w = np.arange(5840.0, 5870.0, 0.01)
    f = fl.inject_line(w, np.ones_like(w), 5853.67, 80.0, 0.17)
    assert fl.equivalent_width(w, f, 5853.67, 0.5) == pytest.approx(80.0, rel=0.02)
    f2 = fl.inject_line(w, f, 5853.67, 20.0, 0.17)
    # multiplicative: the extra absorption adds less than its own EW where the line is deep
    assert 88.0 < fl.equivalent_width(w, f2, 5853.67, 0.5) < 100.0


def test_two_component_recovers_light_ratio():
    rng = np.random.default_rng(2)
    n = 4000
    d1 = np.clip(rng.gamma(0.3, 0.2, n), 0, 0.9)
    d2 = np.clip(rng.gamma(0.3, 0.2, n), 0, 0.9)
    r = 0.05
    y = (d1 + r * d2) / (1 + r) + rng.normal(0, 0.002, n)
    dchi, ratio = fl.two_component_dchi2(y, d1, d2)
    assert ratio == pytest.approx(r, rel=0.1)
    assert dchi > 100
    dchi0, _ = fl.two_component_dchi2(d1 + rng.normal(0, 0.002, n), d1, d2)
    assert dchi0 < 15
