"""Tests for the VSX ephemeris maths (run: uv run pytest spikes/vsx)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ephem as E


def test_linear_ephemeris_recovers_known_elements():
    rng = np.random.default_rng(1)
    p, t0 = 3.0078184, 2459744.8715
    cyc = np.sort(rng.choice(np.arange(-300, 450), 60, replace=False))
    sig = np.full(len(cyc), 30 / 86400)  # 30-s timing errors
    t = t0 + p * cyc + rng.normal(0, sig)
    fit = E.linear_ephemeris(cyc, t, sig)
    # the fitted epoch refers to the reference cycle, not to cycle 0
    assert abs(fit["t_ref"] - (t0 + p * fit["ref_cycle"])) < 4 * fit["e_t_ref"]
    assert abs(fit["p"] - p) < 4 * fit["e_p"]
    # error of P ~ sigma / (std of cycles * sqrt(n))
    expect = sig[0] / (np.std(cyc) * np.sqrt(len(cyc)))
    assert 0.7 < fit["e_p"] / expect < 1.5
    # reference cycle near the weighted mean -> epoch and period almost uncorrelated
    c = np.array(fit["cov"])
    assert abs(c[0, 1] / np.sqrt(c[0, 0] * c[1, 1])) < 0.1


def test_linear_ephemeris_inflates_errors_for_excess_scatter():
    cyc = np.arange(50)
    sig = np.full(50, 1e-4)
    t = 1.5 * cyc + np.random.default_rng(2).normal(0, 1e-3, 50)  # scatter 10x the stated error
    fit = E.linear_ephemeris(cyc, t, sig)
    assert fit["scale"] > 5
    assert fit["e_p"] > 5 * E.linear_ephemeris(cyc, 1.5 * cyc, sig)["e_p"]


def test_half_period_trap_is_detected_by_depth_difference():
    # true P = 3 d with eclipses of 40% and 34%: folded on P/2 both land on one dip; the
    # alternating per-eclipse depths separate cleanly
    d1, d2 = np.full(20, 0.40), np.full(20, 0.34)
    rng = np.random.default_rng(3)
    z = E.depth_difference_z(d1 + rng.normal(0, 0.01, 20), np.full(20, 0.01),
                             d2 + rng.normal(0, 0.01, 20), np.full(20, 0.01))["z"]  # fmt: skip
    assert z > 10
    # two halves of identical eclipses do not
    z0 = E.depth_difference_z(d1[:10] + rng.normal(0, 0.01, 10), np.full(10, 0.01),
                              d1[10:] + rng.normal(0, 0.01, 10), np.full(10, 0.01))["z"]  # fmt: skip
    assert abs(z0) < 4


def test_bjd_to_hjd_is_within_utc_offset_plus_few_seconds():
    bjd = 2459744.8715
    hjd = E.bjd_tdb_to_hjd_utc(bjd, 18.0598, 79.9314)
    d_s = (bjd - hjd) * 86400
    # TDB - UTC = 69.184 s in 2022 (37 leap s + 32.184 s); barycentre vs Sun centre <= ~8 s
    assert 69.184 - 9 < d_s < 69.184 + 9


def test_phase_conventions_and_shape_hints():
    assert E.phase(10.0, 10.0, 2.0) == pytest.approx(0.0)
    assert E.phase(11.0, 10.0, 2.0) == pytest.approx(0.5)
    assert E.ecosw(0.5) == 0.0
    assert E.esinw(1.0, 1.0) == 0.0
    assert E.depth_to_dmag(0.40) == pytest.approx(0.5546, abs=1e-4)
    assert E.undilute(0.38, 0.05) == pytest.approx(0.4)


def test_trapezoid_and_exposure_smearing():
    dt = np.linspace(-0.1, 0.1, 2001)
    y = E.trapezoid(dt, 0.4, 0.06, 0.1)
    assert y.min() == pytest.approx(-0.4)
    assert np.all(y[np.abs(dt) >= 0.03] == 0)
    # a 30-min exposure keeps the area (equivalent width) but makes the dip shallower
    ys = E.binned_model(dt, 30 / 1440, 0.4, 0.06, 0.1, n_sub=31)
    assert ys.min() > -0.4
    assert np.trapezoid(ys, dt) == pytest.approx(np.trapezoid(y, dt), rel=0.02)


def test_gaia_to_v_for_a_red_dwarf():
    # BP-RP = 3.2: G - V ~ -1.72
    assert E.gaia_g_to_v(15.05, 3.2) == pytest.approx(16.77, abs=0.01)
    with pytest.raises(ValueError):
        E.gaia_g_to_v(15.0, 5.5)
