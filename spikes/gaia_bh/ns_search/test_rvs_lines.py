"""Synthetic checks of the RVS line, model, CCF and flux-ratio helpers; no network, no files."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pytest

rl = pytest.importorskip("rvs_lines")

LAM = rl.LAM


def test_grid_and_profile_area():
    assert len(LAM) == 961 and LAM[0] == 846.0 and LAM[-1] == pytest.approx(870.0)
    for cen, w in rl.LINES.values():
        phi = rl.line_profile(LAM, cen, w)
        assert np.sum(phi) * 0.025 == pytest.approx(1.0, rel=1e-3)
    # FWHM at the RVS resolution: 851.4 / 11500 = 0.074 nm
    assert rl.fwhm_nm(851.4) == pytest.approx(0.0740, abs=2e-4)


def test_matched_ew_unbiased_with_right_error():
    cen, w = rl.LINES["Ce"]
    phi = rl.line_profile(LAM, cen, w)
    c0 = float(np.average(cen, weights=w))
    ew_true = 25.0  # mA
    clean = -ew_true * 1e-4 * phi
    ew0, _ = rl.matched_ew(clean, np.full(len(LAM), 0.02), phi, LAM, c0)
    assert ew0 == pytest.approx(ew_true, rel=1e-9)
    rng = np.random.default_rng(1)
    err = np.full(len(LAM), 1 / 40)  # S/N 40 per pixel, like the star
    got = [rl.matched_ew(clean + rng.normal(0, err), err, phi, LAM, c0) for _ in range(3000)]
    got = np.array(got)
    assert np.mean(got[:, 0]) == pytest.approx(ew_true, abs=0.6)
    assert np.std(got[:, 0]) == pytest.approx(got[0, 1], rel=0.05)
    # a constant continuum offset does not leak into the EW (it would without the offset term)
    off = clean + 0.02
    assert rl.matched_ew(off, err, phi, LAM, c0)[0] == pytest.approx(ew_true, rel=1e-9)
    assert rl.matched_ew(off, err, phi, LAM, c0, offset=False)[0] < ew_true - 15
    # NaN pixels are ignored, not propagated
    bad = clean.copy()
    bad[np.argmin(np.abs(LAM - 851.5))] = np.nan
    assert np.isfinite(rl.matched_ew(bad, err, phi, LAM, c0)[0])


def test_label_model_recovers_quadratic_and_cv_is_out_of_sample():
    rng = np.random.default_rng(2)
    n, p = 400, 5
    lab = np.column_stack([rng.uniform(5500, 6800, n), rng.uniform(3.6, 4.7, n),
                           rng.uniform(-1.4, 0.2, n)])  # fmt: skip
    x = rl.design((lab - lab.mean(0)) / lab.std(0))
    theta = rng.normal(0, 0.05, (p, x.shape[1]))
    theta[:, 0] = 0.9
    flux = x @ theta.T
    err = np.full_like(flux, 0.01)
    m = rl.LabelModel(floor=0.0).fit(lab, flux, err)
    assert np.allclose(m.predict(lab), flux, atol=1e-8)
    # an outlier star does not pull its own cross-validated prediction
    flux2 = flux.copy()
    flux2[0] += 0.5
    cv = rl.cv_predict(lab, flux2, err, k=5)
    assert abs(cv[0, 0] - flux[0, 0]) < 0.05
    assert np.isnan(rl.LabelModel().fit(lab, np.where(rng.random(flux.shape) < 0.1, np.nan, flux),
                                        err).predict(lab)).sum() == 0  # fmt: skip


def test_robust_z():
    d = np.random.default_rng(3).normal(10, 2, 20000)
    z, pct, s = rl.robust_z(14.0, d)
    assert s == pytest.approx(2, rel=0.03)
    assert z == pytest.approx(2, rel=0.05)
    assert pct == pytest.approx(97.7, abs=0.5)


def gauss_spec(centres, depth=0.4, sig=0.03):
    f = np.ones_like(LAM)
    for c in centres:
        f -= depth * np.exp(-0.5 * ((LAM - c) / sig) ** 2)
    return f


def test_doppler_and_ccf_velocity():
    rest = gauss_spec([850.035, 854.444, 866.452, 852.0, 858.0, 862.0])
    v = 37.0
    obs = rl.doppler(rest, v)
    # a line at 852.0 moves to 852.0 * (1 + v/c)
    k = np.argmin(obs[(LAM > 851.9) & (LAM < 852.3)])
    assert LAM[(LAM > 851.9) & (LAM < 852.3)][k] == pytest.approx(852.0 * (1 + v / rl.C_KMS),
                                                                  abs=0.0126)  # fmt: skip
    back = rl.doppler(obs, -v)
    ok = np.isfinite(back)
    # linear interpolation smooths a ~1.2-pixel-sigma line: two resamplings lose ~12% of a
    # 0.4-deep core (accepted; the epoch tests calibrate this away by injection-recovery)
    assert np.max(np.abs(back[ok] - rest[ok])) < 0.06
    vg = np.arange(-100, 101, 1.0)
    c = rl.ccf(obs, np.full_like(obs, 0.01), rest, vg)
    vp, _sig, h = rl.peak_fit(vg, c)
    assert vp == pytest.approx(v, abs=0.5)
    assert h == pytest.approx(1.0, abs=0.05)


def test_companion_alpha_recovers_flux_ratio():
    rng = np.random.default_rng(4)
    prim = gauss_spec([850.035, 854.444, 866.452, 852.0])
    comp = gauss_spec([850.035, 854.444, 866.452, 857.0, 861.0], depth=0.6)
    a_true = 0.15
    data, primt, compt = [], [], []
    for v1 in (-20.0, 0.0, 25.0):
        v2 = -0.6 * v1
        p_, c_ = rl.doppler(prim, v1), rl.doppler(comp, v2)
        data.append((1 - a_true) * p_ + a_true * c_)
        primt.append(p_)
        compt.append(c_)
    data = np.array(data)
    err = np.full_like(data, 0.01)
    a, s = rl.companion_alpha(data + rng.normal(0, 0.01, data.shape), err, primt, compt)
    assert a == pytest.approx(a_true, abs=4 * s)
    assert s < 0.01


def test_flux_limits_and_mann_relation():
    assert rl.excess_fraction_limit(0.0) == 0.0
    assert rl.excess_fraction_limit(-0.1) == 0.0
    assert rl.excess_fraction_limit(0.1) == pytest.approx(1 - 10**-0.04)
    assert rl.mann19_mass(7.5) == pytest.approx(10**-0.642)
    m = rl.mann19_mass(np.array([5.0, 6.0, 7.0, 8.0, 9.0]))
    assert np.all(np.diff(m) < 0)  # fainter = less massive
    assert 0.5 < m[0] < 0.7 and 0.1 < m[-1] < 0.2
