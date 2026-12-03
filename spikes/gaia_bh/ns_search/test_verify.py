"""Synthetic checks of the verification-pass helpers (2026-12-04); no data or network needed."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "deepdive_099")]

import numpy as np
import pandas as pd
import pytest

model = pytest.importorskip("model")
mass_cov = pytest.importorskip("mass_cov")
rvs = pytest.importorskip("rv_standout")
mc = pytest.importorskip("make_candidates")
ups = pytest.importorskip("upscatter")
uvc = pytest.importorskip("uv_check")
lmh = pytest.importorskip("lit_muellerhorn")
from orbit import fit_amplitude, k1_from_masses, rv_shape
from test_refit import synthetic


def _theta(period=700.0, e=0.4, a0=2.0):
    ti = model.thiele_innes(a0, 40.0, 110.0, 60.0)
    return np.array([0.0, 0.0, 1.0, 0.0, 0.0, *ti, period, e, 100.0])


def test_jacobian_matches_finite_difference_of_model():
    d = synthetic(700.0, 0.4, a0_mas=2.0)
    th = _theta()
    j = mass_cov.jacobian(d, th)

    def w(t):
        return model.model_w(d, t[:5], t[5:9], t[9], t[10], t[11])

    for k in range(12):
        h = 1e-4 * max(abs(th[k]), 1.0)
        up, dn = th.copy(), th.copy()
        up[k] += h
        dn[k] -= h
        assert np.allclose(j[:, k], (w(up) - w(dn)) / (2 * h), rtol=1e-4, atol=1e-6)


def test_linearised_errors_match_monte_carlo_refits():
    # the covariance's a0 and parallax errors agree with the scatter of refits to noisy copies
    rng = np.random.default_rng(3)
    base = synthetic(700.0, 0.4, a0_mas=2.0, noise=0.0)
    sig = 0.1
    th = _theta()
    cov = mass_cov.covariance(base, th, np.full(len(base), sig))
    a0_err = mass_cov.a0_error_from_cov(th, cov)
    a0s, plxs = [], []
    for _ in range(150):
        d = base.assign(w=base.w + rng.normal(0, sig, len(base)), sig=sig)
        r = model.refine(d, 700.0, 0.4, 100.0)
        a0s.append(model.campbell(*r["ti"])[0])
        plxs.append(r["p5"][2])
    assert np.std(a0s) == pytest.approx(a0_err, rel=0.25)
    assert np.std(plxs) == pytest.approx(np.sqrt(cov[2, 2]), rel=0.25)


def test_thiele_innes_draws_bias_a0_upwards():
    # documented behaviour: a0 from Gaussian draws in A, B, F, G sits above the input a0
    rng = np.random.default_rng(0)
    ti = np.array(model.thiele_innes(1.0, 40.0, 110.0, 60.0))
    draws = ti + rng.normal(0, 0.15, (20000, 4))
    assert np.median(model.campbell(*draws.T)[0]) > 1.0


def test_spectroscopic_mass_inverts_k1():
    m1, m2, p, e, inc = 0.95, 1.58, 1267.0, 0.79, 127.8
    k = k1_from_masses(m1, m2, p, inc, e)
    # orbit.K_MASS is rounded to 212.9 km/s (0.02%), so agreement is to ~1e-3
    assert rvs.spectroscopic_m2(abs(k), p, e, inc, m1) == pytest.approx(m2, rel=1e-3)


def test_rv_basis_matches_rv_shape_convention():
    t = np.linspace(0, 3000, 50)
    p, tp, e, w, k, g = 1200.0, 300.0, 0.6, 250.0, 21.0, 3.0
    v = g + k * rv_shape(t, p, tp, e, w)
    q, chi = rvs.lin_fit(t, v, np.ones_like(t), p, tp, e)
    assert chi < 1e-12
    assert q[0] == pytest.approx(g)
    assert np.hypot(q[1], q[2]) == pytest.approx(k)
    assert np.degrees(np.arctan2(q[2], q[1])) % 360 == pytest.approx(w)
    # and the amplitude-only fit used by rv_epochs.py agrees (omega + 180 flips the sign)
    f = fit_amplitude(t, v, np.ones_like(t), p, tp, e, w - 180)
    assert f["A"] == pytest.approx(-k)


def test_keplerian_fit_recovers_orbit_from_rvs_alone():
    rng = np.random.default_rng(5)
    t = np.sort(rng.uniform(1700, 3650, 40))
    p, tp, e, w, k = 1000.0, 2100.0, 0.4, 70.0, 20.0
    v = k * rv_shape(t, p, tp, e, w) + rng.normal(0, 1.0, t.size)
    r = rvs.keplerian_fit(t, v, np.ones_like(t))
    assert r["period"] == pytest.approx(p, rel=0.05)
    assert r["K"] == pytest.approx(k, rel=0.1)
    assert r["ecc"] == pytest.approx(e, abs=0.1)


@pytest.mark.parametrize(
    ("p50", "p16", "want"),
    [(1.388, 1.201, "fail"), (1.58, 1.51, "ok"), (1.5, 1.35, "doubt"), (np.nan, np.nan, "ok")],
)
def test_dr4_mass_verdict(p50, p16, want):
    assert mc.dr4_mass_verdict(p50, p16) == want


def test_split_normal_is_asymmetric():
    rng = np.random.default_rng(1)
    x = mass_cov.split_normal(rng, 1.0, 0.9, 1.2, 200000)
    assert np.percentile(x, 16) == pytest.approx(0.9, abs=0.01)
    assert np.percentile(x, 84) == pytest.approx(1.2, abs=0.01)
    assert isinstance(pd.Series(x).median(), float)


def test_upscatter_probability():
    # a 1.35 Msun companion measured to 5% gets a 16th percentile above 1.4 about 4% of the
    # time (needs a median above 1.4 e^0.05: 1.8 sigma), to 20% about 12% (1.18 sigma)
    assert ups.upscatter_prob(1.35, 0.05) == pytest.approx(0.042, abs=0.002)
    assert ups.upscatter_prob(1.35, 0.20) == pytest.approx(0.119, abs=0.002)
    assert ups.upscatter_prob(1.0, 0.05) < 1e-9
    assert ups.log_width(np.exp(-0.1), np.exp(0.1)) == pytest.approx(0.1)


def test_vizier_tsv_parser_skips_comments_units_and_dashes():
    txt = "#comment\n#Title: x\n\nGaiaDR3\tfitcpMass\n \tMsun\n---\t---\n123\t1.36\n456\t\n"
    d = lmh.parse_tsv(txt)
    assert list(d.GaiaDR3) == [123, 456]
    assert d.fitcpMass.iloc[0] == pytest.approx(1.36)
    assert np.isnan(d.fitcpMass.iloc[1])
    assert lmh.parse_tsv("#only comments\n").empty


def test_uv_cone_position_moves_with_proper_motion():
    r = pd.Series({"ra": 10.0, "dec": 60.0, "pmra": 1000.0, "pmdec": -1000.0})
    ra, dec = uvc.at_epoch(r, 2007.5)  # 10 yr before 2017.5: 10 arcsec in each direction
    assert dec - 60.0 == pytest.approx(10 / 3600)
    assert (ra - 10.0) * np.cos(np.radians(60.0)) == pytest.approx(-10 / 3600)
