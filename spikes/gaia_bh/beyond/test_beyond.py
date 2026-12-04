"""Tests for the pure logic of the beyond-the-table funnel (``rules.py``, ``jointfit.py``)."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pytest
import rules as R
from amrf import _mg_of_mass

MG = _mg_of_mass()


def test_mass_function_and_orbit_size_earth_sun():
    # a massless star orbiting 1 Msun at 1 AU moves at 29.78 km/s: f = 1 Msun, a1 sin i = 1 AU
    assert R.f_sb1(29.785, 365.25, 0.0) == pytest.approx(1.0, rel=2e-3)
    assert R.a1sini_au(29.785, 365.25, 0.0) == pytest.approx(1.0, rel=2e-3)
    # eccentricity enters as (1 - e^2)^1.5
    assert R.f_sb1(29.785, 365.25, 0.6) == pytest.approx(0.8**3, rel=2e-3)


def test_eggleton_and_roche_fill():
    assert R.eggleton_rl(1.0) == pytest.approx(0.3789, abs=1e-3)
    assert R.eggleton_rl(0.1) < R.eggleton_rl(1.0) < R.eggleton_rl(10.0)
    # the Sun with a 1 Msun companion at 1 yr: separation 1.26 AU, lobe ~0.48 AU >> 1 Rsun
    assert R.roche_fill(1.0, 1.0, 1.0, 365.25) == pytest.approx(0.00465 / (0.3789 * 2 ** (1 / 3)),
                                                               rel=1e-2)  # fmt: skip
    # a 50 Rsun Cepheid-like star with a 5-day "orbit" cannot fit
    assert R.roche_fill(50.0, 5.0, 5.0, 5.0) > 1.2


def test_primary_class():
    assert R.primary_class(0.8, 0.2) == "MS"
    assert R.primary_class(1.0, -2.5) == "evolved"
    assert R.primary_class(0.5, 1.6) == "below MS"
    assert R.primary_class(-0.2, 0.0) == "hot"
    assert R.primary_class(np.nan, 0.0) == "no colour"


def test_m1_reliable():
    assert R.m1_reliable("IsocLum_A0map_MHphot", "", "MS", 20)
    assert not R.m1_reliable("IsocLum_A0map_MHphot", "M", "MS", 20)
    assert not R.m1_reliable("FLAME_GSPPHOT", "", "MS", 20)
    assert not R.m1_reliable("IsocLum_A0map", "", "evolved", 20)
    assert not R.m1_reliable("IsocLum_A0map", "", "MS", 3)


def test_light_fraction_dwarf_vs_giant():
    # a 3 Msun main-sequence star (M_G ~ 0.2) beside a K dwarf system (M_G 6) outshines it
    # ~100 times; beside a luminous giant (M_G -2) it could hide
    assert R.light_fraction(3.0, 6.0, MG) > 50
    assert R.light_fraction(3.0, -2.0, MG) < 0.3
    # a pair of half the mass is fainter than one star of the full mass
    assert R.light_fraction(6.0, 3.0, MG, 2) < R.light_fraction(6.0, 3.0, MG, 1)


def test_amrf_max_observed_brighter_system_allows_bigger_orbit():
    faint = R.amrf_max_observed(1.0, 4.7, MG, 1)
    bright = R.amrf_max_observed(1.0, 0.0, MG, 1)
    assert bright > faint
    # a dark companion's AMRF for q = 3 is (1+q)^(1/3) q/(1+q) = 1.19: no single main-sequence
    # companion of a solar-type system gets there
    assert faint < 1.19
    pair = R.amrf_max_observed(1.0, 4.7, MG, 2)
    assert pair > faint


def test_astrometry_quiet():
    f, _ = R.astrometry_quiet(2.0, 300.0, 1.0)
    assert f and f[0][0] == "D_quiet"
    f, d = R.astrometry_quiet(2.0, 300.0, 3.0)
    assert not f and not d
    f, d = R.astrometry_quiet(0.5, 300.0, 1.0)
    assert not f and d
    # longer than DR3's window: only the curvature counts (factor 0.6 (2 T / P)^2)
    f, _ = R.astrometry_quiet(5.0, 3000.0, 1.0)
    assert f
    f, d = R.astrometry_quiet(2.0, 5000.0, 1.0)
    assert not f and not d
    f, d = R.astrometry_quiet(50.0, 8000.0, 1.0)  # beyond 6000 d: not tested
    assert not f and not d


def test_credibility_rules():
    f, d = R.astro_credibility(30, 2.0, 0.1, 500, 0.3, 0, False)
    assert not f and not d
    f, _ = R.astro_credibility(6, 2.0, 0.1, 500, 0.3, 0, False)
    assert [c for c, _ in f] == ["A_sig"]
    f, _ = R.astro_credibility(30, 2.0, 0.1, 75.4, 0.3, 0, True)
    assert "A_alias" in [c for c, _ in f]
    f, _ = R.astro_credibility(30, 2.0, 0.1, 500, 0.3, 0b100, False)
    assert "A_flags" in [c for c, _ in f]
    f, d = R.sb1_credibility(40, 30, 100, 0.2, (1 << 27) | (1 << 30), 0.1, 1.0)
    assert [c for c, _ in f] == ["S_flag"] and [c for c, _ in d] == ["S_phot"]
    f, _ = R.sb1_credibility(40, 30, 100, 0.95, 0, 0.6, 1.0)
    assert {"S_ecc", "S_gap"} <= {c for c, _ in f}


def test_pulsation_checks():
    f, _ = R.pulsation_checks("CEP", np.nan)
    assert f
    f, _ = R.pulsation_checks("DSCT|GDOR|SXPHE", 0.1)
    assert f
    f, d = R.pulsation_checks("SOLAR_LIKE", 0.1)
    assert not f and d
    f, d = R.pulsation_checks(None, 0.9)
    assert not f and d


# ---------------------------------------------------------------- joint astrometry + RV fit
def _synthetic(seed=3, n_ast=70, n_rv=30, ratio=1.0, rv_noise=1.0):
    """A G dwarf (1 Msun) with a 6 Msun dark companion, P 600 d, at 500 pc, on Gaia-like dates."""
    import jointfit as J
    import model as m
    import pandas as pd

    rng = np.random.default_rng(seed)
    t0 = 2456900.0
    ast = pd.DataFrame({"t_jd": np.sort(rng.uniform(t0, t0 + 1850, n_ast)),
                        "psi": rng.uniform(0, 2 * np.pi, n_ast),
                        "fw": rng.uniform(-1, 1, n_ast), "sig": np.full(n_ast, 0.15)})  # fmt: skip
    rv = pd.DataFrame({"t_jd": np.sort(rng.uniform(t0, t0 + 1850, n_rv)),
                       "sig": np.full(n_rv, rv_noise)})  # fmt: skip
    m1, m2, per, e, tp = 1.0, 6.0, 600.0, 0.3, 100.0
    a_rel = ((m1 + m2) * (per / 365.25) ** 2) ** (1 / 3)
    a1 = a_rel * m2 / (m1 + m2)
    plx = 2.0
    om, Om, inc = 40.0, 120.0, 60.0
    ti = m.thiele_innes(a1 * plx, om, Om, inc)
    c = a1 * np.sin(np.radians(om)) * np.sin(np.radians(inc))
    h = a1 * np.cos(np.radians(om)) * np.sin(np.radians(inc))
    theta = np.array([per, e, tp, 0.0, 0.0, plx, 5.0, -3.0, *ti, 20.0, c, h])
    a2, r2 = J.simulate(ast.assign(w=0.0), rv.assign(v=0.0), theta, rng, ratio)
    return a2, r2, theta, m2


def test_rv_basis_matches_finite_difference_of_z():
    import jointfit as J
    import model as m

    per, e, tp = 300.0, 0.5, 20.0
    t = np.linspace(2457000, 2457600, 50)
    c, h = 0.3, -0.7

    def z(tt):
        x, y = m.xy(tt, per, e, tp)
        return c * x + h * y

    dt = 1e-3
    vz = (z(t + dt) - z(t - dt)) / (2 * dt) * J.KV
    assert np.allclose(J.rv_basis(t, per, e, tp) @ np.array([0.0, c, h]), vz, atol=1e-5)


def test_joint_fit_recovers_dark_companion_and_flags_luminous_one():
    import jointfit as J

    ast, rv, _theta, m2 = _synthetic()
    f = J.fit(ast, rv, 590.0, 0.25, 90.0)
    s = J.summarise(ast, rv, f, 1.0, 0.95, 1.05, plx_bias=0.0, plx_sys=0.0, n=2000)
    lo, mid, hi = s["m2_rv_p16_50_84"]
    assert lo - 0.3 < m2 < hi + 0.3 and abs(mid / m2 - 1) < 0.1
    assert abs(s["ratio_p16_50_84"][1] - 1) < 0.05
    assert s["omega_diff_mod180"] < 5
    st = J.rv_stat(ast, rv, f["x"], plx_bias=0.0)
    assert J.agrees(*st)
    # a luminous companion shrinks the light-centre orbit: ratio 1.6 is recovered and rejected
    ast2, rv2, _, _ = _synthetic(ratio=1.6)
    f2 = J.fit(ast2, rv2, 590.0, 0.25, 90.0)
    st2 = J.rv_stat(ast2, rv2, f2["x"], plx_bias=0.0)
    assert abs(st2[1] - 1.6) < 0.1 and not J.agrees(*st2)


def test_dark_theta_rebuilds_the_light_centre_orbit():
    import jointfit as J

    _, _, theta, _ = _synthetic()  # built with i = 60, node = 120, ratio 1
    th = J.dark_theta(theta, 60.0, 120.0, plx_bias=0.0)
    assert np.allclose(th, theta, atol=1e-9)


def test_scrambled_rvs_rarely_agree():
    import jointfit as J

    ast, rv, theta, _ = _synthetic(rv_noise=3.0)
    out = J.scramble_null(ast, rv, theta[:3], n=200, plx_bias=0.0)
    assert out["observed"]["agrees"]
    assert out["far"] < 0.05


# ---------------------------------------------------------------- SB1 epoch-RV tests
def test_sb1_search_and_null_separate_real_orbit_from_noise():
    import sb1_epochs as S

    rng = np.random.default_rng(5)
    t = np.sort(rng.uniform(0, 1800, 25))
    orb = {"period": 12.3, "t_peri": 4.0, "ecc": 0.2, "omega": 70.0, "K": 40.0, "gamma": 15.0}
    s = np.full(25, 3.0)
    v = S.rv_model(t, **{k: orb[k] for k in ("period", "t_peri", "ecc")}, omega_deg=orb["omega"],
                   k=orb["K"], gamma=orb["gamma"]) + rng.normal(0, 3.0, 25)  # fmt: skip
    real = S.analyse(t, v, s, orb, n_null=12)
    assert real["search_finds_published"] and real["far"] == 0.0
    assert abs(real["K_refit"] / 40 - 1) < 0.1 and real["K_drop2_over_K"] > 0.8
    # pure noise with two wild epochs: a big 'orbit' fitted through the outliers is not robust
    v2 = 15 + rng.normal(0, 3.0, 25)
    v2[[3, 17]] += [250.0, -230.0]
    fake = S.analyse(t, v2, s, orb | {"K": 200.0}, n_null=12)
    assert fake["far"] > 0.05 or fake["K_drop2_over_K"] < 0.3
