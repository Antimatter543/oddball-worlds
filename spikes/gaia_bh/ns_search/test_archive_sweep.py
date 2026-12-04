"""Synthetic checks of the archive-sweep helpers (matching, footprints, RV comparison); no network."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pandas as pd
import pytest

aw = pytest.importorskip("archive_sweep")
from orbit import rv_shape


def test_separation_known_values():
    assert aw.sep_arcsec(10, 0, 10, 1) == pytest.approx(3600, rel=1e-9)
    assert aw.sep_arcsec(10, 60, 11, 60) == pytest.approx(1800, rel=2e-4)  # cos 60 = 0.5
    assert aw.sep_arcsec(359.999, 0, 0.001, 0) == pytest.approx(7.2, rel=1e-6)  # RA wrap


def test_within_filters_and_sorts():
    d = pd.DataFrame({"ra": [100.0, 100.0 + 2 / 3600, 100.0 + 10 / 3600], "dec": [-40.0] * 3,
                      "name": ["a", "b", "c"]})  # fmt: skip
    m = aw.within(d, 100.0 + 1.6 / 3600, -40.0, 5)
    assert list(m.name) == ["b", "a"]  # c is (10 - 1.6) x cos 40 = 6.4" away: outside 5"
    assert m.sep_arcsec.iloc[0] < m.sep_arcsec.iloc[1]
    assert len(aw.within(pd.DataFrame(columns=["ra", "dec"]), 0, 0, 5)) == 0


def test_box_encloses_cone_at_high_dec():
    ra, dec, r = 249.02, -73.65, 5
    lo, hi, dlo, dhi = aw.box(ra, dec, r)
    # a point 5" due east is inside the box
    east = ra + r / 3600 / np.cos(np.radians(dec)) * 0.999
    assert lo < east < hi and dlo < dec < dhi
    assert aw.sep_arcsec(ra, dec, east, dec) == pytest.approx(r * 0.999, rel=1e-3)


def test_error_ellipse_orientation_and_wrap():
    a, b = 0.10, 0.02  # deg
    # PA 0: major axis north-south
    assert aw.in_error_ellipse(50.0, 10.09, 50.0, 10.0, a, b, 0.0)
    assert not aw.in_error_ellipse(
        50.0 + 0.05 / np.cos(np.radians(10)), 10.0, 50.0, 10.0, a, b, 0.0
    )
    # PA 90: major axis east-west
    assert aw.in_error_ellipse(50.0 + 0.09 / np.cos(np.radians(10)), 10.0, 50.0, 10.0, a, b, 90)
    assert not aw.in_error_ellipse(50.0, 10.05, 50.0, 10.0, a, b, 90)
    # PA 45: along the NE diagonal
    d = 0.09 / np.sqrt(2)
    assert aw.in_error_ellipse(50 + d / np.cos(np.radians(10)), 10 + d, 50, 10, a, b, 45)
    assert not aw.in_error_ellipse(50 - d / np.cos(np.radians(10)), 10 + d, 50, 10, a, b, 45)
    # across RA = 0
    assert aw.in_error_ellipse(0.01, 0.0, 359.99, 0.0, a, b, 90)
    # no ellipse (extended source without one) -> never inside
    assert not aw.in_error_ellipse(50, 10, 50, 10, np.nan, np.nan, np.nan)


def test_erass1_de_half():
    assert not aw.in_erass1_de(0.84)  # 6687541573416724608: just east of the boundary
    assert aw.in_erass1_de(283.5) and aw.in_erass1_de(346.8) and aw.in_erass1_de(180.0)
    assert not aw.in_erass1_de(179.9) and not aw.in_erass1_de(359.95)
    assert not aw.in_erass1_de(60.0)


def test_footprint_from_ring():
    assert aw.footprint_from_ring(3, 50) == "in"
    assert aw.footprint_from_ring(0, 50) == "out"  # ~17 expected within 20'
    assert aw.footprint_from_ring(0, 2) == "unclear"


def test_mjd_to_gaia_origin():
    assert aw.mjd_to_gaia(55197.0) == 0.0
    assert aw.mjd_to_gaia(59876.5) == pytest.approx(4679.5)


ORB = {"period": 1267.0, "t_peri": 2400.0, "ecc": 0.79, "omega": 64.0}


def test_compare_full_prediction_recovers_and_flags_offsets():
    t = np.array([3000.0, 3300.0, 3650.0, 4100.0])
    gamma, amp = -20.0, -21.0
    v = gamma + amp * rv_shape(t, ORB["period"], ORB["t_peri"], ORB["ecc"], ORB["omega"])
    c = aw.compare_rvs(t, v, np.full(4, 1.0), 0.0, **ORB, gamma=gamma, amp=amp)
    assert c["mode"] == "full prediction"
    assert c["chi2"] == pytest.approx(0, abs=1e-9)
    assert c["chi2_constant_at_gamma"] > 10  # the orbit moves the star a lot at these dates
    v2 = v.copy()
    v2[2] += 3.0
    c2 = aw.compare_rvs(t, v2, np.full(4, 1.0), 0.0, **ORB, gamma=gamma, amp=amp)
    assert c2["z"][2] == pytest.approx(3.0)
    # zero point and prediction errors widen the error bar
    c3 = aw.compare_rvs(t, v2, np.full(4, 1.0), 1.0, **ORB, gamma=gamma, gamma_err=1.0, amp=amp)
    assert c3["z"][2] == pytest.approx(3.0 / np.sqrt(3.0))


def test_compare_without_gamma_picks_the_node():
    t = np.array([3000.0, 3500.0, 3900.0, 4300.0])
    k = 20.0
    v = 15.0 - k * rv_shape(t, ORB["period"], ORB["t_peri"], ORB["ecc"], ORB["omega"])
    c = aw.compare_rvs(t, v, np.full(4, 0.5), 0.0, **ORB, k_pred=k)
    assert c["mode"] == "gamma fitted" and c["better_node"] == "omega_plus_180"
    assert c["nodes"]["omega_plus_180"]["gamma"] == pytest.approx(15.0)
    assert c["chi2"] == pytest.approx(0, abs=1e-9) and c["chi2_constant"] > 100
    assert c["dof"] == 3


def test_compare_single_epoch_is_untestable():
    c = aw.compare_rvs([3000.0], [10.0], [1.0], 0.0, **ORB, k_pred=20.0)
    assert c["mode"].startswith("untestable")
    assert "chi2" not in c


def test_parse_vizier_tsv_two_tables():
    lines = [
        "#", "#Table\tV_1_a:", "#Title: first", "_r\tName\tRV\tDate",
        " \t \tkm/s\t ", "---\t----\t--\t----", "0.5\tstar1\t-12.6\t2022-10-23",
        "1.9\tstar2\t3\t2021-01-01", "", "#Table\tV_1_b:", "_r\tX", "\t", "-\t-", "",
    ]  # fmt: skip
    t = aw.parse_vizier_tsv("\n".join(lines))
    assert set(t) == {"V_1_a", "V_1_b"}
    a = t["V_1_a"]
    assert list(a.Name) == ["star1", "star2"] and a.RV.dtype.kind == "f"
    assert a.RV.iloc[0] == pytest.approx(-12.6) and a.Date.dtype == object
    assert len(t["V_1_b"]) == 0
    assert t["V_1_a"].attrs["title"] == "first" and t["V_1_b"].attrs["title"] == ""


def test_parse_psrcat_short_csv():
    html = ("<html><pre>\n#;PSRJ;RAJD;DECJD;\n;;(deg);(deg);\n1;J0002+6216;0.74237500;62.26927778;\n"
            "224;J0437-4715;69.31687258;-47.25278395;\n</pre>"
            "<a href='x?JName=JName'>Reference listing</a></html>")  # fmt: skip
    d = aw.parse_psrcat(html)
    assert list(d.JName) == ["J0002+6216", "J0437-4715"]
    assert d.ra.iloc[1] == pytest.approx(69.31687258)
    assert aw.parse_psrcat("<pre>nothing</pre>") == "unparsed answer"


def test_survey_footprint_by_declination():
    assert aw.survey_status("LAMOST DR11", -39.8) == "not in footprint"
    assert aw.survey_status("LAMOST DR11", 32.1) == "not found"
    assert aw.survey_status("RAVE DR6", 36.5) == "not in footprint"
    assert aw.survey_status("APOGEE DR17", -73.6) == "not found"  # no limit given: both skies


def test_dark_hours_follow_the_sun():
    # mid-December: the Sun is at RA ~18 h, so a zenith star at RA 6 h is up all dark night
    # and one at RA 18 h is never up in the dark
    mjd = [61389.0]  # 2026-12-15
    up = aw.dark_hours(90.0, -29.26, mjd)[0]
    down = aw.dark_hours(270.0, -29.26, mjd)[0]
    assert 5.0 < up < 9.0 and down == 0.0


def test_tsv_complete_detects_cut_streams():
    assert aw.tsv_complete(b"#Table\tJ_x:\n#Column\ta\t(F5)\tthing\t[ucd=x]\n")
    assert not aw.tsv_complete(b"#Column\tobs_release_date\t(A20)\ttimestamp [ucd=time.")
    assert not aw.tsv_complete(b"")


def test_split_journal_group():
    assert aw.split_group("J/A+A/*") == [f"J/A+A/{d}*" for d in range(1, 10)]
    assert aw.split_group("J/A+A/6*") == [] and aw.split_group("B/sb9") == []


# ---------------------------------------------------------------- ESO regression (4 Dec 2026)
# The four FEROS science frames of 6687541573416724608 as ESO's dbo.raw lists them (header
# coordinates are the telescope's): the first sweep searched 15" and found none of them.
STANDOUT = (6687541573416724608, 301.926899, -39.801545)  # DR4 position, J2017.5
FEROS_FRAMES = pd.DataFrame({
    "dp_id": ["FEROS.2022-08-24T04:52:03.865", "FEROS.2022-11-21T01:01:54.963",
              "FEROS.2023-05-08T06:51:48.396", "FEROS.2023-06-15T07:28:30.567"],
    "ra": [301.90329, 301.91093194, 301.89916111, 301.90193888],
    "dec": [-39.78635, -39.79135, -39.78704, -39.78541],
    "object": ["DR3_TARG6687541573416724608", "DR3_TARG6687541573416724608",
               "ORBIT_TARG6687541573416724608", "ORBIT_TARG6687541573416724608"],
    "dp_tech": ["ECHELLE"] * 4})  # fmt: skip


def test_eso_regression_standout_frames_found_by_position():
    sid, ra, dec = STANDOUT
    seps = aw.sep_arcsec(ra, dec, FEROS_FRAMES.ra, FEROS_FRAMES.dec)
    assert (seps > 15).all() and (seps < 120).all()  # why the old 15" radius missed them
    # by position alone (names hidden), every frame comes back within the wide radius
    anon = FEROS_FRAMES.assign(object="SOMETHING")
    c = aw.eso_classify(anon, ra, dec, sid)
    assert len(c) == 4 and set(c.match) == {"nearby"}
    assert aw.eso_status(c) == "possible (nearby, other name)"
    # with the real names they are the star's frames at any separation
    c = aw.eso_classify(FEROS_FRAMES, ra, dec, sid)
    assert set(c.match) == {"name"} and aw.eso_status(c) == "found"
    # a frame named for the star is kept even far outside the cone
    far = FEROS_FRAMES.iloc[:1].assign(ra=ra + 1.0)
    assert len(aw.eso_classify(far, ra, dec, sid)) == 1
    # the wide radius must cover the observed FEROS offsets with margin
    assert aw.ESO_R_WIDE >= 1.5 * seps.max()


def test_eso_classify_position_and_rejects():
    sid, ra, dec = STANDOUT
    d = pd.DataFrame({"ra": [ra, ra, ra + 0.5], "dec": [dec + 5 / 3600, dec + 300 / 3600, dec],
                      "object": ["HD 1", "HD 2", "HD 3"], "dp_tech": ["ECHELLE"] * 3})  # fmt: skip
    c = aw.eso_classify(d, ra, dec, sid)
    assert list(c.object) == ["HD 1"] and c.match.iloc[0] == "position"
    assert aw.eso_status(c) == "found"
    assert aw.eso_status(c.iloc[:0]) == "not found"
    assert len(aw.eso_classify(pd.DataFrame(columns=["ra", "dec", "object"]), ra, dec, sid)) == 0


def test_eso_name_like_is_one_clause():
    q = aw.eso_name_like([1, 22], "object")
    assert q == "(object LIKE '%1%' OR object LIKE '%22%')"
