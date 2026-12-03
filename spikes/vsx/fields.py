"""Assemble the VSX "New star" form values from the analysis outputs (nothing is submitted).

Inputs: <main>/data/vsx/{newness,analysis,contam,identity}_<tic>*.json.
  Position  Gaia DR3 moved to epoch J2000.0 with its proper motion (equinox ICRS ~ J2000).
  Range     ZTF r (2" photometry, resolves the 14" neighbour): maximum = median out-of-eclipse
            magnitude, minimum = maximum + 2.5 log10(1/(1 - depth)), depth from analyse.py
            (TESS eclipse shape, free depth). Same for min II and for ZTF g.
  Epoch     primary minimum, HJD (UTC) as VSX asks; BJD_TDB also given.
  D         primary eclipse duration, first to last contact, in % of the period.
Writes <main>/data/vsx/vsx_fields_<tic>.json and prints it.  Usage: python -I spikes/vsx/fields.py TIC
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ephem as E

DV = Path.home() / "Projects" / "oddball-worlds" / "data" / "vsx"


def sexa(ra, dec):
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    return SkyCoord(ra * u.deg, dec * u.deg).to_string("hmsdms", sep=" ", precision=2)


def main():
    tic = int(sys.argv[1])
    new = json.loads(max(DV.glob(f"newness_{tic}_*.json")).read_text())
    an = json.loads((DV / f"analysis_{tic}.json").read_text())
    co = json.loads((DV / f"contam_{tic}.json").read_text())
    idn = json.loads((DV / f"identity_{tic}.json").read_text())
    g = new["gaia_dr3_source"]["rows"][0]
    ra0, de0 = new["pos_j2000_epoch2000"]
    out = {"tic": tic}
    out["position_j2000_epoch2000"] = sexa(ra0, de0)
    out["position_deg"] = [round(ra0, 6), round(de0, 6)]
    out["pm_mas_yr"] = [round(g["pmra"], 2), round(g["pmdec"], 2)]
    zr, zg = an["surveys"]["ztf_zr"], an["surveys"]["ztf_zg"]
    for lab, z in (("r", zr), ("g", zg)):
        mx = z["mag_ooe"]
        d1, d2 = E.depth_to_dmag(z["depth1"]), E.depth_to_dmag(z["depth2"])
        e1 = 1.0857 * z["e_depth1"] / (1 - z["depth1"])
        e2 = 1.0857 * z["e_depth2"] / (1 - z["depth2"])
        out[f"ztf_{lab}"] = {"max": round(mx, 3), "min1": round(mx + d1, 3), "e_min1": round(e1, 3),
                             "min2": round(mx + d2, 3), "e_min2": round(e2, 3),
                             "faintest_point": round(z["mag_min_observed"], 3),
                             "field_zero_points": z["mag_ooe_by_oid"],
                             "n_in_min1": z["n_in_primary"], "n_in_min2": z["n_in_secondary"]}  # fmt: skip
    # TESS band (crowding-corrected TESS-SPOC 600-s sector fit; the deepest, least smeared)
    sp = an["shape_by_exposure"]
    out["tess_spoc_600s"] = {"dmag1": round(E.depth_to_dmag(sp["p_600s"]["depth"]), 3),
                             "dmag2": round(E.depth_to_dmag(sp["s_600s"]["depth"]), 3)}  # fmt: skip
    out["tess_pipeline_depths"] = an["pipeline_depths"]
    out["period"] = an["period"]
    out["e_period"] = an["e_period"]
    out["epoch_hjd_utc"] = an["epoch_hjd_utc"]
    out["epoch_bjd_tdb"] = an["epoch_bjd_tdb"]
    out["e_epoch_d"] = an["e_epoch_d"]
    out["e_epoch_s"] = an["e_epoch_d"] * 86400
    out["D_percent"] = an["D_percent"]
    out["e_D_percent"] = an["e_D_percent"]
    out["t14_h_primary"] = an["shape_primary"]["t14"] * 24
    out["t14_h_secondary"] = an["shape_secondary"]["t14"] * 24
    out["ph2"], out["e_ph2"] = an["ph2"], an["e_ph2"]
    out["ecosw"], out["e_ecosw"] = an["ecosw"], an["e_ecosw"]
    out["esinw"], out["e_esinw"] = an["esinw"], an["e_esinw"]
    out["n_timings"] = len(an["timings"])
    out["baseline_d"], out["n_cycles"] = an["baseline_d"], an["n_cycles_baseline"]
    out["timing_chi2_scale"] = an["ephem_primary"]["scale"]
    out["p_from_secondaries"] = an["p_from_secondaries"]
    out["checks"] = {k: (round(v["z"], 2) if isinstance(v, dict) else round(v, 2))
                     for k, v in an["period_checks"].items()}  # fmt: skip
    out["gaia_mean_G"] = round(g["phot_g_mean_mag"], 3)
    out["gaia_bp_rp"] = round(g["bp_rp"], 3)
    out["mean_V_from_gaia"] = round(E.gaia_g_to_v(g["phot_g_mean_mag"], g["bp_rp"]), 2)
    out["centroid_shift"] = [co["mean_shift_along_nb_arcsec"], co["e_mean_shift"],
                             co["expected_shift_if_target"], co["expected_shift_if_neighbour"]]  # fmt: skip
    out["identity"] = {"overluminous": idn["dr3"]["overluminous_mag"], **idn["per_star"]}
    fp = DV / f"vsx_fields_{tic}.json"
    fp.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
