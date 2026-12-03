"""Identity and physical sanity check of the eclipsing pair (VSX package, step 5).

Gaia DR3 (ESA TAP) and DR4 (bucket rows fetched by newness.py) astrometry and photometry; the
Pecaut & Mamajek mean-dwarf table via spikes/gaia_bh/photometry.py (ms_by_colour, ms_by_mass).
Checks:
  * over-luminosity: an unresolved pair of identical stars is 2.5 log10(2) = 0.753 mag brighter
    than one star of the same colour;
  * per-star mass, Teff and spectral type from the colour (twins share the system's colour);
  * orbit size from Kepler's third law and the sum of radii implied by the primary-eclipse
    duration: for a circular orbit, (R1 + R2) >= a sin(pi T14 / P) (equality for a central
    eclipse), to compare with the radii of such dwarfs.
Writes <main>/data/vsx/identity_<tic>.json.  Usage: python -I spikes/vsx/identity.py TIC GAIA_ID
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / "spikes" / "gaia_bh"), str(ROOT / "src")]

MAIN = Path.home() / "Projects" / "oddball-worlds"
DV = MAIN / "data" / "vsx"
G_CGS, MSUN, RSUN, DAY = 6.674e-8, 1.989e33, 6.957e10, 86400.0


def spectral_type(bp_rp: float) -> str:
    from photometry import dwarfs

    d = dwarfs().dropna(subset=["Bp-Rp"])
    return str(d.iloc[int(np.argmin(np.abs(d["Bp-Rp"].to_numpy() - bp_rp)))]["SpT"])


def radius_by_colour(bp_rp: float) -> float:
    from photometry import dwarfs

    d = dwarfs().dropna(subset=["Bp-Rp", "R_Rsun"]).sort_values("Bp-Rp")
    return float(np.interp(bp_rp, d["Bp-Rp"].to_numpy(), d["R_Rsun"].to_numpy()))


def main():
    from photometry import ms_by_colour

    tic, gid = int(sys.argv[1]), int(sys.argv[2])
    news = json.loads(max(DV.glob(f"newness_{tic}_*.json")).read_text())
    g3 = news["gaia_dr3_source"]["rows"][0]
    dr4 = pd.read_parquet(MAIN / "data" / "gaia_dr4" / "subsets" / f"GaiaSource__vsx{gid}.parquet")
    g4 = dr4.iloc[0]
    an = json.loads((DV / f"analysis_{tic}.json").read_text())
    out = {"tic": tic, "gaia_id": gid}
    for lab, plx, eplx, G, c, ruwe in (
        ("dr3", g3["parallax"], g3["parallax_error"], g3["phot_g_mean_mag"], g3["bp_rp"], g3["ruwe"]),
        ("dr4", float(g4.parallax), float(g4.parallax_error), float(g4.phot_g_mean_mag),
         float(g4.bp_rp), float(g4.ruwe)),
    ):  # fmt: skip
        ms = ms_by_colour(c)
        MG = G + 5 * np.log10(plx / 100.0)
        out[lab] = {"parallax_mas": plx, "e_parallax": eplx, "distance_pc": 1000 / plx,
                    "G": G, "bp_rp": c, "ruwe": ruwe, "M_G": MG,
                    "M_G_single_dwarf_at_colour": ms["MG"],
                    "overluminous_mag": ms["MG"] - MG, "expected_for_twins": 2.5 * np.log10(2)}  # fmt: skip
    c = out["dr3"]["bp_rp"]
    ms = ms_by_colour(c)
    out["per_star"] = {"spectral_type": spectral_type(c), "teff_K": ms["Teff"], "mass_msun": ms["Msun"],
                       "radius_rsun": radius_by_colour(c),
                       "M_G_each_if_twins": out["dr3"]["M_G"] + 2.5 * np.log10(2)}  # fmt: skip
    m_tot = 2 * ms["Msun"]
    P = an["period"]
    a_cm = (G_CGS * m_tot * MSUN * (P * DAY) ** 2 / (4 * np.pi**2)) ** (1 / 3)
    t14 = an["shape_primary"]["t14"]
    out["orbit"] = {"total_mass_msun": m_tot, "a_rsun": a_cm / RSUN, "a_au": a_cm / 1.496e13,
                    "K_each_kms_if_edge_on": np.pi * a_cm / (P * DAY) / 1e5,
                    "sum_radii_min_rsun_from_T14": a_cm / RSUN * np.sin(np.pi * t14 / P),
                    "sum_radii_expected_rsun": 2 * out["per_star"]["radius_rsun"]}  # fmt: skip
    # DR4 extras recorded by newness.py
    d4 = news.get("gaia_dr4", {}).get("rows", {})
    vs = (d4.get("Variability/VariSummary") or [{}])[0]
    vc = (d4.get("Variability/VariClassifierResult") or [{}])[0]
    rv = (d4.get("Variability/VariRadVelStatistics") or [{}])[0]
    out["gaia_dr4"] = {
        "phot_variable_flag": str(g4.get("phot_variable_flag")),
        "phot_variable_score": float(g4.get("phot_variable_score", np.nan)),
        "phot_variable_best_class": str(g4.get("phot_variable_best_class")),
        "teff_gspphot_or_teff": float(g4.get("teff", np.nan)),
        "radial_velocity": float(g4.get("radial_velocity", np.nan)),
        "rv_invalid_reason": int(g4.get("rv_invalid_reason", -1)),
        "vari_summary_g_range": vs.get("range_mag_g_fov"),
        "vari_summary_g_skewness": vs.get("skewness_mag_g_fov"),
        "classifier_best_class": vc.get("classifier_best_class_name"),
        "classifier_top": sorted(((k, v) for k, v in vc.items() if k.startswith("prob_") and v),
                                 key=lambda kv: -kv[1])[:4],
        "rv_epochs": rv.get("num_selected_rv"), "rv_std_kms": rv.get("std_dev_rv"),
        "rv_range_kms": rv.get("range_rv"),
        "nss_two_body_orbit_rows": len(d4.get("Non-single_stars/NssTwoBodyOrbit") or []),
    }  # fmt: skip
    fp = DV / f"identity_{tic}.json"
    fp.write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
