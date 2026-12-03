"""Catalogue look-ups for the light-curve follow-up (VizieR, through the repo's mirror helper).

gaia_nb   Gaia DR3 sources within 60" (G <= 20), for blending: flux of neighbours inside one
          and two TESS pixels (21", 42"), one ASAS-SN pixel (8") and the ASAS-SN / ASAS-3
          photometric apertures (~16" / ~30-60"), and whether any neighbour is a Gaia DR3
          variable (VarFlag = VARIABLE).
asassn_v  ASAS-SN catalogue of variable stars (II/366): class, period, amplitude.
acvs      ASAS Catalogue of Variable Stars (II/264): class and period.
atlas_v   ATLAS variable-star catalogue (J/AJ/156/241, dec > -30 only).

  ODDBALL_DATA=... python -I spikes/gaia_bh/lightcurves/catalogs.py
"""

from __future__ import annotations

import sys
from pathlib import Path

_H = Path(__file__).resolve().parent
sys.path[:0] = [str(_H), str(_H.parent), str(_H.parents[2] / "src")]  # here, gaia_bh, src

import numpy as np
import pandas as pd
from common import DR4_EPOCH, bh_table
from lc_common import LC
from orbit import propagate

from oddball.gallery import research

# key -> (VizieR catalogue, epoch, query radius ["], columns, filters)
CATS = {
    "gaia_nb": ("I/355/gaiadr3", 2016.0, 60.0,
                ["Source", "RA_ICRS", "DE_ICRS", "Gmag", "BP-RP", "VarFlag", "RUWE"], {"Gmag": 20.0}),
    "asassn_v": ("II/366/catv2021", 2016.0, 15.0, ["**"], {}),
    "acvs": ("II/264/asas3", 2005.0, 20.0, ["**"], {}),
    "atlas_v": ("J/AJ/156/241/table4", 2016.0, 5.0, ["**"], {}),
}  # fmt: skip


def run(keys=None, refresh=False):
    research.research_dir = lambda: LC / "catalogs"
    bh = bh_table()
    out = {}
    for key, (cat, epoch, rad, cols, filt) in CATS.items():
        if keys and key not in keys:
            continue
        research.CATALOGUES[f"lc_{key}"] = (cat, rad, cols, filt)
        ra, dec = propagate(bh.ra, bh.dec, bh.pmra, bh.pmdec, DR4_EPOCH, epoch)
        stars = pd.DataFrame({"tic": bh.source_id.astype("int64"), "ra": np.asarray(ra),
                              "dec": np.asarray(dec), "tmag": bh.phot_g_mean_mag})  # fmt: skip
        df = research.query_catalogue(f"lc_{key}", stars, refresh=refresh)
        print(
            f"{key:9s} {cat:22s} {len(df):6d} rows {df.tic.nunique() if len(df) else 0:4d} sources"
        )
        out[key] = df
    return out


def load(key: str) -> pd.DataFrame | None:
    d = LC / "catalogs"
    fq, fp = d / f"lc_{key}_queried.json", d / f"lc_{key}.parquet"
    if not fq.exists():
        return None
    df = pd.read_parquet(fp) if fp.exists() else pd.DataFrame(columns=["tic", "sep_arcsec"])
    return df.rename(columns={"tic": "source_id"})


def blend_summary(nb: pd.DataFrame, source_id: int, g_target: float) -> dict:
    """Neighbour flux relative to the target inside several radii, and variable neighbours.
    The target itself is the row nearest the position with |dG| < 1 (dropped)."""
    rows = nb[nb.source_id == source_id].copy()
    rows["Gmag"] = pd.to_numeric(rows.Gmag, errors="coerce")
    if len(rows):
        self_i = rows[(rows.sep_arcsec < 1.5) & ((rows.Gmag - g_target).abs() < 1.0)]
        rows = rows.drop(index=self_i.index[:1])
    out = {}
    for name, r in (("8", 8.0), ("16", 16.0), ("21", 21.0), ("42", 42.0), ("60", 60.0)):
        m = rows.sep_arcsec <= r
        out[f"nb_flux_ratio_{name}"] = float(np.nansum(10 ** (-0.4 * (rows.Gmag[m] - g_target))))
    var = rows[rows.VarFlag.astype(str).str.upper().str.startswith("VAR")]
    out["nb_variables_42"] = ";".join(f"{float(s):.0f}\"/G{float(g):.1f}" for s, g in
                                      zip(var.sep_arcsec[var.sep_arcsec <= 42],
                                          var.Gmag[var.sep_arcsec <= 42], strict=True))  # fmt: skip
    out["nb_brightest_dG_42"] = (float((rows.Gmag[rows.sep_arcsec <= 42] - g_target).min())
                                 if (rows.sep_arcsec <= 42).any() else np.nan)  # fmt: skip
    return out


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--refresh", action="store_true")
    a = ap.parse_args()
    run(a.only, a.refresh)
