"""Fetch every light curve of one star for the VSX package (anonymous services only).

Reuses the gaia_bh light-curve fetchers unchanged, pointed at ``<main>/data/vsx/lc/<survey>/``:
  tess   MAST TESS + HLSP time series of the TIC id (spikes/gaia_bh/lightcurves/fetch_tess.py
         products_for / read_lc). Unlike fetch_one, ALL products are kept (SPOC, TESS-SPOC and QLP
         of the same sector), so the analysis can compare pipelines and pick per sector.
  ztf    IRSA ZTF light-curve API, 2.5" cone at the J2020.0 position, catflags == 0
         (fetch_ground.ztf).
  gaia   Gaia DR4 epoch photometry (G, BP, RP per field-of-view transit) by Range reads of the
         open DR4 bucket (bucket.read_sources).
  asassn ASAS-SN Sky Patrol v2 probe only (fetch_ground.skypatrol_alive); the star (V ~ 16.7) is
         at the ASAS-SN faint limit, so it is recorded, not used.
ATLAS forced photometry needs an account: not used.

Usage: ODDBALL_DATA=<main>/data python -I spikes/vsx/fetch_lc.py TIC GAIA_ID [--only tess ztf gaia]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GBH = ROOT / "spikes" / "gaia_bh"
sys.path[:0] = [str(GBH / "lightcurves"), str(GBH), str(ROOT / "src")]

import lc_common
import numpy as np
import pandas as pd

MAIN = Path.home() / "Projects" / "oddball-worlds"
LCD = MAIN / "data" / "vsx" / "lc"
lc_common.LC = LCD  # redirect the gaia_bh status/parquet layout away from that project's data


def tess(tic: int, sid: int):
    import fetch_tess as FT

    prods = FT.products_for(tic)
    got, frames = [], []
    for p in prods.itertuples():
        try:
            r = FT.S.get(FT.MAST_DL + p.dataURI, timeout=300)
            r.raise_for_status()
            df = FT.read_lc(r.content, p.provenance_name, int(p.sequence_number))
            df["file"] = p.productFilename
            df["exptime"] = float(p.t_exptime) if p.t_exptime == p.t_exptime else np.nan
            frames.append(df)
            got.append((int(p.sequence_number), p.provenance_name, p.productFilename,
                        len(r.content)))  # fmt: skip
            print("  tess", got[-1], flush=True)
        except Exception as e:  # noqa: BLE001
            got.append((int(p.sequence_number), p.provenance_name, p.productFilename,
                        f"failed {e!r}"[:150]))  # fmt: skip
            print("  tess FAILED", got[-1], flush=True)
    if not frames:
        return lc_common.save_status("tess", sid, "failed", tic=tic, products=got)
    df = pd.concat(frames, ignore_index=True)
    df.to_parquet(lc_common.lc_path("tess", sid), index=False)
    return lc_common.save_status("tess", sid, "covered", tic=tic, products=got, n=len(df),
                                 service="MAST Observations (TESS, HLSP)")  # fmt: skip


def ztf(sid: int, ra: float, dec: float):
    import fetch_ground as FG

    return FG.ztf(sid, ra, dec, radius_arcsec=2.5)


def gaia(sid: int):
    from bucket import BYTES, HOST, read_sources

    b0 = BYTES["n"]
    cols = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "g_n_obs", "bp_obs_time",
            "bp_flux", "bp_flux_error", "rp_obs_time", "rp_flux", "rp_flux_error"]  # fmt: skip
    df = read_sources("Photometry/EpochPhotometry", [sid], columns=cols, log=print)
    if not len(df):
        return lc_common.save_status("gaia", sid, "no_coverage", note="no rows in region files")
    df.sort_values("g_obs_time").to_parquet(lc_common.lc_path("gaia", sid), index=False)
    return lc_common.save_status("gaia", sid, "covered", n=len(df), columns=list(df.columns),
                                 product="Gaia/gdr4/Photometry/EpochPhotometry", host=HOST,
                                 bytes_fetched=BYTES["n"] - b0)  # fmt: skip


def asassn_probe(sid: int):
    import fetch_ground as FG

    alive = FG.skypatrol_alive()
    return lc_common.save_status("asassn", sid, "skipped", skypatrol_alive=alive,
                                 note="V ~ 16.7 is at the ASAS-SN faint limit; not used")  # fmt: skip


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tic", type=int)
    ap.add_argument("gaia_id", type=int)
    ap.add_argument("--only", nargs="*", default=["tess", "ztf", "gaia", "asassn"])
    a = ap.parse_args()
    sys.path.insert(0, str(HERE))
    from newness import gaia_dr3
    from orbit import propagate

    g = gaia_dr3(a.gaia_id)["rows"][0]

    ra20, de20 = propagate(g["ra"], g["dec"], g["pmra"], g["pmdec"], 2016.0, 2020.0)
    out = {}
    if "tess" in a.only:
        out["tess"] = tess(a.tic, a.gaia_id)
    if "ztf" in a.only:
        out["ztf"] = ztf(a.gaia_id, float(ra20), float(de20))
    if "gaia" in a.only:
        out["gaia"] = gaia(a.gaia_id)
    if "asassn" in a.only:
        out["asassn"] = asassn_probe(a.gaia_id)
    for k, v in out.items():
        print(k, json.dumps({x: y for x, y in v.items() if x != "products"}, default=str)[:400])


if __name__ == "__main__":
    main()
