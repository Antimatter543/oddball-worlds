"""Catalogue cross-matches (VizieR) for the 126 black-hole-table sources.

Positions are moved from Gaia DR4's epoch (J2017.5) to each catalogue's own epoch with the DR4
proper motion before the cone search (these stars move up to 0.16"/yr). The batch cone search
itself is ``oddball.gallery.research.query_catalogue`` (IDIA mirror first, empty answers re-asked,
sentinel magnitudes rejected, rows matched back by position); this script only points its cache
at ``<data>/gaia_dr4/evidence/`` and adds the catalogues below. Every row keeps its separation.

Coverage queries (GALEX AIS field list, XMM pointing list) are run the same way, so "not
detected" can be told apart from "never looked".

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/xmatch.py [--only key ...]
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pandas as pd
from common import CACHE, DR4_EPOCH, bh_table
from orbit import propagate

from oddball.gallery import research

# key -> (VizieR catalogue, catalogue epoch [Julian yr], query radius ["], match radius ["], what)
# Match radius: the catalogue's typical position error (x ~3), after proper-motion propagation.
XCATS = {
    # identifiers, earlier Gaia orbits, variability
    "vsx": ("B/vsx/vsx", 2000.0, 10.0, 3.0, "AAVSO variable star index"),
    "dr3_nss_orb": ("I/357/tbooc", 2016.0, 3.0, 1.0, "Gaia DR3 astrometric orbits"),
    "dr3_nss_asb1": ("I/357/tboasb1c", 2016.0, 3.0, 1.0, "Gaia DR3 astrometric+SB1 orbits"),
    "dr3_nss_sb1": ("I/357/tbosb1", 2016.0, 3.0, 1.0, "Gaia DR3 SB1 orbits"),
    "dr3_nss_alt": ("I/357/tbooac", 2016.0, 3.0, 1.0, "Gaia DR3 alternative orbits"),
    # radial velocities from ground-based surveys
    "apogee": ("III/286/catalog", 2000.0, 5.0, 2.0, "APOGEE DR17 allStar"),
    "apogee_vis": ("III/286/allvis", 2000.0, 5.0, 2.0, "APOGEE DR17 visits"),
    "lamost_lrs": ("V/156/dr7lrs", 2000.0, 5.0, 3.0, "LAMOST DR7 low-res spectra"),
    "lamost_mrs": ("V/156/dr7mrs", 2000.0, 5.0, 3.0, "LAMOST DR7 medium-res spectra"),
    "galah": ("J/MNRAS/506/150/stars", 2000.0, 5.0, 2.0, "GALAH DR3"),
    "rave": ("III/283/ravedr6", 2000.0, 5.0, 3.0, "RAVE DR6"),
    # photometry for excess light
    "galex": ("II/335/galex_ais", 2007.0, 8.0, 3.0, "GALEX GUVcat AIS (UV)"),
    # coverage proxy: any GUVcat source within 5' means the AIS imaged this spot
    "galex_area": ("II/335/galex_ais", 2007.0, 300.0, 300.0, "GALEX sources within 5'"),
    "tmass": ("II/246/out", 1999.0, 5.0, 1.5, "2MASS (near-IR)"),
    "allwise": ("II/328/allwise", 2010.5, 6.0, 2.0, "AllWISE (mid-IR)"),
    # X-ray and radio
    "erass1": ("J/A+A/682/A34/erass1-m", 2020.2, 40.0, 15.0, "eROSITA eRASS1 main"),
    "rosat": ("J/A+A/588/A103/cat2rxs", 1990.8, 60.0, 30.0, "ROSAT 2RXS"),
    "xmm": ("IX/69/xmm4d13s", 2012.0, 15.0, 5.0, "XMM-Newton 4XMM-DR13"),
    "chandra": ("IX/57/csc2master", 2008.0, 10.0, 3.0, "Chandra CSC 2.0"),
    "swift": ("IX/58/2sxpscle", 2012.0, 20.0, 8.0, "Swift-XRT 2SXPS clean"),
    "vlass": ("J/ApJS/255/30/comp", 2018.5, 10.0, 3.0, "VLASS epoch 1 quick-look (3 GHz)"),
    # coverage
    "galex_fields": ("II/335/table4", 2007.0, 2100.0, 2100.0, "GALEX AIS field centres"),
    "xmm_obs": ("IX/69/summary", 2012.0, 900.0, 900.0, "XMM pointings"),
}  # fmt: skip


def positions(bh: pd.DataFrame, epoch: float) -> pd.DataFrame:
    ra, dec = propagate(bh.ra, bh.dec, bh.pmra, bh.pmdec, DR4_EPOCH, epoch)
    return pd.DataFrame({"tic": bh.source_id.astype("int64"), "ra": ra, "dec": dec,
                         "tmag": bh.phot_g_mean_mag})  # fmt: skip


def run(keys=None, refresh=False, log=print) -> dict[str, pd.DataFrame]:
    research.research_dir = lambda: CACHE  # cache next to the other DR4 subsets
    bh = bh_table()
    out = {}
    for key, (cat, epoch, rq, _rm, what) in XCATS.items():
        if keys and key not in keys:
            continue
        research.CATALOGUES[f"gbh_{key}"] = (cat, rq, ["**"], {})
        t0 = time.time()
        try:
            df = research.query_catalogue(f"gbh_{key}", positions(bh, epoch), refresh=refresh)
            log(f"{key:13s} {cat:24s} {len(df):5d} rows  {df.tic.nunique() if len(df) else 0:3d} "
                f"sources  ({time.time() - t0:.0f} s)  {what}")  # fmt: skip
        except RuntimeError as e:
            df = None
            log(f"{key:13s} FAILED {e}")
        out[key] = df
    return out


def load(key: str) -> pd.DataFrame | None:
    """Cached rows for one catalogue (column ``tic`` holds the Gaia source_id), or None if the
    query was never run. An empty frame means 'queried, nothing within the query radius'."""
    fq = CACHE / f"gbh_{key}_queried.json"
    if not fq.exists():
        return None
    fp = CACHE / f"gbh_{key}.parquet"
    df = pd.read_parquet(fp) if fp.exists() else pd.DataFrame(columns=["tic", "sep_arcsec"])
    return df.rename(columns={"tic": "source_id"})


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--refresh", action="store_true")
    a = ap.parse_args()
    run(a.only, a.refresh)
