"""TESS light curves (MAST, anonymous) for the BH-table sources.

Per source: TIC id from a 3" TIC cone at the J2000 position (closest; the Gaia DR2 id stored in
the TIC is checked against DR3/DR4 ids where possible), then MAST observations of the TIC id in
``TESS`` (SPOC 2-min / 20-s) and ``HLSP`` (TESS-SPOC FFI, QLP). Per sector one product is kept,
in order of preference SPOC > TESS-SPOC > QLP. FITS bytes are parsed in memory and only a compact
Parquet table is kept (time [BTJD], flux, flux_err, quality, product, sector; flux columns:
PDCSAP and SAP for SPOC/TESS-SPOC, SAP_FLUX and KSPSAP_FLUX for QLP).

TESS pixels are 21"; the analysis step reports the Gaia flux of neighbours within 1 and 2 pixels.
Default selection: all grade-2 rows, grade-1/3 rows with G < 14 (fainter ones are noise- and
blend-dominated), and the eclipsing grade-3 controls whatever their brightness.

    ODDBALL_DATA=... python -I spikes/gaia_bh/lightcurves/fetch_tess.py [--labels BHOI-108]
"""

from __future__ import annotations

import argparse
import io
import sys
import time
from pathlib import Path

_H = Path(__file__).resolve().parent
sys.path[:0] = [str(_H), str(_H.parent), str(_H.parents[2] / "src")]  # here, gaia_bh, src

import numpy as np
import pandas as pd
import requests
from common import DR4_EPOCH, bh_table
from lc_common import lc_path, load_status, save_status, targets
from orbit import propagate

from oddball.common.http import ANON_USER_AGENT

MAST_DL = "https://mast.stsci.edu/api/v0.1/Download/file?uri="
S = requests.Session()
S.headers["User-Agent"] = ANON_USER_AGENT
PREF = {"SPOC": 0, "TESS-SPOC": 1, "QLP": 2}


def _astroquery():
    from astroquery.mast import Catalogs, Observations

    Observations.TIMEOUT = 300
    Catalogs.TIMEOUT = 300
    return Catalogs, Observations


def tic_for(ra: float, dec: float, gmag: float):
    Catalogs, _ = _astroquery()
    t = Catalogs.query_region(f"{ra} {dec}", radius=3 / 3600, catalog="TIC").to_pandas()
    if not len(t):
        return None, t
    t = t.sort_values("dstArcSec")
    return t.iloc[0], t


def products_for(tic: int) -> pd.DataFrame:
    _, Obs = _astroquery()
    obs = Obs.query_criteria(target_name=str(tic), obs_collection=["TESS", "HLSP"],
                             dataproduct_type="timeseries")  # fmt: skip
    if not len(obs):
        return pd.DataFrame()
    o = obs.to_pandas()
    o = o[o.provenance_name.isin(PREF)]
    if not len(o):
        return pd.DataFrame()
    prods = Obs.get_product_list(obs[np.isin(obs["obsid"], o.obsid.values)]).to_pandas()
    keep = prods.productFilename.str.endswith(("_lc.fits", "_llc.fits"))
    prods = prods[keep & (prods.productType == "SCIENCE")].copy()
    meta = o.assign(obsid_i=o.obsid.astype("int64")).set_index("obsid_i")[
        ["provenance_name", "sequence_number", "t_exptime"]
    ]
    prods["obsid_i"] = prods.parent_obsid.astype("int64")
    prods = prods.join(meta, on="obsid_i", rsuffix="_o")
    return prods


def read_lc(data: bytes, product: str, sector: int) -> pd.DataFrame:
    from astropy.io import fits

    with fits.open(io.BytesIO(data), memmap=False) as h:
        d = h[1].data
        names = d.columns.names
        out = {"time": np.asarray(d["TIME"], float)}
        if product == "QLP":
            out["flux"] = np.asarray(d["SAP_FLUX"], float)
            out["flux_alt"] = (
                np.asarray(d["KSPSAP_FLUX"], float) if "KSPSAP_FLUX" in names else np.nan
            )
            out["flux_err"] = (
                np.asarray(d["KSPSAP_FLUX_ERR"], float) if "KSPSAP_FLUX_ERR" in names else np.nan
            )
        else:
            out["flux"] = np.asarray(d["PDCSAP_FLUX"], float)
            out["flux_alt"] = np.asarray(d["SAP_FLUX"], float)
            out["flux_err"] = np.asarray(d["PDCSAP_FLUX_ERR"], float)
        qcol = "QUALITY" if "QUALITY" in names else None
        out["quality"] = np.asarray(d[qcol], np.int64) if qcol else 0
        crowd = h[1].header.get("CROWDSAP", np.nan)
    df = pd.DataFrame(out)
    df["product"] = product
    df["sector"] = sector
    df["crowdsap"] = crowd
    return df[np.isfinite(df.time)]


def fetch_one(sid: int, ra: float, dec: float, gmag: float):
    try:
        best, cone = tic_for(ra, dec, gmag)
    except Exception as e:  # noqa: BLE001
        return save_status("tess", sid, "failed", error=f"TIC query: {e!r}"[:300])
    if best is None:
        return save_status("tess", sid, "no_coverage", note='no TIC star within 3"')
    tic = int(best["ID"])
    info = {"tic": tic, "tic_sep_arcsec": float(best["dstArcSec"]), "tmag": float(best["Tmag"]),
            "tic_gaia": str(best.get("GAIA")), "n_tic_within_3arcsec": len(cone)}  # fmt: skip
    try:
        prods = products_for(tic)
    except Exception as e:  # noqa: BLE001
        return save_status("tess", sid, "failed", error=f"MAST obs query: {e!r}"[:300], **info)
    if not len(prods):
        return save_status("tess", sid, "no_coverage", note="no SPOC/TESS-SPOC/QLP light curve",
                           **info)  # fmt: skip
    prods["pref"] = prods.provenance_name.map(PREF)
    # within SPOC prefer 120-s over 20-s (smaller files, same photometry for our purpose)
    prods["cad"] = prods.productFilename.str.contains("fast-lc").astype(int)
    prods = prods.sort_values(["sequence_number", "pref", "cad"]).drop_duplicates("sequence_number")
    frames, got = [], []
    for p in prods.itertuples():
        try:
            r = S.get(MAST_DL + p.dataURI, timeout=300)
            r.raise_for_status()
            frames.append(read_lc(r.content, p.provenance_name, int(p.sequence_number)))
            got.append((int(p.sequence_number), p.provenance_name, len(r.content)))
        except Exception as e:  # noqa: BLE001
            got.append((int(p.sequence_number), p.provenance_name, f"failed {e!r}"[:120]))
    if not frames:
        return save_status("tess", sid, "failed", error="all downloads failed", sectors=got, **info)
    df = pd.concat(frames, ignore_index=True)
    df.to_parquet(lc_path("tess", sid), index=False)
    return save_status("tess", sid, "covered", sectors=got, n=len(df),
                       bytes=sum(g[2] for g in got if isinstance(g[2], int)), **info)  # fmt: skip


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", nargs="*")
    ap.add_argument("--gmax", type=float, default=14.0)
    ap.add_argument("--redo-failed", action="store_true")
    a = ap.parse_args(argv)
    t = targets()
    bh = bh_table().set_index("source_id")
    ra, dec = propagate(bh.ra, bh.dec, bh.pmra, bh.pmdec, DR4_EPOCH, 2000.0)
    pos = pd.DataFrame({"ra": np.asarray(ra), "dec": np.asarray(dec)}, index=bh.index)
    if a.labels:
        sel = t[t.bhoi.isin(a.labels) | t.label.isin(a.labels)]
    else:
        sel = t[(t.grade == 2) | (t.G < a.gmax) | (t.refute_reason == "eclipsing")]
    for r in sel.itertuples():
        st = load_status("tess", r.source_id)
        if st and (st["status"] in ("covered", "no_coverage")
                   or (st["status"] == "failed" and not a.redo_failed)):  # fmt: skip
            continue
        t0 = time.time()
        rec = fetch_one(r.source_id, *pos.loc[r.source_id, ["ra", "dec"]], r.G)
        print(f"{r.label:15s} G={r.G:5.2f} {rec['status']:12s} "
              f"{[s[0] for s in rec.get('sectors', [])]} ({time.time() - t0:.0f} s)", flush=True)  # fmt: skip
    if a.labels:
        return
    for r in t[~t.source_id.isin(sel.source_id)].itertuples():
        st = load_status("tess", r.source_id)
        if not st or st["status"] == "skipped":
            save_status("tess", r.source_id, "skipped",
                        note=f"G = {r.G:.1f} >= {a.gmax}: not fetched (noise/blend dominated)")  # fmt: skip


if __name__ == "__main__":
    main()
