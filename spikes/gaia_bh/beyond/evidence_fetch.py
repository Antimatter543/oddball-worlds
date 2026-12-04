"""Independent data for the start-set survivors of stages 1-3: catalogues, SIMBAD, light curves.

Everything is reused from the first look and the NS search, pointed at new sources:

* VizieR cone searches (``xmatch.XCATS``, through ``oddball.gallery.research.query_catalogue``:
  IDIA mirror first, empty answers re-asked, sentinel magnitudes rejected): ground RVs (APOGEE,
  LAMOST DR7 LRS/MRS, GALAH DR3, RAVE DR6), GALEX, AllWISE, 2MASS, VSX, X-ray (eRASS1 main, ROSAT
  2RXS, 4XMM, CSC 2.0, 2SXPS), radio (VLASS epoch 1) and coverage proxies (GALEX within 5',
  XMM pointings within 15'). Cached as ``<data>/gaia_dr4/beyond/evidence/gbb_<key>.parquet``.
  Positions: DR3 (J2016.0) moved to each catalogue's epoch with the DR3 proper motion.
* SIMBAD (``ns_search/lit_check.simbad``: by ``Gaia DR3 <id>``, else a 3" cone).
* the local literature lists: the DR4 NS/BH lists (``dr4_ns_lists.csv``), El-Badry 2024,
  Andrews 2022, Shahaf 2024 (WD companions).
* light curves: ZTF (``lightcurves/fetch_ground.ztf``) and Gaia DR4 epoch photometry (G band,
  ``bucket.read_sources``, ~29 MB per source), stored with the first look's light curves.

A failed query is stored as failed, never as "nothing there".

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/beyond/evidence_fetch.py [--skip-lc]
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import bcommon  # noqa: F401  (import path)
import numpy as np
import pandas as pd
from bcommon import BEY, bey

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lightcurves"))

EV = BEY / "evidence"
LIT = BEY.parent / "ns_search" / "lit"
SKIP = {"dr3_nss_orb", "dr3_nss_asb1", "dr3_nss_sb1", "dr3_nss_alt", "galex_fields"}


def survivors() -> pd.DataFrame:
    f = pd.read_parquet(bey("funnel.parquet"))
    return f[(f.set == "start") & (f.stage_out == 4)].copy()


def positions(d: pd.DataFrame, epoch: float) -> pd.DataFrame:
    from orbit import propagate

    ra, dec = propagate(d.g3_ra, d.g3_dec, d.g3_pmra.fillna(0), d.g3_pmdec.fillna(0), 2016.0,
                        epoch)  # fmt: skip
    return pd.DataFrame({"tic": d.source_id.astype("int64"), "ra": ra, "dec": dec,
                         "tmag": d.G})  # fmt: skip


def vizier(d: pd.DataFrame, log=print) -> dict:
    from xmatch import XCATS

    from oddball.gallery import research

    EV.mkdir(parents=True, exist_ok=True)
    research.research_dir = lambda: EV
    st = {}
    for key, (cat, epoch, rq, _rm, what) in XCATS.items():
        if key in SKIP:
            continue
        research.CATALOGUES[f"gbb_{key}"] = (cat, rq, ["**"], {})
        t0 = time.time()
        try:
            df = research.query_catalogue(f"gbb_{key}", positions(d, epoch))
            st[key] = {"status": "ok", "rows": len(df), "sources": int(df.tic.nunique()) if len(df)
                       else 0}  # fmt: skip
        except Exception as e:  # noqa: BLE001
            st[key] = {"status": "failed", "error": repr(e)[:200]}
        log(f"{key:12s} {cat:24s} {st[key]}  ({time.time() - t0:.0f} s)  {what}")
    return st


def load(key: str) -> pd.DataFrame | None:
    """Same contract as ``xmatch.load``, for this search's cache."""
    fq = EV / f"gbb_{key}_queried.json"
    if not fq.exists():
        return None
    fp = EV / f"gbb_{key}.parquet"
    df = pd.read_parquet(fp) if fp.exists() else pd.DataFrame(columns=["tic", "sep_arcsec"])
    return df.rename(columns={"tic": "source_id"})


def literature(d: pd.DataFrame) -> pd.DataFrame:
    from lit_check import simbad

    x = d[["source_id"]].copy()
    x["ra"], x["dec"] = d.g3_ra.to_numpy(), d.g3_dec.to_numpy()
    x["pmra"], x["pmdec"] = d.g3_pmra.fillna(0).to_numpy(), d.g3_pmdec.fillna(0).to_numpy()
    # lit_check propagates from DR4's epoch; DR3 positions are J2016.0, so shift them to J2017.5
    x["ra"] = x.ra + x.pmra * 1.5 / 3.6e6 / np.cos(np.radians(x.dec))
    x["dec"] = x.dec + x.pmdec * 1.5 / 3.6e6
    out = simbad(x)
    lists = {"dr4_ns_bh_lists": ("dr4_ns_lists.csv", "gaia_source_id"),
             "elbadry2024": ("elbadry2024_all_followup.csv", None),
             "andrews2022": ("andrews2022.csv", None),
             "shahaf2024_wd": ("shahaf2024_II_nonclassI_tableI.csv", "source_id")}  # fmt: skip
    for name, (fn, col) in lists.items():
        fp = LIT / fn
        if not fp.exists():
            out[f"in_{name}"] = pd.NA
            continue
        t = pd.read_csv(fp)
        col = col or next(c for c in t.columns if "source_id" in c.lower())
        out[f"in_{name}"] = out.source_id.isin(pd.to_numeric(t[col], errors="coerce"))
    return out


def light_curves(d: pd.DataFrame, log=print, ztf=True) -> dict:
    import fetch_ground as fg
    from bucket import BYTES, read_sources
    from lc_common import lc_path, load_status, save_status

    st = {}
    todo = [int(s) for s in d.source_id if (load_status("gaia", int(s)) or {}).get("status")
            not in ("covered", "no_coverage")]  # fmt: skip
    b0 = BYTES["n"]
    cols = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "g_n_obs"]
    for i in range(0, len(todo), 6):
        ids = todo[i : i + 6]
        try:
            df = read_sources("Photometry/EpochPhotometry", ids, columns=cols, log=log)
        except Exception as e:  # noqa: BLE001
            for s in ids:
                save_status("gaia", s, "failed", error=repr(e)[:300])
            continue
        for s in ids:
            sub = df[df.source_id == s] if len(df) else df
            if len(sub):
                sub.sort_values("g_obs_time").to_parquet(lc_path("gaia", s), index=False)
                save_status("gaia", s, "covered", n=len(sub), columns=cols)
            else:
                save_status("gaia", s, "no_coverage", note="no rows in the region files")
        log(f"gaia epoch phot {i + len(ids)}/{len(todo)}: {(BYTES['n'] - b0) / 1e6:.0f} MB")
    for s in d.source_id:
        st[f"gaia_{int(s)}"] = (load_status("gaia", int(s)) or {}).get("status")
    st["gaia_epoch_phot_MB"] = round((BYTES["n"] - b0) / 1e6, 1)
    # ZTF last: IRSA answered slowly or timed out (~10 min per source, 2026-12-04), so it is
    # optional and every attempt, failed or not, is stored as such
    if ztf:
        for r in positions(d, 2018.5).itertuples():
            rec = load_status("ztf", r.tic) or fg.ztf(int(r.tic), r.ra, r.dec)
            st[f"ztf_{r.tic}"] = rec.get("status")
    return st


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-lc", action="store_true")
    ap.add_argument("--skip-vizier", action="store_true")
    ap.add_argument("--skip-ztf", action="store_true")
    a = ap.parse_args(argv)
    d = survivors()
    log = {"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "n": len(d)}
    if not a.skip_vizier:
        log["vizier"] = vizier(d)
    lit = literature(d)
    lit.to_parquet(bey("literature.parquet"), index=False)
    log["simbad_status"] = lit.simbad_status.value_counts().to_dict()
    if not a.skip_lc:
        log["light_curves"] = light_curves(d, ztf=not a.skip_ztf)
    bey("evidence_fetch.json").write_text(json.dumps(log, indent=1, default=str))
    print(json.dumps({k: v for k, v in log.items() if k != "light_curves"}, indent=1, default=str))


if __name__ == "__main__":
    main()
