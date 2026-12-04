"""Stage 4 inputs for the catalogue survivors (and chosen controls): DR4 per-source rows.

From the open DR4 bucket by HTTP range reads (``bucket.cached_rows``, cached under
``<data>/gaia_dr4/subsets/<Product>__beyond.parquet`` with provenance JSON):

* ``GaiaSource``: DR4 photometry, own parallax bias, ``fraction_double_lined`` (share of RVS
  transits flagged double-lined), ``vbroad``, RV summary, image flags.  ~30 MB per source.
* ``SpuriousSignal``: scan-angle harmonic test (DR4 BH paper Sect. 2.1). ~13 MB per source.
* ``Variability/VariClassifierResult``: DR4 variability class. ~1 MB per source.
* ``Spectroscopy/RvsEpochParametersSingle``: Gaia epoch RVs (sources with G < 15). ~30 MB each.
* ``Spectroscopy/RvsTwoBodyOrbit``: DR4 line-integral RV orbit. small.
* ``Non-single_stars/NssEpochFlags``: which transits the orbit used (astrometric orbits).

Then DR4 per-visit astrometry (DataLink ``EPOCH_ASTROMETRY``, anonymous; ``epochs_fetch.py``)
for astrometric orbits. A failure is recorded as a failure, never as "no data".

The transfer is logged per product (``bucket.BYTES``); the budget for this search is 8 GB.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/beyond/stage4_fetch.py [--ids ...]
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd
from bcommon import GAIA_BH123, bey
from bucket import BYTES, cached_rows
from epochs_fetch import fetch_epochs
from fetch_stage2 import PRODUCTS as NS_PRODUCTS

TAG = "beyond"
PRODUCTS = {
    "GaiaSource": NS_PRODUCTS["GaiaSource"],
    "SpuriousSignal": NS_PRODUCTS["SpuriousSignal"],
    "Variability/VariClassifierResult": None,
    "Spectroscopy/RvsTwoBodyOrbit": None,
}
RV_COLS = ["source_id", "transit_id", "rv_validity_flag", "radial_velocity",
           "radial_velocity_error", "obs_time_rv"]  # fmt: skip


def build_targets() -> pd.DataFrame:
    """Start-set survivors of stages 1-3, plus controls: Gaia BH1-3, the BH-table rows that
    survive stages 1-3, and every BH-table row with an RV-only (SB1) orbit (to calibrate the
    epoch-RV tests on known good and known bad SB1 orbits). Controls already have DR4 rows
    cached from the first look (``*__bh126``), so only start-set rows are downloaded."""
    f = pd.read_parquet(bey("funnel.parquet"))
    s = f[(f.set == "start") & (f.stage_out == 4)]
    c = f[(f.set == "control") & ((f.stage_out == 4) | f.source_id.isin(GAIA_BH123.values())
                                  | (f.kind == "sb1"))]  # fmt: skip
    t = pd.concat([s, c])[["source_id", "set", "kind", "label", "confidence_level", "G",
                           "period", "alpha_min_mas", "stage_out"]].copy()  # fmt: skip
    t["want_rv"] = t.G < 16
    # per-visit astrometry: astrometric orbits (refit / joint fit), and RV-only orbits whose
    # predicted light-centre wobble is big enough for the astrometry to say something
    # (controls: every astrometric orbit that passed stages 1-3, for the refit bootstrap, plus
    # BH1-3, the joint solutions and the grade-3 rows as calibrators)
    big = t.alpha_min_mas.fillna(0) > 0.2
    ctl = t.set == "control"
    calib = t.source_id.isin(GAIA_BH123.values()) | (t.kind == "astrospectro") | (
        t.confidence_level == 3) | ((t.stage_out >= 4) & (t.kind != "sb1"))  # fmt: skip
    t["want_astrometry"] = (~ctl & ((t.kind != "sb1") | big)) | (ctl & (calib | big))
    t.to_parquet(bey("stage4_targets.parquet"), index=False)
    return t


def targets() -> pd.DataFrame:
    return pd.read_parquet(bey("stage4_targets.parquet"))


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-epochs", action="store_true")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--controls-cached", action="store_true", default=True)
    a = ap.parse_args(argv)
    tt = build_targets()
    print(tt.groupby(["set", "kind"]).size().to_string())
    # controls: bucket rows come from the first look's caches (``*__bh126``), not downloaded
    t = tt[tt.set == "start"] if a.controls_cached else tt
    ids = t.source_id.astype("int64").tolist()
    log = {}
    for prod, cols in PRODUCTS.items():
        if prod == "SpuriousSignal":
            # the scan-angle test only means something for astrometric orbits
            ids_p = t[t.kind != "sb1"].source_id.astype("int64").tolist()
            if not ids_p:
                continue
        if a.only and prod.split("/")[-1] not in a.only:
            continue
        t0, b0 = time.time(), BYTES["n"]
        df = cached_rows(prod, ids_p if prod == "SpuriousSignal" else ids, columns=cols, tag=TAG)
        log[prod] = {"rows": len(df), "MB": round((BYTES["n"] - b0) / 1e6, 1),
                     "s": round(time.time() - t0)}  # fmt: skip
        print(prod, log[prod], flush=True)
    if not a.only or "RvsEpochParametersSingle" in a.only:
        rv_ids = t[t.want_rv].source_id.astype("int64").tolist()
        b0 = BYTES["n"]
        df = cached_rows("Spectroscopy/RvsEpochParametersSingle", rv_ids, columns=RV_COLS,
                         tag=TAG)  # fmt: skip
        log["RvsEpochParametersSingle"] = {"rows": len(df), "ids": len(rv_ids),
                                           "MB": round((BYTES["n"] - b0) / 1e6, 1)}  # fmt: skip
        print(log["RvsEpochParametersSingle"], flush=True)
    ast_ids = tt[tt.want_astrometry].source_id.astype("int64").tolist()
    if ast_ids and (not a.only or "NssEpochFlags" in a.only):
        b0 = BYTES["n"]
        df = cached_rows("Non-single_stars/NssEpochFlags", ast_ids, columns=None, tag=TAG)
        log["NssEpochFlags"] = {"rows": len(df), "MB": round((BYTES["n"] - b0) / 1e6, 1)}
        print(log["NssEpochFlags"], flush=True)
    if ast_ids and not a.skip_epochs and not a.only:
        st = {}
        for sid in ast_ids:
            st[str(sid)] = bool(fetch_epochs(sid, tries=3, waits=(60, 180, 300)))
        log["epoch_astrometry_ok"] = st
    prev = json.loads(bey("stage4_fetch.json").read_text()) if bey("stage4_fetch.json").exists() else {}
    prev[time.strftime("%Y-%m-%dT%H:%M:%S")] = log
    bey("stage4_fetch.json").write_text(json.dumps(prev, indent=1))


if __name__ == "__main__":
    main()
