"""Gaia DR4 epoch photometry (``Photometry/EpochPhotometry``) for the 126 BH-table sources.

The product is 7.1 TB in ~33k Parquet files (HEALPix regions, ~190 MB each, two row groups of
~2.5M transits, sorted by source_id). Per source, ``bucket.read_sources`` fetches the footer of
every file in the source's region (~65 kB each) and then only the needed column chunks of the
one row group whose source_id range brackets it. Measured: ~29 MB per source for the G columns
(4 s), ~13 MB more for BP and RP fluxes. So G for all 126 (~3.7 GB) and BP/RP only for the 29
grade-2 rows (~0.4 GB).

Output: ``<data>/gaia_dr4/lightcurves/gaia/<source_id>.parquet`` (one row per field-of-view
transit) + a status JSON per source + ``_provenance.json``.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        python -I spikes/gaia_bh/lightcurves/fetch_gaia_epoch.py [--grade 2] [--limit N]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

_H = Path(__file__).resolve().parent
sys.path[:0] = [str(_H), str(_H.parent), str(_H.parents[2] / "src")]  # here, gaia_bh, src

from bucket import BYTES, HOST, read_sources
from lc_common import lc_path, load_status, save_status, survey_dir, targets, utc_now

PRODUCT = "Photometry/EpochPhotometry"
G_COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "g_n_obs"]
XP_COLS = ["bp_flux", "rp_flux"]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--grade", type=int, nargs="*", default=[1, 2, 3])
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--batch", type=int, default=6)
    a = ap.parse_args(argv)
    t = targets()
    t = t[t.grade.isin(a.grade)]
    todo = [r for r in t.itertuples() if not (load_status("gaia", r.source_id) or {}).get("status")
            in ("covered", "no_coverage")]  # fmt: skip
    if a.limit:
        todo = todo[: a.limit]
    print(f"{len(todo)} sources to fetch", flush=True)
    prov_f = survey_dir("gaia") / "_provenance.json"
    prov = json.loads(prov_f.read_text()) if prov_f.exists() else {"runs": []}
    run = {"product": f"Gaia/gdr4/{PRODUCT}", "host": HOST, "start_utc": utc_now(), "sources": 0}
    b_start = BYTES["n"]
    # batches mix grades; each batch is two calls (with and without BP/RP)
    for i in range(0, len(todo), a.batch):
        chunk = todo[i : i + a.batch]
        t0, b0 = time.time(), BYTES["n"]
        for want_xp in (True, False):
            ids = [r.source_id for r in chunk if (r.grade == 2) == want_xp]
            if not ids:
                continue
            cols = G_COLS + (XP_COLS if want_xp else [])
            try:
                df = read_sources(PRODUCT, ids, columns=cols, log=print)
            except Exception as e:  # noqa: BLE001 - record and move on
                for s in ids:
                    save_status("gaia", s, "failed", error=repr(e)[:300])
                print(f"  batch failed: {e!r}"[:300], flush=True)
                continue
            for s in ids:
                sub = df[df.source_id == s] if len(df) else df
                if len(sub):
                    sub.sort_values("g_obs_time").to_parquet(lc_path("gaia", s), index=False)
                    save_status("gaia", s, "covered", n=len(sub), columns=cols)
                else:
                    save_status("gaia", s, "no_coverage", note="no rows in the region files")
        run["sources"] += len(chunk)
        print(f"[{i + len(chunk)}/{len(todo)}] {(BYTES['n'] - b0) / 1e6:.0f} MB "
              f"{time.time() - t0:.0f} s; total {(BYTES['n'] - b_start) / 1e9:.2f} GB",
              flush=True)  # fmt: skip
    run["bytes_fetched"] = BYTES["n"] - b_start
    run["end_utc"] = utc_now()
    prov["runs"].append(run)
    prov_f.write_text(json.dumps(prov, indent=1))


if __name__ == "__main__":
    main()
