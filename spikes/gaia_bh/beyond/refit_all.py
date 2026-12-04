"""Refit with bootstrap (``ns_search/refit.py``) for every astrometric orbit at stage 4.

The DR4 team's credibility test for astrometric orbits is a per-visit refit with bootstrap. No
start-set astrometric orbit reached stage 4, so here it runs on the controls that did (grade 1
rows and the grade-3 rows refuted for a bad bootstrap). This shows whether the test kills the
right rows. Epoch flags come from ``NssEpochFlags__beyond`` (first batch) or
``NssEpochFlags__beyond_refit`` (fetched here for the rest). Per-visit astrometry comes from
DataLink (``epochs_fetch.py``). Output: ``<data>/gaia_dr4/beyond/refit/<source_id>.json``.

    ODDBALL_DATA=... OPENBLAS_NUM_THREADS=1 uv run python -I spikes/gaia_bh/beyond/refit_all.py
"""

from __future__ import annotations

import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import bcommon  # noqa: F401  (import path)
import pandas as pd
from bcommon import BEY, NS, SUB, bey
from bucket import cached_rows
from epochs_fetch import fetch_epochs, votable_path

HERE = Path(__file__).resolve().parent
OUTD = BEY / "refit"


def solution_type(sid: int) -> str:
    o = pd.concat([pd.read_parquet(NS / f, filters=[("source_id", "=", sid)])
                   for f in ("NssTwoBodyOrbit.parquet", "NssTwoBodyOrbitSupp.parquet")])  # fmt: skip
    types = set(o.solution_type)
    return next(t for t in ("AstroSpectroSB1", "Orbital") if t in types)


def run(sid: int, tag: str, st: str) -> str:
    if (OUTD / f"{sid}.json").exists():
        return f"{sid}: done before"
    cmd = [sys.executable, "-I", str(HERE.parent / "ns_search" / "refit.py"), str(sid),
           "--solution-type", st, "--flags-tag", tag, "--outdir", str(OUTD), "--nboot", "100",
           "--ninj", "50"]  # fmt: skip
    with open(OUTD / f"{sid}.log", "w") as fh:
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, check=False)
    return f"{sid}: exit {r.returncode}"


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=5)
    a = ap.parse_args(argv)
    OUTD.mkdir(parents=True, exist_ok=True)
    f = pd.read_parquet(bey("funnel.parquet"))
    t = f[(f.stage_out >= 4) & (f.kind != "sb1")]
    have = set(pd.read_parquet(SUB / "NssEpochFlags__beyond.parquet").source_id)
    new = sorted(set(t.source_id) - have)
    if new:
        cached_rows("Non-single_stars/NssEpochFlags", new, columns=None, tag="beyond_refit")
    jobs = []
    for sid in t.source_id.astype("int64"):
        if votable_path(int(sid)) is None and not fetch_epochs(int(sid), tries=3,
                                                               waits=(60, 180, 300)):  # fmt: skip
            print(sid, "no per-visit astrometry", flush=True)
            continue
        jobs.append((int(sid), "beyond" if sid in have else "beyond_refit", solution_type(sid)))
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for msg in ex.map(lambda j: run(*j), jobs):
            print(msg, flush=True)


if __name__ == "__main__":
    main()
