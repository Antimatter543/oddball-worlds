"""Measure the bulk epoch-astrometry files: bytes, stars, transits per star, fetch speed.

Picks ``--n`` golden-sample files at random (seeded), reads only the columns a fit needs over
Range requests, bins and packs them, and saves the packed stars (a few MB per file) to
``<data>/gaia_dr4/epoch_probe/packed/`` for the benchmarks. One JSON line per file goes to
``<data>/gaia_dr4/epoch_probe/data_reality.jsonl``.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/epoch_search/data_reality.py --n 3
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
from bucket import file_index
from common import DR4
from golden import PRODUCT, load_packed

OUT = DR4 / "epoch_probe"


def save_packed(p, path: Path):
    np.savez_compressed(path, source_id=p.source_id, n=p.n, g_mag=p.g_mag,
                        **{k: getattr(p, k).astype(np.float64) for k in
                           ("t", "w", "sig", "psi", "fw", "wt")})  # fmt: skip


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=3)
    ap.add_argument("--seed", type=int, default=20261204)
    ap.add_argument("--keys", nargs="*")
    a = ap.parse_args(argv)
    (OUT / "packed").mkdir(parents=True, exist_ok=True)
    idx = file_index(PRODUCT)
    keys = a.keys or list(np.random.default_rng(a.seed).choice(idx.key, a.n, replace=False))
    for key in keys:
        size = int(idx.loc[idx.key == key, "size"].iloc[0])
        name = Path(key).stem
        p, st = load_packed(key, size, raw_cache=OUT / "raw" / f"{name}.parquet")
        save_packed(p, OUT / "packed" / f"{name}.npz")
        st.update(utc=dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
                  mb_per_s=st["bytes_fetched"] / 1e6 / st["fetch_s"],
                  frac_of_file=st["bytes_fetched"] / size,
                  kb_fetched_per_star=st["bytes_fetched"] / 1e3 / max(st["stars"], 1),
                  transits_per_star_p5_50_95=np.percentile(p.n, [5, 50, 95]).tolist(),
                  g_p5_50_95=np.nanpercentile(p.g_mag, [5, 50, 95]).tolist(),
                  median_sig_mas_by_g={f"{g0}-{g0 + 1}": float(np.median(
                      p.sig[(p.g_mag >= g0) & (p.g_mag < g0 + 1)][p.wt[(p.g_mag >= g0) & (
                          p.g_mag < g0 + 1)] > 0])) for g0 in range(6, 16)
                      if np.any((p.g_mag >= g0) & (p.g_mag < g0 + 1))})  # fmt: skip
        with (OUT / "data_reality.jsonl").open("a") as f:
            f.write(json.dumps(st, default=float) + "\n")
        print(json.dumps(st, default=float), flush=True)


if __name__ == "__main__":
    main()
