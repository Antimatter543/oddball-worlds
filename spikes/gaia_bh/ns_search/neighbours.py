"""DR4 neighbours within 5" of each refit source (could a nearby star fake the wobble?).

DR4's own environment table (``Source_environment/GaiaSourceEnvironment``) returned no rows for
any of the 129 step-5 sources (fetched; no information either way), so this reads DR4
``gaia_source`` itself from the open bucket: every source whose id falls in the level-12 HEALPix
pixels touched by a 5" cone (``deepdive_099/fetch_bucket.read_id_ranges``; source ids encode the
pixel). Gaia resolves pairs down to ~0.4-0.6"; anything closer is caught, if at all, by the
image-shape flags and the toy blend model in ``refit.py``. (An AIP TAP cone query was tried first
and never completed.)

Output: ``outputs/gaia_bh/ns_search/neighbours.parquet`` (one row per source in each cone, with
the target id, separation and G difference) and ``neighbours_summary.parquet``.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/neighbours.py <id> [<id> ...]
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "deepdive_099")]

import numpy as np
import pandas as pd
from bucket import BYTES
from common import OUT
from fetch_bucket import read_id_ranges, sep_arcsec
from healpix import cone_pixels

OUTD = OUT / "ns_search"
RADIUS = 5.0
COLS = ["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax", "pmra", "pmdec"]


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("ids", nargs="+", type=int)
    a = ap.parse_args(argv)
    v = pd.read_parquet(OUTD / "stage2_vetted_s5.parquet").set_index("source_id")
    rows, summary = [], []
    for sid in a.ids:
        r = v.loc[sid]
        pix = cone_pixels(r.ra, r.dec, RADIUS)
        b0 = BYTES["n"]
        try:
            c = read_id_ranges("GaiaSource", [(p << 35, (p + 1) << 35) for p in pix], columns=COLS)
            status = "ok"
        except Exception as e:  # noqa: BLE001 - record and move on
            c, status = pd.DataFrame(columns=COLS), f"failed: {e!r}"[:200]
        if len(c):
            c["sep"] = sep_arcsec(r.ra, r.dec, c.ra, c.dec)
            c = c[c.sep <= RADIUS].copy()
            c["target"], c["dG"] = sid, c.phot_g_mean_mag - r.gs_phot_g_mean_mag
            rows.append(c)
        others = c[c.source_id != sid] if len(c) else c
        near = others.sort_values("sep") if len(others) else others
        summary.append(
            {
                "target": sid,
                "status": status,
                "mb_fetched": (BYTES["n"] - b0) / 1e6,
                "target_found": bool(len(c) and (c.source_id == sid).any()),
                "n_neighbours_5as": len(others),
                "closest_sep": float(near.sep.iloc[0]) if len(near) else np.nan,
                "closest_dG": float(near.dG.iloc[0]) if len(near) else np.nan,
            }
        )
        print(summary[-1], flush=True)
    if rows:
        pd.concat(rows, ignore_index=True).to_parquet(OUTD / "neighbours.parquet", index=False)
    s = pd.DataFrame(summary)
    s.to_parquet(OUTD / "neighbours_summary.parquet", index=False)
    pd.set_option("display.width", 200)
    print(s.to_string())


if __name__ == "__main__":
    main()
