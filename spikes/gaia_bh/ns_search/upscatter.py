"""How many "above 1.4 Msun" companions could be lighter ones scattered up by measurement noise?

Verification pass, 2026-12-04. Companions of 1.0-1.4 Msun (massive white dwarfs) are far more
common than heavier ones, so a cut on a noisy mass picks up some lighter companions that happen to
be measured high (Eddington bias). The effect depends on how precise each mass is.

Sample: stage-1 rows (``stage1_mc.parquet``) with a main-sequence isochrone m1 <= 1.2, no DR4
mass warning, all orbit-quality cuts and P >= 130 d (no AMRF cut, so the counts are generous).
For each source with catalogue median m2 < 1.4, take that median as its true mass and its
log-normal width s = (ln p84 - ln p16) / 2 as its error, and ask how likely a measurement would
come out with a 16th percentile above 1.4 (median above 1.4 e^s). Summed per precision bin, that
is the expected number of up-scattered sources, to compare with the number observed above the cut.

This is a toy: using observed medians as true masses double-counts the noise once, so it
*overestimates* the up-scatter, most at low precision. It is used for one tier rule only: in the
lowest-precision bin (s > 0.12) the expected up-scatter is as large as the observed count, so
a candidate there gets a "mass too uncertain" doubt (``make_candidates.py``).

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/upscatter.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pandas as pd
from common import OUT
from scipy.stats import norm
from select_dark import QUALITY

OUTD = OUT / "ns_search"
BINS = [(0.0, 0.05), (0.05, 0.08), (0.08, 0.12), (0.12, 0.30)]
S_MAX = 0.12  # above this log-width the selection is not clearly in excess of the up-scatter


def log_width(p16, p84):
    return (np.log(np.asarray(p84, float)) - np.log(np.asarray(p16, float))) / 2


def upscatter_prob(m2_true, s, limit=1.4):
    """P(measured 16th percentile > limit) for a true mass m2_true and log-normal width s."""
    s = np.asarray(s, float)
    return norm.sf((np.log(limit) + s - np.log(np.asarray(m2_true, float))) / s)


def main():
    x = pd.read_parquet(OUTD / "stage1_mc.parquet")
    x = x[x.mc_ok.fillna(False).astype(bool)]
    ok = (x.m1_ref.fillna("").str.startswith("IsocLum") & ~x.flag.fillna("").str.contains("M")
          & (x.m1 <= 1.2) & (x.period >= 130))  # fmt: skip
    for _, fn in QUALITY.values():
        ok &= np.asarray(fn(x), bool)
    y = x[ok].assign(s=lambda d: log_width(d.m2_mc_p16, d.m2_mc_p84))
    lo, hi = y[y.m2_mc_p50 < 1.4], y[y.m2_mc_p16 > 1.4]
    p = upscatter_prob(lo.m2_mc_p50, lo.s)
    rows = []
    for a, b in BINS:
        m = (lo.s >= a) & (lo.s < b)
        rows.append({"log_width_lo": a, "log_width_hi": b,
                     "observed_p16_gt_1p4": int(((hi.s >= a) & (hi.s < b)).sum()),
                     "expected_upscattered": float(p[m].sum()), "sources_below": int(m.sum())})  # fmt: skip
    out = {"sample": len(y), "bins": rows, "s_max_rule": S_MAX}
    (OUTD / "upscatter.json").write_text(json.dumps(out, indent=1))
    print(pd.DataFrame(rows).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
