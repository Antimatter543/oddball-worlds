"""Folded light curves for the cases that matter: one panel per survey series, folded on the
Gaia orbital period (phase 0 = periastron from the DR4 orbit), with the two conjunction phases
marked, plus an optional panel folded on another period.

    ODDBALL_DATA=... python -I spikes/gaia_bh/lightcurves/plots.py BHOI-108 [--period 13.52]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

_H = Path(__file__).resolve().parent
sys.path[:0] = [str(_H), str(_H.parent), str(_H.parents[2] / "src")]  # here, gaia_bh, src

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from analyse import conjunction_times
from common import SUB, T_PERI_ORIGIN_JD
from lc_common import BTJD0, IMG, targets
from series import LOADERS

COL = {
    "gaia": "#3b6ea8",
    "tess": "#b5533c",
    "ztf": "#4a8c4a",
    "asas3": "#8a5aa8",
    "asassn": "#c08a2a",
}


def binned(ph, y, nb=40):
    b = np.floor(ph * nb).astype(int)
    xs, ys = [], []
    for k in range(nb):
        m = b == k
        if m.sum() >= 3:
            xs.append((k + 0.5) / nb)
            ys.append(np.median(y[m]))
    return np.array(xs), np.array(ys)


def plot(label: str, other_period: float | None = None, bands=("G", "T", "V", "zg", "zr")):
    T = targets()
    row = T[(T.bhoi == label) | (T.label == label)].iloc[0]
    bh = pd.read_parquet(Path(str(SUB).replace("subsets", "bh_two_body_orbit")) / "BhTwoBodyOrbit.parquet",
                         columns=["source_id", "t_periastron", "arg_periastron"]).set_index("source_id")  # fmt: skip
    tp = bh.loc[row.source_id, "t_periastron"] + T_PERI_ORIGIN_JD - BTJD0
    om = bh.loc[row.source_id, "arg_periastron"]
    P = row.P_d
    tc = conjunction_times(P, tp, row.ecc, om) if np.isfinite(om) else []
    ser = [s for name, ld in LOADERS.items() for s in ld(row.source_id) if s.band in bands]
    ncol = 2 if other_period else 1
    fig, axes = plt.subplots(len(ser), ncol, figsize=(4.2 * ncol, 1.9 * len(ser) + 0.4),
                             squeeze=False, sharex=True)  # fmt: skip
    for i, s in enumerate(ser):
        for j, (per, ref) in enumerate([(P, tp)] + ([(other_period, 0.0)] if other_period else [])):
            ax = axes[i, j]
            phs = ((s.t - ref) / per) % 1
            y = s.y
            if s.survey == "tess" and len(y) > 3000:  # thin dense TESS points for the plot
                k = np.random.default_rng(0).choice(len(y), 3000, replace=False)
                phs, y = phs[k], y[k]
            ax.scatter(phs, y, s=2 if s.survey == "tess" else 5, c=COL[s.survey], alpha=0.5, lw=0)
            xb, yb = binned(((s.t - ref) / per) % 1, s.y)
            ax.plot(xb, yb, "k-", lw=0.8)
            if j == 0:
                for c, ls in zip(tc, ("--", ":"), strict=False):
                    ax.axvline(((c - tp) / P) % 1, color="0.4", ls=ls, lw=0.8)
                ax.set_ylabel(f"{s.survey} {s.band}\nΔmag", fontsize=7)
            lo, hi = np.percentile(s.y, [0.5, 99.5])
            pad = 0.15 * (hi - lo)
            ax.set_ylim(hi + pad, lo - pad)  # magnitudes: fainter down
            ax.tick_params(labelsize=7)
            if i == 0:
                ax.set_title(f"fold P = {per:.4g} d" + (" (orbit; - - star behind, ··· in front)"
                                                        if j == 0 and len(tc) else ""), fontsize=7)  # fmt: skip
    for ax in axes[-1]:
        ax.set_xlabel("phase", fontsize=7)
    fig.suptitle(f"{row.label}  (grade {row.grade}{', ' + row.refute_reason if isinstance(row.refute_reason, str) else ''})",
                 fontsize=8)  # fmt: skip
    fig.tight_layout()
    IMG.mkdir(parents=True, exist_ok=True)
    out = IMG / f"gaia_bh_lc_{row.bhoi.lower().replace('-', '')}.png"
    fig.savefig(out, dpi=90)
    plt.close(fig)
    print(out)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("label")
    ap.add_argument("--period", type=float)
    a = ap.parse_args()
    plot(a.label, a.period)
