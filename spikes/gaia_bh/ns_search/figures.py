"""Two figures for docs/spikes/gaia_ns_search.md.

* ``docs/img/gaia_ns_periods.png``: period distribution of heavy dark companions around low-mass
  stars (dark m2 16th percentile > 1.4, m1 <= 1.2) against all DR4 Orbital solutions, with
  scan-law periods marked. Shows the short-period pile-ups.
* ``docs/img/gaia_ns_m1m2.png``: visible-star mass vs dark-companion mass (16th percentile) for the
  stage-1 sample, with the shortlist, El-Badry et al.'s DR3 neutron-star candidates and the BH
  table marked.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/figures.py
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from common import DR4, OUT, RESULTS, ROOT
from select_dark import scan_law_periods

OUTD = OUT / "ns_search"
IMG = ROOT / "docs" / "img"
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = (
    "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")  # fmt: skip
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def style(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)


def periods():
    mc = pd.read_parquet(OUTD / "stage1_mc.parquet", columns=["period", "m1", "m2_mc_p16"])
    o = pd.read_parquet(DR4 / "ns_search" / "NssTwoBodyOrbit.parquet", columns=["period"],
                        filters=[("solution_type", "=", "Orbital")])  # fmt: skip
    heavy = mc[(mc.m2_mc_p16 > 1.4) & (mc.m1 <= 1.2)].period
    bins = np.geomspace(10, 2500, 160)
    fig, ax = plt.subplots(figsize=(8, 3.6), dpi=150)
    c = np.sqrt(bins[1:] * bins[:-1])
    ha, _ = np.histogram(o.period, bins)
    hh, _ = np.histogram(heavy, bins)
    ax.step(
        c,
        ha / ha.sum(),
        where="mid",
        color=INK2,
        lw=1.2,
        label=f"all Orbital solutions ({len(o):,})",
    )
    ax.step(c, hh / hh.sum(), where="mid", color=ORANGE, lw=2,
            label=f"dark m2 > 1.4 Msun around m1 <= 1.2 Msun ({len(heavy):,})")  # fmt: skip
    for p in scan_law_periods():
        if 10 < p < 400:
            ax.axvline(p, color=BLUE, lw=0.6, ls=":", alpha=0.8)
    ax.axvline(np.nan, color=BLUE, lw=0.6, ls=":", label="Gaia scan-law periods")
    ax.set_xscale("log")
    ax.set_xlabel("orbital period (days)", color=INK, fontsize=9)
    ax.set_ylabel("share of sample per bin", color=INK, fontsize=9)
    ax.set_title("Heavy dark companions pile up at short scan-law periods", color=INK, fontsize=10,
                 loc="left")  # fmt: skip
    style(ax)
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(IMG / "gaia_ns_periods.png")
    plt.close(fig)


def m1m2():
    mc = pd.read_parquet(OUTD / "stage1_mc.parquet",
                         columns=["source_id", "m1", "m2_mc_p16", "lit_lists", "in_bh_table"])  # fmt: skip
    cand = pd.read_csv(RESULTS / "gaia_ns_candidates.csv")
    fig, ax = plt.subplots(figsize=(6.4, 4.6), dpi=150)
    ax.scatter(mc.m1, mc.m2_mc_p16, s=2, color="#b8b8b8", lw=0, label="stage-1 dark-mass sample")
    eb = mc[mc.lit_lists.fillna("").str.contains("ElBadry24_NS21")]
    ax.scatter(eb.m1, eb.m2_mc_p16, s=26, color=AQUA, edgecolor="white", lw=0.8,
               label="El-Badry+24 NS candidates (DR4 orbits)")  # fmt: skip
    bh = mc[mc.in_bh_table]
    ax.scatter(bh.m1, bh.m2_mc_p16, s=18, color=VIOLET, edgecolor="white", lw=0.6, marker="s",
               label="DR4 BH table rows")  # fmt: skip
    for tier, col, mk in (("A", ORANGE, "*"), ("B", BLUE, "D"), ("C", INK2, "o")):
        x = cand[cand.tier == tier]
        ax.scatter(x.m1, x.m2_cat_p16, s=90 if mk == "*" else 30, color=col, edgecolor="white",
                   lw=0.8, marker=mk, label=f"shortlist tier {tier} ({len(x)})", zorder=5)  # fmt: skip
    q = np.linspace(0.08, 2.5, 50)
    ax.plot(q, q, color=INK2, lw=0.8, ls="--")
    ax.text(2.0, 2.15, "m2 = m1", color=INK2, fontsize=7)
    ax.axhline(1.4, color=RED, lw=0.8)
    ax.text(0.09, 1.43, "1.4 Msun", color=INK2, fontsize=7)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.08, 2.6)
    ax.set_ylim(0.8, 30)
    ax.set_xlabel("visible star mass m1 (Msun, DR4 isochrones)", color=INK, fontsize=9)
    ax.set_ylabel("dark-companion mass, 16th pct (Msun)", color=INK, fontsize=9)
    style(ax)
    ax.legend(fontsize=6.5, frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(IMG / "gaia_ns_m1m2.png")
    plt.close(fig)


if __name__ == "__main__":
    IMG.mkdir(parents=True, exist_ok=True)
    periods()
    if (RESULTS / "gaia_ns_candidates.csv").exists():
        m1m2()
