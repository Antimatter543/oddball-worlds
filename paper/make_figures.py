"""Forecast figure for the standout (paper/generated/forecast.pdf).

Input: results/gaia_bh/gaia_ns_rv_forecast_6687541573416724608.csv (15-day grid of the predicted
RV on Gaia's velocity scale, 16/50/84th percentiles, and dark hours above 30 deg altitude at
La Silla). The systemic velocity, +3.6 km/s, is the fitted value quoted in
docs/spikes/gaia_ns_search.md (Archive sweep, "Timing matters"); it is not in the CSV.
The Gaia + FEROS predictions at three dates are copied from the FEROS section of that write-up.
Drawn for greyscale: black median, grey band, hatched unobservable spans, dashed systemic line.

    uv run python paper/make_figures.py
"""

from __future__ import annotations

import csv
from datetime import date, timedelta
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SID = "6687541573416724608"
CSV = ROOT / "results" / "gaia_bh" / f"gaia_ns_rv_forecast_{SID}.csv"
CAND = ROOT / "results" / "gaia_bh" / "gaia_ns_candidates.csv"
OUT = Path(__file__).with_name("generated") / "forecast.pdf"
GAMMA = 3.6  # km/s, fitted systemic velocity (gaia_ns_search.md); not in the CSV
STEP = 15  # days between CSV rows


def main() -> None:
    with open(CSV, newline="") as f:
        rows = list(csv.DictReader(f))
    with open(CAND, newline="") as f:
        period = float(next(r for r in csv.DictReader(f) if r["source_id"] == SID)["period_d"])
    d = [date.fromisoformat(r["date"]) for r in rows]
    p16, p50, p84 = ([float(r[k]) for r in rows] for k in ("rv_p16", "rv_p50", "rv_p84"))
    dark = [float(r["hours_dark_alt30_lasilla"]) for r in rows]
    peri = min(rows, key=lambda r: min(float(r["phase"]), 1 - float(r["phase"])))
    peri1 = date.fromisoformat(peri["date"])
    peri2 = peri1 + timedelta(days=period)
    march = next(r for r in rows if r["date"] == "2027-03-16")

    plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6})
    fig, ax = plt.subplots(figsize=(7.0, 2.6))
    # spans with no dark time above 30 deg at La Silla: each grid point covers +-7.5 d
    for di, h in zip(d, dark):
        if h <= 0:
            ax.axvspan(
                di - timedelta(days=STEP / 2),
                di + timedelta(days=STEP / 2),
                facecolor="0.88",
                edgecolor="0.6",
                hatch="////",
                linewidth=0,
                zorder=0,
            )
    ax.fill_between(
        d,
        p16,
        p84,
        color="0.55",
        alpha=0.6,
        linewidth=0,
        zorder=2,
        label="Gaia RVs only: 16th-84th percentile",
    )
    ax.plot(d, p50, color="black", lw=1.1, zorder=3, label="Gaia RVs only: median")
    ax.axhline(
        GAMMA, color="black", ls="--", lw=0.8, zorder=1, label=f"systemic velocity (+{GAMMA} km/s)"
    )
    for pd in (peri1, peri2):
        ax.axvline(pd, color="black", ls=":", lw=0.9, zorder=1)
        ax.text(
            pd,
            1.01,
            f"periastron ~{pd.strftime('%b %Y')}",
            fontsize=7,
            va="bottom",
            ha="center",
            transform=ax.get_xaxis_transform(),
        )
    # Gaia + FEROS fit (FEROS offset free): its predictions on Gaia's scale at three dates, as
    # quoted in gaia_ns_search.md ("Ground-based FEROS spectra", sect. 4, "Next epoch"); the
    # repository has no CSV of this curve, so the three values are copied here.
    gf = [("2027-03-15", 17.3, 18.7, 20.2), ("2027-07-15", 14.1, 15.0, 15.9),
          ("2027-11-01", 11.4, 12.1, 12.9)]  # fmt: skip
    gd = [date.fromisoformat(x[0]) for x in gf]
    gm = [x[2] for x in gf]
    ax.errorbar(gd, gm, yerr=[[x[2] - x[1] for x in gf], [x[3] - x[2] for x in gf]], fmt="s",
                ms=4, mfc="white", mec="black", color="black", lw=0.9, capsize=2, zorder=4,
                label="Gaia + FEROS fit, 16th-84th")  # fmt: skip
    mv, lo, hi = float(march["rv_p50"]), float(march["rv_p16"]), float(march["rv_p84"])
    ax.annotate(
        f"mid-March 2027: {gm[0]:+.1f} ({gf[0][1]:.1f} to {gf[0][3]:.1f}) with FEROS;\n"
        f"{mv:+.1f} ({lo:.1f} to {hi:.1f}) from Gaia alone",
        xy=(gd[0], gm[0]),
        xytext=(gd[0] + timedelta(days=120), 19.5),
        fontsize=7,
        va="center",
        arrowprops={"arrowstyle": "-", "lw": 0.6},
    )
    ax.axvspan(
        d[0],
        d[0],
        facecolor="0.88",
        edgecolor="0.6",
        hatch="////",
        lw=0,
        label="no dark time above 30° at La Silla",
    )
    ax.set_xlim(d[0], peri2 + timedelta(days=60))  # the CSV stops at its last row
    ax.set_ylim(-28, 26)
    ax.set_ylabel("radial velocity (km/s, Gaia scale)")
    ax.set_xlabel("date (UT)")
    ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 7)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    ax.legend(loc="lower center", fontsize=6.5, frameon=True, framealpha=0.95, ncol=2)
    fig.tight_layout()
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT)
    print(f"wrote {OUT.name}; periastra {peri1} and {peri2}")


if __name__ == "__main__":
    main()
