"""Periodogram figure for Gaia-BHOI-099 from the outputs of ``analyse.py``.

uv run python -I spikes/gaia_bh/deepdive_099/figures.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[2] / "outputs" / "gaia_bh" / "deepdive_099"
IMG = HERE.parents[2] / "docs" / "img"


def main():
    res = json.loads((OUT / "orbit_checks.json").read_text())
    per, chi = np.load(OUT / "profile_fine.npy")
    _, circ = np.load(OUT / "profile_circ.npy")
    chi5 = res["single_star"]["chi2"]
    boot = pd.read_parquet(OUT / "bootstrap.parquet")
    inj = np.load(OUT / "inj_scanangle_periods.npy")

    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.2, 4.6), dpi=100, sharex=True,
                                 gridspec_kw={"height_ratios": [2.2, 1]})  # fmt: skip
    a1.plot(per, chi5 - chi, color="#1f4e79", lw=0.8, label="eccentric orbit (best e, T at each P)")
    a1.plot(per, chi5 - circ, color="#d98c1f", lw=0.6, alpha=0.8, label="circular orbit")
    for p, lab in [(101.18, "101.2 d"), (1300.0, "1536 d plateau\n(brown-dwarf mass)"),
                   (45.4, "45 d"), (24.06, "24 d")]:  # fmt: skip
        i = np.argmin(np.abs(per - p))
        a1.annotate(lab, (per[i], chi5 - chi[i]), xytext=(0, 6), textcoords="offset points",
                    ha="center", fontsize=6.5)  # fmt: skip
    for p, lab in [
        (31.4, "visit\ncadence"),
        (63.1, "scan\nprecession"),
        (91.3, "yr/4"),
        (365.25, "1 yr"),
    ]:
        a1.axvline(p, color="0.6", lw=0.6, ls=":")
        a1.text(p, 0.97, lab, fontsize=5.5, color="0.4", ha="center", va="top",
                transform=a1.get_xaxis_transform())  # fmt: skip
    a1.set_xscale("log")
    a1.set_xlim(9, 2600)
    a1.set_ylabel("chi2 improvement over\nsingle star (65 transits)", fontsize=7)
    a1.set_ylim(0, (chi5 - chi.min()) * 1.15)
    a1.legend(fontsize=6, loc="upper left", bbox_to_anchor=(0.45, 0.62), frameon=False)
    a1.tick_params(labelsize=6)
    bins = np.logspace(1, np.log10(2000), 60)
    a2.hist(boot.period, bins=bins, color="#1f4e79", alpha=0.8,
            label=f"bootstrap resamples of the real data (n={len(boot)})")  # fmt: skip
    a2.hist(inj, bins=bins, histtype="step", color="#b22222",
            label=f"fake scan-angle-only signals (n={len(inj)})")  # fmt: skip
    a2.set_yscale("log")
    a2.set_ylabel("best period\n(count)", fontsize=7)
    a2.set_xlabel("trial orbital period (days)", fontsize=7)
    a2.legend(fontsize=6, loc="upper right", frameon=False)
    a2.tick_params(labelsize=6)
    fig.suptitle("Gaia-BHOI-099: period search on the DR4 epoch astrometry", fontsize=8)
    fig.tight_layout()
    IMG.mkdir(parents=True, exist_ok=True)
    fp = IMG / "gaia_bh_099_periodogram.png"
    fig.savefig(fp, dpi=100)
    from PIL import Image

    Image.open(fp).convert("RGB").quantize(colors=64).save(fp, optimize=True)
    print(fp, fp.stat().st_size)


if __name__ == "__main__":
    main()
