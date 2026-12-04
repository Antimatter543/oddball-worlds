"""Shared paths and small loaders for the "beyond the BH table" search.

Intermediates live under ``<data>/gaia_dr4/beyond/`` (not ``outputs/``): they are data products
of this search and the data root is on the big disk. Results that are committed go to
``results/gaia_bh/``; figures to ``docs/img/``.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
GBH = HERE.parent
for p in (str(HERE), str(GBH), str(GBH / "ns_search"), str(GBH / "deepdive_099"),
          str(GBH.parents[1] / "src")):  # fmt: skip
    if p not in sys.path:
        sys.path.insert(0, p)

from common import DR4, RESULTS, ROOT, SUB, bh_table  # noqa: E402

BEY = DR4 / "beyond"
NS = DR4 / "ns_search"
IMG = ROOT / "docs" / "img"

# Known solid black holes that must come out as survivors if they are in the inputs.
GAIA_BH123 = {"Gaia BH1": 4373465352415301632, "Gaia BH2": 5870569352746779008,
              "Gaia BH3": 4318465066420528000}  # fmt: skip


def bey(name: str) -> Path:
    BEY.mkdir(parents=True, exist_ok=True)
    return BEY / name


__all__ = ["BEY", "DR4", "GAIA_BH123", "IMG", "NS", "RESULTS", "ROOT", "SUB", "bey", "bh_table"]
