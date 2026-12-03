"""Shared paths and the Gaia DR4 black-hole table (``bh_two_body_orbit``) for the gaia_bh spike."""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))

from oddball.common.paths import data_root  # noqa: E402

DR4 = data_root() / "gaia_dr4"
BH_FILE = DR4 / "bh_two_body_orbit" / "BhTwoBodyOrbit.parquet"
SUB = DR4 / "subsets"
CACHE = DR4 / "evidence"  # VizieR / SIMBAD / other answers for these sources
OUT = ROOT / "outputs" / "gaia_bh"
RESULTS = ROOT / "results" / "gaia_bh"

DR4_EPOCH = 2017.5  # Julian year of DR4 positions (gaia_source.ref_epoch; checked in fetch)
GAIA_T0_JD = 2455197.5  # Gaia time origin: obs times are BJD(TCB) - 2455197.5 (J2010.0)
# t_periastron in the DR4 NSS / BH orbit tables is in days relative to gaia_source.ref_epoch,
# J2017.5 = JD 2457936.875 (TCB) (DR4 data model; DR3 used J2016.0).
T_PERI_ORIGIN_JD = 2457936.875
T_PERI_ORIGIN_GAIA = T_PERI_ORIGIN_JD - GAIA_T0_JD  # 2739.375 in obs_time_rv units

GROUP = {1: "solid", 2: "uncertain", 3: "refuted"}  # wording of the DR4 BH paper, App. C


def bh_table() -> pd.DataFrame:
    """The 126-row table, without the bulky ``correlations`` column, plus a short label."""
    if not BH_FILE.exists():
        raise SystemExit(f"{BH_FILE} missing: download Performance_verification/BhTwoBodyOrbit "
                         "from the DR4 bucket first (or set ODDBALL_DATA)")  # fmt: skip
    d = pd.read_parquet(BH_FILE).drop(columns=["correlations"], errors="ignore")
    d["label"] = [n if isinstance(n, str) and n else c
                  for n, c in zip(d.gaia_black_hole_name, d.gaia_black_hole_candidate_id,
                                  strict=True)]  # fmt: skip
    d["group"] = d.confidence_level.map(GROUP)
    return d
