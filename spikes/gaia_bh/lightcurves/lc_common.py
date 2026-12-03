"""Shared paths and target list for the light-curve follow-up of the Gaia DR4 black-hole table.

Builds on ``spikes/gaia_bh`` (imported, not edited). All downloads live under
``<data>/gaia_dr4/lightcurves/`` (gitignored); every survey answer is stored per source as a
small Parquet file plus a JSON status record (``covered`` / ``no_coverage`` / ``failed``), so a
silent empty answer can never be mistaken for "covered, nothing seen".
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
GBH = HERE.parent
ROOT = GBH.parents[1]
for p in (str(GBH), str(ROOT / "src")):
    if p not in sys.path:
        sys.path.insert(0, p)

from common import DR4, GAIA_T0_JD, RESULTS

LC = DR4 / "lightcurves"
EVIDENCE_CSV = RESULTS / "gaia_bh_evidence.csv"
OUT_CSV = RESULTS / "gaia_bh_lightcurves.csv"
IMG = ROOT / "docs" / "img"

# Time conventions. Everything is converted to BJD_TDB - 2457000 ("BTJD", the TESS convention
# the repo uses internally). Gaia times are BJD(TCB) - 2455197.5; TCB runs ahead of TDB by
# ~16 s at these epochs (L_B * (t - 1977) ~ 1.55e-8 * 1.2e9 s), far below anything that matters
# for periods of days, so it is ignored (stated in the write-up).
BTJD0 = 2457000.0
GAIA_TO_BTJD = GAIA_T0_JD - BTJD0  # add to Gaia obs_time


def utc_now() -> str:
    return dt.datetime.now(dt.UTC).isoformat(timespec="seconds")


def targets() -> pd.DataFrame:
    """The 126 BH-table rows from the first look's evidence table (read only)."""
    d = pd.read_csv(EVIDENCE_CSV)
    d["bhoi"] = d.label.str.replace("Gaia-", "", regex=False)
    return d


def survey_dir(survey: str) -> Path:
    p = LC / survey
    p.mkdir(parents=True, exist_ok=True)
    return p


def save_status(survey: str, source_id: int, status: str, **info) -> dict:
    """Record what a survey query returned for one source.

    status: ``covered`` (data returned), ``no_coverage`` (the query worked and the survey has
    nothing there), ``failed`` (the query errored or timed out), ``skipped`` (not attempted,
    with a reason).
    """
    assert status in {"covered", "no_coverage", "failed", "skipped"}, status
    rec = {"survey": survey, "source_id": int(source_id), "status": status, "utc": utc_now(),
           **info}  # fmt: skip
    (survey_dir(survey) / f"{source_id}.json").write_text(json.dumps(rec, default=str))
    return rec


def load_status(survey: str, source_id: int) -> dict | None:
    f = survey_dir(survey) / f"{source_id}.json"
    return json.loads(f.read_text()) if f.exists() else None


def lc_path(survey: str, source_id: int) -> Path:
    return survey_dir(survey) / f"{source_id}.parquet"
