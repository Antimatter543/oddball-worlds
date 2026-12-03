"""Per-grade sanity tables from the light-curve results (printed as Markdown for the write-up).

Counts per grade, from ``results/gaia_bh/gaia_bh_lightcurves.csv`` (one row per source) and
``outputs/gaia_bh/lc_series.csv`` (one row per series):
  - coverage per survey (covered / no coverage / failed / skipped)
  - testable at P and at P/2 (some series spans >= 1.5 P, resp. 0.75 P)
  - signal at P or P/2 in >= 1 and in >= 2 independent surveys
  - the same at two fake periods (1.37 P and 0.73 P): the procedure's own false-positive rate
  - eclipse signature (phase-binned dip >= 5 sigma at P)
  - ellipsoidal: a dark companion's predicted signal within reach / detected

    ODDBALL_DATA=... python -I spikes/gaia_bh/lightcurves/summary.py
"""

from __future__ import annotations

import sys
from pathlib import Path

_H = Path(__file__).resolve().parent
sys.path[:0] = [str(_H), str(_H.parent), str(_H.parents[2] / "src")]  # here, gaia_bh, src

import pandas as pd
from lc_common import OUT_CSV

from common import OUT


def md(df: pd.DataFrame, index: bool = True) -> str:
    """Minimal Markdown table (no tabulate dependency)."""
    d = df.reset_index() if index else df
    head = "| " + " | ".join(map(str, d.columns)) + " |"
    sep = "|" + "---|" * len(d.columns)
    body = ["| " + " | ".join(str(v) for v in r) + " |" for r in d.itertuples(index=False)]
    return "\n".join([head, sep, *body])


def nsurv(sr: pd.DataFrame, col: str) -> pd.Series:
    d = sr[sr[col].astype(bool)]
    return d.groupby("source_id").survey.nunique()


def main():
    src = pd.read_csv(OUT_CSV)
    sr = pd.read_csv(OUT / "lc_series.csv")
    rows = []
    for g, gs in src.groupby("grade"):
        ids = set(gs.source_id)
        s = sr[sr.source_id.isin(ids)]
        r = {"grade": g, "rows": len(gs), "with a light curve": s.source_id.nunique()}
        r["testable at P"] = s[s.testable_P.astype(bool)].source_id.nunique()
        r["testable at P/2"] = s[s.testable_P2.astype(bool)].source_id.nunique()
        for lab, cols in (("orbit", ("det_P", "det_P2")), ("fake 1.37P", ("det_P_fakeA", "det_P2_fakeA")),
                          ("fake 0.73P", ("det_P_fakeB", "det_P2_fakeB"))):  # fmt: skip
            n1 = pd.concat([nsurv(s, c) for c in cols], axis=1).max(axis=1) if len(s) else pd.Series(dtype=float)
            r[f"{lab}: P or P/2 in >=1 survey"] = int((n1 >= 1).sum())
            r[f"{lab}: in >=2 surveys"] = int((n1 >= 2).sum())
        tp = s[s.testable_P.astype(bool)]
        r["dip >= 5 sigma at P"] = tp[tp.dip_z >= 5].source_id.nunique()
        r["ellipsoidal within reach"] = int(gs.ell_reach.astype(str).str.startswith(("data reach", "detected")).sum())
        rows.append(r)
    t = pd.DataFrame(rows).set_index("grade").T
    print(md(t))
    print()
    cov = []
    for sv in ("gaia", "tess", "ztf", "asas3", "asassn", "atlas"):
        c = src.groupby("grade")[f"cov_{sv}"].value_counts().unstack(fill_value=0)
        c.insert(0, "survey", sv)
        cov.append(c.reset_index())
    print(md(pd.concat(cov).fillna(0).astype({c: int for c in ('covered', 'no_coverage', 'failed', 'skipped') if c in pd.concat(cov)}, errors='ignore'), index=False))
    print()
    g3 = src[src.grade == 3].copy()
    g3["sig"] = g3.det_P_surveys.fillna("").str.len().gt(0) | g3.det_P2_surveys.fillna("").str.len().gt(0)
    print(md(g3.groupby("refute_reason").agg(rows=("label", "size"), orbital_signal=("sig", "sum"))))


if __name__ == "__main__":
    main()
