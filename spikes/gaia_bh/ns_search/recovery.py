"""Recovery tests: where does each known object drop out of the selection, and why?

Tracked: BHOI-099 (the template), El-Badry et al. 2024's 21 neutron-star candidates, Andrews
et al. 2022's 24, Bashi et al. 2026's 41 DR4 "dark, high mass-function" systems, and the BH
table's 26 solid ("confidence 1") black holes. Per source: whether it has an astrometric
nss_masses row (step 0), the furthest step reached in ``select_dark.py`` / ``vet.py`` and the
first criterion it fails, plus (for literature entries) DR4 vs literature period and mass.

Output: ``results/gaia_bh/gaia_ns_recovery.csv`` (small, one row per tracked source) and a
printed summary.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/recovery.py
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import numpy as np
import pandas as pd
from amrf import amrf_class
from common import OUT, RESULTS, bh_table
from select_dark import QUALITY

OUTD = OUT / "ns_search"
LISTS = ("ElBadry24_NS21", "Andrews22", "Bashi26_LIA_dark41")


def stage_of(r) -> tuple[str, str]:
    """Furthest step and the first failed criterion for one stage-1 (s1) row."""
    if not r.m2_mc_p16 > 1.4:
        return "s1", f"m2 16th pct {r.m2_mc_p16:.2f} <= 1.4"
    if amrf_class([r.amrf_p16], [r.m1])[0] != 3:
        return "s2", "AMRF at a0 - 1 sigma not class III (light allows a main-sequence pair)"
    if not (str(r.m1_ref).startswith("IsocLum") and "M" not in str(r.flag or "")):
        return "s3", f"m1 not from main-sequence isochrones ({r.m1_ref}, flag {r.flag})"
    if not r.m1 <= 1.2:
        return "s4a", f"m1 {r.m1:.2f} > 1.2"
    if not r.m2_mc_p16 > r.m1:
        return "s4a", f"m2 16th pct {r.m2_mc_p16:.2f} <= m1 {r.m1:.2f}"
    x = pd.DataFrame([r])
    for k, (_, fn) in QUALITY.items():
        if not bool(np.asarray(fn(x))[0]):
            return (
                "s4b",
                f"quality: {k} (sig {r.significance:.1f}, e {r.eccentricity:.2f}, P {r.period:.0f})",
            )
    return "s5", ""


def main():
    mc = pd.read_parquet(OUTD / "stage1_mc.parquet")
    v = pd.read_parquet(OUTD / "stage2_vetted_s5.parquet")
    lit = pd.read_csv(RESULTS / "ns_literature_lists.csv", dtype={"dr4_source_id": "Int64"})
    rows = []
    track = [("BHOI-099", 5476577876477650944, None)]
    for name in LISTS:
        for r in lit[lit.list == name].itertuples():
            track.append((name, r.dr4_source_id, r))
    bh = bh_table()
    for r in bh[bh.confidence_level == 1].itertuples():
        track.append(("BH_solid", r.source_id, r))
    for name, sid, r in track:
        rec = {"list": name, "dr4_source_id": sid,
               "name": getattr(r, "name", None) if name != "BH_solid" else r.label,
               "lit_period": getattr(r, "lit_period", np.nan),
               "lit_m2": getattr(r, "lit_m2", np.nan)}  # fmt: skip
        if pd.isna(sid):
            rec.update(stage="none", reason="no DR4 match")
            rows.append(rec)
            continue
        x = mc[mc.source_id == int(sid)]
        if not len(x):
            sols = getattr(r, "dr4_solutions", "") if r is not None else ""
            rec.update(stage="s0", reason="point dark m2 <= 1.0 or no astrometric mass row"
                       + (f" (DR4 solutions: {sols})" if sols else ""))  # fmt: skip
            rows.append(rec)
            continue
        x = x.iloc[0]
        st, why = stage_of(x)
        if st == "s5":
            y = v[v.source_id == int(sid)].iloc[0]
            bad = [k for k, f in (("not main sequence", y.cmd_class != "main sequence"),
                                  ("scan-angle fail", bool(y.scan_fail)),
                                  ("image flags", bool(y.ipd_warn)))
                   if f]  # fmt: skip
            st, why = ("s6", "") if not bad else ("s5", "; ".join(bad))
        rec.update(stage=st, reason=why, dr4_period=x.period, significance=x.significance,
                   eccentricity=x.eccentricity, m1=x.m1, m2_p16=x.m2_mc_p16, m2_p50=x.m2_mc_p50,
                   solution_type=x.solution_type, method=x.combination_method)  # fmt: skip
        rows.append(rec)
    out = pd.DataFrame(rows)
    out["dr4_over_lit_period"] = out.dr4_period / out.lit_period
    out.to_csv(RESULTS / "gaia_ns_recovery.csv", index=False, float_format="%.4g")
    pd.set_option("display.width", 220)
    print(out.groupby(["list", "stage"]).size().unstack(fill_value=0).to_string())
    print(out[out.list.isin(["ElBadry24_NS21", "BH_solid", "BHOI-099"])]
          [["list", "name", "stage", "reason", "dr4_period", "lit_period", "m2_p16", "m2_p50",
            "lit_m2"]].to_string())  # fmt: skip


if __name__ == "__main__":
    main()
