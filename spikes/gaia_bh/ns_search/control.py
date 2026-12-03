"""Control test (verification, 2026-12-04): do the refit tests reject orbits known to be wrong?

The tier rules have two filters that could stop a false positive: the period rule (P < 130 d,
scan-law and pile-up periods go to tier E) and the per-visit refit tests (``refit.py``,
``make_candidates.refit_summary``). All 14 rows of the DR4 black-hole table graded "refuted"
that reach catalogue step 5 have P < 130 d, so the period rule alone puts every one of them in
tier E and says nothing about the refit. This script asks the harder question: with the period
rule switched off, does the *refit* reject them?

Controls (DR4 BH table, ``confidence_level`` 3 = refuted by the DR4 team; reason in brackets):
negatives refuted for a bad bootstrap or for RVs that do not move, plus one long-period refuted
row (BHOI-087, 1746 d, below the significance cut). Positives: two solid rows in the same
period range (BH22 at 104 d, BH11 at 164 d).

    # per-visit data, then one refit per id (each ~20 min single-threaded)
    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/epochs_fetch.py <all ids>
    ODDBALL_DATA=... OPENBLAS_NUM_THREADS=1 uv run python -I spikes/gaia_bh/ns_search/refit.py <id>
    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/control.py

Output: ``results/gaia_bh/gaia_ns_control.csv``.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "deepdive_099")]

import pandas as pd
from common import RESULTS, bh_table
from make_candidates import REFIT, refit_summary

CONTROLS = {
    # negatives: refuted in the DR4 BH table
    6851959003182381312: "Gaia-BHOI-122",
    2143673707068703744: "Gaia-BHOI-050",
    5265852285425304064: "Gaia-BHOI-089",
    2247415034332353024: "Gaia-BHOI-060",
    3799849517726932864: "Gaia-BHOI-069",
    525651323558136576: "Gaia-BHOI-087",
    # positives: solid
    5318768172295153664: "Gaia-BH22",
    2078568806098099840: "Gaia-BH11",
}


def failed_tests(x: dict) -> list[str]:
    ok = {
        "published chi2 reproduced": x["refit_reproduced"],
        "global search returns P": x["refit_best_matches"],
        "bootstrap (paper criterion and >= 80% at P)": x["refit_boot_paper_pass"]
        and x["refit_boot_frac_at_P"] >= 0.8,
        "scan-angle injections avoid P": x["refit_inj_frac_at_P"] < 0.05,
        "white noise below signal": x["refit_null_max_dchi2"] < x["refit_dchi2_vs_single_star"],
        "blend model worse by > 25": x["refit_blend_dchi2"] > 25,
        "drop-one-year jackknife keeps P": x["refit_jackknife_ok"],
    }
    return [k for k, v in ok.items() if not v]


def main():
    bh = bh_table().set_index("source_id")
    rows = []
    for sid, name in CONTROLS.items():
        b = bh.loc[sid]
        rec = {"source_id": sid, "name": name, "dr4_grade": b.group,
               "dr4_refute_reason": b.refute_reason, "period_d": b.period,
               "significance": b.significance, "eccentricity": b.eccentricity}  # fmt: skip
        if not (REFIT / f"{sid}.json").exists():
            rec["refit_status"] = "not run"
            rows.append(rec)
            continue
        x = refit_summary(sid, b.period, "Orbital")
        rec.update(x)
        rec["refit_failed_tests"] = "; ".join(failed_tests(x)) or "none"
        rec["refit_status"] = "pass" if x["refit_pass"] else "fail"
        rows.append(rec)
    d = pd.DataFrame(rows)
    d.to_csv(RESULTS / "gaia_ns_control.csv", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 80)
    print(d[["name", "dr4_grade", "dr4_refute_reason", "period_d", "significance",
             "refit_status", "refit_failed_tests"]].to_string())  # fmt: skip
    neg = d[d.dr4_grade == "refuted"]
    pos = d[d.dr4_grade == "solid"]
    print(f"refuted rows passing the refit: {(neg.refit_status == 'pass').sum()} of "
          f"{(neg.refit_status != 'not run').sum()}; solid rows passing: "
          f"{(pos.refit_status == 'pass').sum()} of {(pos.refit_status != 'not run').sum()}")  # fmt: skip


if __name__ == "__main__":
    main()
