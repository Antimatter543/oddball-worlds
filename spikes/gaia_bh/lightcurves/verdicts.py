"""Light-curve verdict per grade-2 candidate, added as two columns (``lc_verdict``, ``lc_reason``)
to ``results/gaia_bh/gaia_bh_lightcurves.csv``. The first look's evidence table is not edited.

These are judgements made by hand from the light-curve CSV, the per-series table
(``outputs/gaia_bh/lc_series.csv``) and the folded plots; they are written down here so the CSV
can be rebuilt. Vocabulary:
  explained       the light curve shows what the variation is, and it bears on the companion
  conflict        the light curve does not fit the dark-companion description as tabulated
  changes masses  the light curve shows the tabulated star masses cannot be right
  variable only   intrinsic variability, nothing tied to the orbit
  not expected    flat or no limit, but a dark companion would not show anyway (NOT support)
  untestable      the orbit is longer than the data can test
"first-look verdict" (from docs/spikes/gaia_bh.md) is kept in ``first_look``.

    python -I spikes/gaia_bh/lightcurves/verdicts.py
"""

from __future__ import annotations

import sys
from pathlib import Path

_H = Path(__file__).resolve().parent
sys.path[:0] = [str(_H), str(_H.parent), str(_H.parents[2] / "src")]  # here, gaia_bh, src

import pandas as pd
from lc_common import OUT_CSV

FIRST_LOOK = {
    "027": "nothing decisive", "037": "nothing decisive", "039": "nothing decisive",
    "041": "nothing decisive", "042": "nothing decisive (orbit confirmed)", "043": "nothing decisive",
    "044": "nothing decisive", "045": "nothing decisive", "046": "nothing available",
    "057": "nothing decisive", "059": "weakly supports dark companion", "065": "weakly supports dark companion",
    "072": "ordinary", "074": "nothing decisive (orbit confirmed)", "075": "ordinary",
    "085": "ordinary", "094": "nothing decisive", "096": "nothing decisive (orbit confirmed)",
    "097": "nothing decisive", "098": "ordinary", "099": "weakly supports dark companion",
    "104": "ordinary", "107": "ordinary", "108": "nothing decisive",
    "109": "nothing decisive (orbit confirmed)", "110": "nothing available",
    "111": "nothing decisive", "123": "ordinary", "126": "nothing decisive",
}  # fmt: skip

# (verdict, reason). Numbers are semi-amplitudes in mmag from the CSVs.
VERDICT = {
    "108": ("explained: ellipsoidal; leans ordinary (inferred)",
            ("Two humps per orbit at P/2 = 13.52 d in Gaia G/BP/RP, TESS, ASAS-3 and ASAS-SN (2001-2025), "
            "80-93 mmag, minima within 0.01 in phase of the conjunctions predicted by Gaia's SB1 orbit, "
            "deeper minimum when the star is behind its companion (gravity darkening). Not eclipses, "
            "not pulsation. The orbit and period are confirmed by photometry. The amplitude is ~3x what a "
            ">=6.1 Msun dark companion would raise on a star of the luminosity radius (28 mmag), so the "
            "star must nearly fill its Roche lobe. A Roche-filling star around a black hole should be an "
            "X-ray source, and eRASS1 covers it with no detection; with the emission lines this fits a "
            "mass-transferring binary with a disc-hidden ordinary companion better (inference, not tested).")),
    "065": ("conflict (Gaia; ASAS-3 agrees below the cut)",
            ("Gaia G/BP/RP show P/2 = 21.26 d at 8-14 mmag plus a 5 mmag P term, minima at the SB1 "
            "conjunctions (offset <= 0.004). ASAS-3 (2000-2009) shows both terms at 6.8 +- 1.8 mmag (3.8 sigma "
            "each, below the 4-sigma cut) with the P-term phase within 0.04 of Gaia's 10-15 years later "
            "(the orbit's period error gives 0.008 over that gap). A dark companion's tide on a 2.4 Msun, "
            "4 Rsun B star predicts 0.2 mmag; 10 mmag needs a ~15 Rsun star. The deeper minimum is when the "
            "star is in front, the pattern heating by a luminous companion would give (inference). "
            "Weakens 'weakly supports'.")),
    "111": ("changes masses",
            ("The visible source is itself periodic at 0.918 d (1.836 d with unequal minima: a close "
            "eclipsing or ellipsoidal pair) in Gaia (37 mmag), TESS (29 mmag) and ASAS-3 (37 mmag). Gaia's "
            "point-source photometry shows the full amplitude, so it is not a TESS/ASAS blend. A close "
            "binary as the 'visible star' makes it a triple; the single-star m1 (and m2 from it) does not "
            "apply. The 1044 d orbit itself is untested (Gaia covers < 2 cycles).")),
    "085": ("explained: RVb modulation at the orbital period (ordinary, unchanged)",
            ("FY Car (RV Tauri). Besides the 26-27 d pulsation, ASAS-3 (2000-2009, 1036 d) and Gaia BP "
            "(997 d) both show a long, deep modulation at the 1031 d orbital period: the 'RVb' "
            "phenomenon of RV Tau binaries (a circumbinary dust disc). ASAS-3 passes the test at P (3.2 "
            "cycles); Gaia (1.9 cycles) is below the 3-cycle rule, but its faintest phase (0.47-0.48) matches "
            "ASAS-3's (0.47) a decade later. Supports a real orbit of an ordinary post-AGB binary.")),
    "045": ("variable only",
            ("SR variable (ASAS-SN 482 d). ZTF g and r show power at P/2 (26-31 mmag) but the minima are "
            "0.11-0.24 in phase from the conjunctions, so it is not tidal. ATLAS's catalogue gives a 221 d "
            "long-term fit near P = 232 d: a variable whose light centre could move with its brightness "
            "(variability-induced motion) remains possible; not shown.")),
    "072": ("variable only", "Dusty pulsator: ASAS-SN SR 78 d, ~0.2 mag; nothing at P/2 testable (P = 1466 d)."),
    "098": ("variable only",
            ("PV Tel-type variable: ASAS-3, Gaia and TESS give different short periods (0.90, 1.26, 10 d), "
            "none agreeing; ASAS-3 has a 10 mmag P term in one survey only.")),
    "107": ("variable only",
            ("Emission-line irregular variable. Gaia G (16 +- 3 mmag) and ASAS-SN (20 +- 5) both pass the test "
            "at P, but their phases differ by 0.29 of an orbit and ASAS-SN's stronger signal is at its own "
            "126 d best period: not a coherent orbital signal, not counted.")),
    "042": ("untestable", "alpha Cyg variable (ASAS-SN 442 d); P = 2093 d exceeds every useful span."),
    "096": ("untestable", "alpha Cyg variable (ASAS-SN 267 d); P = 1186 d, no limit that reaches a prediction (8.5e-6 mag)."),
    "104": ("untestable", "GCAS variable, saturated (G 7.3); P = 1889 d. Best periods near P are trends."),
    "037": ("untestable", "P = 2547 d; flat apart from a 6.2 d, 8 mmag Gaia-only peak."),
    "039": ("untestable", "P = 2324 d. No short-period signal that would show an inner binary (TESS 3 mmag peak at 13.9 d ~ TESS orbit)."),
    "043": ("untestable", "P = 1150 d; prediction 0.04 mmag. A 6 mmag P/2 signal in Gaia BP only (not G or RP): noise."),
    "046": ("untestable", "P = 2400 d, no m1."),
    "057": ("not expected",
            ("P = 1353 d; prediction 0.14 mmag. ZTF g/r show 8-12 mmag at P/2 (one survey, ~2 orbits, minima "
            "0.07-0.12 off the conjunctions): slow variability, not tides. Gaia covers < 2 orbits.")),
    "075": ("untestable", "P = 874 d; prediction 0.04 mmag; TESS 2.4 d, 12 mmag peak from a 21\" pixel with 0.11 neighbour flux, one survey."),
    "109": ("untestable", "P = 1695 d; prediction 3e-6 mag."),
    "027": ("not expected",
            ("Gaia and ZTF flat to 0.8 mmag at P/2. A dark companion predicts 1.6e-7 mag in a circular orbit; "
            "at e = 0.99 the periastron 'heartbeat' could reach 0.13 mag but lasts hours and the sparse data "
            "would miss it.")),
    "059": ("not expected", "Flat to 1.7 mmag at P/2; prediction 8e-7 mag."),
    "123": ("not expected", "Flat to 0.7 mmag at P/2; prediction 7e-6 mag."),
    "126": ("not expected",
            ("Flat to 1.1 mmag at P/2 (Gaia); prediction 0.8 mmag, just out of reach. TESS/ASAS-3 are blended "
            "(neighbour flux 1.4x the target within 21\").")),
    "044": ("mild tension: flat below prediction (Gaia only)",
            ("The data reach the prediction. Yellow supergiant (6220 K, R1 = 82 Rsun from both luminosity and "
            "logg, A_G = 5.9, i = 47 deg): a dark 11.4 Msun companion should raise 1.4 mmag at P/2 = 275 d. "
            "Gaia G is flat to 0.67 mmag (95%), RP to 0.97. The formula's coefficient and the radius are each "
            "uncertain by tens of percent, so this is mild; if it holds, the star is ~20% smaller or the "
            "mass ratio ~2x lower than tabulated. ZTF limits are 4-13 mmag.")),
    "094": ("not expected",
            ("Gaia shows 2-4 mmag at P/2 (only RP passes 4 sigma), ASAS-3 12 mmag but 0.11 off the "
            "conjunctions: not counted. Prediction 0.4 mmag.")),
    "097": ("not expected", "SPB star; flat at P/2 to ~8 mmag against a 0.13 mmag prediction."),
    "110": ("not expected", "Flat to 14 mmag at P/2 (Wolf-Rayet-like, noisy); prediction 0.6 mmag."),
    "074": ("not expected", "Flat at P/2 to 4 mmag; no m1, so no prediction; ASAS-3 and TESS short periods disagree."),
    "041": ("tension: too little ellipsoidal (Gaia only)",
            ("The data reach the prediction. For the cool supergiant (4080 K, M_G0 -5.5 after A_G = 4.5) the "
            "luminosity radius is 268 Rsun, filling 0.92 of its Roche lobe, and the tidal signal at "
            "P/2 = 372.5 d should be ~35 mmag (i = 58 deg). Gaia G/BP/RP see 4-5 mmag at P/2, minima at the "
            "conjunctions; but P/2 is within resolution of 1 yr, so even that may be a scanning systematic. "
            "Either the star is ~2x smaller than its luminosity radius (the 4.5 mag extinction makes that "
            "easy) or the masses are off. ZTF too noisy to check (limit 46 mmag).")),
    "099": ("not expected",
            ("G = 19.1, Gaia only (too faint for the rest). Flat to ~10 mmag at P/2; an M dwarf around a "
            "2.7 Msun dark companion at 101 d predicts ~2e-8 mag.")),
}  # fmt: skip


def main():
    d = pd.read_csv(OUT_CSV)
    key = d.label.str.replace("Gaia-BHOI-", "", regex=False)
    d["first_look"] = [
        FIRST_LOOK.get(k, "") if g == 2 else "" for k, g in zip(key, d.grade, strict=True)
    ]
    d["lc_verdict"] = [
        VERDICT.get(k, ("", ""))[0] if g == 2 else "" for k, g in zip(key, d.grade, strict=True)
    ]
    d["lc_reason"] = [
        VERDICT.get(k, ("", ""))[1] if g == 2 else "" for k, g in zip(key, d.grade, strict=True)
    ]
    missing = sorted(set(key[d.grade == 2]) - set(VERDICT))
    if missing:
        raise SystemExit(f"grade-2 rows without a verdict: {missing}")
    d.to_csv(OUT_CSV, index=False, float_format="%.5g")
    print(d[d.grade == 2].lc_verdict.value_counts().to_string())


if __name__ == "__main__":
    main()
