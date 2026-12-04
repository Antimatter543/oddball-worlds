"""Expected number of false survivors: companions lighter than 3 Msun measured above the cut.

Companions of 1-3 Msun are far more common than heavier ones, so a cut at m2 > 3 on a noisy mass
collects some lighter companions measured high (``ns_search/upscatter.py`` did the same at
1.4 Msun). Here, for every DR4 ``nss_masses`` row of a dark-able kind paired with its orbit:

* the mass function f and its log-width s_f from the catalogue errors (astrometric:
  s_f^2 = (3 sa0/a0)^2 + (3 splx/plx)^2 + (2 sP/P)^2; spectroscopic:
  s_f^2 = (3 sK/K)^2 + (sP/P)^2), the median m2 from f and DR4's m1, and its log-width
  s = s_f / (3 - 2 m2 / (m1 + m2)) (from differentiating m2^3 = f (m1 + m2)^2);
* treating each source with median m2 < 3 as having that true mass (crude, errs high, as in the
  NS search), the chance that its measured 16th percentile lands above 3 Msun.

Summed per kind of orbit and precision bin this is the expected number of up-scattered sources
in the start set. Multiplied by the share of start-set sources in the same bin that pass funnel
stages 1-3 (the light-centre and light tests treat an up-scattered companion exactly like a real
one, because they use the measured mass) it gives the expected number of false survivors.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/beyond/upscatter_bh.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import bcommon  # noqa: F401  (sets the import path)
import numpy as np
import pandas as pd
from amrf import m2_dark
from bcommon import NS, bey
from scipy.stats import norm
from start import PRIORITY

CUT = 3.0
BINS = [(0.0, 0.05), (0.05, 0.1), (0.1, 0.2), (0.2, 0.4), (0.4, 5.0)]
KIND = {"ASTROSPECTROSB1_M1": "spectro", "SB1_M1": "spectro", "ORBITAL_M1": "astro",
        "ORBITAL_SB1_M1": "astro", "ORBITAL_LIA_M1": "astro"}  # fmt: skip
TYPE = {"ASTROSPECTROSB1_M1": "AstroSpectroSB1", "SB1_M1": "SB1", "ORBITAL_M1": "Orbital",
        "ORBITAL_SB1_M1": "Orbital", "ORBITAL_LIA_M1": "Orbital"}  # fmt: skip


def log_width_f(kind, a0, sa0, plx, splx, per, sper, k, sk):
    if kind == "astro":
        return np.sqrt((3 * sa0 / a0) ** 2 + (3 * splx / plx) ** 2 + (2 * sper / per) ** 2)
    return np.sqrt((3 * sk / k) ** 2 + (sper / per) ** 2)


def m2_log_width(s_f, m1, m2):
    return s_f / (3 - 2 * m2 / (m1 + m2))


def prob_up(m2_true, s, cut=CUT):
    """P(measured 16th percentile > cut | true mass, log-normal width s)."""
    return norm.sf((np.log(cut) + s - np.log(m2_true)) / s)


def population() -> pd.DataFrame:
    m = pd.concat([pd.read_parquet(NS / f, columns=["source_id", "m1", "combination_method"])
                   for f in ("NssMasses.parquet", "NssMassesSupp.parquet")])  # fmt: skip
    m = m[m.combination_method.isin(PRIORITY)].drop_duplicates(["source_id", "combination_method"])
    cols = ["source_id", "solution_type", "semi_major_axis", "semi_major_axis_error", "parallax",
            "parallax_error", "period", "period_error", "semi_amplitude_primary",
            "semi_amplitude_primary_error", "eccentricity", "inclination"]  # fmt: skip
    o = pd.concat([pd.read_parquet(NS / f, columns=cols, filters=[
        ("solution_type", "in", ["SB1", "Orbital", "AstroSpectroSB1"])])
        for f in ("NssTwoBodyOrbit.parquet", "NssTwoBodyOrbitSupp.parquet")])  # fmt: skip
    o = o.drop_duplicates(["source_id", "solution_type"])
    m["solution_type"] = m.combination_method.map(TYPE)
    d = m.merge(o, on=["source_id", "solution_type"], how="inner")
    d["kind"] = d.combination_method.map(KIND)
    astro = d.kind == "astro"
    plx = d.parallax + 0.058
    f_ast = (d.semi_major_axis / plx) ** 3 / (d.period / 365.25) ** 2
    sini3 = np.where(d.solution_type == "AstroSpectroSB1",
                     np.abs(np.sin(np.radians(d.inclination))) ** 3, 1.0)  # fmt: skip
    f_sp = 1.0361e-7 * (1 - d.eccentricity**2) ** 1.5 * d.semi_amplitude_primary**3 * d.period
    d["f"] = np.where(astro, f_ast, f_sp / np.maximum(sini3, 1e-3))
    d["s_f"] = np.where(astro, log_width_f("astro", d.semi_major_axis, d.semi_major_axis_error,
                                           plx, d.parallax_error, d.period, d.period_error, 0, 0),
                        log_width_f("spectro", 0, 0, 0, 0, d.period, d.period_error,
                                    d.semi_amplitude_primary, d.semi_amplitude_primary_error))  # fmt: skip
    d = d[np.isfinite(d.f) & (d.f > 0) & np.isfinite(d.s_f) & (d.s_f > 0) & (d.m1 > 0)]
    d["m2_med"] = m2_dark(d.f.to_numpy(), d.m1.to_numpy())
    d["s"] = m2_log_width(d.s_f, d.m1, d.m2_med)
    d["m2_p16_approx"] = d.m2_med * np.exp(-d.s)
    return d


def main():
    d = population()
    fun = pd.read_parquet(bey("funnel.parquet"))
    st = fun[(fun.set == "start") & (fun.stage_out > 0)][["source_id", "combination_method",
                                                         "stage_out"]]  # fmt: skip
    st = st.merge(d[["source_id", "combination_method", "s"]], how="left",
                  on=["source_id", "combination_method"])  # fmt: skip
    rows = []
    for meth in PRIORITY:
        x = d[d.combination_method == meth]
        lo = x[(x.m2_med < CUT) & (x.m2_med > 0.3)]
        p = prob_up(lo.m2_med, lo.s)
        for a, b in BINS:
            mb = (lo.s >= a) & (lo.s < b)
            sb = st[(st.combination_method == meth) & (st.s >= a) & (st.s < b)]
            frac = (sb.stage_out == 4).mean() if len(sb) else np.nan
            exp_up = float(p[mb].sum())
            rows.append({"method": meth, "s_lo": a, "s_hi": b,
                         "observed_p16_gt_3": int(((x.m2_p16_approx > CUT) & (x.s >= a)
                                                   & (x.s < b)).sum()),
                         "expected_upscattered": exp_up, "start_in_bin": len(sb),
                         "start_pass_s1_s3": int((sb.stage_out == 4).sum()),
                         "pass_fraction": frac,
                         "expected_false_survivors": exp_up * (frac if np.isfinite(frac) else 0)})  # fmt: skip
    t = pd.DataFrame(rows)
    tot = {"expected_false_survivors": float(t.expected_false_survivors.sum()),
           "expected_upscattered": float(t.expected_upscattered.sum()),
           "observed_p16_gt_3": int(t.observed_p16_gt_3.sum()),
           "survivors_matched_to_population": int((st.stage_out == 4).sum())}  # fmt: skip
    t.to_csv(bey("upscatter_bh.csv"), index=False)
    bey("upscatter_bh.json").write_text(json.dumps({"total": tot, "rows": rows}, indent=1,
                                                   default=float))  # fmt: skip
    pd.set_option("display.width", 200)
    print(t.round(3).to_string(index=False))
    print(json.dumps(tot, indent=1))


if __name__ == "__main__":
    main()
