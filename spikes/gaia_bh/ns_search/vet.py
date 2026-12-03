"""Stage 2: vet the stage-1 survivors with DR4 photometry, image flags, scan-angle tests and RVs.

For each source (inputs from ``select_dark.py`` and ``fetch_stage2.py``):

* **mass again, with its own parallax bias** (``tentative_parallax_bias`` from gaia_source).
* **colour-magnitude position**: absolute G, dereddened with gaia_source ``ag`` / ``ebpminrp``
  where given (else none; flagged), against Mamajek's mean dwarf sequence at that colour.
  ``dG_ms`` > 0 means fainter than the mean dwarf. Main sequence: -1.0 <= dG_ms <= +1.0 (an equal
  twin is 0.75 mag brighter; metal-poor dwarfs are fainter).
* **light tests**: share of the system's G light that one main-sequence star of m2 (16th
  percentile), or two of half that mass, would give (``photometry.ms_light_fraction``).
* **image / blend flags**: RUWE (with an orbit, RUWE is the single-star fit and is expected to be
  high: not used as a cut), ``ipd_frac_multi_peak``, ``ipd_gof_harmonic_amplitude``,
  ``ipd_frac_odd_win``, ``blended``, number of sources in the environment analysis.
* **scan-angle test** (DR4 BH paper Sect. 2.1): ``astro_scanangle_ampl35_over_error`` > 5 with
  P < 1 yr is a fail; > 5 at any period is a warning.
* **Gaia RV scatter vs the orbit**: the epoch-RV scatter recovered from ``radial_velocity_error``
  (DR3/DR4 convention: error of the median ~ sqrt(pi / 2N) * scatter, with a 0.11 km/s floor)
  against the RMS swing the astrometric orbit predicts for a dark companion. Only for Orbital
  solutions; AstroSpectroSB1 / LIA orbits used the RVs already.

Output: ``outputs/gaia_bh/ns_search/stage2_vetted.parquet`` and a printed table.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/ns_search/vet.py [--set s5]
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import numpy as np
import pandas as pd
from common import OUT, SUB
from orbit import k1_from_astrometry
from photometry import ms_by_colour, ms_light_fraction
from select_dark import mc_masses

OUTD = OUT / "ns_search"
RV_FLOOR = 0.11  # km/s, constant term in the Gaia DR3/DR4 RV error model (bright stars)


def load(tag: str) -> pd.DataFrame:
    s4 = pd.read_parquet(OUTD / "stage1_s4.parquet")
    d = s4 if tag == "s4" else s4[s4.pass_quality]
    gs = (
        pd.read_parquet(SUB / f"GaiaSource__ns_{tag}.parquet")
        .add_prefix("gs_")
        .rename(columns={"gs_source_id": "source_id"})
    )
    ss = (
        pd.read_parquet(SUB / f"SpuriousSignal__ns_{tag}.parquet")
        .add_prefix("ss_")
        .rename(columns={"ss_source_id": "source_id"})
    )
    d = d.merge(gs, on="source_id", how="left").merge(ss, on="source_id", how="left")
    env_fp = SUB / f"GaiaSourceEnvironment__ns_{tag}.parquet"
    if env_fp.exists():
        env = pd.read_parquet(env_fp)
        keep = [c for c in env.columns if c.startswith("sea_")] + ["source_id"]
        d = d.merge(env[keep], on="source_id", how="left")
    return d


def cmd(d: pd.DataFrame) -> pd.DataFrame:
    plx = d.parallax - d.plx_bias
    ag = d.gs_ag.fillna(0.0)
    ebr = d.gs_ebpminrp.fillna(0.0)
    d["ext_from_gspphot"] = d.gs_ag.notna()
    d["abs_g0"] = d.gs_phot_g_mean_mag + 5 * np.log10(plx) - 10 - ag
    d["abs_g_sys"] = d.gs_phot_g_mean_mag + 5 * np.log10(plx) - 10 - ag
    d["bp_rp0"] = d.gs_bp_rp - ebr
    ms = [ms_by_colour(c) for c in d.bp_rp0]
    d["ms_abs_g_at_colour"] = [m["MG"] for m in ms]
    d["ms_mass_at_colour"] = [m["Msun"] for m in ms]
    d["dG_ms"] = d.abs_g0 - d.ms_abs_g_at_colour
    d["cmd_class"] = np.select(
        [d.dG_ms.isna(), d.dG_ms < -1.0, d.dG_ms > 1.0], ["no colour", "above MS", "below MS"],
        "main sequence")  # fmt: skip
    return d


def light(d: pd.DataFrame) -> pd.DataFrame:
    d["ms1_light_frac"] = [ms_light_fraction(m, g, 1) if np.isfinite(m) and np.isfinite(g)
                           else np.nan for m, g in zip(d.m2_mc_p16, d.abs_g_sys, strict=True)]  # fmt: skip
    d["ms2_light_frac"] = [ms_light_fraction(m, g, 2) if np.isfinite(m) and np.isfinite(g)
                           else np.nan for m, g in zip(d.m2_mc_p16, d.abs_g_sys, strict=True)]  # fmt: skip
    return d


def rv(d: pd.DataFrame) -> pd.DataFrame:
    n = d.gs_rv_nb_transits
    err = d.gs_radial_velocity_error
    d["rv_scatter_obs"] = np.sqrt(np.clip(err**2 - RV_FLOOR**2, 0, None) * 2 * n / np.pi)
    k = k1_from_astrometry(d.semi_major_axis, d.parallax - d.plx_bias, d.period, d.inclination,
                           d.eccentricity)  # fmt: skip
    d["k1_pred"] = k
    d["rv_rms_pred"] = k * rv_rms_factor(d.eccentricity, d.arg_periastron)
    d["rv_scatter_ratio"] = d.rv_scatter_obs / d.rv_rms_pred
    d.loc[n.fillna(0) < 4, "rv_scatter_ratio"] = np.nan
    # a source with a DR4 spectroscopic orbit: compare that K directly instead
    d["k_spec_over_pred"] = d.semi_amplitude_primary / d.k1_pred
    d.loc[d.solution_type.str.contains("SB1", na=False), "rv_scatter_ratio"] = np.nan
    return d


def rv_rms_factor(ecc, omega_deg, n=2000):
    """Time-averaged RMS of cos(nu + omega) + e cos(omega) (RV curve / K) about its mean.
    1/sqrt(2) for a circular orbit; smaller for eccentric ones (the star spends most of the orbit
    near apastron, where the velocity barely changes)."""
    from orbit import rv_shape

    ecc = np.atleast_1d(np.asarray(ecc, float))
    om = np.atleast_1d(np.asarray(omega_deg, float))
    t = np.linspace(0, 1, n, endpoint=False)
    out = np.full(ecc.shape, np.nan)
    for i, (e, w) in enumerate(zip(ecc, om, strict=True)):
        if np.isfinite(e) and np.isfinite(w) and 0 <= e < 1:
            out[i] = rv_shape(t, 1.0, 0.0, e, w).std()
    return out


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--set", choices=["s4", "s5"], default="s5")
    a = ap.parse_args(argv)
    d = load(a.set)
    d["plx_bias"] = d.gs_tentative_parallax_bias
    base = [
        c for c in d.columns if not c.startswith(("m2_mc", "fm_mc", "frac_m2", "amrf", "mc_ok"))
    ]
    d = mc_masses(d[base], plx_bias=-0.058)  # each source's own bias where gaia_source has it
    d = rv(light(cmd(d)))
    d["scan_fail"] = (d.ss_astro_scanangle_ampl35_over_error > 5) & (d.period < 365.25)
    d["scan_warn"] = d.ss_astro_scanangle_ampl35_over_error > 5
    d["ipd_warn"] = (
        (d.gs_ipd_frac_multi_peak > 10)
        | (d.gs_ipd_gof_harmonic_amplitude > 0.1)
        | (d.gs_ipd_frac_odd_win > 10)
    )
    d.to_parquet(OUTD / f"stage2_vetted_{a.set}.parquet", index=False)
    pd.set_option("display.width", 250)
    cols = ["source_id", "bh_label", "lit_lists", "solution_type", "gs_phot_g_mean_mag", "bp_rp0",
            "dG_ms", "cmd_class", "period", "significance", "m1", "m2_mc_p16", "m2_mc_p50",
            "ms1_light_frac", "ss_astro_scanangle_ampl35_over_error", "gs_ipd_frac_multi_peak",
            "rv_scatter_ratio"]  # fmt: skip
    print(d.cmd_class.value_counts().to_string())
    print(d.sort_values("m2_mc_p16", ascending=False)[cols].to_string(max_rows=80))


if __name__ == "__main__":
    main()
