"""Stage 2 inputs: DR4 rows for the stage-1 survivors (photometry, image flags, scan-angle tests).

Range reads from the open bucket (``bucket.cached_rows``; cached under
``<data>/gaia_dr4/subsets/<Product>__ns_<tag>.parquet`` with a provenance JSON each):

* ``gaia_source``: photometry, extinction, parallax bias, RUWE / IPD image-shape flags, RVs.
* ``spurious_signal``: the scan-angle harmonic test the DR4 BH paper cuts on
  (``astro_scanangle_ampl35_over_error``) and the circular-orbit periodogram.
* ``gaia_source_environment``: number of sources found in Gaia's environment analysis.

Which sources: the stage-1 survivors after the orbit-quality cuts (``--set s5``, default) or all
step-4 survivors (``--set s4``), plus the tracked literature / BH-table ids in those sets.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/ns_search/fetch_stage2.py [--set s4]
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import pandas as pd
from bucket import BYTES, cached_rows
from common import OUT

OUTD = OUT / "ns_search"
PRODUCTS = {
    "GaiaSource": ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec",
                   "tentative_parallax_bias", "ruwe", "astrometric_excess_noise",
                   "visibility_periods_used", "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak",
                   "ipd_frac_odd_win", "blended", "phot_g_mean_mag", "phot_bp_mean_mag",
                   "phot_rp_mean_mag", "bp_rp", "phot_g_mean_flux_over_error",
                   "phot_variable_flag", "radial_velocity", "radial_velocity_error",
                   "rv_nb_transits", "rv_renormalised_gof", "rv_expected_sig_to_noise",
                   "fraction_double_lined", "vbroad", "teff", "logg", "mh", "ag", "ebpminrp",
                   "distance_gspphot", "l", "b", "classprob_dsc_combmod_star"],
    "SpuriousSignal": ["source_id", "astro_n_obs", "astro_circ_freq", "astro_circ_freq_fap",
                       "astro_circ_scanangle_freq_offset", "astro_scanangle_ampl35",
                       "astro_scanangle_ampl35_over_error", "astro_scanangle_sig35",
                       "phot_g_scanangle_ampl24_over_error"],
    "Source_environment/GaiaSourceEnvironment": None,
    # DR4 line-integral RV orbits (Bashi et al., arXiv:2612.02782); added 2026-12-04
    "Spectroscopy/RvsTwoBodyOrbit": None,
}  # fmt: skip


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--set", choices=["s4", "s5"], default="s5")
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    s4 = pd.read_parquet(OUTD / "stage1_s4.parquet")
    ids = (s4 if a.set == "s4" else s4[s4.pass_quality]).source_id.unique().tolist()
    print(f"{len(ids)} sources ({a.set})")
    for prod, cols in PRODUCTS.items():
        if a.only and prod.split("/")[-1] not in a.only:
            continue
        t0, b0 = time.time(), BYTES["n"]
        df = cached_rows(prod, ids, columns=cols, tag=f"ns_{a.set}")
        print(f"{prod}: {len(df)} rows, {(BYTES['n'] - b0) / 1e6:.0f} MB, "
              f"{time.time() - t0:.0f} s", flush=True)  # fmt: skip


if __name__ == "__main__":
    main()
