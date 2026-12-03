"""Fetch the Gaia DR4 rows for the 126 black-hole-table sources from the open bulk bucket.

Only the row groups that hold these sources are read (HTTP Range requests, ``bucket.py``); the
subsets are cached under ``<data>/gaia_dr4/subsets/`` with a provenance JSON each.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/fetch_dr4.py
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "src"))

from bucket import BYTES, cached_rows  # noqa: E402
from common import bh_table  # noqa: E402

PRODUCTS = {
    "GaiaSource": ["source_id", "ref_epoch", "ra", "dec", "parallax", "parallax_error", "pmra",
                   "pmdec", "ruwe", "astrometric_excess_noise", "ipd_frac_multi_peak",
                   "ipd_gof_harmonic_amplitude", "phot_g_mean_mag", "bp_rp", "radial_velocity",
                   "radial_velocity_error", "rv_nb_transits", "rv_expected_sig_to_noise",
                   "rv_renormalised_gof", "rv_single_outlier_probability", "has_systemic_rv",
                   "rv_assumed_sb2", "fraction_double_lined", "fraction_emission_lines", "vbroad",
                   "grvs_mag", "phot_variable_flag", "phot_variable_best_class", "teff", "logg",
                   "mh", "ag", "ebpminrp", "l", "b", "blended"],
    "Spectroscopy/RvsEpochParametersSingle": [
        "source_id", "transit_id", "rv_validity_flag", "rv_invalid_reason", "radial_velocity",
        "radial_velocity_error", "obs_time_rv", "rv_outlier_probability", "rv_assumed_sb2",
        "emission_lines"],
    "Variability/VariRadVelStatistics": None,
    "Spectroscopy/RvsTwoBodyOrbit": None,
    "Variability/VariCompactCompanion": ["source_id", "period", "period_error",
                                         "mod_min_mass_ratio", "mod_min_mass_ratio_three_sigma",
                                         "alpha"],
    "Variability/VariClassifierResult": ["source_id", "classifier_name",
                                         "classifier_best_class_name",
                                         "classifier_best_class_prob"],
    "Variability/VariSummary": ["source_id", "num_selected_g_fov", "time_duration_g_fov",
                                "std_dev_mag_g_fov", "range_mag_g_fov", "trimmed_range_mag_g_fov",
                                "abbe_mag_g_fov", "std_dev_over_rms_err_mag_g_fov",
                                "in_vari_classifier_result", "in_vari_eclipsing_binary",
                                "in_vari_compact_companion", "in_vari_long_period_variable",
                                "in_vari_rotation_modulation"],
    "Variability/VariEclipsingBinary": ["source_id", "frequency", "model_type",
                                        "derived_primary_ecl_depth", "global_ranking"],
    "Non-single_stars/NssTwoBodyOrbit": ["source_id", "solution_type", "period", "eccentricity",
                                         "significance", "semi_amplitude_primary",
                                         "center_of_mass_velocity", "rv_n_good_obs_primary",
                                         "mass_function", "bootstrap_probability"],
    "Non-single_stars/NssMasses": ["source_id", "m1", "m1_lower", "m1_upper", "m2", "m2_lower",
                                   "m2_upper", "fluxratio_upper", "combination_method", "m1_ref",
                                   "flag"],
}  # fmt: skip


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", help="subset of product names")
    a = ap.parse_args(argv)
    ids = bh_table().source_id.tolist()
    for prod, cols in PRODUCTS.items():
        if a.only and prod.split("/")[-1] not in a.only:
            continue
        t0, b0 = time.time(), BYTES["n"]
        df = cached_rows(prod, ids, columns=cols, tag="bh126")
        print(f"{prod}: {len(df)} rows, {df.source_id.nunique() if len(df) else 0} sources, "
              f"{(BYTES['n'] - b0) / 1e6:.0f} MB, {time.time() - t0:.0f} s", flush=True)  # fmt: skip


if __name__ == "__main__":
    main()
