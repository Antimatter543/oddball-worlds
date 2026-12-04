"""Gaia DR3 rows for every start-set and control source, from the AIP Gaia TAP mirror.

Why DR3 and not DR4's ``gaia_source``: a DR4 ``GaiaSource`` range read from the open bucket costs
~30 MB of transfer per source (``subsets/GaiaSource__ns_s5.json``: 4.3 GB for 129 sources), so
~2,750 sources would be ~80 GB, ten times this search's budget. DR3 has what the catalogue stage
needs (photometry, extinction, parallax for SB1-only sources, RUWE, the epoch-RV amplitude,
variability class, GSP-Spec metallicity) for the same stars: DR4 keeps most DR3 source ids
(checked: 196 of 200 Orbital sources found by id, positions agree to median 6 mas). DR4
``gaia_source`` is range-read later for the few stage-3 survivors only.

Queries (anonymous async ADQL, ids only, 400 ids per job, ``dr3_nss.query``):
* ``gaiadr3.gaia_source``: astrometry, photometry, RV summary, GSP-Phot.
* ``gaiadr3.astrophysical_parameters``: extinction bounds, radius, FLAME, GSP-Spec [M/H].
* ``gaiadr3.vari_classifier_result``: best variability class.
* ``gaiadr3.nss_two_body_orbit``: DR3 orbit (does the period agree across releases?).

Cached under ``<data>/gaia_dr4/beyond/dr3_<table>.parquet`` with a provenance JSON.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/beyond/dr3_fetch.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd
from bcommon import bey
from dr3_nss import TAP, query

TABLES = {
    "gaia_source": "source_id, ra, dec, l, b, parallax, parallax_error, pmra, pmdec, ruwe, "
    "astrometric_excess_noise, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, "
    "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, phot_variable_flag, "
    "phot_bp_rp_excess_factor, radial_velocity, radial_velocity_error, rv_nb_transits, "
    "rv_amplitude_robust, rv_chisq_pvalue, rv_renormalised_gof, grvs_mag, "
    "rv_expected_sig_to_noise, teff_gspphot, logg_gspphot, mh_gspphot, ag_gspphot, "
    "ebpminrp_gspphot, distance_gspphot, non_single_star",
    "astrophysical_parameters": "source_id, ag_gspphot_lower, ag_gspphot_upper, "
    "ebpminrp_gspphot_upper, radius_gspphot, radius_gspphot_lower, radius_gspphot_upper, "
    "teff_gspspec, logg_gspspec, mh_gspspec, mh_gspspec_lower, mh_gspspec_upper, flags_gspspec, "
    "lum_flame, radius_flame, mass_flame, evolstage_flame, spectraltype_esphs, teff_esphs, "
    "classprob_dsc_combmod_whitedwarf, classprob_dsc_combmod_binarystar",
    "vari_classifier_result": "source_id, best_class_name, best_class_score",
    "nss_two_body_orbit": "source_id, nss_solution_type, period, period_error, eccentricity, "
    "significance, semi_amplitude_primary, semi_amplitude_primary_error, goodness_of_fit",
}
CHUNK = 400


def fetch(table: str, cols: str, ids: list[int], log=print) -> tuple[pd.DataFrame, dict]:
    parts, fails = [], []
    for i in range(0, len(ids), CHUNK):
        chunk = ids[i : i + CHUNK]
        q = f"SELECT {cols} FROM gaiadr3.{table} WHERE source_id IN ({', '.join(map(str, chunk))})"
        for attempt in range(4):
            try:
                parts.append(query(q, wait_s=600))
                break
            except Exception as e:  # noqa: BLE001 - logged and retried, then recorded
                log(f"  {table} chunk {i}: {type(e).__name__}: {str(e)[:120]}")
                if attempt == 3:
                    fails.append(i)
                time.sleep(30 * (attempt + 1))
        log(f"  {table}: {min(i + CHUNK, len(ids))}/{len(ids)}", flush=True)
    df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    prov = {"utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"), "service": TAP,
            "table": f"gaiadr3.{table}", "n_ids": len(ids), "rows": len(df),
            "failed_chunks": fails}  # fmt: skip
    return df, prov


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--refresh", action="store_true")
    a = ap.parse_args(argv)
    ids = sorted(pd.read_parquet(bey("stage0.parquet"), columns=["source_id"]).source_id.unique())
    for t, cols in TABLES.items():
        if a.only and t not in a.only:
            continue
        fp = bey(f"dr3_{t}.parquet")
        if fp.exists() and not a.refresh:
            print(f"{t}: cached ({len(pd.read_parquet(fp))} rows)")
            continue
        df, prov = fetch(t, cols, [int(i) for i in ids], log=lambda *x, **k: print(*x, flush=True))
        df.to_parquet(fp, index=False)
        bey(f"dr3_{t}.json").write_text(json.dumps(prov, indent=1))
        print(json.dumps(prov))


if __name__ == "__main__":
    main()
