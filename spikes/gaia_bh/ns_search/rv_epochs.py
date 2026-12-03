"""Gaia DR4 epoch RVs against the astrometric orbit: does the star move as much as it should?

For an ``Orbital`` (astrometry-only) solution the RVs played no part in the orbit, so this is an
independent test: with P, e, omega and T_peri fixed at the astrometric values, fit
v = gamma + A * shape(t) (``orbit.fit_amplitude``) and compare A with the K1 a *dark* companion
needs (``orbit.k1_from_astrometry``, own parallax bias). A luminous companion or a blend would
make the measured A smaller than predicted; a fake orbit would give A ~ 0. A sign flip is allowed
(astrometry cannot tell the ascending node), so |A| is compared. For joint astrometric + RV
solutions (AstroSpectroSB1) the same fit is shown but is not independent.

Epochs: ``Spectroscopy/RvsEpochParametersSingle`` from the open bucket (``bucket.cached_rows``,
tag ``ns_rv``), only ``rv_validity_flag`` true; errors get the 0.5 km/s floor used in
``evidence.py``, and the amplitude error is inflated by sqrt(chi2/dof) when the fit is poor.

Output: ``outputs/gaia_bh/ns_search/rv_epochs_test.parquet`` and a printed table.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/rv_epochs.py [--set s5]
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pandas as pd
from bucket import cached_rows
from common import OUT, T_PERI_ORIGIN_GAIA
from orbit import fit_amplitude, k1_from_astrometry

OUTD = OUT / "ns_search"
FLOOR = 0.5
COLS = ["source_id", "transit_id", "rv_validity_flag", "radial_velocity", "radial_velocity_error",
        "obs_time_rv"]  # fmt: skip


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="s5")
    a = ap.parse_args(argv)
    v = pd.read_parquet(OUTD / f"stage2_vetted_{a.set}.parquet")
    v = v[~v.in_bh_table & (v.gs_rv_nb_transits.fillna(0) >= 3)]
    ep = cached_rows("Spectroscopy/RvsEpochParametersSingle", v.source_id.tolist(), columns=COLS,
                     tag="ns_rv")  # fmt: skip
    ep = ep[ep.rv_validity_flag.fillna(False).astype(bool) & ep.radial_velocity.notna()]
    rows = []
    for r in v.itertuples():
        e = ep[ep.source_id == r.source_id]
        k_pred = float(k1_from_astrometry(r.semi_major_axis, r.parallax - r.plx_bias, r.period,
                                          r.inclination, r.eccentricity))  # fmt: skip
        rec = {"source_id": r.source_id, "solution_type": r.solution_type,
               "independent": r.solution_type == "Orbital", "n_rv": len(e), "k_pred": k_pred,
               "G": r.gs_phot_g_mean_mag, "period": r.period}  # fmt: skip
        if len(e) >= 3:
            f = fit_amplitude(e.obs_time_rv, e.radial_velocity,
                              np.hypot(e.radial_velocity_error, FLOOR), r.period,
                              r.t_periastron + T_PERI_ORIGIN_GAIA, r.eccentricity,
                              r.arg_periastron)  # fmt: skip
            dof = max(len(e) - 2, 1)
            f["A_err"] *= max(1.0, np.sqrt(f["chi2_orbit"] / dof))
            rec.update({f"rv_{k}": val for k, val in f.items() if k != "n"})
            rec["rv_span_d"] = float(np.ptp(e.obs_time_rv))
            rec["rv_med_err"] = float(e.radial_velocity_error.median())
            rec["A_over_kpred"] = abs(f["A"]) / k_pred
            rec["A_over_kpred_err"] = f["A_err"] / k_pred
            # how many sigma the measured |A| sits below the dark-companion prediction
            rec["sigma_below_pred"] = (k_pred - abs(f["A"])) / f["A_err"]
        rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_parquet(OUTD / "rv_epochs_test.parquet", index=False)
    pd.set_option("display.width", 220)
    cols = ["source_id", "solution_type", "G", "period", "n_rv", "rv_spread", "k_pred", "rv_A",
            "rv_A_err", "A_over_kpred", "sigma_below_pred", "rv_chi2_orbit", "rv_chi2_flat"]  # fmt: skip
    print(out.sort_values("sigma_below_pred")[[c for c in cols if c in out]].to_string())


if __name__ == "__main__":
    main()
