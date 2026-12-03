"""Gaia DR4 epoch astrometry for one source: read the DataLink VOTable, bin it per transit.

What the numbers are. Gaia measures each star mainly in one direction, along its scan ("AL").
Every time the star crosses the focal plane (a *transit*) up to 9 CCDs (AF1-AF9) each give one
AL position ``centroid_pos_al`` (mas) in a local tangent plane centred on (ra0, dec0), with an
error, a scan position angle ``scan_pos_angle`` (deg, 0 = scanning towards North, 90 = East)
and one AL parallax factor per transit. Times are TCB nanoseconds since J2010.0 at Gaia; adding
``obs_time_bary_corr`` gives barycentric time (DR4 data model, ``epoch_astrometry``).

The DR4 non-single-star (NSS) pipeline averages the CCDs of each transit into one point
("binning") and fits those. ``nss_epoch_flags`` (bulk bucket) records which transits and which
CCDs a published solution used; with it this module rebuilds exactly that input, following
``create_binned_epoch_astrometry_from_nss_flags`` and ``AstroTransitWeightedMean`` of the ESA
``nsstools-dr4`` package (gitlab.obspm.fr/gaia/nsstools-dr4, commit 4983d33, read not imported):
inverse-variance mean of the used CCD positions, error sqrt(1/sum w), weighted mean time,
circular weighted mean scan angle.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

GAIA_T0_JD = 2455197.5  # J2010.0 (TCB), origin of obs_time_tcb
NS_PER_DAY = 86400e9
T_REF_JD = GAIA_T0_JD + 7.5 * 365.25  # J2017.5, DR4 reference epoch (2457936.875)

ARRAY_COLS = ["obs_time_tcb", "scan_pos_angle", "centroid_pos_al", "centroid_pos_error_al",
              "used_by_agis_al", "ccd_proc_flags", "gates", "ipd_error_al"]  # fmt: skip


def _arr(v, n=10, dtype=float):
    """Masked VOTable array cell -> plain numpy array of length n (NaN / False where masked)."""
    if v is None or (np.ma.isMaskedArray(v) and v.size == 0):
        return np.full(n, np.nan if dtype is float else False)
    a = np.ma.asarray(v)
    if dtype is bool:
        return np.asarray(a.filled(False), bool)
    return np.asarray(a.astype(float).filled(np.nan), float)


def read_votable(path: Path) -> pd.DataFrame:
    """One row per transit; array columns become numpy arrays of length 10 (SM + AF1..AF9)."""
    from astropy.io.votable import parse_single_table

    t = parse_single_table(str(path)).to_table()
    rows = []
    for r in t:
        d = {"source_id": int(r["source_id"]), "transit_id": int(r["transit_id"]),
             "ra0": float(r["ra0"]), "dec0": float(r["dec0"]),
             "bary_corr_ns": float(np.ma.filled(r["obs_time_bary_corr"], np.nan)),
             "parallax_factor_al": float(np.ma.filled(r["parallax_factor_al"], np.nan)),
             "agis_source_excess_noise": float(r["agis_source_excess_noise"]),
             "blended": bool(r["blended"]), "multipeak": bool(r["multipeak"]),
             "g_mag": float(np.ma.filled(r["g_mag"], np.nan)), "g_class": int(r["g_class"]),
             "transit_acq_flags": int(r["transit_acq_flags"]),
             "transit_proc_flags": int(r["transit_proc_flags"])}  # fmt: skip
        for c in ARRAY_COLS:
            d[c] = _arr(r[c], dtype=bool if c == "used_by_agis_al" else float)
        rows.append(d)
    return pd.DataFrame(rows)


def per_ccd(tr: pd.DataFrame) -> pd.DataFrame:
    """Long table: one row per AF CCD measurement (SM, index 0, is never used by NSS)."""
    out = []
    for r in tr.itertuples():
        for k in range(1, 10):
            w = r.centroid_pos_al[k]
            if not np.isfinite(w):
                continue
            t_ns = r.obs_time_tcb[k] + (r.bary_corr_ns if np.isfinite(r.bary_corr_ns) else 0.0)
            out.append({"transit_id": r.transit_id, "ccd": k,
                        "t_jd": GAIA_T0_JD + t_ns / NS_PER_DAY, "w": w,
                        "sig": r.centroid_pos_error_al[k],
                        "psi": np.radians(r.scan_pos_angle[k]),
                        "fw": r.parallax_factor_al, "agis_used": bool(r.used_by_agis_al[k]),
                        "bary_ok": bool(np.isfinite(r.bary_corr_ns))})  # fmt: skip
    return pd.DataFrame(out)


def bin_transits(ccd: pd.DataFrame, flags: pd.DataFrame | None = None) -> pd.DataFrame:
    """Inverse-variance mean per transit. With ``flags`` (nss_epoch_flags rows of ONE solution)
    only the transits with al_used and the CCDs with al_ccd_used[k] are kept, as in the NSS fit.
    Returns t_jd, w, sig, psi, fw, n_ccd per transit, sorted by time."""
    c = ccd[np.isfinite(ccd.w) & np.isfinite(ccd.sig) & (ccd.sig > 0)].copy()
    if flags is not None:
        if flags.transit_id.duplicated().any():
            raise ValueError("flags list a transit twice: select one solution first")
        used = {int(r.transit_id): np.asarray(r.al_ccd_used, bool)
                for r in flags.itertuples() if r.al_used}  # fmt: skip
        keep = [
            int(t) in used and used[int(t)][k] for t, k in zip(c.transit_id, c.ccd, strict=True)
        ]
        c = c[np.asarray(keep, bool)]
    rows = []
    for tid, g in c.groupby("transit_id"):
        wt = 1.0 / g.sig.to_numpy() ** 2
        sw = wt.sum()
        rows.append({"transit_id": tid, "t_jd": np.sum(wt * g.t_jd) / sw,
                     "w": np.sum(wt * g.w) / sw, "sig": np.sqrt(1.0 / sw),
                     "psi": np.arctan2(np.sum(wt * np.sin(g.psi)), np.sum(wt * np.cos(g.psi))),
                     "fw": g.fw.iloc[0], "n_ccd": len(g)})  # fmt: skip
    return pd.DataFrame(rows).sort_values("t_jd").reset_index(drop=True)


def tuwe(ccd: pd.DataFrame, binned: pd.DataFrame) -> float:
    """Transit unit-weight error as in nsstools: MAD of CCD residuals about their transit mean,
    debiased by sqrt(n_ccd / (n_ccd - n_transit))."""
    m = ccd.merge(binned[["transit_id", "w"]], on="transit_id", suffixes=("", "_mean"))
    r = ((m.w - m.w_mean) / m.sig).to_numpy()
    n, nb = len(r), len(binned)
    f = np.sqrt(n / (n - nb)) if n > nb else 1.0
    return float(f * 1.4826 * np.median(np.abs(r - np.median(r))))
