"""Assemble the per-source evidence table for the 126 sources of Gaia DR4 ``bh_two_body_orbit``.

Inputs (all cached under ``<data>/gaia_dr4/``): the table itself, the DR4 subsets from
``fetch_dr4.py``, the VizieR answers from ``xmatch.py`` and SIMBAD from ``simbad.py``.
Output: ``results/gaia_bh/gaia_bh_evidence.csv`` (one row per source) and, kept out of git,
``outputs/gaia_bh/rv_epochs.parquet`` (every radial velocity used, with its orbital phase).

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/evidence.py
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np
import pandas as pd
import photometry as ph
from common import CACHE, GAIA_T0_JD, OUT, RESULTS, SUB, T_PERI_ORIGIN_GAIA, bh_table
from orbit import fit_amplitude, k1_from_astrometry, orbital_phase, rv_shape
from xmatch import XCATS, load

from oddball.gallery.research import wise_summary

C_KMS = 299792.458
PLX_ZP_SYS = 0.007  # mas, systematic on the parallax bias (DR4 BH paper, Sect. 2.1)
# extra error floors added in quadrature (km/s): survey zero points / underestimated errors
FLOOR = {"gaia": 0.5, "apogee": 0.3, "lamost_mrs": 1.0, "lamost_lrs": 5.0, "rave": 2.0,
         "galah": 0.5}  # fmt: skip
RNG = np.random.default_rng(42)


def sub(name):
    p = SUB / f"{name}__bh126.parquet"
    return pd.read_parquet(p) if p.exists() else pd.DataFrame(columns=["source_id"])


def k_ast_mc(r, n=4000):
    """K1 implied by the photocentre orbit (dark companion), parallax-bias corrected; MC median and
    16/84 percentiles from the quoted errors (correlations ignored)."""
    if not np.isfinite(r.semi_major_axis) or not np.isfinite(r.inclination):
        return np.nan, np.nan, np.nan
    plx0 = r.parallax - r.tentative_parallax_bias
    a0 = RNG.normal(r.semi_major_axis, r.semi_major_axis_error, n)
    plx = RNG.normal(plx0, np.hypot(r.parallax_error, PLX_ZP_SYS), n)
    inc = RNG.normal(r.inclination, np.nan_to_num(r.inclination_error), n)
    ecc = np.clip(RNG.normal(r.eccentricity, np.nan_to_num(r.eccentricity_error), n), 0, 0.995)
    k = k1_from_astrometry(a0, plx, r.period, inc, ecc)
    k = np.abs(k[plx > 0])
    best = float(k1_from_astrometry(r.semi_major_axis, plx0, r.period, r.inclination,
                                    r.eccentricity))  # fmt: skip
    return abs(best), float(np.percentile(k, 16)), float(np.percentile(k, 84))


def mjd_to_gaia(mjd):
    return mjd + 2400000.5 - GAIA_T0_JD


def external_rvs() -> pd.DataFrame:
    """Every ground-survey epoch RV within the match radius, as (source_id, t, rv, err, survey)."""
    rows = []

    def take(key, t, rv, err, d):
        rm = XCATS[key][3]
        ok = (d.sep_arcsec <= rm) & np.isfinite(t) & np.isfinite(rv)
        rows.append(pd.DataFrame({"source_id": d.source_id[ok].astype("int64"), "t": t[ok],
                                  "rv": rv[ok], "err": err[ok], "survey": key,
                                  "sep_arcsec": d.sep_arcsec[ok]}))  # fmt: skip

    d = load("apogee_vis")
    if d is not None and len(d):
        t = pd.to_numeric(d.JD, errors="coerce") - GAIA_T0_JD
        take("apogee", t, pd.to_numeric(d.VHelio, errors="coerce"),
             pd.to_numeric(d.e_RV, errors="coerce").fillna(0.5), d)  # fmt: skip
    d = load("lamost_mrs")
    if d is not None and len(d):
        rv = pd.to_numeric(d.RVbr1, errors="coerce").fillna(
            pd.to_numeric(d.RVlasp1, errors="coerce")
        )
        er = pd.to_numeric(d.e_RVbr1, errors="coerce").fillna(
            pd.to_numeric(d.e_RVlasp1, errors="coerce")
        )
        take(
            "lamost_mrs", mjd_to_gaia(pd.to_numeric(d.MJD, errors="coerce")), rv, er.fillna(2.0), d
        )
    d = load("lamost_lrs")
    if d is not None and len(d):
        z, ez = pd.to_numeric(d.z, errors="coerce"), pd.to_numeric(d.e_z, errors="coerce")
        star = d.Class.astype(str).str.upper().str.startswith("STAR")
        take("lamost_lrs", mjd_to_gaia(pd.to_numeric(d.MJD, errors="coerce")).where(star), z * C_KMS,
             (ez * C_KMS).fillna(10.0), d)  # fmt: skip
    d = load("rave")
    if d is not None and len(d):
        t = pd.to_datetime(d["Obs.date"].astype(str), errors="coerce")
        # date only: take local midnight at Siding Spring (~14 UT); good to ~0.5 d
        jd = t.map(lambda x: x.to_julian_date() if pd.notna(x) else np.nan) + 0.6
        take("rave", jd - GAIA_T0_JD, pd.to_numeric(d.HRV, errors="coerce"),
             pd.to_numeric(d.e_HRV, errors="coerce").fillna(2.0), d)  # fmt: skip
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def multi_fit(t, v, s, survey, r):
    """fit_amplitude with one velocity offset per survey (zero points differ by ~km/s)."""

    f = rv_shape(t, r.period, r.t_periastron + T_PERI_ORIGIN_GAIA, r.eccentricity,
                 r.arg_periastron)  # fmt: skip
    groups = pd.Index(sorted(set(survey)))
    x = np.zeros((len(t), len(groups) + 1))
    for j, g in enumerate(groups):
        x[np.asarray(survey) == g, j] = 1.0
    x[:, -1] = f
    w = 1 / np.asarray(s) ** 2
    xtw = x.T * w
    cov = np.linalg.pinv(xtw @ x)
    beta = cov @ (xtw @ v)
    chi2o = float(np.sum(w * (v - x @ beta) ** 2))
    b0 = np.linalg.pinv(xtw[:-1] @ x[:, :-1]) @ (xtw[:-1] @ v)
    chi2f = float(np.sum(w * (v - x[:, :-1] @ b0) ** 2))
    # spread within surveys that have >= 2 epochs (a lone epoch only fixes its own offset)
    spread = max([np.ptp(f[np.asarray(survey) == g]) for g in groups] + [0.0])
    return {"A": float(beta[-1]), "A_err": float(np.sqrt(cov[-1, -1])), "chi2_orbit": chi2o,
            "chi2_flat": chi2f, "n": len(t), "spread": float(spread)}  # fmt: skip


def nearest(key, sid, cols, rm=None):
    d = load(key)
    if d is None:
        return None, "not queried"
    rm = XCATS[key][3] if rm is None else rm
    m = d[(d.source_id == sid) & (d.sep_arcsec <= rm)].sort_values("sep_arcsec")
    if not len(m):
        return None, "none"
    return m.iloc[0], "hit"


def build() -> pd.DataFrame:
    bh = bh_table()
    gs = sub("GaiaSource").set_index("source_id")
    ep = sub("RvsEpochParametersSingle")
    ep = ep[ep.rv_validity_flag.fillna(False).astype(bool) & ep.radial_velocity.notna()]
    vcr = sub("VariClassifierResult")
    vs = sub("VariSummary").set_index("source_id")
    veb = sub("VariEclipsingBinary")
    vcc = sub("VariCompactCompanion")
    nss = sub("NssTwoBodyOrbit")
    ext = external_rvs()
    sb = pd.read_parquet(CACHE / "simbad_basic.parquet")
    sot = pd.read_parquet(CACHE / "simbad_otypes.parquet")
    dr3 = {k: load(k) for k in ("dr3_nss_orb", "dr3_nss_asb1", "dr3_nss_sb1", "dr3_nss_alt")}
    galex_fields = load("galex_fields")
    galex_area = load("galex_area")
    xmm_obs = load("xmm_obs")
    epochs_out = []
    rows = []
    for r in bh.itertuples(index=False):
        sid = int(r.source_id)
        g = gs.loc[sid] if sid in gs.index else None
        plx0 = r.parallax - r.tentative_parallax_bias
        o = {"source_id": sid, "label": r.label, "grade": r.confidence_level, "group": r.group,
             "refute_reason": r.refute_reason, "solution_type": r.solution_type, "notes": r.notes,
             "ra": r.ra, "dec": r.dec, "l": g.l if g is not None else np.nan,
             "b": g.b if g is not None else np.nan, "G": r.phot_g_mean_mag,
             "bp_rp0": r.bp_rp_dereddened, "A_G": r.ag, "M_G0": r.abs_g_mag_dereddened,
             "dist_pc": 1000 / plx0 if plx0 > 0 else np.nan, "ruwe": g.ruwe if g is not None else np.nan,
             "P_d": r.period, "ecc": r.eccentricity, "incl_deg": r.inclination,
             "a0_mas": r.semi_major_axis, "a0_snr": r.semi_major_axis / r.semi_major_axis_error,
             "m1": r.m1, "m1_lo": r.m1_lower, "m1_hi": r.m1_upper, "m2": r.m2,
             "m2_lo": r.m2_lower, "m2_hi": r.m2_upper, "m1_ref": r.m1_ref,
             "m2lo_over_m1": r.m2_lower / r.m1 if r.m1 else np.nan,
             "fluxratio_upper": r.fluxratio_upper, "K_table": r.semi_amplitude_primary}  # fmt: skip
        k, klo, khi = k_ast_mc(r)
        o.update({"K_ast": k, "K_ast_lo": klo, "K_ast_hi": khi})
        # --- Gaia epoch RVs -------------------------------------------------------------------
        e = ep[ep.source_id == sid]
        o["gaia_rv_n"] = len(e)
        o["gaia_rv_independent"] = r.solution_type == "Orbital"
        tp = r.t_periastron + T_PERI_ORIGIN_GAIA
        if len(e):
            epochs_out.append(pd.DataFrame({"source_id": sid, "t": e.obs_time_rv.to_numpy(),
                                            "rv": e.radial_velocity.to_numpy(),
                                            "err": e.radial_velocity_error.to_numpy(),
                                            "survey": "gaia"}))  # fmt: skip
        if len(e) >= 3:
            f = fit_amplitude(e.obs_time_rv, e.radial_velocity,
                              np.hypot(e.radial_velocity_error, FLOOR["gaia"]), r.period, tp,
                              r.eccentricity, r.arg_periastron)  # fmt: skip
            # extra scatter (pulsating giants, underestimated errors): inflate the amplitude error
            dof = max(len(e) - 2, 1)
            f["A_err"] *= max(1.0, np.sqrt(f["chi2_orbit"] / dof))
            o.update({f"gaia_rv_{k_}": v for k_, v in f.items() if k_ != "n"})
            o["gaia_rv_std"] = float(e.radial_velocity.std())
            o["gaia_rv_med_err"] = float(e.radial_velocity_error.median())
            o["gaia_rv_span_d"] = float(np.ptp(e.obs_time_rv))
        # --- ground-survey RVs ----------------------------------------------------------------
        x = ext[ext.source_id == sid] if len(ext) else ext
        o["ext_rv_n"] = len(x)
        o["ext_rv_surveys"] = (
            ";".join(f"{s_}:{n_}" for s_, n_ in x.survey.value_counts().items()) if len(x) else ""
        )
        if len(x):
            epochs_out.append(x.drop(columns=["sep_arcsec"]).assign(source_id=sid))
            o["ext_rv_span_d"] = float(np.ptp(x.t))
            o["ext_rv_range"] = float(np.ptp(x.rv))
        if len(x) >= 2 and x.survey.value_counts().max() >= 2:
            s_ = np.hypot(x.err.to_numpy(float), x.survey.map(FLOOR).to_numpy(float))
            f = multi_fit(x.t.to_numpy(float), x.rv.to_numpy(float), s_, x.survey.to_numpy(), r)
            o.update({f"ext_rv_{k_}": v for k_, v in f.items() if k_ != "n"})
        if len(x) and len(e) >= 3:
            # older ground-based epochs against the RV curve fitted to Gaia's own epochs
            # (the zero points of the surveys differ by ~1 km/s, small next to these K values)
            pred = o["gaia_rv_gamma"] + o["gaia_rv_A"] * rv_shape(
                x.t.to_numpy(float), r.period, tp, r.eccentricity, r.arg_periastron
            )
            res = x.rv.to_numpy(float) - pred
            o["ext_minus_gaia_model"] = ";".join(
                f"{s_}@{t_ + GAIA_T0_JD - 2400000.5:.0f}:{d_:+.1f}" for s_, t_, d_ in
                zip(x.survey, x.t, res, strict=True))  # fmt: skip
            o["ext_minus_gaia_model_rms"] = float(np.sqrt(np.mean(res**2)))
            # phase drift when the Gaia period is carried back to these dates (in orbits)
            o["ext_phase_err"] = float(
                np.max(np.abs(x.t.to_numpy(float) - e.obs_time_rv.mean()))
                / r.period
                * r.period_error
                / r.period
            )
        # --- excess light: CMD and a hidden normal star --------------------------------------
        ms = ph.ms_by_colour(r.bp_rp_dereddened)
        o["ms_MG_at_colour"] = ms["MG"]
        o["above_ms_mag"] = ms["MG"] - r.abs_g_mag_dereddened
        if np.isfinite(r.m2_lower):
            o["ms1_light_frac"] = ph.ms_light_fraction(r.m2_lower, r.abs_g_mag_dereddened, 1)
            o["ms2_light_frac"] = ph.ms_light_fraction(r.m2_lower, r.abs_g_mag_dereddened, 2)
        # 2MASS
        t2, st = nearest("tmass", sid, None)
        o["tmass"] = st
        if t2 is not None:
            ks = pd.to_numeric(t2.Kmag, errors="coerce")
            o.update({"Ks": ks, "tmass_sep": t2.sep_arcsec, "tmass_qflg": str(t2.Qflg)})
            gk0 = (r.phot_g_mean_mag - ks) - r.ag * (1 - ph.A_K_PER_A_G)
            o["G_Ks0_excess"] = gk0 - ms["G-Ks"]
        # WISE (reuses the gallery's summary)
        w = load("allwise")
        if w is not None:
            ww = w[(w.source_id == sid) & (w.sep_arcsec <= XCATS["allwise"][3])]
            ws = wise_summary(ww)
            o.update({"wise": "hit" if ws.get("wise_match") else "none",
                      "W1_W2": ws.get("W1_W2"), "W1_W4": ws.get("W1_W4"),
                      "wise_ir_excess": ws.get("ir_excess", ""),
                      "wise_confused": ws.get("wise_confused")})  # fmt: skip
        # GALEX: coverage, detection, photosphere and a hypothetical hot companion
        # covered = GUVcat has any source within 5' (the AIS skipped most of the Galactic plane)
        o["galex_n_within_5arcmin"] = (
            int((galex_area.source_id == sid).sum()) if galex_area is not None else np.nan
        )
        o["galex_covered"] = bool(o["galex_n_within_5arcmin"] > 0)
        if galex_fields is not None:
            gf = galex_fields[galex_fields.source_id == sid]
            o["galex_field_sep_deg"] = gf.sep_arcsec.min() / 3600 if len(gf) else np.nan
        gx, st = nearest("galex", sid, None)
        o["galex"] = st
        teff = g.teff if g is not None and np.isfinite(g.teff) else ms["Teff"]
        o["teff_used"] = teff
        a_nuv = ph.A_NUV_PER_A_G * r.ag
        o["nuv_photosphere_bb"] = r.phot_g_mean_mag + ph.bb_nuv_minus_g(teff) + a_nuv - r.ag
        if gx is not None:
            nuv = pd.to_numeric(gx.NUVmag, errors="coerce")
            o.update({"NUV": nuv, "FUV": pd.to_numeric(gx.FUVmag, errors="coerce"),
                      "galex_sep": gx.sep_arcsec})  # fmt: skip
            o["nuv_excess_vs_bb"] = o["nuv_photosphere_bb"] - nuv  # >0: brighter than a blackbody
        if np.isfinite(r.m2_lower) and plx0 > 0:
            c2 = ph.ms_by_mass(r.m2_lower)
            dm = 5 * np.log10(1000 / plx0) - 5
            o["nuv_if_ms_companion"] = c2["MG"] + ph.bb_nuv_minus_g(c2["Teff"]) + dm + a_nuv
        # X-ray / radio
        # flux columns: eRASS1 0.2-2.3 keV erg/cm2/s; 2RXS count rate; 4XMM 0.2-12 keV erg/cm2/s;
        # CSC 2.0 broad-band photon flux ph/cm2/s; 2SXPS observed 0.3-10 keV erg/cm2/s (power
        # law); VLASS total flux mJy
        for key, col in (("erass1", "MLFlux1"), ("rosat", "CRate"), ("xmm", "Flux8"),
                         ("chandra", "PFluxb"), ("swift", "FPO0"), ("vlass", "Ftot")):  # fmt: skip
            hit, st = nearest(key, sid, None)
            o[key] = (
                st if hit is None else f'hit {hit.sep_arcsec:.1f}" {col}={hit.get(col, np.nan)}'
            )
        o["erass1_covered"] = bool(np.isfinite(o["l"]) and o["l"] >= 180.0)
        o["vlass_covered"] = bool(r.dec > -40.0)
        if xmm_obs is not None:
            o["xmm_pointed"] = bool(
                len(xmm_obs[(xmm_obs.source_id == sid) & (xmm_obs.sep_arcsec <= 900)])
            )
        # Gaia variability
        c = vcr[vcr.source_id == sid]
        o["vari_class"] = ";".join(
            f"{a}:{b}({p:.2f})"
            for a, b, p in zip(
                c.classifier_name,
                c.classifier_best_class_name,
                c.classifier_best_class_prob,
                strict=True,
            )
        )
        if sid in vs.index:
            v = vs.loc[sid]
            o.update({"vari_std_g": v.std_dev_mag_g_fov, "vari_range_g": v.trimmed_range_mag_g_fov})
        o["vari_eb"] = bool((veb.source_id == sid).any()) if len(veb) else False
        o["vari_compact_companion"] = bool((vcc.source_id == sid).any()) if len(vcc) else False
        o["dr4_nss_solutions"] = ";".join(
            sorted(nss[nss.source_id == sid].solution_type.astype(str))
        )
        o["dr3_nss"] = ";".join(k_ for k_, d in dr3.items() if d is not None and
                                ((d.source_id == sid) & (d.sep_arcsec <= 1.0)).any())  # fmt: skip
        hit, st = nearest("vsx", sid, None)
        o["vsx"] = "" if hit is None else f'{hit.Name} [{hit.Type}] {hit.sep_arcsec:.1f}"'
        s = sb[sb.source_id == sid]
        if len(s):
            s = s.iloc[0]
            o.update({"simbad_id": s.main_id, "simbad_otype": s.otype, "simbad_nref": s.nbref,
                      "simbad_otypes": ",".join(sorted(set(sot[sot.oid == s.oid].otype)))})  # fmt: skip
        rows.append(o)
    df = pd.DataFrame(rows)
    # derived: observed / predicted RV swing
    for pre in ("gaia_rv", "ext_rv"):
        if f"{pre}_A" in df:
            ratio = df[f"{pre}_A"].abs() / df.K_ast
            df[f"{pre}_ratio"] = ratio
            rel = np.hypot(df[f"{pre}_A_err"] / df[f"{pre}_A"].abs(),
                           (df.K_ast_hi - df.K_ast_lo) / 2 / df.K_ast)  # fmt: skip
            df[f"{pre}_ratio_err"] = ratio * rel
    # the same ratio without the parallax zero-point correction (sensitivity to that correction)
    plx_raw = bh_table().set_index("source_id").loc[df.source_id, "parallax"].to_numpy()
    df["gaia_rv_ratio_rawplx"] = df.gaia_rv_ratio * plx_raw * df.dist_pc / 1000
    if epochs_out:
        ee = pd.concat(epochs_out, ignore_index=True)
        per = bh.set_index("source_id")
        ee["phase"] = orbital_phase(ee.t, per.loc[ee.source_id, "period"].to_numpy(),
                                    per.loc[ee.source_id, "t_periastron"].to_numpy()
                                    + T_PERI_ORIGIN_GAIA)  # fmt: skip
        OUT.mkdir(parents=True, exist_ok=True)
        ee.to_parquet(OUT / "rv_epochs.parquet", index=False)
    return df


def main():
    df = build()
    RESULTS.mkdir(parents=True, exist_ok=True)
    df.to_csv(RESULTS / "gaia_bh_evidence.csv", index=False, float_format="%.5g")
    print(f"wrote {RESULTS / 'gaia_bh_evidence.csv'} ({len(df)} rows, {df.shape[1]} columns)")


if __name__ == "__main__":
    main()
