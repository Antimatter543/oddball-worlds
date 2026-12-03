"""Run the same light-curve procedure on every BH-table source and every survey series.

Per series (one survey, one band):
  1. Lomb-Scargle period search (unweighted: survey errors are unreliable, and the DR4 G-flux
     errors are a known issue), top peaks, Baluev false-alarm probability of the best peak,
     spectral-window peaks and alias flags.
  2. Two-harmonic fit at the Gaia orbital period: semi-amplitude at P and at P/2 with empirical
     significance and 95% upper limits (``periodogram.orbital_test``); deepest phase-binned dip
     at P; faint-tail fractions (eclipse signature).
  3. Does the best photometric period match P, P/2 or 2P (within 1.5 / baseline in frequency)?
Per source:
  4. The ellipsoidal semi-amplitude a dark companion of the tabulated mass would cause
     (``physics``), compared with each series' 95% limit at P/2.
  5. Phase of the photometric minima relative to the orbit's conjunctions (for a P/2 signal).
  6. Blending (Gaia DR3 neighbours) and the variable-star catalogue entries.
  7. Cross-survey agreement: a periodic signal counts as real only if it appears in two
     independent surveys (ZTF g and r, Gaia G/BP/RP count as one survey each).

Outputs: ``outputs/gaia_bh/lc_series.csv`` (one row per series, not committed) and
``results/gaia_bh/gaia_bh_lightcurves.csv`` (one row per source).

    ODDBALL_DATA=... python -I spikes/gaia_bh/lightcurves/analyse.py [--labels BHOI-108]
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

_H = Path(__file__).resolve().parent
sys.path[:0] = [str(_H), str(_H.parent), str(_H.parents[2] / "src")]  # here, gaia_bh, src

import numpy as np
import pandas as pd
import periodogram as pg
import physics as ph
from catalogs import blend_summary
from catalogs import load as load_cat
from common import OUT, SUB, T_PERI_ORIGIN_JD
from lc_common import BTJD0, OUT_CSV, targets
from series import LOADERS, coverage

warnings.filterwarnings("ignore")
SIG_P = 0.01  # empirical false-alarm level for "signal at P or P/2"
SIG_SNR = 4.0  # and amplitude / error
FAP_BEST = 1e-3  # Baluev FAP for "a periodic signal exists"
FAKE = {"fakeA": 1.37, "fakeB": 0.73}  # null-control periods, as multiples of P_orb


# ------------------------------------------------------------------ orbit geometry
def conjunction_times(period, t_peri_btjd, ecc, omega_deg):
    """BTJD times (one orbit, near t_peri) of the two conjunctions: nu + omega = 90 deg (the
    visible star is behind the companion, if omega is the visible star's) and 270 deg."""
    out = []
    for target in (90.0, 270.0):
        nu = np.radians(target - omega_deg)
        ea = 2 * np.arctan2(np.sqrt(1 - ecc) * np.sin(nu / 2), np.sqrt(1 + ecc) * np.cos(nu / 2))
        m = ea - ecc * np.sin(ea)
        out.append(t_peri_btjd + (m / (2 * np.pi)) % 1.0 * period)
    return out


def minima_offset(period, phase_maxmag_p2, t_conj):
    """Smallest |offset| (in orbital phase, 0-0.25) between a conjunction and a time of
    maximum magnitude (minimum light) of the P/2 harmonic."""
    t_min = phase_maxmag_p2 * period  # first minimum after t = 0; others every P/2
    d = ((np.asarray(t_conj) - t_min) / period) % 0.5
    d = np.minimum(d, 0.5 - d)
    return float(np.min(d))


# ------------------------------------------------------------------ physics per source
def expected_ellipsoidal(row, src) -> dict:
    m1 = row.m1
    m2 = row.m2 if np.isfinite(row.m2) else row.m2_lo
    out = {"m2_used": m2}
    teff = src.get("teff", np.nan)
    teff = row.teff_used if np.isfinite(row.teff_used) else teff
    logg = src.get("logg", np.nan)
    r_lum = float(ph.radius_from_lum(row.M_G0, teff)) if np.isfinite(row.M_G0) else np.nan
    r_logg = (
        float(ph.radius_from_logg(m1, logg)) if np.isfinite(m1) and np.isfinite(logg) else np.nan
    )
    out.update(R1_lum=r_lum, R1_logg=r_logg, teff=teff, logg=logg)
    # sanity: GSP-Phot logg of very cool / dusty stars can be wild; keep radii in 0.05-3000 Rsun
    r_lum = r_lum if np.isfinite(r_lum) and 0.05 < r_lum < 3000 else np.nan
    r_logg = r_logg if np.isfinite(r_logg) and 0.05 < r_logg < 3000 else np.nan
    out.update(R1_lum=r_lum, R1_logg=r_logg)
    r1 = r_lum if np.isfinite(r_lum) else r_logg
    if (
        not np.isfinite(r1)
        and np.isfinite(m1)
        and np.isfinite(row.M_G0)
        and row.M_G0 > 8
        and m1 < 0.7
    ):
        r1 = float(m1)  # cool dwarf outside the BC range: R ~ M for 0.1-0.7 Msun main sequence
        out["R1_note"] = "R ~ M (M dwarf)"
    out["R1_used"] = r1
    if not (np.isfinite(m1) and np.isfinite(m2) and np.isfinite(r1)):
        out.update(pred_ell_mag=np.nan, pred_ell_peri_mag=np.nan, a_rsun=np.nan, fill=np.nan)
        return out
    inc = row.incl_deg if np.isfinite(row.incl_deg) else 90.0
    base, peri, a = ph.ellipsoidal_amp(m1, m2, r1, row.P_d, inc, row.ecc)
    rl = float(ph.roche_lobe_frac(m1 / m2)) * float(a) * (1 - row.ecc)
    out.update(pred_ell_mag=float(ph.frac_to_mag(base)), pred_ell_peri_mag=float(ph.frac_to_mag(peri)),
               a_rsun=float(a), incl_used=inc, fill=r1 / rl)  # fmt: skip
    # largest radius in the two estimates, for a generous prediction
    if np.isfinite(r_logg) and np.isfinite(r_lum):
        b2, _, _ = ph.ellipsoidal_amp(m1, m2, max(r_lum, r_logg), row.P_d, inc, row.ecc)
        out["pred_ell_mag_hiR"] = float(ph.frac_to_mag(b2))
    return out


# ------------------------------------------------------------------ one series
def analyse_series(s, P, rng_seed=0) -> dict:
    t, y = s.t, s.y
    span = s.span
    rec = {"survey": s.survey, "band": s.band, "n": s.n, "span_d": span, "segment_d": s.segment_d,
           "t0_btjd": float(t.min()), "t1_btjd": float(t.max()), "rms_mag": pg.robust_std(y),
           "med_err": float(np.nanmedian(s.dy)) if np.isfinite(s.dy).any() else np.nan,
           "notes": "; ".join(s.notes)}  # fmt: skip
    # long periods are meaningless beyond one zero-point segment
    pmax = min(1.5 * span, max(s.segment_d, 1.0) * 1.0) if s.survey == "tess" else 1.5 * span
    fmin = 1.0 / max(pmax, 2.0)
    freq = pg.freq_grid(t, fmin=fmin, fmax=s.fmax, oversample=10)
    ls, power = pg.lomb_scargle(t, y, None, freq)
    peaks = pg.top_peaks(freq, power, n=5, min_sep=2.0 / span)
    fw = np.linspace(fmin, s.fmax, min(len(freq), 20000))
    win = pg.spectral_window(t, fw)
    wpk = [f for f, _ in pg.top_peaks(fw, win, n=3, min_sep=2.0 / span)]
    rec["window_peaks_d"] = ",".join(f"{1 / f:.3g}" for f in wpk)
    if peaks:
        fb, pb = peaks[0]
        Pb = 1 / fb
        fitb = pg.harmonic_fit(t, y, Pb, nharm=1)
        rec.update(best_P=Pb, best_power=pb, best_fap=float(ls.false_alarm_probability(pb, minimum_frequency=fmin,
                   maximum_frequency=s.fmax)), best_amp=fitb["amp"][0],
                   best_alias=",".join(pg.alias_names(Pb, span, wpk)),
                   peaks="; ".join(f"{1 / f:.4g}:{p:.2f}" for f, p in peaks))  # fmt: skip
        rel = ""
        for name, mult in (("P", 1.0), ("P/2", 0.5), ("2P", 2.0), ("P/3", 1 / 3)):
            if pg.same_period(Pb, P * mult, span):
                rel = name
                break
        rec["best_vs_orbit"] = rel
    # fixed orbital period
    ot = pg.orbital_test(t, y, P, n_trials=300, rng=np.random.default_rng(rng_seed))
    if s.survey == "tess":  # zero point is per sector
        ot["testable_P"] = s.segment_d >= 1.5 * P
        ot["testable_P2"] = s.segment_d >= 0.75 * P
    rec.update(ot)
    rec.update(pg.dip_test(t, y, P))
    # shape at P: 4-harmonic model, its deepest and second minimum light (max magnitude)
    f4 = pg.harmonic_fit(t, y, P, nharm=4)
    phg = np.linspace(0, 1, 2000, endpoint=False)
    mod = pg.design(phg * P, P, 4) @ f4["coef"]
    i1 = int(np.argmax(mod))
    away = np.abs(((phg - phg[i1] + 0.5) % 1) - 0.5) > 0.2
    i2 = int(np.argmax(np.where(away, mod, -np.inf)))
    rec.update(h3_over_h2=f4["amp"][2] / max(f4["amp"][1], 1e-9),
               h4_over_h2=f4["amp"][3] / max(f4["amp"][1], 1e-9),
               min1_phase=float(phg[i1]), min2_phase=float(phg[i2]),
               min1_depth=float(mod[i1] - f4["coef"][0]), min2_depth=float(mod[i2] - f4["coef"][0]),
               ptp_model=float(mod.max() - mod.min()))  # fmt: skip
    ft, bt = pg.faint_tail(y)
    rec.update(faint_tail=ft, bright_tail=bt)
    # for TESS the zero point is per sector, so resolution is set by the sector, not the span
    span_res = s.segment_d if s.survey == "tess" else span
    rec["orbit_alias"] = (",".join(pg.alias_names(P, span_res)) + "|"
                          + ",".join(pg.alias_names(P / 2, span_res)))  # fmt: skip
    for key in ("P", "P2"):
        rec[f"det_{key}"] = bool(rec[f"testable_{key}"] and rec[f"p_emp_{key}"] <= SIG_P
                                 and rec[f"amp_{key}"] >= SIG_SNR * rec[f"amp_{key}_err"])  # fmt: skip
    # null control: the identical test at two periods with no reason to carry a signal
    for tag, mult in FAKE.items():
        Pf = P * mult
        of = pg.orbital_test(t, y, Pf, n_trials=200, rng=np.random.default_rng(rng_seed + 7))
        if s.survey == "tess":
            of["testable_P"] = s.segment_d >= 1.5 * Pf
            of["testable_P2"] = s.segment_d >= 0.75 * Pf
        for key in ("P", "P2"):
            rec[f"det_{key}_{tag}"] = bool(of[f"testable_{key}"] and of[f"p_emp_{key}"] <= SIG_P
                                           and of[f"amp_{key}"] >= SIG_SNR * of[f"amp_{key}_err"])  # fmt: skip
    return rec


def survey_family(survey):
    return survey  # ztf g/r and gaia G/BP/RP share a family by construction (survey name)


def summarise(row, srec: pd.DataFrame, ell: dict, cov: dict, blend: dict, cats: dict) -> dict:
    """One row per source: coverage, best signals, agreement across surveys, ellipsoidal test."""
    P = row.P_d
    out = {"source_id": row.source_id, "label": row.label, "grade": row.grade,
           "refute_reason": row.refute_reason, "G": row.G, "P_orb_d": P, "ecc": row.ecc}  # fmt: skip
    for k, v in cov.items():
        out[f"cov_{k}"] = v
    usable = srec[srec.n >= 15] if len(srec) else srec
    out["surveys_with_data"] = ",".join(sorted(set(usable.survey))) if len(usable) else ""
    # strongest periodic signal per survey family (its best band)
    per = []
    if len(usable):
        for fam, g in usable.groupby("survey"):
            g = g.sort_values("best_power", ascending=False)
            b = g.iloc[0]
            if b.get("best_fap", 1) < FAP_BEST and not b.get("best_alias"):
                per.append((fam, b.band, b.best_P, b.best_amp, b.best_vs_orbit))
    out["periodic"] = "; ".join(f"{f}/{bd}: {p:.4g} d ({a * 1000:.0f} mmag){' =' + r if r else ''}"
                                for f, bd, p, a, r in per)  # fmt: skip
    # agreement of best periods across >= 2 families (also through x2 / x0.5)
    agree = []
    for i in range(len(per)):
        for j in range(i + 1, len(per)):
            a, b = per[i], per[j]
            span = float(max(usable.span_d.max(), 1))
            for mult in (1.0, 2.0, 0.5):
                if pg.same_period(a[2], b[2] * mult, min(span, 3000)):
                    agree.append((a[0], b[0], a[2], b[2]))
    out["periodic_agree"] = "; ".join(f"{a}={b} ({pa:.4g}/{pb:.4g})" for a, b, pa, pb in agree)
    # orbital signals: per family, any band detected at P or P/2
    for key, lab in (("P", "P"), ("P2", "P/2")):
        fams_det = sorted(set(usable.survey[usable[f"det_{key}"]])) if len(usable) else []
        fams_test = sorted(set(usable.survey[usable[f"testable_{key}"]])) if len(usable) else []
        out[f"det_{key}_surveys"] = ",".join(fams_det)
        out[f"testable_{key}_surveys"] = ",".join(fams_test)
        # best (smallest) 95% limit among testable series, and the largest detected amplitude
        t_ = (
            usable[usable[f"testable_{key}"].astype(bool)].dropna(subset=[f"ul95_{key}"])
            if len(usable)
            else usable
        )
        out[f"ul95_{key}_best_mag"] = float(t_[f"ul95_{key}"].min()) if len(t_) else np.nan
        out[f"ul95_{key}_best_survey"] = (t_.loc[t_[f"ul95_{key}"].idxmin(), "survey"] + "/"
                                          + t_.loc[t_[f"ul95_{key}"].idxmin(), "band"]) if len(t_) else ""  # fmt: skip
        d_ = usable[usable[f"det_{key}"]] if len(usable) else usable
        out[f"amp_{key}_det_mag"] = ("; ".join(f"{r.survey}/{r.band} {r[f'amp_{key}'] * 1000:.0f}±"
                                               f"{r[f'amp_{key}_err'] * 1000:.0f}" for _, r in d_.iterrows())
                                     if len(d_) else "")  # fmt: skip
    # eclipse signature at P
    if len(usable) and usable.testable_P.astype(bool).any():
        dz = usable[usable.testable_P.astype(bool)].sort_values("dip_z", ascending=False).iloc[0]
        out.update(dip_z_max=float(dz.dip_z), dip_depth_mag=float(dz.dip_depth),
                   dip_survey=f"{dz.survey}/{dz.band}", faint_tail_max=float(usable.faint_tail.max()))  # fmt: skip
        tp_ = usable[usable.testable_P.astype(bool)]
        out["dip_surveys_z5"] = ",".join(sorted(set(tp_.survey[tp_.dip_z >= 5])))
    out.update({k: ell.get(k) for k in ("R1_used", "R1_lum", "R1_logg", "a_rsun", "fill", "m2_used",
                                         "pred_ell_mag", "pred_ell_peri_mag", "pred_ell_mag_hiR")})  # fmt: skip
    pe = ell.get("pred_ell_mag", np.nan)
    ul = out["ul95_P2_best_mag"]
    d_ = usable[usable.det_P2] if len(usable) else usable
    if not np.isfinite(pe):
        out["ell_reach"] = "no prediction (no m1 or radius)"
    elif len(d_):
        amax = float(d_.amp_P2.max())
        out["ell_reach"] = (
            f"detected {amax * 1000:.0f} mmag vs predicted {pe * 1000:.2g} (x{amax / pe:.2g})"
        )
    elif not np.isfinite(ul):
        out["ell_reach"] = "no testable data at P/2"
    elif ul < pe:
        out["ell_reach"] = "data reach it"
    else:
        out["ell_reach"] = f"below reach (x{ul / pe:.2g})" if pe > 0 else "below reach"
    out.update(blend)
    out.update(cats)
    return out


def catalog_entries(source_id) -> dict:
    out = {}
    for key, cols in (("asassn_v", ("Type", "Per", "Amp")), ("acvs", ("Class", "Per", "Vamp")),
                      ("atlas_v", ("fp-LSper", "fp-lngfitper", None))):  # fmt: skip
        d = load_cat(key)
        if d is None:
            out[f"cat_{key}"] = "not queried"
            continue
        r = d[d.source_id == source_id]
        if not len(r):
            out[f"cat_{key}"] = "none"
            continue
        r = r.sort_values("sep_arcsec").iloc[0]
        vals = [str(r[c]) if c in r and str(r[c]) != "nan" else "-" for c in cols if c]
        out[f"cat_{key}"] = " ".join(vals) + f' ({r.sep_arcsec:.1f}")'
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", nargs="*")
    a = ap.parse_args(argv)
    T = targets()
    if a.labels:
        T = T[T.bhoi.isin(a.labels) | T.label.isin(a.labels)]
    gs = pd.read_parquet(SUB / "GaiaSource__bh126.parquet").set_index("source_id")
    bh = pd.read_parquet(Path(str(SUB).replace("subsets", "bh_two_body_orbit")) / "BhTwoBodyOrbit.parquet",
                         columns=["source_id", "t_periastron", "arg_periastron"]).set_index("source_id")  # fmt: skip
    nb = load_cat("gaia_nb")
    series_rows, src_rows = [], []
    for row in T.itertuples():
        t0 = time.time()
        src = gs.loc[row.source_id].to_dict() if row.source_id in gs.index else {}
        cov = coverage(row.source_id)
        recs = []
        for loader in LOADERS.values():
            for s in loader(row.source_id):
                r = analyse_series(s, row.P_d)
                r.update(source_id=row.source_id, label=row.label, grade=row.grade)
                recs.append(r)
        srec = pd.DataFrame(recs)
        ell = expected_ellipsoidal(row, src)
        # phase of light minima vs conjunctions for P/2 detections
        tp = bh.loc[row.source_id, "t_periastron"] + T_PERI_ORIGIN_JD - BTJD0
        om = bh.loc[row.source_id, "arg_periastron"]
        if len(srec) and np.isfinite(tp) and np.isfinite(om):
            tc = conjunction_times(row.P_d, tp, row.ecc, om)
            srec["conj_offset_P2"] = [minima_offset(row.P_d, p2, tc) for p2 in srec.phase_maxmag_P2]
        blend = blend_summary(nb, row.source_id, row.G) if nb is not None else {}
        s_out = summarise(row, srec, ell, cov, blend, catalog_entries(row.source_id))
        if len(srec) and "conj_offset_P2" in srec:
            d_ = srec[srec.det_P2]
            s_out["conj_offset_P2"] = ",".join(f"{v:.3f}" for v in d_.conj_offset_P2)
            # which conjunction holds the deepest minimum (only meaningful when omega is known,
            # i.e. SB1 / AstroSpectroSB1; for pure astrometric orbits omega is +-180 deg)
            lab = []
            for _, r in d_[d_.det_P].iterrows():  # unequal minima only where the P term is real
                dd = [abs(((r.min1_phase * row.P_d - c) / row.P_d + 0.5) % 1 - 0.5) for c in tc]
                k = int(np.argmin(dd))
                lab.append(
                    f"{r.survey}/{r.band}:{'star-behind' if k == 0 else 'star-in-front'}"
                    f"({dd[k]:.3f})"
                )
            s_out["deeper_min_at"] = ",".join(lab)
        src_rows.append(s_out)
        series_rows.extend(srec.to_dict("records") if len(srec) else [])
        print(f"{row.label:15s} g{row.grade} {len(srec)} series  per: {s_out['periodic'][:90]}  "
              f"P/2 det: {s_out['det_P2_surveys']}  ({time.time() - t0:.0f} s)", flush=True)  # fmt: skip
    OUT.mkdir(parents=True, exist_ok=True)
    sr = pd.DataFrame(series_rows)
    src = pd.DataFrame(src_rows)
    tag = "" if not a.labels else "_partial"
    sr.to_csv(OUT / f"lc_series{tag}.csv", index=False, float_format="%.6g")
    if not a.labels:
        src.to_csv(OUT_CSV, index=False, float_format="%.5g")
    else:
        src.to_csv(OUT / "lc_sources_partial.csv", index=False, float_format="%.5g")
    print(f"wrote {len(sr)} series rows, {len(src)} source rows")


if __name__ == "__main__":
    main()
