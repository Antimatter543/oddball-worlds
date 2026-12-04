"""What Gaia's own spectra say about the companion of 6687541573416724608.

Four questions (docs/spikes/gaia_ns_search.md, "Gaia's own spectra of the standout"):

  inventory  which Gaia spectra and GSP-Spec values exist for the source (DR3 via the AIP TAP
             mirror, DR4 from the open bucket).
  sprocess   a differential test of the Ce II 851.4 nm triplet (and Zr II 852.7, Nd II 859.4):
             a per-pixel quadratic model of flux in (Teff, log g, [M/H]) is trained on stars
             from the same DR4 row groups (GSP-Spec ANN labels), and the extra line strength of
             the star is compared with that of its "twins" (similar labels and S/N). Positive
             controls: GALAH DR4 barium dwarfs (Ba, Y and Ce or La all enhanced) whose DR4 RVS
             mean spectra were fetched. Calibration: every GALAH star in the same row groups.
             Injection: an extra Ce line of known equivalent width added to the star's spectrum.
  epochs     the 39 DR4 epoch spectra (golden sample): CCF peak and width against orbital
             velocity, and a flux-ratio fit for a second star moving on the outer orbit, with
             injection-recovery for the detection limit.
  ir         2MASS / AllWISE colours of the star against twins with the same Gaia colour: how
             much extra infrared light is allowed, and what M dwarf that corresponds to.

Data: ``rvs_fetch.py`` (bucket row groups) and the cached tables under
``<data>/gaia_dr4/ns_search/rvs_spec/``. Pure helpers: ``rvs_lines.py`` (tests:
``test_rvs_lines.py``).

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py fetch
    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py inventory
    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py sprocess
    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py epochs
    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py ir
    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py figure

Outputs: ``outputs/gaia_bh/ns_search/rvs_*.json|parquet`` (not committed) and the figure
``docs/img/gaia_ns_rvs_ce_6687541573416724608.png``.
"""

from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pandas as pd
import rvs_lines as rl
from common import OUT, ROOT

STAR = 6687541573416724608
OUTD = OUT / "ns_search"
FIG = ROOT / "docs" / "img" / f"gaia_ns_rvs_ce_{STAR}.png"
LABELS = ["teff_gspspec_ann", "logg_gspspec_ann", "mh_gspspec_ann"]
# training box (covers the star and every positive control)
BOX = {"teff_gspspec_ann": (5400, 7000), "logg_gspspec_ann": (3.5, 4.8),
       "mh_gspspec_ann": (-1.5, 0.3)}  # fmt: skip
TWIN = {"teff_gspspec_ann": 150.0, "logg_gspspec_ann": 0.25, "mh_gspspec_ann": 0.15}
SNR_RANGE = (0.6, 1.6)  # twin S/N relative to the star's
# GALAH DR4 barium dwarfs whose row groups were fetched (rvs_fetch, 4 Dec 2026). Chosen from the
# 225 GALAH dwarfs (Teff 5700-6800, log g 3.6-4.7, [Fe/H] -1.2..0, flag_sp 0) with
# [Ba/Fe] > 0.8 and [Y/Fe] > 0.4 (flags 0) and [Ce/Fe] or [La/Fe] > 0.4 (flag 0): closest in
# Teff / [Fe/H] to the star, highest S/N, or several per row group.
CONTROL_SEEDS = [6656461300277847040, 6672931430407877632, 5707071630039205248,
                 4668774826805442688, 3595794212745874304, 5574427234457886336]  # fmt: skip


def cache():
    from rvs_fetch import CACHE

    return CACHE


# --------------------------------------------------------------------------- fetch
def cmd_fetch():
    import rvs_fetch as rf

    for s in [STAR, *CONTROL_SEEDS]:
        rf.read_rowgroup(rf.MEAN, s, rf.MEAN_COLS)
        for p in rf.AP:
            rf.read_region_table(p, s)
    rf.read_rowgroup(rf.EPOCH, STAR, rf.EPOCH_COLS)
    print(f"fetched this run: {rf.bytes_fetched() / 1e6:.0f} MB")


def galah_in_rowgroups(rg: pd.DataFrame) -> pd.DataFrame:
    """Every GALAH DR4 spectrum whose Gaia DR3 id falls in a fetched row group (id ranges)."""
    from archive_sweep import tap

    cols = ("sobject_id, gaiadr3_source_id, teff, logg, fe_h, ba_fe, flag_ba_fe, y_fe, "
            "flag_y_fe, la_fe, flag_la_fe, ce_fe, e_ce_fe, flag_ce_fe, nd_fe, flag_nd_fe, "
            "zr_fe, flag_zr_fe, flag_sp, snr_px_ccd4")  # fmt: skip
    out = [tap("datacentral", f"SELECT {cols} FROM galah_dr4.mainspectable WHERE "
                              f"gaiadr3_source_id BETWEEN {r.lo} AND {r.hi}")
           for r in rg.itertuples()]  # fmt: skip
    g = pd.concat(out, ignore_index=True)
    return g.sort_values("snr_px_ccd4", ascending=False).drop_duplicates("gaiadr3_source_id")


# --------------------------------------------------------------------------- sample
def load_sample():
    """Mean spectra of every fetched row group joined to DR4 GSP-Spec ANN labels."""
    c = cache()
    ap = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(str(c / "ap" / "ApRvs_*.parquet")))])
    ap = ap.drop_duplicates("source_id")[["source_id", *LABELS, "flags_gspspec_ann",
                                          "teff_gspspec_calib", "logg_gspspec_calib",
                                          "mh_gspspec_calib", "flags_gspspec"]]  # fmt: skip
    rows, spec_f, spec_e, rgs = [], [], [], []
    for f in sorted(glob.glob(str(c / "rg" / "RvsMeanSpectrum_*.parquet"))):
        m = pd.read_parquet(f)
        meta = json.loads(Path(f).with_suffix(".json").read_text())
        rgs.append({"file": Path(f).name, "lo": int(m.source_id.min()),
                    "hi": int(m.source_id.max()), "n_spectra": len(m), "key": meta["key"],
                    "row_group": meta["row_group"]})  # fmt: skip
        m = m.merge(ap, on="source_id", how="inner")
        keep = m[LABELS].notna().all(axis=1)
        for k, (lo, hi) in BOX.items():  # memory: only stars that can enter any comparison
            keep &= m[k].between(lo, hi)
        m = m[keep | (m.source_id == STAR)].reset_index(drop=True)
        m["rowgroup"] = Path(f).stem
        spec_f.append(np.stack(m.flux.to_numpy()).astype(float))
        spec_e.append(np.stack(m.flux_error.to_numpy()).astype(float))
        rows.append(m.drop(columns=["flux", "flux_error", "index"]))
    d = pd.concat(rows, ignore_index=True)
    fl, er = np.vstack(spec_f), np.vstack(spec_e)
    band = (rl.LAM > 848) & (rl.LAM < 868)
    d["snr"] = np.nanmedian(fl[:, band] / er[:, band], axis=1)
    return d, fl, er, pd.DataFrame(rgs)


def good_labels(d: pd.DataFrame) -> pd.Series:
    # ANN flag chain: the first three characters are the vbroad flags for Teff, log g, [M/H]
    # ('9' = no vbroad measured, which is most stars and not a quality problem; '2' = strong
    # broadening). Broadened lines would bias a line-strength test, so '2' is excluded.
    fl = d.flags_gspspec_ann.fillna("222").str[:3]
    ok = d[LABELS].notna().all(axis=1) & ~fl.str.contains("2")
    for k, (lo, hi) in BOX.items():
        ok &= d[k].between(lo, hi)
    return ok & ~d.is_contaminated.fillna(True) & ~d.has_spikes.fillna(True) & (d.snr > 10)


# --------------------------------------------------------------------------- s-process
def ew_table(d, fl, er, pred):
    """Matched-filter EW (mA) of every line, on the model residual and on the raw flux."""
    out = {}
    for el, (cen, w) in rl.LINES.items():
        phi = rl.line_profile(rl.LAM, cen, w)
        c0 = float(np.average(cen, weights=w))
        res = np.array([rl.matched_ew(fl[i] - pred[i], er[i], phi, rl.LAM, c0)
                        for i in range(len(d))])  # fmt: skip
        raw = np.array([rl.matched_ew(fl[i] - 1.0, er[i], phi, rl.LAM, c0)[0]
                        for i in range(len(d))])  # fmt: skip
        # variant without the local continuum offset (narrower window): a check only
        nof = np.array([rl.matched_ew(fl[i] - pred[i], er[i], phi, rl.LAM, c0, half=0.15,
                                      offset=False)[0] for i in range(len(d))])  # fmt: skip
        out[f"ew_{el}"], out[f"ew_{el}_err"], out[f"raw_{el}"] = res[:, 0], res[:, 1], raw
        out[f"nof_{el}"] = nof
    return pd.DataFrame(out, index=d.index)


def cmd_sprocess():
    from rvs_fetch import CACHE

    d, fl, er, rgs = load_sample()
    galah = galah_in_rowgroups(rgs)
    galah.to_csv(CACHE / "galah_in_rowgroups.csv", index=False)
    d = d.merge(galah.rename(columns={"gaiadr3_source_id": "source_id"}), on="source_id",
                how="left")  # fmt: skip
    strict = (((d.flag_ba_fe == 0) & (d.ba_fe > 0.8) & (d.flag_y_fe == 0) & (d.y_fe > 0.4))
              & (((d.flag_ce_fe == 0) & (d.ce_fe > 0.4)) | ((d.flag_la_fe == 0) & (d.la_fe > 0.4))))  # fmt: skip
    s_rich = ((d.flag_ba_fe == 0) & (d.ba_fe > 0.5)) | ((d.flag_ce_fe == 0) & (d.ce_fe > 0.5))
    ok = good_labels(d)
    is_star = d.source_id == STAR
    d["role"] = np.where(is_star, "star", np.where(strict & ok, "control",
                         np.where(ok & ~s_rich, "train", "other")))  # fmt: skip
    print(f"sample: {len(d)} spectra with DR4 GSP-Spec rows in {len(rgs)} row groups; "
          f"train {np.sum(d.role == 'train')}, controls {np.sum(d.role == 'control')}, "
          f"GALAH matches {d.sobject_id.notna().sum()}")  # fmt: skip
    if not is_star.any():
        raise SystemExit("star not in the sample")
    tr = (d.role == "train").to_numpy()
    lab = d[LABELS].to_numpy(float)
    pred = np.full_like(fl, np.nan)
    pred[tr] = rl.cv_predict(lab[tr], fl[tr], er[tr], k=5)
    model = rl.LabelModel().fit(lab[tr], fl[tr], er[tr])
    rest = ~tr & d[LABELS].notna().all(axis=1).to_numpy()
    pred[rest] = model.predict(lab[rest])
    d = pd.concat([d, ew_table(d, fl, er, pred)], axis=1)

    d["twin"] = twin_mask(d, d[is_star].iloc[0])
    st = d[is_star].iloc[0]
    tw = d.twin
    print(f"star: S/N {st.snr:.1f}, labels {[round(float(st[k]), 2) for k in LABELS]}; "
          f"twins {tw.sum()}")  # fmt: skip

    summ = {"star": int(STAR), "n_train": int(tr.sum()), "n_twins": int(tw.sum()),
            "star_snr": float(st.snr), "star_labels": {k: float(st[k]) for k in LABELS},
            "rowgroups": rgs.to_dict("records"), "lines": {}}  # fmt: skip
    for el in rl.LINES:
        z, pct, s = rl.robust_z(st[f"ew_{el}"], d.loc[tw, f"ew_{el}"])
        zr, pr, sr = rl.robust_z(st[f"raw_{el}"], d.loc[tw, f"raw_{el}"])
        zn, _pn, sn = rl.robust_z(st[f"nof_{el}"], d.loc[tw, f"nof_{el}"])
        summ["lines"][el] = {"z_no_offset": zn, "twin_sigma_no_offset_mA": sn,
            "star_ew_resid_mA": float(st[f"ew_{el}"]), "star_ew_err_mA": float(st[f"ew_{el}_err"]),
            "twin_resid_median_mA": float(d.loc[tw, f"ew_{el}"].median()),
            "twin_resid_sigma_mA": s, "z_resid": z, "pct_resid": pct,
            "excess_mA": float(st[f"ew_{el}"] - d.loc[tw, f"ew_{el}"].median()),
            "star_raw_mA": float(st[f"raw_{el}"]),
            "twin_raw_median_mA": float(d.loc[tw, f"raw_{el}"].median()),
            "twin_raw_sigma_mA": sr, "z_raw": zr, "pct_raw": pr,
            "twin_median_noise_mA": float(d.loc[tw, f"ew_{el}_err"].median()),
            "limit_3sigma_mA": 3 * s,
        }  # fmt: skip
        print(f"  {el}: star resid {st[f'ew_{el}']:+.1f} +- {st[f'ew_{el}_err']:.1f} mA, twins "
              f"{d.loc[tw, f'ew_{el}'].median():+.1f} sd {s:.1f} (noise "
              f"{d.loc[tw, f'ew_{el}_err'].median():.1f}) -> z {z:+.2f} ({pct:.0f}%); raw "
              f"{st[f'raw_{el}']:.1f} vs {d.loc[tw, f'raw_{el}'].median():.1f} sd {sr:.1f} "
              f"(z {zr:+.2f})")  # fmt: skip

    # line broadening of the mean spectrum: CCF width against the twins' median spectrum
    tmpl = np.nanmedian(fl[tw.to_numpy()], axis=0)
    vg = np.arange(-60.0, 60.1, 1.0)
    mask = (rl.LAM > 847.0) & (rl.LAM < 869.0)
    wid = {}
    for j in [*np.flatnonzero(tw.to_numpy()), int(np.flatnonzero(is_star)[0])]:
        wid[j] = rl.peak_fit(vg, rl.ccf(fl[j], er[j], tmpl, vg, mask=mask))[1]
    tws = np.array([wid[j] for j in np.flatnonzero(tw.to_numpy())])
    zw, pw, sw = rl.robust_z(wid[int(np.flatnonzero(is_star)[0])], tws)
    summ["mean_ccf_width"] = {"star_kms": float(wid[int(np.flatnonzero(is_star)[0])]),
                              "twins_median_kms": float(np.nanmedian(tws)), "twins_sd_kms": sw,
                              "z": zw, "pct": pw}  # fmt: skip
    print(f"  mean-spectrum CCF width: star {summ['mean_ccf_width']['star_kms']:.2f} km/s, twins "
          f"{np.nanmedian(tws):.2f} sd {sw:.2f} (z {zw:+.2f})")  # fmt: skip

    # positive controls: the same test, each against its own twins (labels and S/N)
    rows = []
    for _, c in d[d.role == "control"].iterrows():
        m = twin_mask(d, c)
        rec = {"source_id": int(c.source_id), "snr": float(c.snr), "n_twins": int(m.sum()),
               **{k: float(c[k]) for k in LABELS},
               **{f"galah_{k}": float(c[k]) for k in ("teff", "logg", "fe_h", "ba_fe", "y_fe",
                                                      "ce_fe", "la_fe", "nd_fe", "zr_fe")}}  # fmt: skip
        for el in rl.LINES:
            z, pct, s = rl.robust_z(c[f"ew_{el}"], d.loc[m, f"ew_{el}"]) if m.sum() >= 8 else (
                np.nan, np.nan, np.nan)  # fmt: skip
            rec.update({f"ew_{el}": float(c[f"ew_{el}"]), f"ew_{el}_err": float(c[f"ew_{el}_err"]),
                        f"excess_{el}": float(c[f"ew_{el}"] - d.loc[m, f"ew_{el}"].median()),
                        f"twin_sd_{el}": s, f"z_{el}": z})  # fmt: skip
        rows.append(rec)
    ctrl = pd.DataFrame(rows)
    # all controls together: inverse-variance mean of (excess / twin sd), i.e. a stacked z
    for el in rl.LINES:
        ok = ctrl[f"twin_sd_{el}"].notna()
        zz = ctrl.loc[ok, f"z_{el}"]
        summ[f"controls_stacked_z_{el}"] = float(zz.sum() / np.sqrt(ok.sum()))
    w = 1 / ctrl.twin_sd_Ce**2
    summ["controls_wmean_excess_Ce_mA"] = float(np.sum(w * ctrl.excess_Ce) / np.sum(w))
    summ["controls_wmean_excess_Ce_err_mA"] = float(1 / np.sqrt(np.sum(w)))
    print(f"  controls stacked: z_Ce {summ['controls_stacked_z_Ce']:+.2f}, z_Zr "
          f"{summ['controls_stacked_z_Zr']:+.2f}, z_Nd {summ['controls_stacked_z_Nd']:+.2f}; "
          f"weighted mean Ce excess {summ['controls_wmean_excess_Ce_mA']:+.1f} +- "
          f"{summ['controls_wmean_excess_Ce_err_mA']:.1f} mA")  # fmt: skip
    pd.set_option("display.width", 250)
    print(ctrl[["source_id", "snr", "n_twins", "teff_gspspec_ann", "galah_fe_h", "galah_ba_fe",
                "galah_ce_fe", "excess_Ce", "ew_Ce_err", "twin_sd_Ce", "z_Ce", "z_Zr",
                "z_Nd"]].round(2).to_string())  # fmt: skip
    summ["controls"] = ctrl.to_dict("records")

    # GALAH calibration: residual EW against GALAH [Ce/Fe] (flag 0) for good-label stars
    summ["galah_cal"] = {}
    for tag, sel in (("all", d.teff > 0), ("teff_gt_5900", d.teff > 5900)):
        cal = d[good_labels(d) & (d.flag_ce_fe == 0) & d.ce_fe.notna() & (d.snr > 20) & sel
                & (d.role != "star")]  # fmt: skip
        if len(cal) < 10:
            continue
        x = 10 ** cal.ce_fe.to_numpy() - 1
        y = cal.ew_Ce.to_numpy()
        w = 1 / cal.ew_Ce_err.to_numpy() ** 2
        b, berr, chi2 = wls_line(x, y, w)
        summ["galah_cal"][tag] = {
            "n": len(cal), "intercept_mA": b[0], "slope_mA": b[1], "slope_err_mA": berr[1],
            "chi2_dof": chi2, "spearman_ce": float(cal.ew_Ce.corr(cal.ce_fe, method="spearman")),
            "teff_median": float(cal.teff.median()), "fe_h_median": float(cal.fe_h.median()),
            "n_ce_gt_0p5": int((cal.ce_fe > 0.5).sum())}  # fmt: skip
        print(f"GALAH calibration [{tag}]:", {k: round(v, 3) if isinstance(v, float) else v
                                               for k, v in summ["galah_cal"][tag].items()})  # fmt: skip

    # injection into the twins: an extra Ce line of EW e added to each twin; completeness =
    # share whose recovered EW exceeds the uninjected twins' median + 3 sigma
    phi = rl.line_profile(rl.LAM, *rl.LINES["Ce"])
    c0 = float(np.average(rl.LINES["Ce"][0], weights=rl.LINES["Ce"][1]))
    idx = np.flatnonzero(tw.to_numpy())
    base = d.loc[tw, "ew_Ce"].to_numpy()
    thr = np.median(base) + 3 * summ["lines"]["Ce"]["twin_resid_sigma_mA"]
    inj = []
    for e in [0, 10, 20, 30, 40, 50, 60, 80, 100]:
        rec = np.array([rl.matched_ew(fl[j] - e * 1e-4 * phi - pred[j], er[j], phi, rl.LAM, c0)[0]
                        for j in idx])  # fmt: skip
        inj.append({"inj_mA": e, "rec_minus_base_mA": float(np.median(rec - base)),
                    "completeness": float(np.mean(rec > thr))})  # fmt: skip
    summ["injection_Ce"] = {"threshold_mA": float(thr), "rows": inj}
    print("injection (EW, recovered-base, completeness):",
          [(r["inj_mA"], round(r["rec_minus_base_mA"], 1), round(r["completeness"], 2))
           for r in inj])  # fmt: skip

    # the 3-sigma EW limit in dex, from the GALAH calibration slope b (EW per unit of
    # 10^[Ce/Fe] - 1, at the calibration stars' median [Fe/H] and Teff ~5800 K). A weak line
    # scales with the number of Ce atoms, so at the star's lower [M/H] b shrinks by
    # 10^([M/H] - [Fe/H]_cal); the star is also hotter, which weakens Ce II further (not
    # modelled, so the star's dex limits are lower bounds on the true limit).
    cal = summ["galah_cal"].get("all")
    if cal:
        lim = summ["injection_Ce"]["threshold_mA"] - summ["lines"]["Ce"]["twin_resid_median_mA"]
        scale = 10 ** (st.mh_gspspec_ann - cal["fe_h_median"])
        out = {}
        for tag, b in (("slope", cal["slope_mA"]), ("slope+1sig", cal["slope_mA"] + cal["slope_err_mA"]),
                       ("slope-1sig", cal["slope_mA"] - cal["slope_err_mA"])):
            out[tag] = {"cal_star_dex": float(np.log10(1 + lim / b)) if b > 0 else np.inf,
                        "this_star_dex": float(np.log10(1 + lim / (b * scale))) if b > 0 else np.inf}
        summ["ce_limit_dex"] = {"ew_limit_mA": float(lim), "metal_scale": float(scale), **out}
        print("  3-sigma Ce limit in dex:", {k: (round(v["cal_star_dex"], 2), round(v["this_star_dex"], 2))
                                             for k, v in out.items()})  # fmt: skip

    OUTD.mkdir(parents=True, exist_ok=True)
    i = int(np.flatnonzero(is_star)[0])
    d.to_parquet(OUTD / "rvs_sprocess_sample.parquet", index=False)
    np.save(OUTD / "rvs_sprocess_pred_star.npy", pred[i])
    keep = (d.role.isin(["star", "control"]) | d.twin).to_numpy()
    np.savez_compressed(OUTD / "rvs_sprocess_spectra.npz", source_id=d.source_id.to_numpy()[keep],
                        flux=fl[keep], err=er[keep], pred=pred[keep])
    (OUTD / "rvs_sprocess.json").write_text(json.dumps(summ, indent=1, default=float))
    return d, fl, er, pred


def twin_mask(d: pd.DataFrame, row) -> pd.Series:
    """Training stars within TWIN of ``row``'s labels and SNR_RANGE of its S/N."""
    m = d.role.eq("train") & (d.source_id != row.source_id)
    for k, h in TWIN.items():
        m &= (d[k] - row[k]).abs() <= h
    return m & d.snr.between(SNR_RANGE[0] * row.snr, SNR_RANGE[1] * row.snr)


def wls_line(x, y, w):
    """Weighted straight line y = b0 + b1 x: coefficients, errors scaled by sqrt(chi2/dof)
    when that exceeds 1, and chi2/dof."""
    a = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(a.T @ (a * w[:, None]))
    b = cov @ (a.T @ (w * y))
    chi2 = float(np.sum(w * (y - a @ b) ** 2) / max(len(y) - 2, 1))
    err = np.sqrt(np.diag(cov) * max(chi2, 1.0))
    return [float(v) for v in b], [float(v) for v in err], chi2


# --------------------------------------------------------------------------- epochs
M1, M2 = 0.95, 1.58  # DR4 m1 and the dark mass (shortlist values)
VGRID = np.arange(-150.0, 150.1, 1.0)
CCF_MASK = (rl.LAM > 847.0) & (rl.LAM < 869.0)


def self_template(f, e, v):
    """Inverse-variance mean of epoch spectra shifted to the star's rest frame (-v)."""
    num = np.zeros(len(rl.LAM))
    den = np.zeros(len(rl.LAM))
    for fi, ei, vi in zip(f, e, v, strict=True):
        r, re = rl.doppler(fi, -vi), rl.doppler(ei, -vi)
        ok = np.isfinite(r) & np.isfinite(re) & (re > 0)
        num[ok] += r[ok] / re[ok] ** 2
        den[ok] += 1 / re[ok] ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def alpha_fit(f, e, v1, v2, comp, prim_rest=None):
    """Flux ratio of a companion with spectrum ``comp`` (rest frame) at velocities v2. The
    primary is ``prim_rest`` (rest frame) at v1, or by default the self-built mean of the same
    epochs, which absorbs part of a companion that moves little relative to the primary."""
    p = self_template(f, e, v1) if prim_rest is None else prim_rest
    prim = np.array([rl.doppler(p, v) for v in v1])
    cmp_ = np.array([rl.doppler(comp, v) for v in v2])
    return rl.companion_alpha(f, e, prim, cmp_)


def scan_epoch(fi, ei, prim_t, comp, v1, vgrid, exclude=20.0):
    """alpha / sigma for a companion at each trial velocity in one epoch."""
    out = np.full(len(vgrid), np.nan)
    for k, v in enumerate(vgrid):
        if abs(v - v1) < exclude:
            continue
        a, s = rl.companion_alpha(fi, ei, prim_t, rl.doppler(comp, v))
        out[k] = a / s
    return out


def epoch_sets():
    """Star's epochs, comparison stars' epochs and mean spectra, templates."""
    c = cache()
    ep = pd.read_parquet(glob.glob(str(c / "rg" / "RvsEpochSpectrumGoldenSample_*.parquet"))[0])
    mean = pd.read_parquet(c / "rg" / "RvsMeanSpectrum_B212_001_003__rg1.parquet",
                           columns=["source_id", "flux", "flux_error", "is_contaminated"])  # fmt: skip
    ap = pd.read_parquet(c / "ap" / "ApRvs_B212_001_001.parquet",
                         columns=["source_id", *LABELS, "flags_gspspec_ann"])  # fmt: skip
    return ep, mean, ap


def median_template(mean, ap, teff, logg_min=4.4, snr_min=30):
    j = mean.merge(ap, on="source_id")
    j = j[j.teff_gspspec_ann.between(*teff) & (j.logg_gspspec_ann > logg_min) & ~j.is_contaminated]
    f = np.stack(j.flux.to_numpy()).astype(float)
    e = np.stack(j.flux_error.to_numpy()).astype(float)
    snr = np.nanmedian(f / e, axis=1)
    return np.nanmedian(f[snr > snr_min], axis=0), int(np.sum(snr > snr_min))


def cmd_epochs():
    import archive_sweep as aw
    from orbit import rv_shape

    ep, mean, ap = epoch_sets()
    t = aw.load_targets()
    t = t[t.source_id == STAR].iloc[0]
    fit = aw.gaia_epoch_fit(t)
    gamma, amp = fit["gamma"], fit["amp"]
    rv = pd.read_parquet(aw.SUB / "RvsEpochParametersSingle__ns_rv.parquet")
    s = ep[ep.source_id == STAR].merge(rv[rv.source_id == STAR], on=["source_id", "transit_id"],
                                       suffixes=("", "_rv"))  # fmt: skip
    s = s[s.rv_validity_flag.fillna(False).astype(bool)].sort_values("obs_time_rv")
    f = np.stack(s.flux.to_numpy()).astype(float)
    e = np.stack(s.flux_error.to_numpy()).astype(float)
    v1 = s.radial_velocity.to_numpy(float)
    v1_model = gamma + amp * rv_shape(s.obs_time_rv.to_numpy(), t.period, t.t_peri_gaia,
                                      t.eccentricity, t.arg_periastron)  # fmt: skip
    gmean = np.array(mean[mean.source_id == STAR].flux.iloc[0], float)
    snr_ep = np.nanmedian(f / e, axis=1)
    print(f"star: {len(s)} epochs with spectra and valid RVs; per-pixel S/N median "
          f"{np.median(snr_ep):.1f} (range {snr_ep.min():.1f}-{snr_ep.max():.1f}); "
          f"gamma {gamma:.2f}, amplitude {amp:.2f} km/s")  # fmt: skip

    # 1. CCF of each epoch against Gaia's mean spectrum: peak velocity and width
    rows = []
    for i in range(len(s)):
        c = rl.ccf(f[i], e[i], gmean, VGRID, mask=CCF_MASK)
        vp, sig, h = rl.peak_fit(VGRID, c)
        rows.append({"transit_id": int(s.transit_id.iloc[i]), "t": float(s.obs_time_rv.iloc[i]),
                     "snr": snr_ep[i], "v_gaia": v1[i], "v_model": v1_model[i], "v_ccf": vp,
                     "ccf_sigma": sig, "ccf_peak": h})  # fmt: skip
    st = pd.DataFrame(rows)
    st["sep"] = (1 + M1 / M2) * np.abs(st.v_model - gamma)  # primary-companion separation
    print(f"  CCF v - Gaia RV: median {np.median(st.v_ccf - st.v_gaia):+.2f}, rms "
          f"{np.std(st.v_ccf - st.v_gaia):.2f} km/s")  # fmt: skip

    # comparison: label-similar stars with golden-sample epochs in the same row group
    cmpids = ap[ap.teff_gspspec_ann.between(5800, 6500) & ap.logg_gspspec_ann.between(3.8, 4.5)
                & ap.mh_gspspec_ann.between(-1.0, -0.3)].source_id  # fmt: skip
    cmpids = sorted(set(cmpids) & set(ep.source_id) & set(mean.source_id) - {STAR})
    crow, null_scan = [], []
    ktemp, nk = median_template(mean, ap, (4300, 4900))
    for sid in cmpids:
        ce = ep[ep.source_id == sid]
        cf = np.stack(ce.flux.to_numpy()).astype(float)
        cerr = np.stack(ce.flux_error.to_numpy()).astype(float)
        cm = np.array(mean[mean.source_id == sid].flux.iloc[0], float)
        vs = []
        for i in range(len(ce)):
            c = rl.ccf(cf[i], cerr[i], cm, VGRID, mask=CCF_MASK)
            vp, sig, h = rl.peak_fit(VGRID, c)
            vs.append(vp)
            crow.append({"source_id": sid, "snr": float(np.nanmedian(cf[i] / cerr[i])),
                         "ccf_sigma": sig, "v_ccf": vp})  # fmt: skip
        vs = np.array(vs)
        pt = self_template(cf, cerr, vs)
        for i in range(len(ce)):
            sc = scan_epoch(cf[i], cerr[i], rl.doppler(pt, vs[i]), ktemp, vs[i], VGRID[::2])
            null_scan.append(np.nanmax(np.abs(sc)))
    cmp_ = pd.DataFrame(crow)
    cmp_["v_rms_star"] = cmp_.groupby("source_id").v_ccf.transform("std")
    single = cmp_[cmp_.v_rms_star < 5]  # comparison epochs of apparently single stars
    match = single[single.snr.between(0.7 * np.median(snr_ep), 1.4 * np.median(snr_ep))]
    sp_w = float(st.ccf_sigma.corr(st.sep, method="spearman"))
    a = np.vstack([np.ones(len(st)), st.sep]).T
    ok = np.isfinite(st.ccf_sigma)
    coef, _res, *_ = np.linalg.lstsq(a[ok], st.ccf_sigma[ok], rcond=None)
    rms = np.std(st.ccf_sigma[ok] - a[ok] @ coef)
    cov = np.linalg.inv(a[ok].T @ a[ok]) * rms**2
    print(f"  CCF width (Gaussian sigma): star median {st.ccf_sigma.median():.2f} km/s "
          f"(scatter {1.4826 * np.median(np.abs(st.ccf_sigma - st.ccf_sigma.median())):.2f}); "
          f"{len(cmpids)} comparison stars, {len(match)} epochs at matched S/N: median "
          f"{match.ccf_sigma.median():.2f} (scatter "
          f"{1.4826 * np.median(np.abs(match.ccf_sigma - match.ccf_sigma.median())):.2f})")  # fmt: skip
    print(f"  width vs separation: Spearman {sp_w:+.2f}, slope {coef[1]:+.3f} +- "
          f"{np.sqrt(cov[1, 1]):.3f} km/s per km/s")  # fmt: skip

    # 2. companion on the outer orbit (scenario A): flux-ratio fit with injection-recovery
    v2 = gamma - (M1 / M2) * (v1_model - gamma)
    mtemp, nm = median_template(mean, ap, (3500, 4100), logg_min=4.3, snr_min=15)
    temps = {"same as primary (G)": gmean, f"K dwarf (median of {nk})": ktemp,
             f"early M dwarf (median of {nm})": mtemp}  # fmt: skip
    # primary model: (i) the self-built mean of the epochs; (ii) the label model's prediction
    # for the star (``sprocess``), which cannot absorb a companion but may not match exactly
    pfile = OUTD / "rvs_sprocess_pred_star.npy"
    prims = {"self": None, "label model": np.load(pfile) if pfile.exists() else None}
    scen_a = {}
    for pname, prest in prims.items():
        if pname != "self" and prest is None:
            continue
        for name, comp in temps.items():
            recs = []
            for ainj in [0.0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4]:
                cmp_t = np.array([rl.doppler(comp, v) for v in v2])
                fi = (1 - ainj) * f + ainj * np.where(np.isfinite(cmp_t), cmp_t, 1.0)
                a_hat, a_sig = alpha_fit(fi, e, v1, v2, comp, prest)
                recs.append({"alpha_inj": ainj, "alpha_hat": a_hat, "alpha_sig": a_sig,
                             "snr": a_hat / a_sig})  # fmt: skip
            r = pd.DataFrame(recs)
            eff = np.polyfit(r.alpha_inj, r.alpha_hat, 1)[0]  # recovered per injected
            # the injected flux ratio at which the fit reaches 3 sigma, given this data's offset
            lim = float(np.interp(3.0, r.snr, r.alpha_inj, right=np.nan)) \
                if r.snr.is_monotonic_increasing else np.nan  # fmt: skip
            key = f"{pname} | {name}"
            scen_a[key] = {"alpha_hat": float(r.alpha_hat.iloc[0]),
                           "alpha_sig": float(r.alpha_sig.iloc[0]), "efficiency": float(eff),
                           "inj_at_3sigma": lim, "injection": r.to_dict("records")}  # fmt: skip
            print(f"  scenario A [{key}]: alpha = {r.alpha_hat.iloc[0]:+.4f} +- "
                  f"{r.alpha_sig.iloc[0]:.4f}; efficiency {eff:.2f}; injected flux ratio "
                  f"giving 3 sigma: {lim:.3f}")  # fmt: skip

    # 3. a second star at any velocity in any single epoch (scenario B), K-dwarf template
    p = self_template(f, e, v1)
    smax, sig_ep = [], []
    for i in range(len(s)):
        sc = scan_epoch(f[i], e[i], rl.doppler(p, v1[i]), ktemp, v1[i], VGRID[::2])
        smax.append(np.nanmax(np.abs(sc)))
        _, s_ = rl.companion_alpha(f[i], e[i], rl.doppler(p, v1[i]),
                                    rl.doppler(ktemp, v1[i] + 60.0))  # fmt: skip
        sig_ep.append(s_)
    null = np.array(null_scan)
    thr = float(np.quantile(null, 0.99))
    st["scan_max_abs_snr"] = smax
    st["alpha_sig_K_60kms"] = sig_ep
    print(f"  scenario B: star's per-epoch max |alpha/sigma| over v2: median "
          f"{np.median(smax):.2f}, max {np.max(smax):.2f}; comparison epochs ({len(null)}): "
          f"median {np.median(null):.2f}, 99th pct {thr:.2f}; epochs above it: "
          f"{int(np.sum(np.array(smax) > thr))}; per-epoch alpha sigma (K, 60 km/s off) median "
          f"{np.median(sig_ep):.3f}")  # fmt: skip

    summ = {"gamma": gamma, "amp": amp, "n_epochs": len(s), "snr_epoch_median": float(np.median(snr_ep)),
            "ccf_minus_gaia_median": float(np.median(st.v_ccf - st.v_gaia)),
            "ccf_minus_gaia_rms": float(np.std(st.v_ccf - st.v_gaia)),
            "width_star_median": float(st.ccf_sigma.median()),
            "width_cmp_median": float(match.ccf_sigma.median()),
            "width_cmp_scatter": float(1.4826 * np.median(np.abs(match.ccf_sigma - match.ccf_sigma.median()))),
            "n_cmp_stars": len(cmpids), "n_cmp_epochs_matched": len(match),
            "width_sep_spearman": sp_w, "width_sep_slope": float(coef[1]),
            "width_sep_slope_err": float(np.sqrt(cov[1, 1])),
            "scenario_A": scen_a, "scenario_B": {
                "star_max_snr": float(np.max(smax)), "star_median_snr": float(np.median(smax)),
                "null_median": float(np.median(null)), "null_p99": thr, "n_null": len(null),
                "n_epochs_above_p99": int(np.sum(np.array(smax) > thr)),
                "alpha_sigma_epoch_median": float(np.median(sig_ep))}}  # fmt: skip
    OUTD.mkdir(parents=True, exist_ok=True)
    st.to_parquet(OUTD / "rvs_epochs_star.parquet", index=False)
    (OUTD / "rvs_epochs.json").write_text(json.dumps(summ, indent=1, default=float))


# --------------------------------------------------------------------------- AIP TAP
def aip(adql: str, wait_s: float = 600.0, tries: int = 8) -> pd.DataFrame:
    """ADQL on the AIP Gaia TAP mirror (anonymous async jobs, as ``dr3_nss.query``), with a
    file cache and a back-off while the shared anonymous queue is full ("Too many active
    jobs", HTTP 400) or the server answers 5xx."""
    import hashlib
    import io
    import time

    import requests

    from oddball.common.http import ANON_USER_AGENT

    f = cache() / "aip" / (hashlib.sha1(adql.encode()).hexdigest()[:20] + ".csv")
    if f.exists():
        return pd.read_csv(f)
    h = {"User-Agent": ANON_USER_AGENT}
    for k in range(tries):
        r = requests.post("https://gaia.aip.de/tap/async", data={
            "REQUEST": "doQuery", "LANG": "ADQL", "QUERY": adql, "FORMAT": "csv",
            "PHASE": "RUN"}, headers=h, timeout=60, allow_redirects=False)  # fmt: skip
        job = r.headers.get("Location")
        if r.status_code in (200, 303) and job:
            break
        busy = "Too many active jobs" in r.text or r.status_code >= 500 or r.status_code == 429
        if not busy or k == tries - 1:
            raise RuntimeError(f"AIP TAP: HTTP {r.status_code} {r.text[-300:]}")
        print(f"  AIP busy (HTTP {r.status_code}), retry in {30 * (k + 1)} s", flush=True)
        time.sleep(30 * (k + 1))
    t0 = time.time()
    while time.time() - t0 < wait_s:
        try:
            ph = requests.get(job + "/phase", headers=h, timeout=60).text.strip()
        except requests.RequestException:
            ph = "?"
        if ph == "COMPLETED":
            res = requests.get(job + "/results/result", headers=h, timeout=300)
            res.raise_for_status()
            d = pd.read_csv(io.StringIO(res.text))
            f.parent.mkdir(parents=True, exist_ok=True)
            d.to_csv(f, index=False)
            f.with_suffix(".adql").write_text(adql)
            return d
        if ph in ("ERROR", "ABORTED"):
            raise RuntimeError(f"AIP TAP job {ph}: {job}")
        time.sleep(3)
    raise RuntimeError(f"AIP TAP job did not finish in {wait_s} s: {job}")


# --------------------------------------------------------------------------- inventory
def cmd_inventory():
    """Which Gaia spectra and GSP-Spec values exist for the star, DR3 and DR4."""
    import rvs_fetch as rf
    from bucket import read_sources
    out = {"source_id": STAR}
    try:
        g3 = aip("SELECT source_id, has_rvs, has_xp_continuous, has_xp_sampled, grvs_mag, "
                 "rv_expected_sig_to_noise, rv_nb_transits, vbroad FROM gaiadr3.gaia_source "
                 f"WHERE source_id = {STAR}", tries=2)  # fmt: skip
        a3 = aip(f"SELECT * FROM gaiadr3.astrophysical_parameters WHERE source_id = {STAR}",
                 tries=2)  # fmt: skip
        out["dr3_source"] = "AIP TAP"
    except RuntimeError as e:
        # the same two AIP answers saved earlier the same day (05:55 UTC, 4 Dec 2026)
        print(f"  AIP unavailable ({str(e)[:80]}); using the saved answers")
        g3 = pd.read_csv(cache() / "dr3_gs_star.csv")
        a3 = pd.read_csv(cache() / "dr3_ap_star.csv")
        out["dr3_source"] = "AIP TAP answers saved 2026-12-04 05:55 UTC (AIP queue full later)"
    out["dr3_gaia_source"] = g3.iloc[0].to_dict()
    ab = [c for c in a3.columns if c.endswith("_gspspec") and "fe" in c]
    out["dr3_gspspec"] = {k: a3.iloc[0][k] for k in ["teff_gspspec", "logg_gspspec",
                                                     "mh_gspspec", "alphafe_gspspec",
                                                     "flags_gspspec"]}  # fmt: skip
    out["dr3_abundances_non_null"] = {k: a3.iloc[0][k] for k in ab if pd.notna(a3.iloc[0][k])}
    out["dr3_abundance_columns_checked"] = ab
    ap4 = rf.read_region_table("Astrophysical_parameters/ApRvs", STAR)
    ch4 = rf.read_region_table("Astrophysical_parameters/ApChem", STAR)
    ep4 = rf.read_region_table("Astrophysical_parameters/ApRvsEpoch", STAR)
    r = ap4[ap4.source_id == STAR].iloc[0]
    out["dr4_gspspec"] = {k: r[k] for k in ["teff_gspspec_calib", "logg_gspspec_calib",
                                            "mh_gspspec_calib", "alphafe_gspspec_calib",
                                            "flags_gspspec", *LABELS, "flags_gspspec_ann"]}  # fmt: skip
    c = ch4[ch4.source_id == STAR].iloc[0]
    out["dr4_apchem_non_null"] = {k: c[k] for k in ch4.columns
                                  if k not in ("source_id", "solution_id") and pd.notna(c[k])}  # fmt: skip
    out["dr4_apchem_s_process"] = {k: c[k] for k in ch4.columns
                                   if k.split("_")[0] in ("cefe", "zrfe", "ndfe")}  # fmt: skip
    out["dr4_aprvsepoch_rows"] = int((ep4.source_id == STAR).sum())
    m = rf.read_rowgroup(rf.MEAN, STAR, rf.MEAN_COLS)
    mr = m[m.source_id == STAR].iloc[0]
    band = (rl.LAM > 848) & (rl.LAM < 868)
    f, e = np.array(mr.flux, float), np.array(mr.flux_error, float)
    out["dr4_rvs_mean"] = {k: mr[k] for k in ["combined_transits", "combined_ccds",
                                              "deblended_ccds", "is_contaminated",
                                              "has_spikes", "invalid_radial_velocity"]}  # fmt: skip
    out["dr4_rvs_mean"]["snr_per_pixel_median"] = float(np.nanmedian(f[band] / e[band]))
    ep = rf.read_rowgroup(rf.EPOCH, STAR, rf.EPOCH_COLS)
    out["dr4_rvs_epoch_spectra"] = int((ep.source_id == STAR).sum())
    dbl = rf.read_region_table("Spectroscopy/RvsEpochParametersDouble", STAR)
    out["dr4_rvs_epoch_parameters_double_rows"] = int((dbl.source_id == STAR).sum())
    xs = read_sources("Spectroscopy/XpSummary", [STAR])
    out["dr4_xp_summary_rows"] = len(xs)
    if len(xs):
        out["dr4_xp_summary"] = {k: xs.iloc[0][k] for k in xs.columns
                                 if any(t in k for t in ("n_transits", "n_measurements",
                                                         "n_relevant"))}  # fmt: skip
    out["bytes_fetched_this_run"] = rf.bytes_fetched()
    OUTD.mkdir(parents=True, exist_ok=True)
    (OUTD / "rvs_inventory.json").write_text(json.dumps(out, indent=1, default=str))
    print(json.dumps(out, indent=1, default=str)[:6000])


# --------------------------------------------------------------------------- infrared
IR_RADIUS_DEG = 1.0
BANDS = ["Jmag", "Hmag", "Kmag", "W1mag", "W2mag", "W3mag"]
DIST_PC = 354.0  # shortlist distance (DR4 parallax 2.773 mas with the tentative bias)


def cmd_ir():
    """G minus infrared colours of the star against Gaia-colour twins in a 1-degree cone."""
    import archive_sweep as aw

    ra, dec = 301.930, -39.802
    # Gaia DR3 from the VizieR mirrors (the AIP TAP anonymous queue was full on 4 Dec 2026)
    gv = aw.vizier("I/355/gaiadr3", ra, dec, IR_RADIUS_DEG * 3600, out_max=50000,
                   extra={"-out": "Source,RA_ICRS,DE_ICRS,Plx,RPlx,pmRA,pmDE,RUWE,Gmag,BP-RP,"
                                  "GRVSmag,logg", "RPlx": ">10", "Gmag": "<15.5"},
                   all_cols=False, timeout=300)  # fmt: skip
    g = next(iter(gv.values())).rename(columns={
        "Source": "source_id", "RA_ICRS": "ra", "DE_ICRS": "dec", "Plx": "parallax",
        "pmRA": "pmra", "pmDE": "pmdec", "RUWE": "ruwe", "Gmag": "phot_g_mean_mag",
        "BP-RP": "bp_rp", "GRVSmag": "grvs_mag", "logg": "logg_gspphot"})  # fmt: skip
    g["source_id"] = g.source_id.astype("int64")
    cols = "RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,Jmag,e_Jmag,Hmag," \
           "e_Hmag,Kmag,e_Kmag,ccf,ex,qph"  # fmt: skip
    w = aw.vizier("II/328/allwise", ra, dec, IR_RADIUS_DEG * 3600, out_max=50000,
                  extra={"-out": cols, "W1mag": "<14"}, all_cols=False, timeout=300)  # fmt: skip
    w = next(iter(w.values()))
    # control: the star itself must come back, and the answer must not be cut off
    print(f"cone: {len(g)} Gaia DR3 stars (parallax/error > 10, G < 15.5), {len(w)} AllWISE "
          f"rows (W1 < 14)")  # fmt: skip
    # Gaia (J2016) -> AllWISE mean epoch ~2010.5
    from orbit import propagate

    gra, gdec = propagate(g.ra, g.dec, g.pmra.fillna(0), g.pmdec.fillna(0), 2016.0, 2010.5)
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    c1 = SkyCoord(np.asarray(gra) * u.deg, np.asarray(gdec) * u.deg)
    c2 = SkyCoord(w.RAJ2000.to_numpy(float) * u.deg, w.DEJ2000.to_numpy(float) * u.deg)
    idx, sep, _ = c1.match_to_catalog_sky(c2)
    g = g.assign(**{b: np.where(sep.arcsec < 1.0, w[b].to_numpy(float)[idx], np.nan)
                    for b in BANDS + [f"e_{b}" for b in BANDS]})  # fmt: skip
    for k in ("ccf", "ex", "qph"):
        g[k] = np.where(sep.arcsec < 1.0, w[k].astype(str).to_numpy()[idx], "")
    g["sep_wise"] = sep.arcsec
    star = g[g.source_id == STAR]
    if not len(star) or not np.isfinite(star.Kmag.iloc[0]):
        raise SystemExit("control failed: the star itself is not matched in the cone")
    st = star.iloc[0]
    g["MG"] = g.phot_g_mean_mag + 5 * np.log10(g.parallax / 100)
    # the star's DR3 parallax (4.12 mas, RUWE 13) is pulled by the orbit: use DR4's distance
    g.loc[g.source_id == STAR, "MG"] = st.phot_g_mean_mag - 5 * np.log10(DIST_PC / 10)
    st = g[g.source_id == STAR].iloc[0]
    clean = (g.ccf.str.startswith("0000") & (g.ex.astype(str) == "0") & (g.ruwe < 1.4))
    tw = (clean & (g.source_id != STAR) & ((g.bp_rp - st.bp_rp).abs() < 0.04)
          & ((g.MG - st.MG).abs() < 0.6) & (g.e_Kmag < 0.05))  # fmt: skip
    print(f"star: G {st.phot_g_mean_mag:.3f}, BP-RP {st.bp_rp:.3f}, M_G {st.MG:.2f}; "
          f"{tw.sum()} twins (|dBP-RP| < 0.04, |dM_G| < 0.6, clean AllWISE)")  # fmt: skip
    res = {}
    for b in BANDS:
        y = (g.phot_g_mean_mag - g[b])[tw & g[b].notna()]
        x = g.bp_rp[tw & g[b].notna()]
        if len(y) < 8:
            continue
        p = np.polyfit(x, y, 1)
        r = y - np.polyval(p, x)
        sd = 1.4826 * np.median(np.abs(r - np.median(r)))
        val = (st.phot_g_mean_mag - st[b]) - np.polyval(p, st.bp_rp) - np.median(r)
        np.hypot(sd, st[f"e_{b}"]) if np.isfinite(st[f"e_{b}"]) else sd
        up = max(val, 0.0) + 3 * sd
        res[b] = {"star_colour": float(st.phot_g_mean_mag - st[b]), "excess_mag": float(val),
                  "twin_sd_mag": float(sd), "n_twins": len(y), "z": float(val / sd),
                  "excess_3sigma_upper_mag": float(up),
                  "max_extra_light_fraction": rl.excess_fraction_limit(up)}  # fmt: skip
        print(f"  G-{b[:-3]}: star {st.phot_g_mean_mag - st[b]:.3f}, excess {val:+.3f} "
              f"(twin sd {sd:.3f}, z {val / sd:+.2f}, n {len(y)}); 3-sigma room for "
              f"{100 * res[b]['max_extra_light_fraction']:.1f}% extra light")  # fmt: skip
    dm = 5 * np.log10(DIST_PC / 10)
    mks_tot = st.Kmag - dm
    fk = res["Kmag"]["max_extra_light_fraction"]
    mk_single = mks_tot - 2.5 * np.log10(fk)
    mk_pair = mks_tot - 2.5 * np.log10(fk / 2)
    out = {"star": {k: float(st[k]) for k in ["phot_g_mean_mag", "bp_rp", "MG", *BANDS]},
           "n_twins": int(tw.sum()), "colours": res, "M_Ks_total": float(mks_tot),
           "Ks_fraction_limit": fk,
           "single_M_dwarf": {"M_Ks": float(mk_single), "mass": float(rl.mann19_mass(mk_single))},
           "equal_pair_each": {"M_Ks": float(mk_pair), "mass": float(rl.mann19_mass(mk_pair))}}  # fmt: skip
    print(f"  Ks: room for {100 * fk:.1f}% extra light -> one M dwarf with M_Ks >= "
          f"{mk_single:.2f} (<= {out['single_M_dwarf']['mass']:.2f} Msun, Mann+2019), or two "
          f"equal ones with M_Ks >= {mk_pair:.2f} each (<= "
          f"{out['equal_pair_each']['mass']:.2f} Msun each)")  # fmt: skip

    # RVS flux ratio -> companion type: empirical M_GRVS -> M_Ks of single dwarfs in the cone
    dw = g[clean & g.grvs_mag.notna() & g.Kmag.notna() & (g.logg_gspphot > 4.2)].copy()
    dw["MGRVS"] = dw.grvs_mag + 5 * np.log10(dw.parallax / 100)
    dw["MKs"] = dw.Kmag + 5 * np.log10(dw.parallax / 100)
    st_mgrvs = st.grvs_mag - dm
    rel = []
    for a in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3):
        mc = st_mgrvs - 2.5 * np.log10(a / (1 - a))
        near = dw[(dw.MGRVS - mc).abs() < 0.25]
        mk = float(near.MKs.median()) if len(near) >= 5 else np.nan
        rel.append({"alpha": a, "M_GRVS": float(mc), "M_Ks_median": mk, "n": len(near),
                    "mass_mann19": float(rl.mann19_mass(mk)) if 4 <= mk <= 11 else np.nan})  # fmt: skip
    out["rvs_flux_ratio_to_companion"] = rel
    out["star_M_GRVS"] = float(st_mgrvs)
    print("  RVS flux ratio -> companion:", [(r["alpha"], round(r["M_GRVS"], 2),
                                              round(r["M_Ks_median"], 2), r["n"],
                                              round(r["mass_mann19"], 2)) for r in rel])  # fmt: skip
    OUTD.mkdir(parents=True, exist_ok=True)
    (OUTD / "rvs_ir.json").write_text(json.dumps(out, indent=1, default=float))


# --------------------------------------------------------------------------- figure
def cmd_figure():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = pd.read_parquet(OUTD / "rvs_sprocess_sample.parquet")
    summ = json.loads((OUTD / "rvs_sprocess.json").read_text())
    z = np.load(OUTD / "rvs_sprocess_spectra.npz")
    ids = list(z["source_id"])
    tw = d[d.twin].source_id.tolist()
    ti = [ids.index(s) for s in tw]
    si = ids.index(STAR)
    cdf = pd.DataFrame(summ["controls"]).sort_values("snr", ascending=False)
    cid = int(cdf.source_id.iloc[0])  # read the int column before a mixed row turns it float
    ctrl = cdf.iloc[0]
    ci = ids.index(cid)
    lam = rl.LAM
    win = (lam > 850.85) & (lam < 853.1)
    phi = rl.line_profile(lam, *rl.LINES["Ce"])
    lim = summ["injection_Ce"]["threshold_mA"] - summ["lines"]["Ce"]["twin_resid_median_mA"]

    fig, ax = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True,
                           gridspec_kw={"height_ratios": [2.2, 1.4]})  # fmt: skip
    tf = z["flux"][ti][:, win]
    ax[0].fill_between(lam[win], *np.nanpercentile(tf, [16, 84], axis=0), color="0.8",
                       label=f"{len(ti)} twins, 16-84%")  # fmt: skip
    ax[0].plot(lam[win], np.nanmedian(tf, axis=0), color="0.45", lw=1, label="twins, median")
    ax[0].errorbar(lam[win], z["flux"][si][win], z["err"][si][win], fmt=".", ms=3, color="C0",
                   elinewidth=0.6, label=f"{STAR} (S/N {d[d.source_id == STAR].snr.iloc[0]:.0f})")  # fmt: skip
    ax[0].plot(lam[win], z["flux"][ci][win] - 0.25, color="C3", lw=1,
               label=f"control: GALAH Ba dwarf, [Ce/Fe] {ctrl.galah_ce_fe:+.2f} (S/N "
                     f"{ctrl.snr:.0f}), shifted -0.25")  # fmt: skip
    ax[0].plot(lam[win], z["pred"][ci][win] - 0.25, color="C3", lw=0.8, ls=":",
               label="its label-model prediction")  # fmt: skip
    for el, (cen, w) in rl.LINES.items():
        c0 = float(np.average(cen, weights=w))
        if lam[win][0] < c0 < lam[win][-1]:
            for a in ax:
                a.axvline(c0, color="C2", lw=0.8, ls="--")
            ax[0].text(c0, 1.035, f"{el} II", color="C2", ha="center", fontsize=8)
    ax[0].set_ylim(0.45, 1.07)
    ax[0].set_ylabel("normalised flux")
    ax[0].legend(fontsize=7, loc="lower left", ncol=1)
    r = z["flux"][si] - z["pred"][si]
    ax[1].errorbar(lam[win], r[win], z["err"][si][win], fmt=".", ms=3, color="C0",
                   elinewidth=0.6, label="star minus label model")  # fmt: skip
    tr = z["flux"][ti] - z["pred"][ti]
    ax[1].fill_between(lam[win], *np.nanpercentile(tr[:, win], [16, 84], axis=0), color="0.85",
                       label="twins minus model, 16-84%")  # fmt: skip
    ax[1].plot(lam[win], -lim * 1e-4 * phi[win], color="C2", lw=1.2,
               label=f"extra Ce line needed for 3 sigma ({lim:.0f} mA)")  # fmt: skip
    ax[1].axhline(0, color="0.3", lw=0.6)
    ax[1].set_ylabel("residual")
    ax[1].set_xlabel("vacuum wavelength (nm), star's rest frame")
    ax[1].legend(fontsize=7, loc="lower right")
    L = summ["lines"]["Ce"]
    fig.suptitle(f"Gaia DR4 RVS mean spectrum around Ce II 851.4 nm: extra Ce line "
                 f"{L['excess_mA']:+.0f} +- {L['twin_resid_sigma_mA']:.0f} mA vs twins", fontsize=10)  # fmt: skip
    fig.tight_layout()
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG, dpi=130)
    print(f"wrote {FIG}")


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["fetch", "inventory", "sprocess", "epochs", "ir", "figure"])
    a = ap.parse_args(argv)
    {"fetch": cmd_fetch, "inventory": cmd_inventory, "sprocess": cmd_sprocess,
     "epochs": cmd_epochs, "ir": cmd_ir, "figure": cmd_figure}[a.cmd]()


if __name__ == "__main__":
    main()
