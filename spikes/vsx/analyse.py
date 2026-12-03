"""Period, epoch, depths, durations, odd/even, spots and flares for one eclipsing binary (VSX package).

Inputs (fetch_lc.py): <main>/data/vsx/lc/{tess,gaia,ztf}/<gaia_id>.parquet.

TESS. One light curve per sector: TESS-SPOC PDCSAP where it exists (crowding-corrected), otherwise
QLP SAP_FLUX (raw aperture flux; QLP's KSPSAP spline can eat eclipses). Quality == 0 only. Each
sector is normalised, the eclipses are masked with the starting ephemeris (+-0.07 d), and a 0.75-d
biweight (wotan, as in cool/ebscan.py) fitted to the rest is divided out.
Method.
  1. Global shape: trapezoid (depth, T14, flat fraction) for the primary and the secondary, each
     model averaged over the point's own exposure (1800/600/200 s), fitted by least squares.
  2. Timings: every eclipse with points on both sides of its centre is refitted with the global
     shape held fixed (free: centre, depth, baseline). Error: least-squares covariance scaled by the
     residual rms.
  3. Ephemeris: weighted linear fit T = T_ref + P E to the primary timings; errors inflated by
     sqrt(chi2/dof) when the timings scatter more than their errors. Secondaries give an
     independent period and the secondary phase.
  4. Half/double-period checks: primary vs secondary depths and durations (if the true period were
     P/2 they would be one population); even vs odd cycles of each type (if it were 2P they would
     split).
  5. Out-of-eclipse variability: Lomb-Scargle of the normalised (not detrended) flux with eclipses
     masked, per sector. Flares: >= 2 consecutive points above +4 sigma of the detrended flux
     (200-s and 600-s sectors only; a 30-min point smears a flare).
  6. Ground and Gaia: the same ephemeris folds Gaia DR4 G (0.7" resolution) and ZTF g/r (catflags
     0); depth per band from the global shape scaled by a free depth.
Writes <main>/data/vsx/analysis_<tic>.json and the two figures in docs/img/.

Usage: python -I spikes/vsx/analyse.py TIC GAIA_ID [--P 3.0078184 --tc 2744.8715 --ph2 0.4987]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ephem as E

MAIN = Path.home() / "Projects" / "oddball-worlds"
LCD = MAIN / "data" / "vsx" / "lc"
GAIA_T0_JD = 2455197.5  # Gaia epoch-photometry times: BJD(TCB) - 2455197.5
HW_MASK = 0.07  # d, half-width of the eclipse mask for detrending (T14/2 ~ 0.029 d)


# ------------------------------------------------------------------------------------- TESS
def load_tess(gid: int) -> pd.DataFrame:
    d = pd.read_parquet(LCD / "tess" / f"{gid}.parquet")
    keep = []
    for s, g in d.groupby("sector"):
        prods = set(g["product"])
        p = "TESS-SPOC" if "TESS-SPOC" in prods else ("SPOC" if "SPOC" in prods else "QLP")
        x = g[(g["product"] == p) & (g.quality == 0) & np.isfinite(g.flux) & (g.flux > 0)].copy()
        x["flux"] = x.flux / np.nanmedian(x.flux)
        x["flux_err"] = x.flux_err / np.nanmedian(g.flux[g["product"] == p])
        keep.append(x)
    out = pd.concat(keep, ignore_index=True).sort_values("time").reset_index(drop=True)
    out["expo"] = out.exptime / 86400.0
    return out


def in_eclipse(t, P, tc, ph2, hw=HW_MASK):
    d1 = np.abs((((t - tc) / P + 0.5) % 1 - 0.5) * P)
    d2 = np.abs((((t - tc) / P - ph2 + 0.5) % 1 - 0.5) * P)
    return (d1 < hw) | (d2 < hw)


def detrend(d: pd.DataFrame, P, tc, ph2, window=0.75):
    from wotan import flatten

    r = np.full(len(d), np.nan)
    trend = np.full(len(d), np.nan)
    m_ecl = in_eclipse(d.time.to_numpy(), P, tc, ph2)
    for s in d.sector.unique():
        m = (d.sector == s).to_numpy()
        t, f = d.time.to_numpy()[m], d.flux.to_numpy()[m]
        ff = np.where(m_ecl[m], np.nan, f)
        tr = flatten(t, ff, method="biweight", window_length=window, break_tolerance=0.5,
                     edge_cutoff=0, return_trend=True)[1]  # fmt: skip
        bad = ~np.isfinite(tr)
        good = np.isfinite(tr)
        if bad.any() and good.sum() > 10:
            tr[bad] = np.interp(t[bad], t[good], tr[good])
        trend[m] = tr
        r[m] = f / tr - 1.0
    d = d.copy()
    d["r"] = r
    d["trend"] = trend
    d["in_ecl"] = m_ecl
    return d[np.isfinite(d.r)].reset_index(drop=True)


def robust_sigma(x):
    x = np.asarray(x)[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


# --------------------------------------------------------------------------------- fitting
def fit_shape(dt, y, expo, t14_0=0.058):
    """Global trapezoid: free depth, T14, flat fraction, centre offset, baseline."""
    from scipy.optimize import least_squares

    def res(p):
        return E.binned_model(dt - p[3], expo, p[0], p[1], p[2]) + p[4] - y

    best = None
    for f0 in (0.05, 0.3, 0.6):
        for k in (0.8, 1.0, 1.3):
            p0 = [max(-np.percentile(y[np.abs(dt) < 0.01], 10), 0.05), t14_0 * k, f0, 0.0, 0.0]
            s = least_squares(
                res, p0, bounds=([0, 0.01, 0, -0.01, -0.05], [1, 0.3, 0.95, 0.01, 0.05])
            )
            if best is None or s.cost < best.cost:
                best = s
    J = best.jac
    s2 = 2 * best.cost / max(len(y) - 5, 1)
    err = np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J) * s2), 0, None))
    names = ["depth", "t14", "flat", "dt0", "base"]
    out = {n: float(v) for n, v in zip(names, best.x)}
    out.update({f"e_{n}": float(v) for n, v in zip(names, err)})
    out.update(n=len(y), rms=float(np.sqrt(s2)))
    return out


def fit_one(dt, y, expo, shape, sig):
    """One eclipse with the global shape fixed: free centre, depth, baseline (and slope)."""
    from scipy.optimize import least_squares

    def res(p):
        return (E.binned_model(dt - p[0], expo, p[1], shape["t14"], shape["flat"]) + p[2]
                + p[3] * dt - y) / sig  # fmt: skip

    s = least_squares(res, [0.0, shape["depth"], 0.0, 0.0],
                      bounds=([-0.03, 0, -0.1, -1], [0.03, 1, 0.1, 1]))  # fmt: skip
    J = s.jac
    chi2r = 2 * s.cost / max(len(y) - 4, 1)
    err = np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)) * max(chi2r, 1.0), 0, None))
    return s.x, err, chi2r


def timings(d, P, tc, ph2, shape1, shape2):
    rows = []
    t, r, ex = d.time.to_numpy(), d.r.to_numpy(), d.expo.to_numpy()
    for kind, off, shape in (("p", 0.0, shape1), ("s", ph2, shape2)):
        cyc = np.round((t - tc) / P - off)
        for c in np.unique(cyc):
            tc_k = tc + (c + off) * P
            m = np.abs(t - tc_k) < 2.5 * shape["t14"]
            if m.sum() < 8:
                continue
            dt = t[m] - tc_k
            half = shape["t14"] / 2
            n_in = np.sum(np.abs(dt) < half)
            # need points in eclipse on both sides of the centre and out-of-eclipse on both sides
            if not ((dt[np.abs(dt) < half] < 0).any() and (dt[np.abs(dt) < half] > 0).any()
                    and (dt < -half).sum() >= 2 and (dt > half).sum() >= 2):  # fmt: skip
                continue
            sec = int(d.sector.to_numpy()[m][0])
            sig = robust_sigma(r[m][np.abs(dt) > half * 1.2]) or 0.01
            x, e, chi2r = fit_one(dt, r[m], ex[m], shape, sig)
            rows.append({"kind": kind, "cycle": int(c), "sector": sec, "t_pred": float(tc_k),
                         "t": float(tc_k + x[0]), "e_t": float(e[0]), "depth": float(x[1]),
                         "e_depth": float(e[1]), "n": int(m.sum()), "n_in": int(n_in),
                         "chi2r": float(chi2r), "expo_s": float(np.median(ex[m]) * 86400)})  # fmt: skip
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- other surveys
def gaia_epochs(gid):
    f = LCD / "gaia" / f"{gid}.parquet"
    if not f.exists():
        return None
    d = pd.read_parquet(f)
    out = {}
    for band, tcol, fcol, ecol in (("G", "g_obs_time", "g_flux", "g_flux_error"),
                                   ("BP", "bp_obs_time", "bp_flux", "bp_flux_error"),
                                   ("RP", "rp_obs_time", "rp_flux", "rp_flux_error")):  # fmt: skip
        if fcol not in d:
            continue
        x = d[[tcol, fcol, ecol]].dropna()
        x = x[x[fcol] > 0]
        t = x[tcol].to_numpy(float) + GAIA_T0_JD - E.BTJD0
        fl = x[fcol].to_numpy(float)
        out[band] = pd.DataFrame({"time": t, "flux": fl, "flux_err": x[ecol].to_numpy(float)})
    return out


def ztf_epochs(gid):
    f = LCD / "ztf" / f"{gid}.parquet"
    if not f.exists():
        return None
    d = pd.read_parquet(f)
    out = {}
    for band in ("zg", "zr", "zi"):
        b = d[d.filtercode == band]
        if len(b) < 10:
            continue
        # one ZTF id per field/ccd/quadrant: normalise each id separately (zero points differ)
        fl = 10 ** (-0.4 * (b.mag.to_numpy() - 25))
        fl = (
            fl
            / b.groupby("oid")
            .mag.transform(lambda m: np.median(10 ** (-0.4 * (m - 25))))
            .to_numpy()
        )
        out[band] = pd.DataFrame({"time": b.hjd.to_numpy(float) - E.BTJD0, "flux": fl,
                                  "flux_err": b.magerr.to_numpy() / 1.0857 * fl,
                                  "mag": b.mag.to_numpy(), "oid": b.oid.to_numpy()})  # fmt: skip
    return out


def band_depths(df, P, tc, ph2, sh1, sh2, expo_d=0.0):
    """Out-of-eclipse level and depths of both eclipses in one survey band (shape from TESS)."""
    from scipy.optimize import least_squares

    t, f, e = df.time.to_numpy(), df.flux.to_numpy(), df.flux_err.to_numpy()
    ooe = ~in_eclipse(t, P, tc, ph2, hw=0.05)
    base = np.median(f[ooe])
    y = f / base - 1
    sig = np.maximum(e / base, robust_sigma(y[ooe]))
    dt1 = (((t - tc) / P + 0.5) % 1 - 0.5) * P
    dt2 = (((t - tc) / P - ph2 + 0.5) % 1 - 0.5) * P
    expo = np.full(len(t), expo_d)

    def res(p):
        m = (E.binned_model(dt1, expo, p[0], sh1["t14"], sh1["flat"])
             + E.binned_model(dt2, expo, p[1], sh2["t14"], sh2["flat"]) + p[2])  # fmt: skip
        return (m - y) / sig

    s = least_squares(res, [0.3, 0.3, 0.0], bounds=([0, 0, -0.1], [1, 1, 0.1]))
    chi2r = 2 * s.cost / max(len(y) - 3, 1)
    err = np.sqrt(np.clip(np.diag(np.linalg.pinv(s.jac.T @ s.jac)) * max(chi2r, 1), 0, None))
    n1 = int(np.sum(np.abs(dt1) < sh1["t14"] / 2))
    n2 = int(np.sum(np.abs(dt2) < sh2["t14"] / 2))
    mag_ooe = float(-2.5 * np.log10(base))  # instrumental, relative
    return {"n": len(t), "n_in_primary": n1, "n_in_secondary": n2,
            "depth1": float(s.x[0]), "e_depth1": float(err[0]),
            "depth2": float(s.x[1]), "e_depth2": float(err[1]), "chi2r": float(chi2r),
            "rms_ooe": float(robust_sigma(y[ooe])), "base_flux": float(base),
            "mag_ooe_rel": mag_ooe, "y": y, "sig": sig}  # fmt: skip


# ----------------------------------------------------------------------- spots and flares
def spots(d, P, tc, ph2):
    """Out-of-eclipse modulation per sector: Lomb-Scargle peak between 0.3 and 8 d (a sector lasts
    ~27 d; longer periods are not separable from pipeline trends) and the peak-to-peak of the
    out-of-eclipse flux folded on the ORBITAL period (20 phase bins), i.e. synchronised spots."""
    from astropy.timeseries import LombScargle

    rows = []
    for s, g in d.groupby("sector"):
        g = g[~g.in_ecl]
        if len(g) < 100:
            continue
        ls = LombScargle(g.time, g.flux)
        fr, pw = ls.autopower(
            minimum_frequency=1 / 8, maximum_frequency=1 / 0.3, samples_per_peak=20
        )
        i = int(np.argmax(pw))
        ph = (((g.time - tc) / P) % 1).to_numpy()
        b = pd.Series(g.flux.to_numpy()).groupby((ph * 20).astype(int)).median()
        rows.append({"sector": int(s), "product": str(g["product"].iloc[0]), "ls_period": float(1 / fr[i]),
                     "ls_power": float(pw[i]), "ptp_at_porb": float(b.max() - b.min()),
                     "phase_of_min_at_porb": float((b.idxmin() + 0.5) / 20), "n": len(g)})  # fmt: skip
    return rows


def flares(d, nsig=4.0):
    out = []
    for s, g in d.groupby("sector"):
        if g.expo.median() * 86400 > 700:
            continue
        g = g[~g.in_ecl]
        sg = robust_sigma(g.r)
        hi = (g.r > nsig * sg).to_numpy()
        t = g.time.to_numpy()
        # runs of >= 2 consecutive cadences above threshold
        i = 0
        while i < len(hi):
            if hi[i]:
                j = i
                while j + 1 < len(hi) and hi[j + 1] and t[j + 1] - t[j] < 3 * g.expo.median():
                    j += 1
                if j > i:
                    out.append({"sector": int(s), "t_peak": float(t[i:j + 1][np.argmax(g.r.to_numpy()[i:j + 1])]),
                                "peak": float(g.r.to_numpy()[i:j + 1].max()), "n_pts": int(j - i + 1),
                                "sigma": float(sg)})  # fmt: skip
                i = j + 1
            else:
                i += 1
    days = float(sum(g.time.max() - g.time.min() for s, g in d.groupby("sector")
                     if g.expo.median() * 86400 <= 700))  # fmt: skip
    return out, days


# ------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tic", type=int)
    ap.add_argument("gaia_id", type=int)
    ap.add_argument("--P", type=float, default=3.0078184316)
    ap.add_argument("--tc", type=float, default=2744.8715278)
    ap.add_argument("--ph2", type=float, default=0.4987)
    ap.add_argument("--no-plots", action="store_true")
    a = ap.parse_args()
    P, tc, ph2 = a.P, a.tc, a.ph2
    raw = load_tess(a.gaia_id)
    res = {"tic": a.tic, "gaia_id": a.gaia_id, "start": {"P": P, "tc_btjd": tc, "ph2": ph2}}
    res["tess_sectors"] = (raw.groupby("sector").agg(product=("product", "first"),
                           n=("time", "size"), expo_s=("exptime", "first"),
                           crowdsap=("crowdsap", "first")).reset_index().to_dict("records"))  # fmt: skip
    # two passes: the second uses the ephemeris and phase found by the first
    for it in range(2):
        d = detrend(raw, P, tc, ph2)
        t, r, ex = d.time.to_numpy(), d.r.to_numpy(), d.expo.to_numpy()
        dt1 = (((t - tc) / P + 0.5) % 1 - 0.5) * P
        dt2 = (((t - tc) / P - ph2 + 0.5) % 1 - 0.5) * P
        w1, w2 = np.abs(dt1) < 0.15, np.abs(dt2) < 0.15
        sh1 = fit_shape(dt1[w1], r[w1], ex[w1])
        sh2 = fit_shape(dt2[w2], r[w2], ex[w2])
        tm = timings(d, P, tc, ph2, sh1, sh2)
        tp, ts = tm[tm.kind == "p"], tm[tm.kind == "s"]
        fp = E.linear_ephemeris(tp.cycle, tp.t, tp.e_t)
        fs = E.linear_ephemeris(ts.cycle, ts.t, ts.e_t, ref_cycle=fp["ref_cycle"])
        P = fp["p"]
        tc = fp["t_ref"]  # new reference: the primary minimum nearest the weighted mean
        ph2_new = ((fs["t_ref"] - fp["t_ref"]) / P) % 1.0
        e_ph2 = float(np.hypot(fs["e_t_ref"], fp["e_t_ref"]) / P)
        ph2 = ph2_new
        print(f"pass {it}: P={P:.8f}+-{fp['e_p']:.8f} T0(BTJD)={tc:.6f}+-{fp['e_t_ref']:.6f} "
              f"ph2={ph2:.5f}+-{e_ph2:.5f} n_p={len(tp)} n_s={len(ts)} scale={fp['scale']:.2f}",
              flush=True)  # fmt: skip
    tm["cycle"] = np.round((tm.t_pred - tc) / P - np.where(tm.kind == "s", ph2, 0)).astype(int)
    res["shape_primary"], res["shape_secondary"] = sh1, sh2
    res["timings"] = tm.to_dict("records")
    res["ephem_primary"] = {k: v for k, v in fp.items() if k != "residuals"}
    res["ephem_secondary"] = {k: v for k, v in fs.items() if k != "residuals"}
    res["ph2"], res["e_ph2"] = float(ph2), e_ph2
    res["ecosw"] = E.ecosw(ph2)
    res["e_ecosw"] = float(np.pi / 2 * e_ph2)
    res["esinw"] = E.esinw(sh1["t14"], sh2["t14"])
    res["e_esinw"] = float(np.hypot(sh1["e_t14"], sh2["e_t14"]) / (sh1["t14"] + sh2["t14"]))
    # the period as seen by the secondaries alone (independent check)
    res["p_from_secondaries"] = (fs["p"], fs["e_p"])

    # half/double period checks (per-eclipse depths: same exposure class only, as 30-min points
    # make eclipses shallower)
    checks = {}
    for lab, sel in (("all", np.ones(len(tm), bool)), ("200s", (tm.expo_s < 300).to_numpy())):
        x = tm[sel]
        p_, s_ = x[x.kind == "p"], x[x.kind == "s"]
        checks[f"prim_vs_sec_{lab}"] = E.depth_difference_z(
            p_.depth, p_.e_depth, s_.depth, s_.e_depth
        )
        for k, y in (("prim", p_), ("sec", s_)):
            ev, od = y[y.cycle % 2 == 0], y[y.cycle % 2 == 1]
            if len(ev) > 1 and len(od) > 1:
                checks[f"{k}_even_vs_odd_{lab}"] = E.depth_difference_z(ev.depth, ev.e_depth, od.depth,
                                                                         od.e_depth)  # fmt: skip
    checks["t14_prim_vs_sec_z"] = float(
        (sh1["t14"] - sh2["t14"]) / np.hypot(sh1["e_t14"], sh2["e_t14"])
    )
    res["period_checks"] = checks

    # depths per exposure class (30-min points smear the eclipse; the 200-s fit is the cleanest)
    per_expo = {}
    for lab, sel in (("200s", ex < 300 / 86400), ("600s", np.abs(ex - 600 / 86400) < 1e-4),
                     ("1800s", ex > 1000 / 86400)):  # fmt: skip
        for kk, dtt in (("p", dt1), ("s", dt2)):
            m = sel & (np.abs(dtt) < 0.15)
            if m.sum() > 50:
                per_expo[f"{kk}_{lab}"] = fit_shape(dtt[m], r[m], ex[m])
    res["shape_by_exposure"] = per_expo
    # QLP vs TESS-SPOC depth on the sectors that have both (dilution handling differs)
    both = {}
    full = pd.read_parquet(LCD / "tess" / f"{a.gaia_id}.parquet")
    for s in (53, 73):
        for prod in ("QLP", "TESS-SPOC"):
            g = full[(full.sector == s) & (full["product"] == prod) & (full.quality == 0)
                     & np.isfinite(full.flux)].copy()  # fmt: skip
            if len(g) < 100:
                continue
            g["flux"] = g.flux / np.nanmedian(g.flux)
            g["expo"] = g.exptime / 86400
            gd = detrend(g, P, tc, ph2)
            dtt = (((gd.time - tc) / P + 0.5) % 1 - 0.5) * P
            m = (np.abs(dtt) < 0.15).to_numpy()
            both[f"S{s}_{prod}"] = fit_shape(
                dtt.to_numpy()[m], gd.r.to_numpy()[m], gd.expo.to_numpy()[m]
            )["depth"]
    res["pipeline_depths"] = both

    res["spots"] = spots(d, P, tc, ph2)
    fl, fdays = flares(d)
    res["flares"], res["flare_days"] = fl, fdays

    # Gaia DR4 and ZTF on the TESS ephemeris
    surveys = {}
    ga = gaia_epochs(a.gaia_id)
    if ga:
        for band, df in ga.items():
            surveys[f"gaia_{band}"] = band_depths(df, P, tc, ph2, sh1, sh2, expo_d=4.4 / 86400)
            surveys[f"gaia_{band}"]["df"] = df
    zt = ztf_epochs(a.gaia_id)
    if zt:
        for band, df in zt.items():
            surveys[f"ztf_{band}"] = band_depths(df, P, tc, ph2, sh1, sh2, expo_d=30 / 86400)
            surveys[f"ztf_{band}"]["df"] = df
            ooe = ~in_eclipse(df.time.to_numpy(), P, tc, ph2, hw=0.05)
            mags = df[ooe].groupby("oid").mag.agg(["median", "size"])
            surveys[f"ztf_{band}"]["mag_ooe_by_oid"] = {str(k): [float(v["median"]), int(v["size"])]
                                                        for k, v in mags.iterrows()}  # fmt: skip
            surveys[f"ztf_{band}"]["mag_ooe"] = float(np.median(df.mag[ooe]))
            surveys[f"ztf_{band}"]["mag_min_observed"] = float(df.mag.max())
    res["surveys"] = {k: {kk: vv for kk, vv in v.items() if kk not in ("y", "sig", "df")}
                      for k, v in surveys.items()}  # fmt: skip

    # epoch for VSX: the primary minimum at the reference cycle (near the data's weighted mean)
    bjd = tc + E.BTJD0
    gsrc = json.loads(max((MAIN / "data" / "vsx").glob(f"newness_{a.tic}_*.json"))
                      .read_text())["gaia_dr3_source"]["rows"][0]  # fmt: skip
    res["epoch_bjd_tdb"] = bjd
    res["epoch_hjd_utc"] = E.bjd_tdb_to_hjd_utc(bjd, gsrc["ra"], gsrc["dec"])
    res["e_epoch_d"] = fp["e_t_ref"]
    res["period"], res["e_period"] = P, fp["e_p"]
    res["baseline_d"] = float(tm.t.max() - tm.t.min())
    res["n_cycles_baseline"] = float(res["baseline_d"] / P)
    res["D_percent"] = float(100 * sh1["t14"] / P)
    res["e_D_percent"] = float(100 * sh1["e_t14"] / P)
    out = MAIN / "data" / "vsx" / f"analysis_{a.tic}.json"
    out.write_text(json.dumps(res, indent=1, default=float))
    print("wrote", out)
    summary = {k: res[k] for k in ("period", "e_period", "epoch_bjd_tdb", "epoch_hjd_utc", "e_epoch_d",
                                   "ph2", "e_ph2", "ecosw", "esinw", "D_percent", "baseline_d",
                                   "pipeline_depths", "flare_days")}  # fmt: skip
    print(json.dumps(summary, indent=1, default=float))
    print("shape p", {k: round(v, 5) for k, v in sh1.items()})
    print("shape s", {k: round(v, 5) for k, v in sh2.items()})
    print("by exposure", json.dumps({k: (round(v["depth"], 4), round(v["e_depth"], 4), round(v["t14"] * 24, 3))
                                     for k, v in per_expo.items()}))  # fmt: skip
    print("checks", json.dumps(checks, indent=0, default=float))
    print("surveys", json.dumps(res["surveys"], indent=0, default=float))
    print("spots", json.dumps(res["spots"]))
    print("flares", len(fl), "in", round(fdays, 1), "d", json.dumps(fl[:12]))
    if not a.no_plots:
        import figures

        figures.phase_plot(a.tic, res, d, surveys)


if __name__ == "__main__":
    main()
