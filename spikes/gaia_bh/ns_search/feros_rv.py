"""Ground-based FEROS spectra of 6687541573416724608: radial velocities and the orbit test.

The ESO archive holds reduced FEROS spectra (Phase 3 "ADP" products, R = 48000) of the standout
from El-Badry et al.'s follow-up programmes (docs/spikes/gaia_ns_search.md, "Ground-based FEROS
spectra of the standout"). Stages:

  fetch    find and download the ADP spectra: the star, IAU radial-velocity standards of similar
           type (Soubiran et al. 2018, J/A+A/616/A7) observed with FEROS in 2022-23, and
           El-Badry et al. 2026 FEROS targets observed on the same nights as the star (their
           published RVs, CaltechDATA 10.22002/0jxb3-ny611, are a same-night zero-point check).
  rv       RV of every spectrum: continuum-normalised cross-correlation against a PHOENIX
           template (vacuum -> air) in ~40 windows of 50 A between 4400 and 6800 A; the RV is
           the clipped mean over windows and its error the scatter / sqrt(N). Also: the
           velocity of the telluric O2 B and A bands (SkyCalc transmission model as template),
           which must sit at the barycentric correction the pipeline applied, and that
           correction recomputed with astropy.
  orbit    the DR4 (and DR3) orbit's predicted RV at each FEROS epoch with a Monte Carlo band
           (``archive_sweep.rv_forecast``: P, T_peri, e, omega drawn from their errors, gamma
           and amplitude refitted to Gaia's epoch RVs per draw), the measured-minus-predicted
           in sigma, the zero-point-free epoch differences, and an RV-only fit of Gaia + FEROS
           RVs with P, e, T_peri drawn from the astrometric orbit (``rv_standout.rv_basis`` /
           ``spectroscopic_m2``) for the companion mass.
  figure   DR4-predicted RV curve, Gaia epoch RVs and FEROS points on one time axis.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/feros_rv.py fetch|rv|orbit|figure

Downloads: ``<data>/gaia_dr4/ns_search/feros/`` (adp/, phoenix/, skycalc/). Outputs:
``outputs/gaia_bh/ns_search/feros_*.json|csv`` and ``results/gaia_bh/gaia_ns_feros_rvs.csv``.
"""

from __future__ import annotations

import json
import sys
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import feros_lines as fl
import numpy as np
import pandas as pd
from common import DR4, OUT, RESULTS, ROOT

from oddball.common.http import ANON_USER_AGENT

STAR = 6687541573416724608
DATA = DR4 / "ns_search" / "feros"
ADP = DATA / "adp"
PHX = DATA / "phoenix"
SKY = DATA / "skycalc" / "transmission_lasilla_air_440-800nm_R300k.fits"
ELB = DR4 / "ns_search" / "lit" / "elbadry2026" / "caltechdata" / "data_release" / "tables"
OUTD = OUT / "ns_search"
R_FEROS = 48000.0
DV = 0.25  # km/s per pixel of the CCF grid
LA_SILLA = (-70.7346, -29.2584, 2400.0)

# windows: 50 A from 4400 to 6800 A, minus broad Balmer lines, Na D (interstellar), telluric
# bands. A window is dropped if more than 30% of it is masked.
MASK = [(4840.0, 4885.0), (5885.0, 5900.0), (6270.0, 6330.0), (6460.0, 6600.0)]
WINDOWS = [(lo, lo + 50.0) for lo in np.arange(4400.0, 6800.0, 50.0)]
WINDOWS = [w for w in WINDOWS
           if sum(max(0.0, min(w[1], b) - max(w[0], a)) for a, b in MASK) < 15.0]  # fmt: skip
# telluric O2 B (6867-6935) and A (7594-7700) bands
TELL_WINDOWS = [(6867.0, 6885.0), (6885.0, 6903.0), (6903.0, 6921.0), (7594.0, 7621.0),
                (7621.0, 7648.0), (7648.0, 7675.0)]  # fmt: skip

# IAU / Gaia RV standards (Soubiran et al. 2018) with FEROS ADP spectra in 2022-23, F6-G8
# dwarfs and subgiants, most of them metal-poor like the star (SpType from the catalogue).
STANDARDS = ["HIP054400", "HIP007357", "HIP016852", "HIP036795", "HIP044811", "HIP009381",
             "HIP065302", "HIP111746", "HIP113044", "HIP023852", "HIP001444", "HIP101966"]  # fmt: skip
STD_MATCH_ARCSEC = 150.0  # FEROS ADP coordinates sit 50-110" from the star (eso_pointing)
FEROS_PROGS = ("0109.A-9001(A)", "0110.A-9014(A)", "0111.A-9003(A)")
STAR_NIGHTS_MJD = (59815.2, 59904.04, 60072.29, 60110.31)  # the star's four FEROS exposures


def _get(url: str, dest: Path, timeout: float = 300) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": ANON_USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        b = r.read()
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".part")
    tmp.write_bytes(b)
    tmp.rename(dest)
    return dest


def adp_path(dp_id: str) -> Path:
    return ADP / f"{dp_id}.fits"


def download_adp(dp_id: str) -> Path:
    return _get(f"https://dataportal.eso.org/dataPortal/file/{dp_id}", adp_path(dp_id))


# --------------------------------------------------------------------------- fetch
P3 = "dp_id, target_name, s_ra, s_dec, t_min, t_exptime, snr, proposal_id"


def find_star() -> pd.DataFrame:
    from archive_sweep import tap

    d = tap("eso", f"SELECT {P3} FROM ivoa.ObsCore WHERE target_name LIKE '%{STAR}%'",
            timeout=600)  # fmt: skip
    return d.assign(kind="star", name=str(STAR), cat_rv=np.nan, cat_rv_err=np.nan)


def find_standards() -> pd.DataFrame:
    from archive_sweep import tap, vizier
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    s = vizier("J/A+A/616/A7", None, None, None, out_max=20000)["J_A_A_616_A7_rvstdcat"]
    f = tap("eso", f"SELECT {P3} FROM ivoa.ObsCore WHERE obs_collection='FEROS' AND "
                   "t_min BETWEEN 59580 AND 60310", timeout=600)  # fmt: skip
    c1 = SkyCoord(f.s_ra.to_numpy() * u.deg, f.s_dec.to_numpy() * u.deg)
    c2 = SkyCoord(s._RAJ2000.to_numpy() * u.deg, s._DEJ2000.to_numpy() * u.deg)
    i, d2, _ = c1.match_to_catalog_sky(c2)
    f["sep"], f["name"] = d2.arcsec, s.ID.astype(str).str.strip().to_numpy()[i]
    f["cat_rv"], f["cat_rv_err"] = s.RV.to_numpy()[i], s.eRV.to_numpy()[i]
    f["sptype"], f["vmag"] = s.SpType.astype(str).str.strip().to_numpy()[i], s.Vmag.to_numpy()[i]
    m = f[(f.sep < STD_MATCH_ARCSEC) & f.name.isin(STANDARDS)]
    return m.assign(kind="standard")


def find_elbadry_same_night(max_per_night: int = 6) -> pd.DataFrame:
    """FEROS spectra of El-Badry et al. targets taken on the star's nights, with their RVs."""
    from archive_sweep import tap

    f = ELB / "table1_radial_velocities.csv"
    if not f.exists():
        raise SystemExit(f"{f} missing: it is data_release/tables/ in the El-Badry et al. 2026 "
                         "CaltechDATA zip (doi 10.22002/0jxb3-ny611); fetched by hand, see the doc")  # fmt: skip
    t1 = pd.read_csv(f)
    t1 = t1[t1.instrument == "FEROS"].copy()
    t1["mjd"] = t1.bjd - 2400000.5
    near = np.zeros(len(t1), bool)
    for m in STAR_NIGHTS_MJD:
        near |= np.abs(t1.mjd - m) < 0.5
    t1 = t1[near]
    ids = sorted(set(t1.source_id))
    like = " OR ".join(f"target_name LIKE '%{i}%'" for i in ids)
    p3 = tap("eso", f"SELECT {P3} FROM ivoa.ObsCore WHERE obs_collection='FEROS' AND ({like})",
             timeout=600)  # fmt: skip
    rows = []
    for r in t1.itertuples():
        c = p3[p3.target_name.str.contains(str(r.source_id), regex=False)]
        # ADP t_min is the exposure start (MJD UTC); El-Badry's BJD is mid-exposure
        dt = (c.t_min + c.t_exptime / 86400 / 2 - r.mjd).abs()
        if len(c) and dt.min() < 0.03:
            x = c.loc[dt.idxmin()]
            rows.append({**x.to_dict(), "kind": "elbadry", "name": str(r.source_id),
                         "cat_rv": r.rv_kms, "cat_rv_err": r.rv_error_kms,
                         "night": int(np.argmin([abs(r.mjd - m) for m in STAR_NIGHTS_MJD]))})  # fmt: skip
    d = pd.DataFrame(rows)
    # a few per night, highest S/N first
    return (d.sort_values("snr", ascending=False).groupby("night").head(max_per_night)
            .drop(columns="night"))  # fmt: skip


def cmd_fetch():
    lst = pd.concat([find_star(), find_standards(), find_elbadry_same_night()], ignore_index=True)
    lst = lst.drop_duplicates("dp_id")
    t0 = time.time()
    for r in lst.itertuples():
        p = download_adp(r.dp_id)
        print(f"{r.kind:9s} {r.name:22s} {r.dp_id} MJD {r.t_min:.3f} S/N {r.snr} "
              f"{p.stat().st_size / 1e6:.1f} MB", flush=True)  # fmt: skip
    OUTD.mkdir(parents=True, exist_ok=True)
    lst.to_csv(OUTD / "feros_spectra.csv", index=False)
    (OUTD / "feros_spectra.json").write_text(json.dumps(
        {"downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
         "source": "ESO archive Phase 3 (ADP) FEROS 1-D spectra, dataportal.eso.org",
         "n": len(lst), "seconds": time.time() - t0}, indent=1))  # fmt: skip


# --------------------------------------------------------------------------- spectra
def load_adp(dp_id: str) -> dict:
    """Wavelength (air, as the header's TUCD1 says), flux and the header facts that set the
    velocity frame. Raises if the frame is not what the code assumes."""
    from astropy.io import fits

    with fits.open(adp_path(dp_id)) as h:
        p, t = h[0].header, h[1].header
        d = h[1].data
        w = np.asarray(d["WAVE"][0], float)
        f = np.asarray(d["FLUX"][0], float)
        alpha, delta = p.get("HIERARCH ESO TEL TARG ALPHA"), p.get("HIERARCH ESO TEL TARG DELTA")
        info = {"dp_id": dp_id, "object": p.get("OBJECT"), "specsys": p.get("SPECSYS"),
                "air": "obs.atmos" in str(t.get("TUCD1", "")), "tmid": float(t["TMID"]),
                "mjd_obs": float(p["MJD-OBS"]), "exptime": float(p["EXPTIME"]),
                "barycorr_drs": float(p["HIERARCH ESO DRS BARYCORR"]),
                "snr": float(p.get("SNR", np.nan)), "procsoft": p.get("PROCSOFT"),
                "targ_ra": _sexa(alpha, 15.0), "targ_dec": _sexa(delta, 1.0),
                "ra_hdr": float(p["RA"]), "dec_hdr": float(p["DEC"])}  # fmt: skip
    if info["specsys"] != "BARYCENT" or not info["air"]:
        raise ValueError(f"{dp_id}: frame {info['specsys']} air={info['air']} not handled")
    good = np.isfinite(f) & (f != 0)
    return {"w": w[good], "f": f[good], **info}


def _sexa(x, scale: float) -> float:
    """ESO TEL TARG ALPHA/DELTA (hhmmss.ss / ddmmss.ss as a float) to degrees."""
    if x is None:
        return float("nan")
    s = -1.0 if x < 0 else 1.0
    x = abs(float(x))
    hh, rest = divmod(x, 10000.0)
    mm, ss = divmod(rest, 100.0)
    return s * (hh + mm / 60 + ss / 3600) * scale


def barycentric_astropy(ra, dec, tmid_mjd) -> float:
    """Barycentric correction (km/s) at La Silla, mid-exposure, for the target position."""
    import astropy.units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    loc = EarthLocation.from_geodetic(LA_SILLA[0] * u.deg, LA_SILLA[1] * u.deg, LA_SILLA[2] * u.m)
    c = SkyCoord(ra * u.deg, dec * u.deg)
    t = Time(tmid_mjd, format="mjd", scale="utc")
    return float(
        c.radial_velocity_correction("barycentric", obstime=t, location=loc).to("km/s").value
    )


_TMPL: dict = {}


def phoenix(teff: int, logg: float, z: float) -> tuple[np.ndarray, np.ndarray]:
    """PHOENIX-ACES HiRes spectrum, 4300-8000 A, air wavelengths, at FEROS resolution."""
    from astropy.io import fits

    key = (teff, logg, z)
    if key in _TMPL:
        return _TMPL[key]
    zs = f"Z-{abs(z):.1f}" if z <= 0 else f"Z+{z:.1f}"
    f = (
        PHX
        / f"lte{teff:05d}-{logg:.2f}{'-' if z <= 0 else '+'}{abs(z):.1f}.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits"
    )
    if not f.exists():
        url = (f"https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/"
               f"PHOENIX-ACES-AGSS-COND-2011/{zs}/{f.name}")  # fmt: skip
        _get(url, f)
    wv = fits.getdata(PHX / "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits")
    fl_ = fits.getdata(f)
    m = (wv > 4250) & (wv < 8100)
    wa = fl.vac_to_air(wv[m])
    grid = fl.log_grid(4280.0, 8050.0, DV)
    fg = fl.gaussian_broaden(np.interp(grid, wa, fl_[m]), DV, fl.C_KMS / R_FEROS)
    _TMPL[key] = (grid, fg)
    return _TMPL[key]


def telluric_template() -> tuple[np.ndarray, np.ndarray]:
    from astropy.io import fits

    if "sky" not in _TMPL:
        d = fits.getdata(SKY, 1)
        w = np.asarray(d["lam"], float) * 10  # nm -> A (air, as requested from SkyCalc)
        grid = fl.log_grid(6800.0, 7720.0, DV)
        t = fl.gaussian_broaden(np.interp(grid, w, np.asarray(d["trans"], float)), DV,
                                fl.C_KMS / R_FEROS)  # fmt: skip
        _TMPL["sky"] = (grid, t)
    return _TMPL["sky"]


def template_for(row) -> tuple[int, float, float]:
    """PHOENIX grid point for a spectrum: the star's GSP-Spec values (6408 K, 4.0, -0.45) for
    the star; for controls the nearest of the downloaded grid points to a rough Teff."""
    if row.kind == "star":
        return (6400, 4.0, -0.5)
    sp = str(getattr(row, "sptype", "") or "")
    teff = getattr(row, "teff", np.nan)
    if not np.isfinite(teff):
        teff = {"F": 6300, "G": 5700, "K": 4800}.get(sp[:1], 5800)
        if sp[:1] == "G" and len(sp) > 1 and sp[1].isdigit():
            teff = 5900 - 100 * int(sp[1])
    grid = [(6400, 4.0, -0.5), (5800, 4.5, -0.5), (5800, 4.5, 0.0), (5200, 4.5, 0.0),
            (4600, 4.5, 0.0), (6400, 4.0, 0.0)]  # fmt: skip
    feh = -0.5 if "Fe-" in sp else 0.0
    return min(grid, key=lambda g: abs(g[0] - teff) / 200 + abs(g[2] - feh) / 0.5)


def measure(spec: dict, tmpl, windows=WINDOWS, mask=MASK, v_guess=None) -> dict:
    """Per-window RVs and their combination. A first pass over the whole 4400-6800 A range
    (coarse, +/-300 km/s) sets the guess; windows then search +/-25 km/s around it."""
    wt, ft = tmpl
    if v_guess is None:
        r0 = fl.window_rv(spec["w"], spec["f"], wt, ft, 5000.0, 5600.0, v_lo=-300, v_hi=300,
                          dv=1.0, deg=5, mask=mask)  # fmt: skip
        v_guess = r0["v"]
    per = []
    for lo, hi in windows:
        r = fl.window_rv(spec["w"], spec["f"], wt, ft, lo, hi, dv=DV, v_guess=v_guess,
                         search=25.0, mask=mask)  # fmt: skip
        per.append({"lo": lo, "hi": hi, "v": r["v"], "peak": r["peak"], "n_pix": r["n_pix"]})
    per = pd.DataFrame(per)
    good = per[(per.peak > 0.2) & per.v.notna()]
    comb = fl.combine_windows(good.v.to_numpy())
    return {"v_guess": v_guess, **comb, "windows": per}


def cmd_rv():
    lst = pd.read_csv(OUTD / "feros_spectra.csv")
    out, per_all = [], []
    for r in lst.itertuples():
        s = load_adp(r.dp_id)
        g = template_for(r)
        m = measure(s, phoenix(*g))
        tel = measure(s, telluric_template(), windows=TELL_WINDOWS, mask=None,
                      v_guess=s["barycorr_drs"])  # fmt: skip
        ra, dec = s["targ_ra"], s["targ_dec"]
        if not np.isfinite(ra):
            ra, dec = r.s_ra, r.s_dec
        bc = barycentric_astropy(ra, dec, s["tmid"])
        rec = {"kind": r.kind, "name": r.name, "dp_id": r.dp_id, "object": s["object"],
               "tmid_mjd": s["tmid"], "exptime": s["exptime"], "snr": s["snr"],
               "template": f"{g[0]}/{g[1]}/{g[2]}", "rv_adp": m["rv"], "rv_err": m["err"],
               "rv_std_windows": m["std"], "n_windows": m["n"], "n_rejected": m["n_rejected"],
               "barycorr_drs": s["barycorr_drs"], "barycorr_astropy": bc,
               "v_telluric_adp": tel["rv"], "v_telluric_err": tel["err"],
               "n_tell_windows": tel["n"],
               "v_telluric_topo": fl.undo_barycentric(tel["rv"], s["barycorr_drs"]),
               "cat_rv": r.cat_rv, "cat_rv_err": r.cat_rv_err,
               "sptype": getattr(r, "sptype", None)}  # fmt: skip
        # the RV with the pipeline's correction replaced by astropy's (first order)
        rec["rv_bary"] = rec["rv_adp"] - rec["barycorr_drs"] + bc
        out.append(rec)
        per_all.append(m["windows"].assign(dp_id=r.dp_id, name=r.name, kind=r.kind))
        print(f"{r.kind:9s} {r.name:22s} {s['tmid']:.3f} RV {m['rv']:8.3f} +- {m['err']:.3f} "
              f"(std {m['std']:.2f}, n {m['n']}) tell(topo) {rec['v_telluric_topo']:+.3f} "
              f"+- {tel['err']:.3f}  BC drs {s['barycorr_drs']:+.4f} astropy {bc:+.4f}  "
              f"cat {r.cat_rv}", flush=True)  # fmt: skip
    d = pd.DataFrame(out)
    d.to_csv(OUTD / "feros_rvs_all.csv", index=False, float_format="%.5f")
    pd.concat(per_all).to_csv(OUTD / "feros_rv_windows.csv", index=False, float_format="%.4f")
    summarise_controls(d)


def summarise_controls(d: pd.DataFrame) -> dict:
    """Zero point from standards and same-night El-Badry targets; telluric and BC checks."""
    res = {}
    for kind in ("standard", "elbadry"):
        k = d[d.kind == kind].copy()
        if not len(k):
            continue
        k["diff"] = k.rv_bary - k.cat_rv
        w = 1 / (k.rv_err**2 + k.cat_rv_err.fillna(0) ** 2 + 0.05**2)
        res[kind] = {"n": len(k), "mean_diff": float(k["diff"].mean()),
                     "wmean_diff": float(np.sum(w * k["diff"]) / np.sum(w)),
                     "median_diff": float(k["diff"].median()),
                     "std_diff": float(k["diff"].std(ddof=1)),
                     "sem_diff": float(k["diff"].std(ddof=1) / np.sqrt(len(k))),
                     "rows": k[["name", "tmid_mjd", "rv_bary", "rv_err", "cat_rv", "cat_rv_err",
                                "diff"]].to_dict("records")}  # fmt: skip
    res["telluric_topo"] = {"mean": float(d.v_telluric_topo.mean()),
                            "std": float(d.v_telluric_topo.std(ddof=1)),
                            "median_err": float(d.v_telluric_err.median()), "n": len(d)}  # fmt: skip
    res["bc_drs_minus_astropy"] = {"mean": float((d.barycorr_drs - d.barycorr_astropy).mean()),
                                   "std": float((d.barycorr_drs - d.barycorr_astropy).std(ddof=1)),
                                   "max_abs": float((d.barycorr_drs - d.barycorr_astropy).abs().max())}  # fmt: skip
    (OUTD / "feros_controls.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "rows"} for k, v in res.items()},
                     indent=1, default=float))  # fmt: skip
    return res


# --------------------------------------------------------------------------- orbit test
ZP_NIGHT = 0.15  # km/s per FEROS ADP epoch: night-to-night zero point (HD 22484 pair 4 nights
#                  apart differs by 0.19; per-night offsets against El-Badry et al.'s CERES RVs
#                  -0.12 +- 0.08, +0.02 +- 0.11, -0.05 +- 0.06 on the star's three nights)
ZP_GAIA = 0.5  # km/s: Gaia DR4 epoch RV scale vs FEROS (absolute comparisons only)
DR3_T0_GAIA = 2457389.0 - 2455197.5  # DR3 t_periastron origin J2016.0 in Gaia obs-time units
DR3_FILE = DATA / f"dr3_nss_two_body_orbit_{STAR}.csv"
N_DRAW = 2000
FORECAST_MJD = [61479.0, 61601.0, 61710.0]  # 2027-03-15, 2027-07-15, 2027-11-01


def star_epochs() -> pd.DataFrame:
    d = pd.read_csv(OUTD / "feros_rvs_all.csv")
    d = d[d.kind == "star"].sort_values("tmid_mjd").reset_index(drop=True)
    d["err_tot"] = np.hypot(d.rv_err, ZP_NIGHT)
    return d


def dr3_orbit() -> dict:
    """DR3 AstroSpectroSB1 solution: P, T_peri, e and the RV amplitude and omega from the
    Thiele-Innes C, H (v = gamma + K [cos(nu + w) + e cos w] with K cos w ~ H, K sin w ~ C)."""
    if not DR3_FILE.exists():
        from dr3_nss import query

        query(f"SELECT * FROM gaiadr3.nss_two_body_orbit WHERE source_id = {STAR}").to_csv(
            DR3_FILE, index=False)  # fmt: skip
    r = pd.read_csv(DR3_FILE).iloc[0]
    return {k: float(r[k]) for k in ("period", "period_error", "t_periastron",
                                      "t_periastron_error", "eccentricity", "eccentricity_error",
                                      "c_thiele_innes", "c_thiele_innes_error", "h_thiele_innes",
                                      "h_thiele_innes_error", "center_of_mass_velocity",
                                      "center_of_mass_velocity_error")}  # fmt: skip


def dr3_k_omega(c, h, period, ecc):
    """K (km/s) and omega (deg) of the RV curve from Thiele-Innes C, H (AU)."""
    from orbit import AU_KM, DAY_S

    a = np.hypot(c, h)
    k = 2 * np.pi * a * AU_KM / (np.asarray(period) * DAY_S) / np.sqrt(1 - np.asarray(ecc) ** 2)
    return k, np.degrees(np.arctan2(c, h)) % 360


def dr3_target(o: dict):
    """A target-like record of the DR3 orbit for ``archive_sweep.rv_forecast`` (shape from DR3,
    gamma and amplitude refitted to the DR4 epoch RVs)."""
    from types import SimpleNamespace

    rng = np.random.default_rng(3)
    c = rng.normal(o["c_thiele_innes"], o["c_thiele_innes_error"], 20000)
    h = rng.normal(o["h_thiele_innes"], o["h_thiele_innes_error"], 20000)
    _, w = dr3_k_omega(o["c_thiele_innes"], o["h_thiele_innes"], o["period"], o["eccentricity"])
    ws = (np.degrees(np.arctan2(c, h)) - w + 180) % 360 - 180
    return SimpleNamespace(source_id=STAR, period=o["period"], period_error=o["period_error"],
                           t_peri_gaia=o["t_periastron"] + DR3_T0_GAIA,
                           t_periastron_error=o["t_periastron_error"],
                           eccentricity=o["eccentricity"], eccentricity_error=o["eccentricity_error"],
                           arg_periastron=w, arg_periastron_error=float(np.std(ws)))  # fmt: skip


def dr3_own_draws(o: dict, mjds, sign: float, n: int = N_DRAW, seed: int = 5) -> np.ndarray:
    """DR3's own curve (its gamma and K, nothing refitted), Monte Carlo over its errors."""
    from archive_sweep import mjd_to_gaia
    from orbit import rv_shape

    rng = np.random.default_rng(seed)
    tg = mjd_to_gaia(np.asarray(mjds, float))
    out = []
    for k in range(n):
        z = rng.standard_normal(6) if k else np.zeros(6)
        p = o["period"] + z[0] * o["period_error"]
        tp = o["t_periastron"] + DR3_T0_GAIA + z[1] * o["t_periastron_error"]
        e = float(np.clip(o["eccentricity"] + z[2] * o["eccentricity_error"], 0, 0.98))
        c = o["c_thiele_innes"] + z[3] * o["c_thiele_innes_error"]
        h = o["h_thiele_innes"] + z[4] * o["h_thiele_innes_error"]
        g = o["center_of_mass_velocity"] + z[5] * o["center_of_mass_velocity_error"]
        kk, w = dr3_k_omega(c, h, p, e)
        out.append(g + sign * kk * rv_shape(tg, p, tp, e, w))
    return np.array(out)


def compare(ep: pd.DataFrame, draws: np.ndarray, label: str) -> dict:
    """Measured vs predicted per epoch (absolute, with the Gaia-FEROS zero point) and for the
    epoch differences (zero-point free), plus chi2 with a free FEROS-Gaia offset."""
    v, s = ep.rv_bary.to_numpy(), ep.err_tot.to_numpy()
    lo, med, hi = np.percentile(draws, [16, 50, 84], axis=0)
    sp = (hi - lo) / 2
    per = []
    for i in range(len(ep)):
        r = v[i] - med[i]
        per.append({"orbit": label, "epoch": i, "pred_p16": lo[i], "pred_p50": med[i],
                    "pred_p84": hi[i], "pred_nominal": draws[0, i], "resid": r,
                    "z_abs": r / np.sqrt(s[i] ** 2 + sp[i] ** 2 + ZP_GAIA**2)})  # fmt: skip
    diffs = []
    for i in range(len(ep)):
        for j in range(i + 1, len(ep)):
            dd = draws[:, j] - draws[:, i]
            dlo, dmed, dhi = np.percentile(dd, [16, 50, 84])
            meas, me = v[j] - v[i], np.hypot(s[i], s[j])
            diffs.append({"orbit": label, "pair": f"{j}-{i}", "measured": meas, "meas_err": me,
                          "pred_p16": dlo, "pred_p50": dmed, "pred_p84": dhi,
                          "z": (meas - dmed) / np.hypot(me, (dhi - dlo) / 2)})  # fmt: skip
    # free offset: weighted mean residual from the nominal curve; chi2 with n-1 dof
    w = 1 / (s**2 + sp**2)
    off = float(np.sum(w * (v - med)) / np.sum(w))
    chi2 = float(np.sum(w * (v - med - off) ** 2))
    from scipy.stats import chi2 as c2

    return {"per_epoch": per, "diffs": diffs, "offset_feros_minus_gaia": off,
            "offset_err": float(1 / np.sqrt(np.sum(w))), "chi2_free_offset": chi2,
            "dof": len(ep) - 1, "p_value": float(c2.sf(chi2, len(ep) - 1))}  # fmt: skip


def gaia_epochs():
    from common import SUB

    ep = pd.read_parquet(SUB / "RvsEpochParametersSingle__ns_rv.parquet")
    ep = ep[(ep.source_id == STAR) & ep.rv_validity_flag.fillna(False).astype(bool)
            & ep.radial_velocity.notna()].sort_values("obs_time_rv")  # fmt: skip
    from archive_sweep import RV_FLOOR

    return (ep.obs_time_rv.to_numpy(), ep.radial_velocity.to_numpy(),
            np.hypot(ep.radial_velocity_error.to_numpy(), RV_FLOOR))  # fmt: skip


def mass_fit(t, ep: pd.DataFrame | None, n: int = N_DRAW, seed: int = 11, pred_mjds=None) -> dict:
    """K and the dark-companion mass from Gaia's epoch RVs (+ FEROS with a free offset), with
    P, T_peri, e drawn from the DR4 astrometric orbit and K, omega, gamma fitted (linear least
    squares on ``rv_standout.rv_basis``); the coefficient covariance is sampled too. Mass from
    ``rv_standout.spectroscopic_m2`` with the astrometric inclination and DR4's m1.
    ``pred_mjds``: also return the fitted curve's 16/50/84% there, on Gaia's scale."""
    from archive_sweep import mjd_to_gaia
    from rv_standout import rv_basis, spectroscopic_m2

    tg, vg, sg = gaia_epochs()
    ng = len(tg)
    if ep is not None:
        tt = np.concatenate([tg, mjd_to_gaia(ep.tmid_mjd.to_numpy())])
        vv = np.concatenate([vg, ep.rv_bary.to_numpy()])
        ss = np.concatenate([sg, ep.err_tot.to_numpy()])
    else:
        tt, vv, ss = tg, vg, sg
    isf = (np.arange(len(tt)) >= ng).astype(float)
    mm = pd.read_parquet(DR4 / "ns_search" / "NssMasses.parquet",
                         filters=[("source_id", "=", STAR)]).iloc[0]  # fmt: skip
    rng = np.random.default_rng(seed)
    ks, ws, m2s, chis, offs, preds = [], [], [], [], [], []
    for k in range(n):
        z = rng.standard_normal(6) if k else np.zeros(6)
        p = t.period + z[0] * t.period_error
        tp = t.t_peri_gaia + z[1] * t.t_periastron_error
        e = float(np.clip(t.eccentricity + z[2] * t.eccentricity_error, 0, 0.98))
        x = rv_basis(tt, p, tp, e)
        if ep is not None:
            x = np.column_stack([x[:, :1], isf, x[:, 1:]])
        xw = x / ss[:, None]
        cov = np.linalg.inv(xw.T @ xw)
        q = cov @ (xw.T @ (vv / ss))
        chis.append(float(np.sum(((vv - x @ q) / ss) ** 2)))
        qq = rng.multivariate_normal(q, cov) if k else q
        kc, ksn = qq[-2], qq[-1]
        kk = float(np.hypot(kc, ksn))
        inc = t.inclination + z[3] * t.inclination_error
        m1 = max(mm.m1 + (z[4] * (mm.m1 - mm.m1_lower) if z[4] < 0
                          else z[4] * (mm.m1_upper - mm.m1)), 0.05)  # fmt: skip
        ks.append(kk)
        ws.append(float(np.degrees(np.arctan2(ksn, kc)) % 360))
        m2s.append(float(spectroscopic_m2(kk, p, e, inc, m1)))
        offs.append(float(qq[1]) if ep is not None else np.nan)
        if pred_mjds is not None:
            xp = rv_basis(mjd_to_gaia(np.asarray(pred_mjds, float)), p, tp, e)
            preds.append(qq[0] + xp[:, 1:] @ qq[-2:])
    ks, m2s = np.array(ks), np.array(m2s)
    return {"n_rv": len(tt), "n_feros": int(isf.sum()), "K_nominal": ks[0], "chi2_nominal": chis[0],
            "dof": len(tt) - (5 if ep is not None else 4),
            "K_p16_50_84": np.percentile(ks, [16, 50, 84]).tolist(),
            "omega_p16_50_84": np.percentile(ws, [16, 50, 84]).tolist(),
            "offset_feros_minus_gaia_p16_50_84": (np.percentile(offs, [16, 50, 84]).tolist()
                                                  if ep is not None else None),
            "m2_p16_50_84": np.percentile(m2s, [16, 50, 84]).tolist(),
            "m2_frac_lt_1p4": float(np.mean(m2s < 1.4)),
            "m2_frac_lt_1p2": float(np.mean(m2s < 1.2)),
            "pred": (None if pred_mjds is None else
                     {"mjd": list(map(float, pred_mjds)),
                      "p16_50_84": np.percentile(preds, [16, 50, 84], axis=0).T.tolist()})}  # fmt: skip


def cmd_orbit():
    from archive_sweep import load_targets, mjd_to_gaia, rv_forecast
    from orbit import fit_amplitude

    ep = star_epochs()
    t = load_targets()
    t = t[t.source_id == STAR].iloc[0]
    mjds = ep.tmid_mjd.to_numpy()
    _, d4 = rv_forecast(t, mjds, n_draw=N_DRAW, return_draws=True)
    o3 = dr3_orbit()
    t3 = dr3_target(o3)
    _, d3r = rv_forecast(t3, mjds, n_draw=N_DRAW, return_draws=True)
    tg, vg, sg = gaia_epochs()
    f3 = fit_amplitude(tg, vg, sg, t3.period, t3.t_peri_gaia, t3.eccentricity, t3.arg_periastron)
    f4 = fit_amplitude(tg, vg, sg, t.period, t.t_peri_gaia, t.eccentricity, t.arg_periastron)
    sign3 = float(np.sign(f3["A"]))
    d3o = dr3_own_draws(o3, mjds, sign3)
    res = {"epochs": ep[["dp_id", "tmid_mjd", "snr", "rv_bary", "rv_err", "err_tot",
                         "v_telluric_topo", "v_telluric_err"]].to_dict("records"),
           "zp_night": ZP_NIGHT, "zp_gaia": ZP_GAIA,
           "gaia_epoch_fit": {"dr4_shape": f4, "dr3_shape": f3},
           "dr3_orbit": {**o3, "t_peri_jd": o3["t_periastron"] + 2457389.0,
                         "omega_rv": t3.arg_periastron, "omega_rv_error": t3.arg_periastron_error,
                         "K": float(dr3_k_omega(o3["c_thiele_innes"], o3["h_thiele_innes"],
                                                o3["period"], o3["eccentricity"])[0])},
           "dr4_orbit": {"period": t.period, "period_error": t.period_error,
                         "t_peri_jd": t.t_peri_gaia + 2455197.5, "t_peri_error": t.t_periastron_error,
                         "ecc": t.eccentricity, "ecc_error": t.eccentricity_error,
                         "omega": t.arg_periastron, "omega_error": t.arg_periastron_error,
                         "k_pred_dark": t.k_pred},
           "compare": {"dr4": compare(ep, d4, "DR4"), "dr3_refit": compare(ep, d3r, "DR3 shape, refit"),
                       "dr3_own": compare(ep, d3o, "DR3 own gamma, K")},
           "mass": {"gaia_only": mass_fit(t, None, pred_mjds=FORECAST_MJD),
                    "gaia_plus_feros": mass_fit(t, ep, pred_mjds=FORECAST_MJD)}}  # fmt: skip
    # next periastra
    for name, tp, p in (("dr4", t.t_peri_gaia, t.period), ("dr3", t3.t_peri_gaia, t3.period)):
        tg_now = mjd_to_gaia(mjds)
        nper = np.ceil((tg_now.min() - 400 - tp) / p)
        res[f"periastra_jd_{name}"] = [float(tp + (nper + i) * p + 2455197.5) for i in range(3)]
    (OUTD / "feros_orbit.json").write_text(json.dumps(res, indent=1, default=float))
    write_results(ep, res, d4, d3r, d3o)
    show = {k: v for k, v in res.items() if k not in ("epochs",)}
    print(json.dumps(show, indent=1, default=lambda x: float(x) if np.isscalar(x) else str(x)))


def write_results(ep, res, d4, d3r, d3o):
    """``results/gaia_bh/gaia_ns_feros_rvs.csv``: the star's epochs with predictions, then the
    control spectra (standards, same-night El-Badry targets) with their catalogue RVs."""
    rows = []
    for i, r in ep.iterrows():
        row = {"kind": "star", "name": str(STAR), "dp_id": r.dp_id,
               "date": str((pd.Timestamp("1858-11-17") + pd.Timedelta(days=r.tmid_mjd)).date()),
               "mjd_mid": r.tmid_mjd, "rv": r.rv_bary, "rv_err_meas": r.rv_err,
               "rv_err_tot": r.err_tot, "v_telluric_topo": r.v_telluric_topo,
               "v_telluric_err": r.v_telluric_err}  # fmt: skip
        for lab, dd in (("dr4", d4), ("dr3refit", d3r), ("dr3own", d3o)):
            lo, med, hi = np.percentile(dd[:, i], [16, 50, 84])
            row.update({f"pred_{lab}_p16": lo, f"pred_{lab}_p50": med, f"pred_{lab}_p84": hi})
        row["z_dr4_abs"] = res["compare"]["dr4"]["per_epoch"][i]["z_abs"]
        row["z_dr3refit_abs"] = res["compare"]["dr3_refit"]["per_epoch"][i]["z_abs"]
        rows.append(row)
    a = pd.read_csv(OUTD / "feros_rvs_all.csv")
    for r in a[a.kind != "star"].itertuples():
        rows.append({"kind": r.kind, "name": r.name, "dp_id": r.dp_id,
                     "date": str((pd.Timestamp("1858-11-17") + pd.Timedelta(days=r.tmid_mjd)).date()),
                     "mjd_mid": r.tmid_mjd, "rv": r.rv_bary, "rv_err_meas": r.rv_err,
                     "v_telluric_topo": r.v_telluric_topo, "v_telluric_err": r.v_telluric_err,
                     "cat_rv": r.cat_rv, "cat_rv_err": r.cat_rv_err,
                     "rv_minus_cat": r.rv_bary - r.cat_rv, "template": r.template,
                     "sptype": r.sptype})  # fmt: skip
    pd.DataFrame(rows).to_csv(RESULTS / "gaia_ns_feros_rvs.csv", index=False, float_format="%.4f")


FIG = ROOT / "docs" / "img" / f"gaia_ns_feros_rv_{STAR}.png"


def _year(mjd):
    return 2000.0 + (np.asarray(mjd, float) - 51544.5) / 365.25


def cmd_figure():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from archive_sweep import load_targets, rv_forecast

    ep = star_epochs()
    res = json.loads((OUTD / "feros_orbit.json").read_text())
    t = load_targets()
    t = t[t.source_id == STAR].iloc[0]
    grid = np.arange(56750.0, 62000.0, 4.0)
    fc = rv_forecast(t, grid, n_draw=600)
    o3 = dr3_orbit()
    d3 = dr3_own_draws(o3, grid, float(np.sign(res["gaia_epoch_fit"]["dr3_shape"]["A"])), n=1)[0]
    tg, vg, sg = gaia_epochs()
    off = res["compare"]["dr4"]["offset_feros_minus_gaia"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.0), gridspec_kw={"width_ratios": [2.2, 1]})
    for ax, (x0, x1) in zip(axes, ((2014.3, 2028.0), (2022.45, 2023.75)), strict=True):
        ax.fill_between(_year(grid), fc.rv_p16, fc.rv_p84, color="C0", alpha=0.25, lw=0,
                        label="DR4 orbit, 16-84% (Gaia scale)")  # fmt: skip
        ax.plot(_year(grid), fc.rv_p50, color="C0", lw=1.2)
        ax.plot(_year(grid), d3, color="C3", lw=1, ls="--", label="DR3 orbit (its own gamma, K)")
        ax.errorbar(_year(tg + 55197.0), vg, sg, fmt="o", ms=3, color="0.35", lw=0.7,
                    label="Gaia DR4 epoch RVs (39)")  # fmt: skip
        ax.errorbar(_year(ep.tmid_mjd), ep.rv_bary, ep.err_tot, fmt="s", ms=6, mfc="C1",
                    mec="k", color="k", lw=1, zorder=5,
                    label="FEROS (this work, ESO ADP spectra)")  # fmt: skip
        ax.set_xlim(x0, x1)
        ax.set_xlabel("year")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("radial velocity (km/s)")
    axes[0].set_ylim(-40, 40)
    axes[1].set_ylim(-30, 10)
    axes[1].set_title("2022-23 zoom", fontsize=9)
    axes[1].set_xticks([2022.6, 2022.9, 2023.2, 2023.5])
    for jd in res["periastra_jd_dr4"]:
        for ax in axes:
            ax.axvline(_year(jd - 2400000.5), color="C0", lw=0.6, ls=":")
    axes[0].legend(fontsize=7, loc="upper left", ncol=2)
    c = res["compare"]["dr4"]
    fig.suptitle(f"Gaia DR4 {STAR}: FEROS RVs against the DR4 orbit (FEROS - Gaia offset "
                 f"{off:+.2f} +- {c['offset_err']:.2f} km/s, chi2 {c['chi2_free_offset']:.2f} "
                 f"for {c['dof']} dof; dotted lines: DR4 periastron passages)", fontsize=9)  # fmt: skip
    fig.tight_layout()
    fig.savefig(FIG, dpi=120)
    print("figure", FIG)


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["fetch", "rv", "orbit", "figure"])
    a = ap.parse_args(argv)
    {"fetch": cmd_fetch, "rv": cmd_rv, "orbit": cmd_orbit, "figure": cmd_figure}[a.stage]()


if __name__ == "__main__":
    main()
