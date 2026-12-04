"""What the FEROS spectra of 6687541573416724608 say about its companion.

  sb2       A second set of lines. For each epoch: the full-range CCF against the primary's
            template (peak width, any second peak), and a two-template fit of the line depths
            (primary at its measured velocity + a cooler star at velocity offset dv, light ratio
            free) scanned over dv = -150..+150 km/s. Sensitivity by injection: a PHOENIX
            secondary (4600 K or 3800 K) added to the real spectrum at light ratio r and offset
            dv counts as recovered when the scan's highest peak (|dv| >= 10 km/s) lands within
            3 km/s of dv and beats the highest peak of the real spectrum.
  sprocess  Barium-group lines (Ba II 4554, 5853, 6141, 6496; Y II; Sr II 4215; Li I 6708)
            measured differentially: equivalent widths ratioed to Fe II lines of similar
            strength, compared with normal dwarfs (FEROS spectra of the RV standards) and with
            known barium dwarfs / CH subgiants (positive controls, ESO archive spectra).
            Sensitivity by injection of extra Ba II absorption into the star's spectrum.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/feros_companion.py sb2|sprocess

Needs ``feros_rv.py fetch`` and ``rv`` first. Outputs ``outputs/gaia_bh/ns_search/feros_sb2.json``,
``feros_sprocess.json|csv`` (the table also as ``results/gaia_bh/gaia_ns_feros_sprocess.csv``)
and figures in ``docs/img/``.
"""

from __future__ import annotations

import json
import sys
import urllib.error
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import feros_lines as fl
import feros_rv as fr
import numpy as np
import pandas as pd
from common import RESULTS, ROOT

STAR = fr.STAR
OUTD = fr.OUTD
DV2 = 1.0  # km/s grid step for the two-template scan
SCAN = np.arange(-150.0, 151.0, 2.0)
EXCL = 10.0  # |dv| below this the second star's lines blend with the primary's
SEC_TEMPLATES = [(4600, 4.5, -0.5), (3800, 4.5, -0.5)]
SB2_WINDOWS = [w for w in fr.WINDOWS if w[0] >= 4800]  # cool-star flux is low in the blue
RATIOS = [0.005, 0.01, 0.02, 0.03, 0.05, 0.08]
DV_INJ = [-120.0, -60.0, -30.0, -15.0, 15.0, 30.0, 60.0, 120.0]


def normalised_template(tmpl, chunk: float = 50.0):
    """A template normalised to its upper envelope in overlapping chunks (rest frame)."""
    w, f = tmpl
    out = np.full_like(f, np.nan)
    lo = w[0]
    while lo < w[-1]:
        m = (w >= lo - 5) & (w <= lo + chunk + 5)
        core = (w >= lo) & (w < lo + chunk)
        if m.sum() > 10:
            n = fl.continuum_normalise(w[m], f[m])
            out[core] = n[core[m]]
        lo += chunk
    return w, out


class Scan:
    """Line depths of one observed spectrum and of the templates on a common ln(lambda) grid."""

    def __init__(self, spec, v1, tmpl1, windows=SB2_WINDOWS):
        self.grid = np.concatenate([fl.log_grid(lo, hi, DV2) for lo, hi in windows])
        parts = []
        for lo, hi in windows:
            g = fl.log_grid(lo, hi, DV2)
            n = fl.continuum_normalise(g, np.interp(g, spec["w"], spec["f"], left=np.nan,
                                                    right=np.nan))  # fmt: skip
            for a, b in fr.MASK:
                n[(g >= a) & (g <= b)] = np.nan
            parts.append(n)
        self.n_obs = np.concatenate(parts)
        self.v1 = v1
        w1, n1 = normalised_template(tmpl1)
        self.d1 = 1 - np.interp(self.grid / (1 + v1 / fl.C_KMS), w1, n1)
        r = self.d1_resid_sigma()
        self.sigma = r

    def d1_resid_sigma(self):
        y = 1 - self.n_obs
        ok = np.isfinite(y) & np.isfinite(self.d1)
        a = np.column_stack([np.ones(ok.sum()), self.d1[ok]])
        q, *_ = np.linalg.lstsq(a, y[ok], rcond=None)
        return float(np.std(y[ok] - a @ q))

    def secondary(self, tmpl2n, dv):
        w2, n2 = tmpl2n
        return np.interp(self.grid / (1 + (self.v1 + dv) / fl.C_KMS), w2, n2)

    def scan(self, tmpl2n, n_obs=None, dvs=SCAN):
        y = 1 - (self.n_obs if n_obs is None else n_obs)
        out = [fl.two_component_dchi2(y, self.d1, 1 - self.secondary(tmpl2n, dv), self.sigma)
               for dv in dvs]  # fmt: skip
        return np.array([o[0] for o in out]), np.array([o[1] for o in out])

    def inject(self, tmpl2n, r, dv):
        return (self.n_obs + r * self.secondary(tmpl2n, dv)) / (1 + r)


def ccf_profile(spec, tmpl, v1):
    """Mean CCF over the RV windows, +/-150 km/s around the primary, and its Gaussian FWHM."""
    from scipy.optimize import curve_fit

    wt, ft = tmpl
    cs = []
    for lo, hi in fr.WINDOWS:
        r = fl.window_rv(spec["w"], spec["f"], wt, ft, lo, hi, dv=DV2, v_guess=v1, search=150.0,
                         mask=fr.MASK)  # fmt: skip
        if "ccf" in r and np.isfinite(r["v"]):
            cs.append(r["ccf"])
    v = r["ccf_v"] - v1 if "ccf_v" in r else None
    c = np.mean(cs, axis=0)

    def g(x, a, mu, s, b):
        return b + a * np.exp(-0.5 * ((x - mu) / s) ** 2)

    p, _ = curve_fit(g, v, c, p0=[c.max() - np.median(c), 0.0, 5.0, np.median(c)])
    resid = c - g(v, *p)
    far = np.abs(v) > 3 * abs(p[2])
    return {"v": v.tolist(), "ccf": c.tolist(), "fwhm": float(2.3548 * abs(p[2])),
            "peak": float(p[0]), "max_side_peak": float(np.max(resid[far])),
            "rms_side": float(np.std(resid[far]))}  # fmt: skip


def cmd_sb2():
    all_ = pd.read_csv(OUTD / "feros_rvs_all.csv")
    st = all_[all_.kind == "star"].sort_values("tmid_mjd")
    t1 = fr.phoenix(6400, 4.0, -0.5)
    res = {"epochs": []}
    for r in st.itertuples():
        spec = fr.load_adp(r.dp_id)
        sc = Scan(spec, r.rv_adp, t1)
        prof = ccf_profile(spec, t1, r.rv_adp)
        ep = {"dp_id": r.dp_id, "mjd": r.tmid_mjd, "snr": r.snr, "ccf": prof, "templates": {}}
        for g2 in SEC_TEMPLATES:
            t2n = normalised_template(fr.phoenix(*g2))
            dchi, ratio = sc.scan(t2n)
            far = np.abs(SCAN) >= EXCL
            i = int(np.argmax(np.where(far, dchi, -np.inf)))
            thr = float(dchi[i])
            inj = []
            for rr in RATIOS:
                for dv in DV_INJ:
                    di, _ = sc.scan(t2n, sc.inject(t2n, rr, dv))
                    j = int(np.argmax(np.where(far, di, -np.inf)))
                    inj.append({"r": rr, "dv": dv, "dchi2_max": float(di[j]),
                                "dv_found": float(SCAN[j]),
                                "recovered": bool(abs(SCAN[j] - dv) <= 3.0 and di[j] > thr)})  # fmt: skip
            inj = pd.DataFrame(inj)
            frac = inj.groupby("r").recovered.mean()
            lim = next((float(k) for k, v in frac.items() if v == 1.0), None)
            ep["templates"][f"{g2[0]}/{g2[1]}/{g2[2]}"] = {
                "best_dv": float(SCAN[i]), "best_dchi2": thr, "best_ratio": float(ratio[i]),
                "dchi2_scan": dchi.round(2).tolist(), "ratio_scan": ratio.round(4).tolist(),
                "recovery_by_ratio": {str(k): float(v) for k, v in frac.items()},
                "limit_all_dv_recovered": lim, "injections": inj.to_dict("records")}  # fmt: skip
            print(f"{r.dp_id} {g2}: real max dchi2 {thr:.1f} at dv {SCAN[i]:+.0f} (ratio "
                  f"{ratio[i]:+.4f}); recovered fraction by r: {frac.round(2).to_dict()}", flush=True)  # fmt: skip
        print(f"  CCF FWHM {prof['fwhm']:.2f} km/s, side-peak max {prof['max_side_peak']:.4f} "
              f"(rms {prof['rms_side']:.4f}, main {prof['peak']:.3f})", flush=True)  # fmt: skip
        res["epochs"].append(ep)
    (OUTD / "feros_sb2.json").write_text(json.dumps(res, default=float))
    sb2_figure(res)


def sb2_figure(res):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
    for k, ep in enumerate(res["epochs"]):
        c = ep["ccf"]
        ax[0].plot(c["v"], np.array(c["ccf"]) + 0.0 * k, lw=1,
                   label=f"MJD {ep['mjd']:.0f} (S/N {ep['snr']:.0f}), FWHM {c['fwhm']:.1f} km/s")  # fmt: skip
        t = ep["templates"]["4600/4.5/-0.5"]
        ax[1].plot(SCAN, t["dchi2_scan"], lw=1, label=f"MJD {ep['mjd']:.0f}")
    ax[0].set_xlabel("velocity relative to the star (km/s)")
    ax[0].set_ylabel("mean CCF (6400 K template)")
    ax[0].legend(fontsize=7)
    ax[1].axvspan(-EXCL, EXCL, color="0.85")
    ax[1].set_xlabel("second star's velocity offset dv (km/s)")
    ax[1].set_ylabel("chi2 gain from a 4600 K second star")
    ax[1].legend(fontsize=7)
    fig.suptitle(f"Gaia DR4 {STAR}: FEROS CCFs and the search for a second set of lines",
                 fontsize=9)  # fmt: skip
    fig.tight_layout()
    out = ROOT / "docs" / "img" / f"gaia_ns_feros_sb2_{STAR}.png"
    fig.savefig(out, dpi=110)
    print("figure", out)


# --------------------------------------------------------------------------- s-process
# air wavelengths (A); half-width of the integration window (A)
S_LINES = {"Ba II 4554": (4554.03, 0.55), "Ba II 5853": (5853.67, 0.45),
           "Ba II 6141": (6141.71, 0.50), "Ba II 6496": (6496.90, 0.50),
           "Y II 4883": (4883.68, 0.35), "Y II 4900": (4900.12, 0.35),
           "Y II 5087": (5087.42, 0.35), "Y II 5200": (5200.41, 0.35),
           "Sr II 4215": (4215.52, 0.55), "Li I 6708": (6707.83, 0.40)}  # fmt: skip
FE2_LINES = [4508.29, 4520.22, 4576.34, 4620.51, 5197.58, 5234.62, 5264.81, 5284.11, 5325.55,
             5414.07, 5425.25, 6084.11, 6149.25, 6247.56, 6369.46, 6416.92, 6432.68, 6456.38,
             6516.08]  # fmt: skip
FE2_HALF = 0.35
# positive controls: stars classed as barium / CH / Sr-enhanced dwarfs, subgiants or mild giants
# (SIMBAD spectral types: HD 2454 F5VSr, HD 106191 F8/G1V, HD 147513 G5V, HD 150862 F7V,
# HD 22589 Ba subgiant, HD 4395 CH subgiant, HD 89948 G2IIIBa1, HD 123585 G0III Ba3 CH,
# HD 127392 G2IIIBa4, HD 87080 G6III Ba5.5 CH) with ESO FEROS/HARPS/UVES archive spectra.
# Which of them are dwarfs is decided by PASTEL log g (>= 3.7), not by the label.
BA_CONTROLS = ["HD 2454", "HD 106191", "HD 147513", "HD 150862", "HD 22589", "HD 4395",
               "HD 89948", "HD 123585", "HD 127392", "HD 87080"]  # fmt: skip
DWARF_LOGG = 3.7
# more normal F dwarfs from the same Soubiran et al. 2018 list (FEROS 2022-23 ADPs, S/N > 200),
# so the normal-star trend covers the star's Teff (6400 K) instead of extrapolating to it.
# HD 15115 (F4IV, a young debris-disc star) was left out: young stars can show high Ba.
EXTRA_NORMALS = ["HIP043797", "HIP023816", "HIP094858", "HIP109245", "HIP053818", "HIP038908",
                 "HIP005862"]  # fmt: skip
MIN_SNR_CONTROL = 30.0


def load_any(dp_id: str) -> dict:
    """1-D ESO ADP spectrum (FEROS, HARPS or UVES) in air wavelengths. The velocity frame is
    not needed here: lines are measured after shifting by the spectrum's own CCF velocity."""
    from astropy.io import fits

    with fits.open(fr.adp_path(dp_id)) as h:
        p, t = h[0].header, h[1].header
        d = h[1].data
        names = [n.upper() for n in d.columns.names]
        w = np.asarray(d[d.columns.names[names.index("WAVE")]][0], float)
        fcol = "FLUX" if "FLUX" in names else ("FLUX_REDUCED" if "FLUX_REDUCED" in names
                                               else names[1])  # fmt: skip
        f = np.asarray(d[d.columns.names[names.index(fcol)]][0], float)
        air = "obs.atmos" in str(t.get("TUCD1", "")) or "air" in str(t.get("TUCD1", "")).lower()
        vac = "vac" in str(t.get("TCOMM1", "")).lower() or "vac" in str(t.get("TUCD1", "")).lower()
        info = {"instrument": p.get("INSTRUME"), "object": p.get("OBJECT"),
                "snr": float(p.get("SNR", np.nan)), "unit": t.get("TUNIT1"),
                "tucd1": t.get("TUCD1")}  # fmt: skip
    if str(info["unit"]).lower().startswith("nm"):
        w = w * 10
    if vac and not air:
        w = fl.vac_to_air(w)
    good = np.isfinite(f) & (f != 0) & np.isfinite(w)
    return {"w": w[good], "f": f[good], **info}


CONT_TEMPLATES = [(5800, 4.5, -0.5), (6400, 4.0, -0.5)]
CONT_LEVEL = 0.985  # template pixels above this (in both templates) count as continuum
_CONT: dict = {}


def continuum_pixels(w_rest):
    """True where both PHOENIX templates (rest frame, FEROS resolution) are line-free."""
    if "mask" not in _CONT:
        ws, ok = None, None
        for t in CONT_TEMPLATES:
            w, n = normalised_template(fr.phoenix(*t))
            ws = w if ws is None else ws
            o = np.interp(ws, w, n) > CONT_LEVEL
            ok = o if ok is None else ok & o
        _CONT["mask"] = (ws, ok.astype(float))
    ws, ok = _CONT["mask"]
    return np.interp(w_rest, ws, ok, left=0.0, right=0.0) > 0.99


def local_norm(w, f, centre, half_cont: float = 4.0):
    """Normalised flux within +/- half_cont A of a line, and the continuum rms. The continuum is
    a straight line fitted by least squares (3-sigma clipped both ways) to the pixels that the
    templates call line-free. A plain least-squares fit is unbiased at any S/N, unlike an
    upper-envelope fit, which sits higher in noisier spectra and inflates their EWs."""
    m = (w >= centre - half_cont) & (w <= centre + half_cont) & np.isfinite(f)
    c = m & continuum_pixels(w)
    n = np.full_like(f, np.nan)
    if c.sum() < 8:
        return n, np.nan, 0
    x, y = w[c] - centre, f[c]
    keep = np.ones(len(x), bool)
    for _ in range(5):
        p = np.polyfit(x[keep], y[keep], 1)
        r = y - np.polyval(p, x)
        s = np.std(r[keep])
        new = np.abs(r) < 3 * s
        if new.sum() < 8 or np.array_equal(new, keep):
            break
        keep = new
    cont = np.polyval(p, w[m] - centre)
    n[m] = f[m] / cont
    return n, float(s / np.mean(y[keep])), int(keep.sum())


def line_ew(w_rest, f, centre, half) -> tuple[float, float]:
    """EW (mA) over centre +/- half, and its 1-sigma error from the continuum rms: pixel noise
    over the integration window plus the error of the continuum level."""
    n, rms, nc = local_norm(w_rest, f, centre)
    ew = fl.equivalent_width(w_rest, n, centre, half)
    if not np.isfinite(ew):
        return np.nan, np.nan
    win = (w_rest >= centre - half) & (w_rest <= centre + half)
    dl = float(np.median(np.diff(w_rest[win]))) if win.sum() > 2 else np.nan
    e_pix = rms * dl * np.sqrt(win.sum())
    e_cont = rms / np.sqrt(nc) * 2 * half
    return ew, float(np.hypot(e_pix, e_cont) * 1000)


def line_ews(w, f, v_kms) -> dict:
    """EWs and errors (mA) of the s-process lines and the Fe II reference lines, rest frame."""
    wr = w / (1 + v_kms / fl.C_KMS)
    out = {k: line_ew(wr, f, c, h) for k, (c, h) in S_LINES.items()}
    out["Fe II lines"] = [line_ew(wr, f, c, FE2_HALF) for c in FE2_LINES]
    return out


BA_INDEX_LINES = ("Ba II 5853", "Ba II 6141", "Ba II 6496")  # 4554 is saturated and blended
Y_INDEX_LINES = ("Y II 4883", "Y II 4900", "Y II 5087", "Y II 5200")


def index_from_ews(ew: dict, ref: np.ndarray) -> dict:
    """Line-strength indices: log10 of the summed EW of a group of lines over the summed EW of
    the Fe II lines in ``ref`` (the same Fe II lines for every star). Ba II and Fe II are both
    ionised species, so the ratio depends little on surface gravity. Errors propagated."""
    fe = np.array([e for e, _ in ew["Fe II lines"]], float)[ref]
    efe = np.array([s for _, s in ew["Fe II lines"]], float)[ref]
    sfe, esfe = float(np.sum(fe)), float(np.sqrt(np.sum(efe**2)))
    out = {"fe2_sum_mA": sfe}
    for name, lines in (("ba_index", BA_INDEX_LINES), ("y_index", Y_INDEX_LINES)):
        e = np.array([ew[k][0] for k in lines], float)
        s = np.array([ew[k][1] for k in lines], float)
        if not np.all(np.isfinite(e)) or sfe <= 0:
            out[name], out[name + "_err"] = np.nan, np.nan
            continue
        tot = float(np.sum(e))
        out[name] = float(np.log10(tot / sfe))
        out[name + "_err"] = float(np.hypot(np.sqrt(np.sum(s**2)) / tot, esfe / sfe) / np.log(10))
    for k in S_LINES:
        out[f"EW {k}"], out[f"EWerr {k}"] = ew[k]
    return out


def simbad_pos(names) -> pd.DataFrame:
    from archive_sweep import tap

    il = ",".join(f"'{n}'" for n in names)
    return tap("simbad", "SELECT i.id, b.main_id, b.ra, b.dec, b.sp_type FROM basic b JOIN ident i "
                         f"ON i.oidref = b.oid WHERE i.id IN ({il})")  # fmt: skip


def pastel_params(ra, dec) -> dict:
    """Median Teff, log g, [Fe/H] of the PASTEL entries within 5" (B/pastel)."""
    from archive_sweep import vizier

    t = vizier("B/pastel/pastel", ra, dec, 5, out_max=50)
    d = next((x for x in t.values() if len(x)), None)
    if d is None:
        return {"teff": np.nan, "logg": np.nan, "feh": np.nan, "n_pastel": 0}
    g = lambda c: float(pd.to_numeric(d[c], errors="coerce").median()) if c in d else np.nan
    return {"teff": g("Teff"), "logg": g("logg"), "feh": g("[Fe/H]"), "n_pastel": len(d)}


def find_extra_normals() -> pd.DataFrame:
    """Highest-S/N FEROS ADP of each EXTRA_NORMALS star (the RV-standard cross-match of
    ``feros_rv.find_standards`` without its name filter)."""
    from archive_sweep import tap, vizier
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    s = vizier("J/A+A/616/A7", None, None, None, out_max=20000)["J_A_A_616_A7_rvstdcat"]
    f = tap("eso", f"SELECT {fr.P3} FROM ivoa.ObsCore WHERE obs_collection='FEROS' AND "
                   "t_min BETWEEN 59580 AND 60310", timeout=600)  # fmt: skip
    c1 = SkyCoord(f.s_ra.to_numpy() * u.deg, f.s_dec.to_numpy() * u.deg)
    c2 = SkyCoord(s._RAJ2000.to_numpy() * u.deg, s._DEJ2000.to_numpy() * u.deg)
    i, d2, _ = c1.match_to_catalog_sky(c2)
    f["sep"], f["name"] = d2.arcsec, s.ID.astype(str).str.strip().to_numpy()[i]
    f["sptype"] = s.SpType.astype(str).str.strip().to_numpy()[i]
    m = f[(f.sep < fr.STD_MATCH_ARCSEC) & f.name.isin(EXTRA_NORMALS)]
    return m.sort_values("snr", ascending=False).drop_duplicates("name")


def find_controls() -> pd.DataFrame:
    """Best ESO spectrum (FEROS, else HARPS, else UVES covering 5800-6500 A) per Ba control."""
    from archive_sweep import adql_cone, tap, within

    pos = simbad_pos(BA_CONTROLS)
    rows = []
    for r in pos.itertuples():
        d = tap("eso", "SELECT dp_id, obs_collection, target_name, t_min, snr, em_min, em_max, "
                       "s_ra, s_dec FROM ivoa.ObsCore WHERE dataproduct_type='spectrum' AND "
                       "obs_collection IN ('FEROS','HARPS','UVES') AND "
                       + adql_cone("s_ra", "s_dec", r.ra, r.dec, 150), timeout=600)  # fmt: skip
        d = within(d, r.ra, r.dec, 150, "s_ra", "s_dec")
        d = d[(d.em_min < 5.8e-7) & (d.em_max > 6.5e-7)]
        if not len(d):
            continue
        d["rank"] = d.obs_collection.map({"FEROS": 0, "HARPS": 1, "UVES": 2})
        b = None
        d["low"] = d.snr.fillna(0) < 40  # a low-S/N FEROS frame is worse than a good HARPS one
        for c in d.sort_values(["low", "rank", "snr"], ascending=[True, True, False]).itertuples():
            try:  # some products are still proprietary (HTTP 401): take the next one
                fr.download_adp(c.dp_id)
            except urllib.error.HTTPError as e:
                print(f"  {r.id}: {c.dp_id} not downloadable ({e.code})", flush=True)
                continue
            b = c
            break
        if b is None:
            continue
        rows.append({"name": " ".join(str(r.id).split()), "sptype": r.sp_type, "ra": r.ra,
                     "dec": r.dec, "dp_id": b.dp_id, "instrument": b.obs_collection, "snr": b.snr,
                     "sep_arcsec": b.sep_arcsec, "kind": "ba_control"})  # fmt: skip
    return pd.DataFrame(rows)


STAR_PARAMS = {"teff": 6408.0, "logg": 4.0, "feh": -0.45}  # Gaia DR3 GSP-Spec (assumed here)
INJ_FRACS = (0.05, 0.1, 0.15, 0.2, 0.3, 0.5)


def wmean(x, e) -> tuple[float, float, float]:
    """Inverse-variance mean, its error, and chi2 of the inputs about it."""
    x, e = np.asarray(x, float), np.asarray(e, float)
    w = 1 / e**2
    m = float(np.sum(w * x) / np.sum(w))
    return m, float(np.sqrt(1 / np.sum(w))), float(np.sum(w * (x - m) ** 2))


def star_spectra(st: pd.DataFrame):
    return [(fr.load_adp(r.dp_id), r.rv_adp) for r in st.itertuples()]


def star_index(specs, ref, extra: float = 0.0) -> dict:
    """Epoch indices and their weighted mean; ``extra`` > 0 first multiplies each Ba II index
    line by extra absorption of ``extra`` x the line's EW in that spectrum (injection)."""
    rows = []
    for s, v in specs:
        w, f = s["w"], s["f"].copy()
        if extra > 0:
            wr = w / (1 + v / fl.C_KMS)
            for k in BA_INDEX_LINES:
                c, h = S_LINES[k]
                ew0, _ = line_ew(wr, f, c, h)
                n, _, _ = local_norm(wr, f, c)
                m = np.isfinite(n)
                f[m] = (f[m] / n[m]) * fl.inject_line(wr[m], n[m], c, extra * ew0,
                                                      c * 10.0 / fl.C_KMS)  # fmt: skip
        rows.append(index_from_ews(line_ews(w, f, v), ref))
    out = {"epochs": rows}
    for k in ("ba_index", "y_index"):
        out[k], out[k + "_err"], out[k + "_chi2"] = wmean([r[k] for r in rows],
                                                          [r[k + "_err"] for r in rows])  # fmt: skip
    for k in S_LINES:
        e = [r[f"EW {k}"] for r in rows]
        s = [r[f"EWerr {k}"] for r in rows]
        ok = np.isfinite(e) & np.isfinite(s)
        out[f"EW {k}"], out[f"EWerr {k}"] = (wmean(np.array(e)[ok], np.array(s)[ok])[:2]
                                             if ok.any() else (np.nan, np.nan))  # fmt: skip
    out["fe2_sum_mA"] = float(np.mean([r["fe2_sum_mA"] for r in rows]))
    return out


def cmd_sprocess():
    all_ = pd.read_csv(OUTD / "feros_rvs_all.csv")
    st = all_[all_.kind == "star"].sort_values("tmid_mjd")
    std = (all_[all_.kind == "standard"].sort_values("snr", ascending=False)
           .drop_duplicates("name"))  # fmt: skip
    ext = find_extra_normals()
    t_f = fr.phoenix(6400, 4.0, -0.5)
    for r in ext.itertuples():
        fr.download_adp(r.dp_id)
    ext["rv_adp"] = [fr.measure(fr.load_adp(r.dp_id), t_f)["rv"] for r in ext.itertuples()]
    std = pd.concat([std, ext], ignore_index=True)
    ctl = find_controls()
    t_g = fr.phoenix(5800, 4.5, -0.5)
    meas = []  # (row info, raw EWs)
    hip = [f"HIP {int(n[3:])}" for n in std.name]
    sp = simbad_pos(hip)
    sp["key"] = sp.id.map(lambda x: " ".join(str(x).split()))
    sp = sp.drop_duplicates("key").set_index("key")
    for r, h in zip(std.itertuples(), hip, strict=True):
        s = fr.load_adp(r.dp_id)
        prm = pastel_params(sp.loc[h, "ra"], sp.loc[h, "dec"]) if h in sp.index else {}
        meas.append(({"kind": "normal", "name": h, "sptype": r.sptype, "dp_id": r.dp_id,
                      "instrument": "FEROS", "snr": r.snr, **prm},
                     line_ews(s["w"], s["f"], r.rv_adp)))  # fmt: skip
    for r in ctl.itertuples():
        s = load_any(r.dp_id)
        v = fr.measure(s, t_g)["rv"]
        meas.append(({"kind": "ba_control", "name": r.name, "sptype": r.sptype, "dp_id": r.dp_id,
                      "instrument": r.instrument, "snr": r.snr, "rv": v,
                      **pastel_params(r.ra, r.dec)}, line_ews(s["w"], s["f"], v)))  # fmt: skip
    specs = star_spectra(st)
    for (s, v), r in zip(specs, st.itertuples(), strict=True):
        meas.append(({"kind": "star_epoch", "name": str(STAR), "dp_id": r.dp_id,
                      "instrument": "FEROS", "snr": r.snr, **STAR_PARAMS},
                     line_ews(s["w"], s["f"], v)))  # fmt: skip
    # Fe II lines measured (EW > 5 mA) in every spectrum: the same reference set for all
    fe = np.array([[e for e, _ in ew["Fe II lines"]] for _, ew in meas], float)
    ref = np.all(np.isfinite(fe) & (fe > 5), axis=0)
    rows = [info | index_from_ews(ew, ref) for info, ew in meas]
    si = star_index(specs, ref)
    rows.append({"kind": "star", "name": str(STAR), "dp_id": "mean of 3 epochs",
                 "instrument": "FEROS", "snr": float(np.sqrt(np.sum(st.snr**2))), **STAR_PARAMS,
                 **{k: v for k, v in si.items() if k != "epochs"}})  # fmt: skip
    d = pd.DataFrame(rows)
    res = assess(d, specs, ref, si)
    res["fe2_lines_used"] = [c for c, ok in zip(FE2_LINES, ref, strict=True) if ok]
    d.to_csv(OUTD / "feros_sprocess.csv", index=False, float_format="%.4f")
    d.to_csv(RESULTS / "gaia_ns_feros_sprocess.csv", index=False, float_format="%.4f")
    (OUTD / "feros_sprocess.json").write_text(json.dumps(res, indent=1, default=float))
    pd.set_option("display.width", 250)
    print(d[["kind", "name", "sptype", "instrument", "snr", "teff", "logg", "feh", "ba_index",
             "ba_index_err", "y_index", "y_index_err", "EW Ba II 5853", "EW Ba II 6496",
             "EW Li I 6708", "EWerr Li I 6708", "fe2_sum_mA"]].round(3).to_string())  # fmt: skip
    print(json.dumps(res, indent=1, default=float))
    sprocess_figure(d, res)


def assess(d: pd.DataFrame, specs, ref, si) -> dict:
    """Trend of each index with Teff and [Fe/H] among the normal stars; residuals of the star
    and the controls in units of the normal stars' scatter (plus their own measurement error);
    injection sensitivity for Ba."""
    out = {"n_fe2_lines": int(ref.sum()), "star_params_assumed": STAR_PARAMS}
    nrm = d[(d.kind == "normal") & d.teff.notna() & d.feh.notna()]

    def design(x):
        return np.column_stack([np.ones(len(x)), (x.teff - 6000) / 500, x.feh])

    for idx in ("ba_index", "y_index"):
        # fit, drop normals > 4 robust sigma off (a bad pixel in one line), refit
        use = np.ones(len(nrm), bool)
        for _ in range(3):
            q, *_ = np.linalg.lstsq(design(nrm[use]), nrm[idx][use], rcond=None)
            res_n = nrm[idx] - design(nrm) @ q
            mad = 1.4826 * np.median(np.abs(res_n[use]))
            new = np.abs(res_n.to_numpy()) < 4 * mad
            if np.array_equal(new, use):
                break
            use = new
        sig = float(np.std(res_n[use], ddof=3))

        def z(row, q=q, sig=sig, idx=idx):
            r = float(getattr(row, idx) - (q[0] + q[1] * (row.teff - 6000) / 500 + q[2] * row.feh))
            return {"resid": r, "err": float(getattr(row, idx + "_err")),
                    "z": r / float(np.hypot(sig, getattr(row, idx + "_err")))}  # fmt: skip

        out[idx] = {"coef": q.tolist(), "sigma_normal": sig, "n_normal": int(use.sum()),
                    "normal_rejected": nrm.name[~use].tolist(),
                    "teff_range_normal": [float(nrm.teff.min()), float(nrm.teff.max())],
                    "normal_resid": dict(zip(nrm.name, res_n.round(4), strict=True)),
                    "controls": {r.name: {**z(r), "logg": r.logg, "snr": r.snr,
                                          "dwarf": bool(r.logg >= DWARF_LOGG),
                                          "counts": bool(r.snr >= MIN_SNR_CONTROL)}
                                 for r in d[d.kind == "ba_control"].itertuples()
                                 if np.isfinite(r.teff) and np.isfinite(r.feh)},
                    "star": z(next(d[d.kind == "star"].itertuples())),
                    "star_epochs": [z(r) for r in d[d.kind == "star_epoch"].itertuples()],
                    "star_epoch_chi2": si[idx + "_chi2"]}  # fmt: skip
    # injection: extra Ba II absorption in each epoch's three index lines
    base, sig_tot = si["ba_index"], float(np.hypot(out["ba_index"]["sigma_normal"],
                                                   si["ba_index_err"]))  # fmt: skip
    inj = []
    for frac in INJ_FRACS:
        sj = star_index(specs, ref, extra=frac)
        gain = np.mean([sj[f"EW {k}"] / si[f"EW {k}"] - 1 for k in BA_INDEX_LINES])
        inj.append({"injected_frac": frac, "measured_ew_gain": float(gain),
                    "ba_index": sj["ba_index"], "shift_dex": sj["ba_index"] - base,
                    "shift_sigma": (sj["ba_index"] - base) / sig_tot,
                    "star_z_after": out["ba_index"]["star"]["z"] + (sj["ba_index"] - base) / sig_tot})  # fmt: skip
    out["ba_injection"] = inj
    out["ba_sigma_total_for_star"] = sig_tot
    return out


def sprocess_figure(d, res):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
    for a, idx, lab in ((ax[0], "ba_index", "Ba II 5853+6141+6496"),
                        (ax[1], "y_index", "Y II 4883+4900+5087+5200")):  # fmt: skip
        q = res[idx]["coef"]
        sig = res[idx]["sigma_normal"]
        for kind, mk, col in (("normal", "o", "0.45"), ("ba_control", "^", "C3"),
                              ("star", "*", "C0")):  # fmt: skip
            x = d[(d.kind == kind) & d.teff.notna() & d.feh.notna()]
            y = x[idx] - (q[0] + q[2] * x.feh)
            a.errorbar(x.teff, y, yerr=x[idx + "_err"], fmt=mk, ms=12 if kind == "star" else 6,
                       color=col, ecolor=col, lw=0.8, zorder=3,
                       label={"normal": "normal dwarfs (RV standards)",
                              "ba_control": "Ba / Sr / CH stars (controls)",
                              "star": f"{STAR} (3 epochs)"}[kind])  # fmt: skip
            if kind == "ba_control":
                for r in x.itertuples():
                    lab_ = r.name.replace("HD ", "") + (f" (S/N {r.snr:.0f}, not counted)"
                                                         if r.snr < MIN_SNR_CONTROL else "")  # fmt: skip
                    a.annotate(lab_, (r.teff, getattr(r, idx) - q[0]
                               - q[2] * r.feh), fontsize=6, xytext=(3, 2),
                               textcoords="offset points")  # fmt: skip
        tt = np.linspace(5300, 6700, 10)
        a.plot(tt, q[1] * (tt - 6000) / 500, color="0.45", lw=1)
        a.fill_between(tt, q[1] * (tt - 6000) / 500 - sig, q[1] * (tt - 6000) / 500 + sig,
                       color="0.45", alpha=0.15, lw=0)  # fmt: skip
        a.set_xlabel("Teff (K): PASTEL; the star: Gaia GSP-Spec")
        a.set_ylabel(f"log EW({lab}) / EW(Fe II)\n[Fe/H] term removed")
    ax[0].legend(fontsize=7, loc="upper right")
    fig.suptitle(f"Gaia DR4 {STAR}: s-process line strengths against normal dwarfs and "
                 "enhanced controls (FEROS)", fontsize=9)  # fmt: skip
    fig.tight_layout()
    out = ROOT / "docs" / "img" / f"gaia_ns_feros_sprocess_{STAR}.png"
    fig.savefig(out, dpi=110)
    print("figure", out)


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["sb2", "sprocess"])
    a = ap.parse_args(argv)
    {"sb2": cmd_sb2, "sprocess": cmd_sprocess}[a.stage]()


if __name__ == "__main__":
    main()
