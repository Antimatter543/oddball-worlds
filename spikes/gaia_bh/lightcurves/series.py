"""Load each survey's stored light curve as one or more series (t [BTJD], relative mag, err).

Relative magnitude = -2.5 log10(flux / median) or mag - median, so positive = fainter. Each
instrument zero point (ZTF field/CCD ``oid``, ASAS-3 field ``dataset``, ASAS-SN camera, TESS
sector) gets its own median removed, because those offsets are not astrophysical. This kills
signals much longer than one segment, which is stated per series (``segment_d``).

Times: Gaia BJD(TCB) - 2455197.5; ZTF and ASAS-SN HJD; ASAS-3 HJD - 2450000; TESS BTJD. All
become BTJD = BJD - 2457000. HJD vs BJD (< 4 s), UTC vs TDB (~69 s) and TCB vs TDB (~16 s) are
ignored: they are 1e-3 of the shortest period considered here.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from lc_common import GAIA_TO_BTJD, lc_path, load_status
from periodogram import clean, dedupe, robust_std


@dataclass
class Series:
    survey: str
    band: str
    t: np.ndarray
    y: np.ndarray
    dy: np.ndarray
    segment_d: float  # longest stretch over which the zero point is common
    fmax: float = 2.0
    notes: list = field(default_factory=list)

    @property
    def n(self):
        return len(self.t)

    @property
    def span(self):
        return float(np.ptp(self.t)) if len(self.t) else 0.0


def _finish(survey, band, t, y, dy, seg, fmax=2.0, notes=None):
    t, y, dy = dedupe(t, y, dy)
    ok = clean(t, y, dy)
    t, y, dy = t[ok], y[ok], dy[ok]
    if len(t) < 15:
        return None
    y = y - np.median(y)
    return Series(survey, band, t, y, dy, seg, fmax, notes or [])


def _segments(groups: pd.Series, t: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float]:
    """Subtract each group's median; return the new y and the longest group span."""
    y = y.copy()
    seg = 0.0
    for idx in pd.Series(np.arange(len(t))).groupby(groups.to_numpy()).groups.values():
        idx = np.asarray(idx)
        if len(idx) == 0:
            continue
        y[idx] -= np.nanmedian(y[idx])
        seg = max(seg, float(np.ptp(t[idx])))
    return y, seg


def gaia(source_id) -> list[Series]:
    f = lc_path("gaia", source_id)
    if not f.exists():
        return []
    d = pd.read_parquet(f)
    out = []
    t = d.g_obs_time.to_numpy(float) + GAIA_TO_BTJD
    for band, col, ecol in (("G", "g_flux", "g_flux_error"), ("BP", "bp_flux", None),
                            ("RP", "rp_flux", None)):  # fmt: skip
        if col not in d:
            continue
        fl = d[col].to_numpy(float)
        good = np.isfinite(fl) & (fl > 0)
        if good.sum() < 15:
            continue
        med = np.median(fl[good])
        y = np.where(good, -2.5 * np.log10(np.where(good, fl, 1) / med), np.nan)
        dy = (
            (1.0857 * d[ecol].to_numpy(float) / np.where(good, fl, np.nan))
            if ecol
            else np.full_like(y, np.nan)
        )
        s = _finish("gaia", band, t[good], y[good], dy[good], float(np.ptp(t[good])))
        if s:
            out.append(s)
    return out


def ztf(source_id) -> list[Series]:
    f = lc_path("ztf", source_id)
    if not f.exists():
        return []
    d = pd.read_parquet(f)
    out = []
    for band in ("zg", "zr", "zi"):
        b = d[d.filtercode == band]
        if len(b) < 15:
            continue
        t = b.hjd.to_numpy(float) - 2457000.0
        y, seg = _segments(b.oid.astype(str), t, b.mag.to_numpy(float))
        notes = [f"{b.oid.nunique()} ZTF ids"]
        s = _finish("ztf", band, t, y, b.magerr.to_numpy(float), seg, notes=notes)
        if s:
            out.append(s)
    return out


def asas3(source_id) -> list[Series]:
    f = lc_path("asas3", source_id)
    if not f.exists():
        return []
    d = pd.read_parquet(f)
    d = d[d.grade.isin(["A", "B"])]
    if len(d) < 15:
        return []
    # per dataset, the aperture with the smallest robust scatter
    parts = []
    for ds, g in d.groupby("dataset"):
        if len(g) < 10:
            continue
        aps = [k for k in range(5) if f"mag_{k}" in g]
        best = min(
            aps, key=lambda k: robust_std(g[f"mag_{k}"]) if g[f"mag_{k}"].notna().sum() > 10 else 9
        )
        m = g[f"mag_{best}"].to_numpy(float)
        parts.append(pd.DataFrame({"t": g.hjd.to_numpy(float) + 2450000.0 - 2457000.0,
                                   "y": m - np.nanmedian(m), "dy": g[f"mer_{best}"].to_numpy(float),
                                   "ds": ds}))  # fmt: skip
    if not parts:
        return []
    p = pd.concat(parts)
    seg = float(p.groupby("ds").t.agg(np.ptp).max())
    s = _finish("asas3", "V", p.t.to_numpy(), p.y.to_numpy(), p.dy.to_numpy(), seg,
                notes=[f"{p.ds.nunique()} ASAS fields"])  # fmt: skip
    return [s] if s else []


def asassn(source_id) -> list[Series]:
    f = lc_path("asassn", source_id)
    if not f.exists():
        return []
    d = pd.read_parquet(f)
    d = d[np.isfinite(d.mag) & (d.mag < 30)]
    if len(d) < 15:
        return []
    t = d.hjd.to_numpy(float) - 2457000.0
    y, seg = _segments(d.camera.astype(str), t, d.mag.to_numpy(float))
    s = _finish("asassn", "V", t, y, d.mag_err.to_numpy(float), seg,
                notes=[f"{d.camera.nunique()} cameras"])  # fmt: skip
    return [s] if s else []


def tess(source_id, bin_d: float = 1 / 48) -> list[Series]:
    f = lc_path("tess", source_id)
    if not f.exists():
        return []
    d = pd.read_parquet(f)
    d = d[(d.quality == 0) & np.isfinite(d.flux) & (d.flux > 0)]
    if len(d) < 50:
        return []
    frames = []
    for sec, g in d.groupby("sector"):
        y = -2.5 * np.log10(g.flux.to_numpy(float) / np.median(g.flux))
        t = g.time.to_numpy(float)
        b = np.floor(t / bin_d).astype(np.int64)
        _u, inv = np.unique(b, return_inverse=True)
        n = np.bincount(inv)
        frames.append(pd.DataFrame({"t": np.bincount(inv, t) / n, "y": np.bincount(inv, y) / n,
                                    "sector": sec, "product": g["product"].iloc[0]}))  # fmt: skip
    p = pd.concat(frames)
    seg = float(p.groupby("sector").t.agg(np.ptp).median())
    prods = ",".join(f"{s}:{q}" for s, q in p.groupby("sector")["product"].first().items())
    s = _finish("tess", "T", p.t.to_numpy(), p.y.to_numpy(), np.full(len(p), np.nan), seg,
                fmax=5.0, notes=[prods])  # fmt: skip
    return [s] if s else []


LOADERS = {"gaia": gaia, "tess": tess, "ztf": ztf, "asas3": asas3, "asassn": asassn}


def coverage(source_id) -> dict:
    """status per survey: covered / no_coverage / failed / skipped / not_run."""
    out = {}
    for s in ("gaia", "tess", "ztf", "asas3", "asassn", "atlas"):
        st = load_status(s, source_id)
        out[s] = st["status"] if st else "not_run"
    return out
