"""Pure helpers for radial velocities and line strengths from 1-D echelle spectra (FEROS ADP).

No I/O and no network: tested in ``test_feros_lines.py``. Used by ``feros_rv.py``.

Velocity convention: a source moving away at v (km/s) shows lambda_obs = lambda_rest (1 + v/c).
Spectra are resampled onto a grid uniform in ln(lambda) with step ``dv`` km/s, so a velocity
shift is a shift by v / dv pixels.
"""

from __future__ import annotations

import numpy as np

C_KMS = 299792.458


def vac_to_air(w_vac):
    """Vacuum to air wavelength (Angstrom), Morton (2000) / Ciddor form used by VALD."""
    w = np.asarray(w_vac, float)
    s2 = (1e4 / w) ** 2
    n = 1 + 0.0000834254 + 0.02406147 / (130 - s2) + 0.00015998 / (38.9 - s2)
    return w / n


def log_grid(w_lo: float, w_hi: float, dv: float) -> np.ndarray:
    """Wavelengths uniform in ln(lambda) with step dv km/s, covering [w_lo, w_hi]."""
    step = np.log1p(dv / C_KMS)
    n = int(np.floor(np.log(w_hi / w_lo) / step)) + 1
    return w_lo * np.exp(step * np.arange(n))


def gaussian_broaden(flux_log, dv: float, fwhm_kms: float):
    """Convolve a spectrum on a uniform ln(lambda) grid (step dv) with a Gaussian of FWHM km/s."""
    sig = fwhm_kms / 2.3548 / dv
    if sig < 0.3:
        return np.asarray(flux_log, float)
    half = int(np.ceil(5 * sig))
    x = np.arange(-half, half + 1)
    k = np.exp(-0.5 * (x / sig) ** 2)
    k /= k.sum()
    f = np.asarray(flux_log, float)
    pad = np.concatenate([np.full(half, f[0]), f, np.full(half, f[-1])])
    return np.convolve(pad, k, mode="valid")


def continuum_normalise(w, f, deg: int = 3, n_iter: int = 8, lo: float = 1.0, hi: float = 3.0):
    """Divide by a polynomial fitted iteratively to the upper envelope (absorption spectra):
    points more than ``lo`` sigma below the fit are dropped each pass, ``hi`` sigma above too
    (cosmics). Returns normalised flux (NaN where the input is not finite)."""
    w, f = np.asarray(w, float), np.asarray(f, float)
    good = np.isfinite(f) & np.isfinite(w)
    if good.sum() < deg + 3:
        return np.full_like(f, np.nan)
    x = (w - w[good].mean()) / max(np.ptp(w[good]), 1e-9)
    keep = good.copy()
    for _ in range(n_iter):
        c = np.polyfit(x[keep], f[keep], deg)
        m = np.polyval(c, x)
        r = f - m
        s = np.std(r[keep])
        new = good & (r > -lo * s) & (r < hi * s)
        if new.sum() < deg + 3 or np.array_equal(new, keep):
            break
        keep = new
    out = np.full_like(f, np.nan)
    ok = good & (m > 0)
    out[ok] = f[ok] / m[ok]
    return out


def ccf_shift(obs_depth, tmpl_depth, kmin: int, kmax: int):
    """CCF of two line-depth arrays on the same ln(lambda) grid for integer pixel shifts
    k in [kmin, kmax]: C(k) = sum_i obs[i] tmpl[i - k] / norm (template shifted to the red for
    k > 0). NaNs in ``obs`` are ignored. ``tmpl_depth`` must be longer than ``obs_depth`` by
    the shift range: tmpl index i - k maps to tmpl[i - k + pad] with pad = kmax."""
    o = np.nan_to_num(np.asarray(obs_depth, float))
    t = np.asarray(tmpl_depth, float)
    n = len(o)
    pad = kmax
    if len(t) < n + kmax - kmin:
        raise ValueError("template too short for the shift range")
    ks = np.arange(kmin, kmax + 1)
    c = np.empty(len(ks))
    on = np.sqrt(np.sum(o**2))
    for j, k in enumerate(ks):
        seg = t[pad - k : pad - k + n]
        c[j] = np.dot(o, seg) / (on * np.sqrt(np.sum(seg**2)) + 1e-30)
    return ks, c


def peak_velocity(v, c, half_width: float = 3.0) -> float:
    """Centroid of a CCF peak: parabola fitted to points within half_width km/s of the maximum."""
    v, c = np.asarray(v, float), np.asarray(c, float)
    i = int(np.nanargmax(c))
    m = np.abs(v - v[i]) <= half_width
    if m.sum() < 3 or i in (0, len(v) - 1):
        return float("nan")
    a, b, _ = np.polyfit(v[m] - v[i], c[m], 2)
    if a >= 0:
        return float("nan")
    return float(v[i] - b / (2 * a))


def window_rv(w_obs, f_obs, w_tmpl, f_tmpl, lo: float, hi: float, *, dv: float = 0.25,
              v_lo: float = -150.0, v_hi: float = 150.0, v_guess: float | None = None,
              search: float = 30.0, deg: int = 3, mask=None) -> dict:  # fmt: skip
    """RV of one wavelength window [lo, hi] (Angstrom) by cross-correlating the continuum-
    normalised line depths of the observation with those of the template.

    The template (already at the instrument's resolution) is normalised over the window
    extended by the velocity range. ``mask`` is a list of (w1, w2) intervals to ignore in the
    observed spectrum (telluric bands, interstellar lines). Returns v, the CCF peak height and
    the number of usable pixels."""
    grid = log_grid(lo, hi, dv)
    if v_guess is not None:
        v_lo, v_hi = v_guess - search, v_guess + search
    kmin, kmax = int(np.floor(v_lo / dv)), int(np.ceil(v_hi / dv))
    step = np.log1p(dv / C_KMS)
    tgrid = grid[0] * np.exp(step * np.arange(-kmax, len(grid) - kmin))
    fo = np.interp(grid, w_obs, f_obs, left=np.nan, right=np.nan)
    no = continuum_normalise(grid, fo, deg=deg)
    if mask is not None:
        for a, b in mask:
            no[(grid >= a) & (grid <= b)] = np.nan
    ft = np.interp(tgrid, w_tmpl, f_tmpl, left=np.nan, right=np.nan)
    nt = continuum_normalise(tgrid, ft, deg=deg)
    good = np.isfinite(no)
    if good.sum() < 0.5 * len(grid) or not np.isfinite(nt).all():
        return {"v": float("nan"), "peak": float("nan"), "n_pix": int(good.sum())}
    od = np.where(good, 1 - no, np.nan)
    od = od - np.nanmean(od)
    td = (1 - nt) - np.mean(1 - nt)
    ks, c = ccf_shift(od, td, kmin, kmax)
    v = ks * dv
    return {"v": peak_velocity(v, c), "peak": float(np.nanmax(c)), "n_pix": int(good.sum()),
            "ccf_v": v, "ccf": c}  # fmt: skip


def combine_windows(v, n_clip: float = 3.0, n_iter: int = 5) -> dict:
    """Sigma-clipped mean of per-window velocities; error = std / sqrt(N) (std from the MAD,
    then the clipped sample's standard deviation)."""
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    keep = np.ones(len(v), bool)
    for _ in range(n_iter):
        if keep.sum() < 3:
            break
        med = np.median(v[keep])
        s = 1.4826 * np.median(np.abs(v[keep] - med))
        new = np.abs(v - med) <= n_clip * max(s, 1e-3)
        if np.array_equal(new, keep):
            break
        keep = new
    vk = v[keep]
    n = len(vk)
    sd = float(np.std(vk, ddof=1)) if n > 1 else float("nan")
    return {"rv": float(np.mean(vk)) if n else float("nan"), "err": sd / np.sqrt(n) if n > 1
            else float("nan"), "std": sd, "n": n, "n_rejected": int(len(v) - n),
            "median": float(np.median(vk)) if n else float("nan")}  # fmt: skip


def doppler(w, v_kms):
    """Wavelengths shifted by velocity v (first order)."""
    return np.asarray(w, float) * (1 + np.asarray(v_kms, float) / C_KMS)


def undo_barycentric(v_bary_frame: float, bc_kms: float) -> float:
    """Velocity in the topocentric frame of a feature measured in a spectrum whose wavelengths
    were multiplied by (1 + bc/c): (1 + v_topo/c) = (1 + v/c) / (1 + bc/c)."""
    return C_KMS * ((1 + v_bary_frame / C_KMS) / (1 + bc_kms / C_KMS) - 1)


def equivalent_width(w, f_norm, centre: float, half: float, cont=None) -> float:
    """Equivalent width (mA) of an absorption line: integral of (1 - f) over centre +/- half
    Angstrom, with f the normalised flux (optionally re-normalised by ``cont``, a constant)."""
    w, f = np.asarray(w, float), np.asarray(f_norm, float)
    m = (w >= centre - half) & (w <= centre + half) & np.isfinite(f)
    if m.sum() < 3:
        return float("nan")
    ff = f[m] / (cont if cont else 1.0)
    return float(np.trapezoid(1 - ff, w[m]) * 1000)


def inject_line(w, f_norm, centre: float, ew_ma: float, fwhm_a: float):
    """Multiply a normalised spectrum by (1 - g), g a Gaussian of area ew_ma (mA) and FWHM
    (A). On the continuum this adds ew_ma; inside an existing line it adds less (the extra
    absorption scales with the remaining flux), so measure the resulting EW, don't assume it."""
    w = np.asarray(w, float)
    sig = fwhm_a / 2.3548
    depth = ew_ma / 1000 / (sig * np.sqrt(2 * np.pi))
    prof = depth * np.exp(-0.5 * ((w - centre) / sig) ** 2)
    return np.asarray(f_norm, float) * (1 - prof)


def two_star_ccf(ccf_v, ccf_primary, v2: float, ratio: float):
    """CCF of a composite (primary + secondary scaled by flux ratio ``ratio``, same template
    shape) approximated as primary CCF plus a shifted, scaled copy: used for injections."""
    v = np.asarray(ccf_v, float)
    c = np.asarray(ccf_primary, float)
    base = np.median(c)
    shifted = np.interp(v - v2 + v[np.argmax(c)], v, c - base, left=0.0, right=0.0)
    return (c + ratio * shifted) / (1 + ratio)


def two_component_dchi2(d_obs, d1, d2, sigma: float | None = None) -> tuple[float, float]:
    """Improvement in chi2 from adding a second template to a one-template fit of line depths:
    d_obs ~ c + a d1 (+ b d2). Returns (dchi2, b / a). b / a is the light ratio of the second
    star to the first when both depth arrays come from normalised templates (composite depth
    = (d1 + r d2) / (1 + r)). ``sigma`` defaults to the one-template residual rms."""
    y = np.asarray(d_obs, float)
    ok = np.isfinite(y) & np.isfinite(d1) & np.isfinite(d2)
    y, x1, x2 = y[ok], np.asarray(d1, float)[ok], np.asarray(d2, float)[ok]
    one = np.ones_like(y)
    a1 = np.column_stack([one, x1])
    q1, *_ = np.linalg.lstsq(a1, y, rcond=None)
    r1 = y - a1 @ q1
    a2 = np.column_stack([one, x1, x2])
    q2, *_ = np.linalg.lstsq(a2, y, rcond=None)
    r2 = y - a2 @ q2
    s = sigma if sigma else float(np.std(r1))
    return float((r1 @ r1 - r2 @ r2) / s**2), float(q2[2] / q2[1]) if q2[1] else float("nan")
