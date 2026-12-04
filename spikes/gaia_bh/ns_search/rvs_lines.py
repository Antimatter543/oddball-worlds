"""Pure helpers for the Gaia RVS spectrum tests of 6687541573416724608 (no network, no files).

Wavelengths are vacuum nm. Gaia DR4 RVS spectra (mean and epoch) are sampled on
``LAM = 846 + 0.025 i`` nm, i = 0..960 (checked: the Ca II triplet minima of the star's mean
spectrum fall at 850.025 / 854.450 / 866.450 nm against vacuum 850.035 / 854.444 / 866.452).
Mean spectra are in the star's rest frame; epoch spectra are in the barycentric frame.
"""

from __future__ import annotations

import numpy as np

C_KMS = 299792.458
LAM = 846.0 + 0.025 * np.arange(961)
R_RVS = 11500.0  # RVS resolving power (Gaia DR3/DR4 documentation, ~11,500)

# s-process lines used by GSP-Spec (vacuum nm). Ce II: the triplet of Contursi et al. 2023,
# Table 1 (log gf -2.530, -2.120, -2.840). Zr II and Nd II: Recio-Blanco et al. 2023, Table 7.
LINES = {
    "Ce": ((851.3676, 851.3812, 851.3859), (10**-2.530, 10**-2.120, 10**-2.840)),
    "Zr": ((852.748,), (1.0,)),
    "Nd": ((859.389,), (1.0,)),
}
HALF_WINDOW_NM = 0.20  # matched-filter window: +-8 pixels, about +-2.7 resolution FWHM


def fwhm_nm(lam0: float, r: float = R_RVS) -> float:
    return lam0 / r


def line_profile(lam: np.ndarray, centres, weights, r: float = R_RVS) -> np.ndarray:
    """Unit-area (nm^-1) Gaussian profile of a (multiplet) line at the RVS resolution."""
    centres, weights = np.atleast_1d(centres), np.atleast_1d(weights).astype(float)
    weights = weights / weights.sum()
    sig = fwhm_nm(float(np.mean(centres)), r) / (2 * np.sqrt(2 * np.log(2)))
    out = np.zeros_like(lam, dtype=float)
    for c, w in zip(centres, weights, strict=True):
        out += w * np.exp(-0.5 * ((lam - c) / sig) ** 2) / (sig * np.sqrt(2 * np.pi))
    return out


def matched_ew(resid: np.ndarray, err: np.ndarray, phi: np.ndarray, lam: np.ndarray,
               centre: float, half: float = HALF_WINDOW_NM, offset: bool = True,
               ) -> tuple[float, float]:  # fmt: skip
    """Equivalent width (mA) of an extra absorption line of shape ``phi`` in a residual
    spectrum (data - expected, continuum units), by weighted least squares:
    resid = c - EW * phi, with a free constant c (local continuum offset) when ``offset``.
    Without the offset a continuum level error c leaks into the EW as -c * sum(phi)/sum(phi^2)
    (about -1100 mA per unit c at the RVS resolution, i.e. -22 mA for a 2% offset).
    Positive EW = more absorption than expected. NaN pixels are ignored."""
    sel = (np.abs(lam - centre) <= half) & np.isfinite(resid) & np.isfinite(err) & (err > 0)
    if sel.sum() < 4:
        return np.nan, np.nan
    w = 1.0 / err[sel] ** 2
    cols = [-phi[sel]] + ([np.ones(sel.sum())] if offset else [])
    a = np.column_stack(cols)
    cov = np.linalg.inv(a.T @ (a * w[:, None]))
    beta = cov @ (a.T @ (w * resid[sel]))
    return float(beta[0] * 1e4), float(np.sqrt(cov[0, 0]) * 1e4)  # nm -> mA


def design(labels: np.ndarray) -> np.ndarray:
    """Quadratic design matrix in standardised labels (N x 3 -> N x 10): 1, x, x^2, cross."""
    x = np.atleast_2d(labels)
    cols = [np.ones(len(x))] + [x[:, k] for k in range(3)]
    cols += [x[:, k] ** 2 for k in range(3)]
    cols += [x[:, 0] * x[:, 1], x[:, 0] * x[:, 2], x[:, 1] * x[:, 2]]
    return np.column_stack(cols)


class LabelModel:
    """Per-pixel quadratic model of the normalised flux in (Teff, log g, [M/H]): a minimal
    data-driven spectral model ("The Cannon" without the scatter term). Weights are
    1 / (err^2 + floor^2); pixels with NaN flux get zero weight."""

    def __init__(self, floor: float = 0.005):
        self.floor = floor

    def fit(self, labels: np.ndarray, flux: np.ndarray, err: np.ndarray) -> LabelModel:
        self.mu, self.sd = labels.mean(0), labels.std(0)
        x = design((labels - self.mu) / self.sd)
        ok = np.isfinite(flux) & np.isfinite(err)
        w = np.where(ok, 1.0 / (np.where(ok, err, 1.0) ** 2 + self.floor**2), 0.0)
        y = np.where(ok, flux, 0.0)
        self.theta = np.empty((flux.shape[1], x.shape[1]))
        for j in range(flux.shape[1]):
            a = x.T @ (x * w[:, j : j + 1])
            b = x.T @ (w[:, j] * y[:, j])
            self.theta[j] = np.linalg.lstsq(a, b, rcond=None)[0]
        return self

    def predict(self, labels: np.ndarray) -> np.ndarray:
        return design((np.atleast_2d(labels) - self.mu) / self.sd) @ self.theta.T


def cv_predict(labels, flux, err, k: int = 5, seed: int = 0, floor: float = 0.005):
    """K-fold out-of-sample predictions, so a training star is never predicted by a model
    that saw it."""
    n = len(labels)
    fold = np.random.default_rng(seed).permutation(n) % k
    out = np.empty_like(flux, dtype=float)
    for f in range(k):
        tr, te = fold != f, fold == f
        out[te] = LabelModel(floor).fit(labels[tr], flux[tr], err[tr]).predict(labels[te])
    return out


def robust_z(x: float, dist: np.ndarray) -> tuple[float, float, float]:
    """(z, percentile, robust sigma) of x against a distribution: median and 1.4826 MAD."""
    d = np.asarray(dist, float)
    d = d[np.isfinite(d)]
    med = np.median(d)
    s = 1.4826 * np.median(np.abs(d - med))
    return float((x - med) / s), float(100.0 * np.mean(d < x)), float(s)


def doppler(flux: np.ndarray, v_kms: float, lam: np.ndarray = LAM) -> np.ndarray:
    """Spectrum given in its rest frame, seen at velocity v (positive = redshift), resampled
    onto ``lam`` by linear interpolation; NaN outside the shifted range. Linear interpolation
    smooths the ~1.2-pixel-sigma RVS lines slightly (a shift and back loses ~6% of a line core
    per resampling); the epoch tests are calibrated by injection-recovery, which includes it."""
    src = lam * (1 + v_kms / C_KMS)
    ok = np.isfinite(flux)
    return np.interp(lam, src[ok], flux[ok], left=np.nan, right=np.nan)


def ccf(flux, err, template, vgrid, lam=LAM, mask=None):
    """Normalised cross-correlation of (1 - flux) with (1 - template shifted by v)."""
    out = np.full(len(vgrid), np.nan)
    base = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if mask is not None:
        base &= mask
    for i, v in enumerate(vgrid):
        t = doppler(template, v, lam)
        ok = base & np.isfinite(t)
        if ok.sum() < 50:
            continue
        a, b, w = 1 - flux[ok], 1 - t[ok], 1 / err[ok] ** 2
        out[i] = np.sum(w * a * b) / np.sqrt(np.sum(w * a * a) * np.sum(w * b * b))
    return out


def peak_fit(vgrid, c, half: float = 40.0):
    """Gaussian + constant fitted to the CCF around its maximum: (v, sigma, height)."""
    from scipy.optimize import curve_fit

    k = int(np.nanargmax(c))
    sel = (np.abs(vgrid - vgrid[k]) <= half) & np.isfinite(c)

    def g(v, a, mu, s, b):
        return b + a * np.exp(-0.5 * ((v - mu) / s) ** 2)

    try:
        p, _ = curve_fit(g, vgrid[sel], c[sel], p0=[c[k], vgrid[k], 12.0, 0.0], maxfev=5000)
        return float(p[1]), float(abs(p[2])), float(p[0])
    except (RuntimeError, ValueError):
        return float(vgrid[k]), np.nan, float(c[k])


def companion_alpha(data, err, prim, comp):
    """Linear least-squares flux ratio of a second star: data = (1-a) prim + a comp
    (all continuum-normalised, already on the data's velocity frame) -> (a, sigma_a).
    Accepts stacked epochs (2-D arrays): the sums run over every finite pixel."""
    d, e, p, c = (np.asarray(x, float) for x in (data, err, prim, comp))
    ok = np.isfinite(d) & np.isfinite(e) & (e > 0) & np.isfinite(p) & np.isfinite(c)
    w = 1 / e[ok] ** 2
    x = c[ok] - p[ok]
    den = np.sum(w * x * x)
    return float(np.sum(w * (d[ok] - p[ok]) * x) / den), float(1 / np.sqrt(den))


def excess_fraction_limit(delta_mag_upper: float) -> float:
    """Largest extra-light fraction f = F_extra / F_total allowed by a colour excess upper
    limit (mag): Delta m = -2.5 log10(1 - f) ... solved for f."""
    return float(1 - 10 ** (-0.4 * max(delta_mag_upper, 0.0)))


def mann19_mass(mks):
    """M-dwarf mass (Msun) from absolute Ks, Mann et al. 2019 (ApJ 871, 63) 5th-order fit
    without [Fe/H], valid 4 < M_Ks < 11. Coefficients entered from memory of the paper, not
    copied from it: checked only for sense (tests), so treat masses as approximate."""
    a = (-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4)
    x = np.asarray(mks, float) - 7.5
    return 10 ** sum(c * x**k for k, c in enumerate(a))
