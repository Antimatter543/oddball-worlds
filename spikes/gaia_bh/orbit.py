"""Small orbit helpers: predicted radial-velocity swing, the RV curve, and moving a star's position.

Plain-language note. A star orbiting an unseen companion moves towards and away from us. The
size of that back-and-forth in velocity is the *semi-amplitude* K (half the peak-to-peak swing).
Gaia's astrometric orbit gives the size of the star's own ellipse on the sky (``a0``, in
milliarcseconds), which with the parallax becomes a size in AU, so K follows without assuming
any masses:

    K1 = 2 pi a1 sin(i) / (P sqrt(1 - e^2)),   a1 [AU] = a0 [mas] / parallax [mas]

(exact if the companion gives no light; a luminous companion would make the true K larger). The
mass route, K1 = (2 pi G / P)^(1/3) m2 sin(i) / (m1 + m2)^(2/3) / sqrt(1 - e^2), is kept as a
cross-check and to carry the m2 bounds through.
"""

from __future__ import annotations

import numpy as np

AU_KM = 1.495978707e8
DAY_S = 86400.0
K_MASS = 212.9  # (2 pi G Msun / 1 day)^(1/3) in km/s
MAS_PER_DEG = 3.6e6


def k1_from_astrometry(a0_mas, parallax_mas, period_d, incl_deg, ecc):
    """Primary's RV semi-amplitude (km/s) from the photocentre orbit, dark companion assumed."""
    a1_au = np.asarray(a0_mas, float) / np.asarray(parallax_mas, float)
    return (2 * np.pi * a1_au * AU_KM * np.sin(np.radians(incl_deg))
            / (np.asarray(period_d, float) * DAY_S * np.sqrt(1 - np.asarray(ecc, float) ** 2)))  # fmt: skip


def k1_from_masses(m1, m2, period_d, incl_deg, ecc):
    """Primary's RV semi-amplitude (km/s) from the masses (Msun)."""
    m1, m2 = np.asarray(m1, float), np.asarray(m2, float)
    return (K_MASS * m2 * np.sin(np.radians(incl_deg)) / (m1 + m2) ** (2 / 3)
            * np.asarray(period_d, float) ** (-1 / 3) / np.sqrt(1 - np.asarray(ecc, float) ** 2))  # fmt: skip


def eccentric_anomaly(mean_anom, ecc, tol=1e-12):
    """Solve Kepler's equation E - e sin E = M (Newton, vectorised)."""
    m = np.mod(np.asarray(mean_anom, float), 2 * np.pi)
    e = np.asarray(ecc, float)
    big = e > 0.8
    ea = np.where(big, np.pi, m)
    for _ in range(100):
        f = ea - e * np.sin(ea) - m
        step = f / (1 - e * np.cos(ea))
        ea = ea - step
        if np.all(np.abs(step) < tol):
            break
    return ea


def rv_shape(t, period, t_peri, ecc, omega_deg):
    """cos(nu + omega) + e cos(omega): the RV curve divided by K, zero-mean over an orbit."""
    m = 2 * np.pi * (np.asarray(t, float) - t_peri) / period
    ea = eccentric_anomaly(m, ecc)
    nu = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(ea / 2), np.sqrt(1 - ecc) * np.cos(ea / 2))
    w = np.radians(omega_deg)
    return np.cos(nu + w) + ecc * np.cos(w)


def orbital_phase(t, period, t_peri):
    return np.mod((np.asarray(t, float) - t_peri) / period, 1.0)


def fit_amplitude(t, v, sig, period, t_peri, ecc, omega_deg, jitter=0.0):
    """Fit v = gamma + A * shape(t) with the orbit's shape fixed; returns A, its error, chi2s.

    A > 0 matches the tabulated omega, A < 0 the omega + 180 deg alternative (a pure astrometric
    orbit cannot tell which node is ascending, so either sign is allowed). ``spread`` is the
    peak-to-peak of the shape at the observed epochs: the swing these dates could show if the
    orbit is right, in units of K. A small spread means the dates sample similar phases and the
    test is weak whatever the velocities do."""
    t, v, sig = (np.asarray(x, float) for x in (t, v, sig))
    s = np.hypot(sig, jitter)
    f = rv_shape(t, period, t_peri, ecc, omega_deg)
    w = 1 / s**2
    x = np.column_stack([np.ones_like(f), f])
    cov = np.linalg.pinv(x.T @ (x * w[:, None]))
    beta = cov @ (x.T @ (w * v))
    chi2_orbit = float(np.sum(w * (v - x @ beta) ** 2))
    gamma0 = np.sum(w * v) / np.sum(w)
    chi2_flat = float(np.sum(w * (v - gamma0) ** 2))
    return {"A": float(beta[1]), "A_err": float(np.sqrt(cov[1, 1])), "gamma": float(beta[0]),
            "chi2_orbit": chi2_orbit, "chi2_flat": chi2_flat, "n": len(t),
            "spread": float(f.max() - f.min()) if len(f) else np.nan}  # fmt: skip


def propagate(ra, dec, pmra, pmdec, epoch_from, epoch_to):
    """Linear proper-motion propagation (deg, mas/yr, Julian years). Radial motion ignored,
    which is fine for the decades and distances here."""
    dt = np.asarray(epoch_to, float) - np.asarray(epoch_from, float)
    dec_r = np.radians(dec)
    new_dec = np.asarray(dec, float) + np.nan_to_num(pmdec) * dt / MAS_PER_DEG
    new_ra = np.asarray(ra, float) + np.nan_to_num(pmra) * dt / MAS_PER_DEG / np.cos(dec_r)
    return np.mod(new_ra, 360.0), new_dec
