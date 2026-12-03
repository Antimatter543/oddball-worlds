"""Small, tested maths for the VSX package: eclipse timing, linear ephemeris, time systems, depths.

Conventions: times are BJD_TDB unless a name says otherwise; "BTJD" = BJD_TDB - 2457000 (TESS).
"""

from __future__ import annotations

import numpy as np

BTJD0 = 2457000.0


# ----------------------------------------------------------------------------- eclipse model
def trapezoid(dt, depth, t14, flat):
    """Trapezoid dip (relative flux, 0 out of eclipse): `depth` at the bottom, total duration
    `t14` (first to last contact, same unit as dt), flat bottom lasting flat * t14."""
    a = np.abs(np.asarray(dt, float))
    h, hf = t14 / 2.0, flat * t14 / 2.0
    y = np.zeros_like(a)
    y[a <= hf] = -depth
    m = (a > hf) & (a < h)
    y[m] = -depth * (h - a[m]) / max(h - hf, 1e-9)
    return y


def binned_model(dt, expo, depth, t14, flat, n_sub=15):
    """Trapezoid averaged over each point's exposure `expo` (days), as an integrating camera sees it."""
    off = np.linspace(-0.5, 0.5, n_sub)
    expo = np.broadcast_to(np.asarray(expo, float), np.shape(dt))
    return np.mean([trapezoid(dt + o * expo, depth, t14, flat) for o in off], axis=0)


# --------------------------------------------------------------------------- linear ephemeris
def linear_ephemeris(cycle, t, sig, ref_cycle=None):
    """Weighted least-squares T(E) = T_ref + P (E - E_ref).

    Returns dict with t_ref, p, their 1-sigma errors and covariance, chi2, dof and the
    reduced-chi2 scale factor. Errors are multiplied by sqrt(max(1, chi2/dof)) so that timing
    scatter beyond the formal errors (spots, sampling) widens them rather than being ignored.
    With ref_cycle=None the reference cycle is the one nearest the weighted mean (period and
    epoch then nearly uncorrelated)."""
    E = np.asarray(cycle, float)
    t = np.asarray(t, float)
    w = 1.0 / np.asarray(sig, float) ** 2
    if ref_cycle is None:
        ref_cycle = float(np.round(np.sum(w * E) / np.sum(w)))
    x = E - ref_cycle
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    beta = cov @ (A.T @ (w * t))
    res = t - A @ beta
    chi2 = float(np.sum(w * res**2))
    dof = max(len(t) - 2, 1)
    scale = float(np.sqrt(max(1.0, chi2 / dof)))
    cov_s = cov * scale**2
    return {"ref_cycle": ref_cycle, "t_ref": float(beta[0]), "p": float(beta[1]),
            "e_t_ref": float(np.sqrt(cov_s[0, 0])), "e_p": float(np.sqrt(cov_s[1, 1])),
            "cov": cov_s.tolist(), "chi2": chi2, "dof": dof, "scale": scale,
            "residuals": res.tolist()}  # fmt: skip


def cycle_numbers(t, t0, p, offset=0.0):
    """Integer cycle of each time for minima at t0 + p (E + offset)."""
    return np.round((np.asarray(t, float) - t0) / p - offset).astype(int)


def phase(t, t0, p):
    """Orbital phase in [-0.25, 0.75): primary minimum at 0, secondary near 0.5."""
    return ((np.asarray(t, float) - t0) / p + 0.25) % 1.0 - 0.25


# ------------------------------------------------------------------------- orbit shape hints
def ecosw(phase_sec):
    """First-order e cos(omega) from the secondary-eclipse phase (Sterne 1940):
    phase_sec - 0.5 ~ (2/pi) e cos(omega)."""
    return float(np.pi / 2.0 * (phase_sec - 0.5))


def esinw(dur_prim, dur_sec):
    """First-order e sin(omega) from the eclipse durations: (D_s - D_p) / (D_s + D_p)."""
    return float((dur_sec - dur_prim) / (dur_sec + dur_prim))


# -------------------------------------------------------------------------------- photometry
def depth_to_dmag(depth):
    """Fractional flux loss -> magnitudes fainter."""
    return float(-2.5 * np.log10(1.0 - depth))


def undilute(depth_obs, frac_other):
    """True depth when a fraction `frac_other` of the measured flux comes from other stars."""
    return float(depth_obs / (1.0 - frac_other))


def gaia_g_to_v(g, bp_rp):
    """Johnson V from Gaia DR3 G and BP-RP (Riello et al. 2021, Gaia DR3 documentation
    table 5.9: G - V = -0.02704 + 0.01424 c - 0.2156 c^2 + 0.01426 c^3, scatter 0.03 mag,
    valid for -0.5 < BP-RP < 5.0)."""
    c = float(bp_rp)
    if not -0.5 < c < 5.0:
        raise ValueError(f"BP-RP {c} outside the calibration range")
    return float(g - (-0.02704 + 0.01424 * c - 0.2156 * c**2 + 0.01426 * c**3))


# ------------------------------------------------------------------------------ time systems
def bjd_tdb_to_hjd_utc(bjd_tdb, ra_deg, dec_deg):
    """Heliocentric JD (UTC) of an event given as BJD_TDB, for a star at (ra, dec).

    BJD and HJD refer the same event to the solar-system barycentre and to the Sun's centre,
    so HJD = BJD - (barycentric delay) + (heliocentric delay), with the delays computed for
    the Earth's position at the (Earth-arrival) time; the result is then put on the UTC scale.
    The observer's own position does not enter (both are corrections away from it)."""
    import astropy.units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time

    star = SkyCoord(ra_deg * u.deg, dec_deg * u.deg)
    geo = EarthLocation.from_geocentric(0 * u.m, 0 * u.m, 0 * u.m)
    tb = Time(np.atleast_1d(bjd_tdb), format="jd", scale="tdb", location=geo)
    t_obs = tb
    for _ in range(3):  # arrival time at the Earth: t_obs + ltt_bary(t_obs) = BJD
        t_obs = tb - t_obs.light_travel_time(star, "barycentric")
    t_hel = t_obs + t_obs.light_travel_time(star, "heliocentric")
    out = t_hel.utc.jd
    return float(out[0]) if np.ndim(bjd_tdb) == 0 else out


# ------------------------------------------------------------------------- odd/even testing
def depth_difference_z(d1, e1, d2, e2):
    """z-score of the difference between the mean depths of two eclipse sets. Each set's error
    is the larger of the formal error of its weighted mean and its empirical scatter / sqrt(n),
    so eclipse-to-eclipse scatter (sampling, spots) cannot fake significance."""

    def wmean(d, e):
        d, e = np.asarray(d, float), np.asarray(e, float)
        w = 1.0 / e**2
        m = float(np.sum(w * d) / np.sum(w))
        err = float(1.0 / np.sqrt(np.sum(w)))
        if len(d) > 1:
            err = max(err, float(np.std(d, ddof=1) / np.sqrt(len(d))))
        return m, err

    m1, s1 = wmean(d1, e1)
    m2, s2 = wmean(d2, e2)
    return {"mean1": m1, "err1": s1, "mean2": m2, "err2": s2,
            "z": float((m1 - m2) / np.hypot(s1, s2))}  # fmt: skip
