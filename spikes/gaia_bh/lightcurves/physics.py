"""How much brightness variation would a dark companion of the tabulated mass cause?

Plain-language note. A companion's gravity stretches the visible star into a slight egg shape
pointing at the companion. As the egg turns, we see more or less of its surface: two humps per
orbit ("ellipsoidal variation"), so the signal is at *half* the orbital period. Its size grows
with the mass ratio and very steeply (cubed) with how big the star is compared with the orbit:

    A_ell  ~  alpha * (m2 / m1) * (R1 / a)^3 * sin^2 i      (fractional semi-amplitude)
    alpha  =  0.15 (15 + u)(1 + tau) / (3 - u)               (Morris & Naftilan 1993)

u is limb darkening (~0.6) and tau gravity darkening (~0.4 for hot, ~0.2-0.3 for cool stars);
alpha ~ 1.1-1.4 in practice; 1.3 is used. This is the standard low-order formula (e.g. Faigler &
Mazeh 2011; Shporer 2017) and it under-predicts once the star nearly fills its Roche lobe.

The star's radius R1 comes from its luminosity (dereddened absolute G magnitude plus a
bolometric correction for its temperature, Andrae et al. 2018) or, as a cross-check, from its
surface gravity and mass (R = sqrt(G m / g)). For eccentric orbits the stretching peaks at
periastron, where the separation is a(1 - e); ``A_peri`` uses that separation (an upper bound
on the brief "heartbeat" flash; the orbit-averaged signal at P/2 is smaller).

Doppler beaming (the star's light is boosted when it moves towards us) gives ~ 4 K / c ~ 1e-4
for K ~ 10 km/s and is ignored.
"""

from __future__ import annotations

import numpy as np

RSUN_PER_AU = 215.032
TSUN = 5772.0
MBOL_SUN = 4.74
ALPHA_ELL = 1.3
LOGG_SUN = 4.438


def bc_g(teff):
    """Gaia G bolometric correction, Andrae et al. 2018 (valid 3300-8000 K, NaN outside)."""
    t = np.asarray(teff, float)
    x = t - TSUN
    hi = np.polyval([-7.197e-15, 2.859e-11, -6.647e-08, 6.731e-05, 6.000e-02], x)
    lo = np.polyval([-4.183e-11, -8.966e-08, 3.737e-07, 1.977e-03, 1.749e00], x)
    out = np.where(t >= 4000, hi, lo)
    return np.where((t >= 3300) & (t <= 8000), out, np.nan)


def radius_from_lum(mg0, teff):
    """R/Rsun from dereddened absolute G and Teff (NaN where the BC is undefined)."""
    mbol = np.asarray(mg0, float) + bc_g(teff)
    lum = 10 ** (-0.4 * (mbol - MBOL_SUN))
    return np.sqrt(lum) * (TSUN / np.asarray(teff, float)) ** 2


def radius_from_logg(m1, logg):
    return np.sqrt(np.asarray(m1, float) / 10 ** (np.asarray(logg, float) - LOGG_SUN))


def semi_major_axis_rsun(m_tot, period_d):
    """Relative orbit size a (Rsun) from Kepler's third law."""
    return RSUN_PER_AU * (
        np.asarray(m_tot, float) * (np.asarray(period_d, float) / 365.25) ** 2
    ) ** (1 / 3)


def roche_lobe_frac(q_star):
    """Eggleton (1983) Roche-lobe radius / a for the star, q_star = m_star / m_other."""
    q = np.asarray(q_star, float)
    q23 = q ** (2 / 3)
    return 0.49 * q23 / (0.6 * q23 + np.log1p(q ** (1 / 3)))


def ellipsoidal_amp(m1, m2, r1, period_d, incl_deg=90.0, ecc=0.0, alpha=ALPHA_ELL):
    """Predicted fractional semi-amplitude of ellipsoidal variation (circular-orbit value) and
    the periastron value. Inclination 90 deg (sin i = 1) gives the largest possible signal."""
    m1, m2, r1 = (np.asarray(v, float) for v in (m1, m2, r1))
    a = semi_major_axis_rsun(m1 + m2, period_d)
    s2 = np.sin(np.radians(np.asarray(incl_deg, float))) ** 2
    base = alpha * (m2 / m1) * (r1 / a) ** 3 * s2
    peri = base / (1 - np.asarray(ecc, float)) ** 3
    return base, peri, a


def frac_to_mag(f):
    """Small fractional flux semi-amplitude -> magnitudes (1.0857 f)."""
    return 2.5 / np.log(10) * np.asarray(f, float)


def m2_from_ellipsoidal(amp_frac, m1, r1, period_d, incl_deg=90.0, alpha=ALPHA_ELL):
    """Companion mass that would produce a measured ellipsoidal semi-amplitude (solved by
    iteration, since a depends on m2). Returns NaN if no mass up to 1000 Msun reaches it."""
    s2 = np.sin(np.radians(incl_deg)) ** 2
    lo, hi = 1e-3, 1e3

    def f(m2):
        a = semi_major_axis_rsun(m1 + m2, period_d)
        return alpha * (m2 / m1) * (r1 / a) ** 3 * s2 - amp_frac

    if f(hi) < 0:
        return np.nan
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return float(np.sqrt(lo * hi))
