"""Along-scan astrometric model: single star (5 parameters) and single star + Keplerian orbit.

Convention (Gaia DR4 NSS, as in nsstools-dr4 ``orbital_campbell_eccentric_model`` and the
``spurious_signal`` data model): for a transit at barycentric time t with scan angle psi and AL
parallax factor f_w,

    w = sin(psi) * (da + pmra * tau + dx_orb) + cos(psi) * (dd + pmdec * tau + dy_orb) + plx * f_w

with tau = (t - J2017.5) / 365.25 yr, (da, dd) offsets from the epoch table's (ra0, dec0) in mas
(da = Delta alpha * cos(delta), towards East), and the photocentre orbit written with
Thiele-Innes constants:

    dy_orb (North) = A X + F Y,   dx_orb (East) = B X + G Y,
    X = cos E - e,  Y = sqrt(1 - e^2) sin E,  E - e sin E = 2 pi (t - t_ref - T_peri) / P.

For fixed (P, e, T_peri) the model is linear in (da, dd, plx, pmra, pmdec, A, B, F, G), so the
nine are solved by weighted least squares and only three numbers are searched non-linearly.
That is what makes a *global* period search cheap: every trial period gets its own best orbit.
"""

from __future__ import annotations

import numpy as np

T_REF_JD = 2457936.875  # J2017.5
YR = 365.25


def kepler_E(mean_anom, e, tol=1e-12):
    m = np.mod(np.asarray(mean_anom, float), 2 * np.pi)
    ea = np.where(e > 0.8, np.pi, m)
    for _ in range(60):
        step = (ea - e * np.sin(ea) - m) / (1 - e * np.cos(ea))
        ea = ea - step
        if np.all(np.abs(step) < tol):
            break
    return ea


def xy(t_jd, period, e, t_peri):
    """Elliptical rectangular coordinates X, Y (dimensionless) at times t; t_peri is days from
    J2017.5 as in the DR4 tables."""
    ea = kepler_E(2 * np.pi * (np.asarray(t_jd, float) - T_REF_JD - t_peri) / period, e)
    return np.cos(ea) - e, np.sqrt(1 - e * e) * np.sin(ea)


def basis_5p(t_jd, psi, fw):
    tau = (np.asarray(t_jd, float) - T_REF_JD) / YR
    s, c = np.sin(psi), np.cos(psi)
    return np.column_stack([s, c, fw, s * tau, c * tau])  # da, dd, plx, pmra, pmdec


def basis_orbit(t_jd, psi, period, e, t_peri):
    x, y = xy(t_jd, period, e, t_peri)
    s, c = np.sin(psi), np.cos(psi)
    return np.column_stack([c * x, s * x, c * y, s * y])  # A, B, F, G


def wls(m, w, sig):
    """Weighted linear least squares. Returns params, covariance, chi2."""
    a = m / sig[:, None]
    b = w / sig
    p, *_ = np.linalg.lstsq(a, b, rcond=None)
    cov = np.linalg.pinv(a.T @ a)
    r = b - a @ p
    return p, cov, float(r @ r)


def fit_5p(d):
    return wls(basis_5p(d.t_jd, d.psi, d.fw), d.w.to_numpy(), d.sig.to_numpy())


def fit_orbit_fixed(d, period, e, t_peri, jitter=0.0):
    """Best 9 linear parameters for fixed (P, e, T_peri)."""
    sig = np.hypot(d.sig.to_numpy(), jitter)
    m = np.column_stack(
        [
            basis_5p(d.t_jd, d.psi, d.fw),
            basis_orbit(d.t_jd.to_numpy(), d.psi.to_numpy(), period, e, t_peri),
        ]
    )
    return wls(m, d.w.to_numpy(), sig)


def model_w(d, p5, ti, period, e, t_peri):
    m5 = basis_5p(d.t_jd, d.psi, d.fw) @ np.asarray(p5)
    if ti is None:
        return m5
    return m5 + basis_orbit(d.t_jd.to_numpy(), d.psi.to_numpy(), period, e, t_peri) @ np.asarray(ti)


def thiele_innes(a0, omega_deg, Omega_deg, inc_deg):
    w, W, i = np.radians(omega_deg), np.radians(Omega_deg), np.radians(inc_deg)
    A = a0 * (np.cos(w) * np.cos(W) - np.sin(w) * np.sin(W) * np.cos(i))
    B = a0 * (np.cos(w) * np.sin(W) + np.sin(w) * np.cos(W) * np.cos(i))
    F = a0 * (-np.sin(w) * np.cos(W) - np.cos(w) * np.sin(W) * np.cos(i))
    G = a0 * (-np.sin(w) * np.sin(W) + np.cos(w) * np.cos(W) * np.cos(i))
    return A, B, F, G


def campbell(A, B, F, G):
    """Thiele-Innes -> (a0, omega, Omega, inclination) in mas and deg, with Omega in [0, 180)."""
    u = (A * A + B * B + F * F + G * G) / 2
    v = A * G - B * F
    a0 = np.sqrt(u + np.sqrt(np.maximum((u + v) * (u - v), 0.0)))
    inc = np.degrees(np.arccos(np.clip(v / a0**2, -1, 1)))
    s = np.arctan2(B - F, A + G)  # omega + Omega
    dlt = np.arctan2(-(B + F), A - G)  # omega - Omega
    om, Om = (s + dlt) / 2, (s - dlt) / 2
    k = np.floor(Om / np.pi)  # shifting both angles by pi leaves A, B, F, G unchanged
    Om, om = Om - k * np.pi, om - k * np.pi
    return a0, np.degrees(np.mod(om, 2 * np.pi)), np.degrees(Om), inc


def offsets_mas(ra, dec, ra0, dec0):
    """(da*, dd) of (ra, dec) from the tangent point, mas (small-offset approximation)."""
    da = ((ra - ra0 + 180) % 360 - 180) * 3.6e6 * np.cos(np.radians(dec))
    return da, (dec - dec0) * 3.6e6


def published_params(row, ra0, dec0):
    """5 + TI parameter vectors of a DR4 orbit-table row, in this module's ordering."""
    da, dd = offsets_mas(row.ra, row.dec, ra0, dec0)
    p5 = [da, dd, row.parallax, row.pmra, row.pmdec]
    ti = thiele_innes(row.semi_major_axis, row.arg_periastron, row.pos_ascending_node,
                      row.inclination)  # fmt: skip
    return np.array(p5), np.array(ti)


def chi2_profile(d, periods, eccs=(0.0, 0.2, 0.4, 0.6, 0.8), n_tp=12, jitter=0.0):
    """For every trial period: the lowest chi2 over a grid of (e, T_peri), linear parts solved.
    Returns array (n_period,) of chi2 and the argmin (e, T_peri) per period."""
    t = d.t_jd.to_numpy()
    psi = d.psi.to_numpy()
    sig = np.hypot(d.sig.to_numpy(), jitter)
    a5 = basis_5p(t, psi, d.fw.to_numpy()) / sig[:, None]
    b = d.w.to_numpy() / sig
    s, c = np.sin(psi), np.cos(psi)
    best = np.full(len(periods), np.inf)
    arg = np.zeros((len(periods), 2))
    for k, p in enumerate(periods):
        for e in eccs:
            for tp in np.arange(n_tp) * p / n_tp if e > 0 else [0.0]:
                x, y = xy(t, p, e, tp)
                a = np.column_stack(
                    [a5, (c * x) / sig, (s * x) / sig, (c * y) / sig, (s * y) / sig]
                )
                q, *_ = np.linalg.lstsq(a, b, rcond=None)
                r = b - a @ q
                chi = float(r @ r)
                if chi < best[k]:
                    best[k], arg[k] = chi, (e, tp)
    return best, arg


def chi2_profile_fast(d, periods, eccs=(0.0, 0.2, 0.4, 0.6, 0.8), n_tp=12, jitter=0.0):
    """Same answer as ``chi2_profile`` (tested), batched over the T_peri grid with normal
    equations: about 30x faster, which makes bootstrap and jackknife period searches cheap."""
    t = d.t_jd.to_numpy()
    psi = d.psi.to_numpy()
    sig = np.hypot(d.sig.to_numpy(), jitter)
    a5 = basis_5p(t, psi, d.fw.to_numpy()) / sig[:, None]  # (n, 5)
    b = d.w.to_numpy() / sig
    s, c = np.sin(psi) / sig, np.cos(psi) / sig
    n55 = a5.T @ a5
    r5 = a5.T @ b
    bb = b @ b
    best = np.full(len(periods), np.inf)
    arg = np.zeros((len(periods), 2))
    for k, p in enumerate(periods):
        for e in eccs:
            tps = np.arange(n_tp) * p / n_tp if e > 0 else np.array([0.0])
            x, y = xy(t[None, :], p, e, tps[:, None])  # (m, n)
            o = np.stack([c * x, s * x, c * y, s * y], axis=-1)  # (m, n, 4)
            m = len(tps)
            nmat = np.zeros((m, 9, 9))
            nmat[:, :5, :5] = n55
            cross = np.einsum("ni,mnj->mij", a5, o)
            nmat[:, :5, 5:] = cross
            nmat[:, 5:, :5] = np.transpose(cross, (0, 2, 1))
            nmat[:, 5:, 5:] = np.einsum("mni,mnj->mij", o, o)
            rhs = np.concatenate([np.broadcast_to(r5, (m, 5)), np.einsum("mni,n->mi", o, b)], 1)
            try:
                q = np.linalg.solve(nmat, rhs[..., None])[..., 0]
            except np.linalg.LinAlgError:
                continue
            chi = bb - np.einsum("mi,mi->m", q, rhs)
            j = int(np.argmin(chi))
            if chi[j] < best[k]:
                best[k], arg[k] = chi[j], (e, tps[j])
    return best, arg


def refine(d, period, e, t_peri, jitter=0.0, bounds_p=None):
    """Non-linear refinement of (P, e, T_peri) with the 9 linear parameters profiled out."""
    from scipy.optimize import least_squares

    t = d.t_jd.to_numpy()
    psi = d.psi.to_numpy()
    sig = np.hypot(d.sig.to_numpy(), jitter)
    a5 = basis_5p(t, psi, d.fw.to_numpy()) / sig[:, None]
    b = d.w.to_numpy() / sig

    def resid(x):
        p, ee, tp = x
        a = np.column_stack([a5, basis_orbit(t, psi, p, ee, tp) / sig[:, None]])
        q, *_ = np.linalg.lstsq(a, b, rcond=None)
        return b - a @ q

    lo_p, hi_p = bounds_p if bounds_p else (period * 0.9, period * 1.1)
    r = least_squares(resid, [period, min(max(e, 0.0), 0.95), t_peri],
                      bounds=([lo_p, 0.0, t_peri - 2 * period], [hi_p, 0.97, t_peri + 2 * period]),
                      x_scale=[period * 0.01, 0.05, period * 0.05])  # fmt: skip
    p, ee, tp = r.x
    q, cov, chi2 = fit_orbit_fixed(d, p, ee, tp, jitter)
    return {"period": p, "ecc": ee, "t_peri": tp, "p5": q[:5], "ti": q[5:], "cov": cov,
            "chi2": chi2}  # fmt: skip


def f2(chi2, dof):
    """Gaia 'gof' (Wilson-Hilferty F2) for chi2 with dof degrees of freedom."""
    return np.sqrt(9 * dof / 2) * ((chi2 / dof) ** (1 / 3) + 2 / (9 * dof) - 1)
