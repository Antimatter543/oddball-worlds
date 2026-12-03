"""Period search, fixed-period harmonic fits and their significance for sparse survey light curves.

Plain-language notes.
- A *periodogram* (here the generalised Lomb-Scargle) scores how well a sine wave of each trial
  period fits the data. The best-scoring period is the "strongest photometric period".
- *Folding* on a period P puts every point at its phase, (t / P) mod 1, so a signal at P lines up.
- *Harmonic fit at a fixed period P*: brightness = c + a1 cos(2 pi t/P) + b1 sin(...) + a2 cos(4 pi
  t/P) + b2 sin(...). The first pair measures a signal at P (one hump per cycle), the second at
  P/2 (two humps per cycle, the shape of ellipsoidal variation). Amplitudes here are
  *semi-amplitudes* (half of peak-to-peak) in magnitudes.
- *Significance without trusting error bars.* Survey error bars are often wrong and many of these
  stars vary on their own (red noise). So the amplitude at the orbital period is compared with
  the same fit at a few hundred other trial periods near it (P/1.6 ... 1.6 P, skipping the
  orbital period's own resolution element), fitted to what is left after removing the fit at
  the orbital period. ``p_emp`` is the fraction of those trial periods that give an amplitude
  at least as large. The 95% upper limit is the larger of the measured
  amplitude and the 95th percentile of the trial amplitudes: "anything bigger than this at the
  orbital period would have stood out".
- *Sampling aliases.* Uneven sampling makes false peaks at frequencies f +- f_w, where f_w are
  the peaks of the *spectral window* (the periodogram of the sampling pattern alone: 1 day,
  1 year, the Moon, Gaia's 63-day scan precession, TESS's 13.7-day orbit). Peaks close to those
  are flagged.
"""

from __future__ import annotations

import numpy as np

# Known sampling periods (days) that make aliases.
ALIAS_PERIODS = {
    "1 d": 1.0,
    "sidereal d": 0.99727,
    "1/2 d": 0.5,
    "lunar month": 29.53,
    "1 yr": 365.25,
    "1/2 yr": 182.6,
    "TESS orbit": 13.7,
    "TESS sector": 27.4,
    "Gaia precession": 63.12,
    "Gaia precession/2": 31.56,
}


def robust_std(x) -> float:
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return np.nan
    return 1.4826 * float(np.median(np.abs(x - np.median(x))))


def dedupe(t, y, dy=None):
    """Average points that share a time stamp (Gaia lists some transits twice)."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    dy = np.full_like(y, np.nan) if dy is None else np.asarray(dy, float)
    u, inv = np.unique(np.round(t, 7), return_inverse=True)
    if len(u) == len(t):
        o = np.argsort(t)
        return t[o], y[o], dy[o]
    n = np.bincount(inv)
    ym = np.bincount(inv, weights=y) / n
    tm = np.bincount(inv, weights=t) / n
    dym = np.sqrt(np.bincount(inv, weights=np.nan_to_num(dy) ** 2)) / n
    dym[~np.isfinite(dym) | (dym == 0)] = np.nan
    return tm, ym, dym


def clean(t, y, dy=None, bright_clip: float = 6.0, faint_cap: float = 2.0):
    """Mask of usable points: finite, not absurd, and no extreme *brightening* outliers.

    Faint outliers are kept up to ``faint_cap`` mag below the median, because eclipses are
    faint outliers and must survive cleaning. Bright outliers beyond ``bright_clip`` robust
    sigma (cosmic rays, blends with a passing bright object) are dropped.
    """
    t, y = np.asarray(t, float), np.asarray(y, float)
    ok = np.isfinite(t) & np.isfinite(y)
    if dy is not None:
        dy = np.asarray(dy, float)
        ok &= ~(np.isfinite(dy) & (dy <= 0))
    if ok.sum() < 5:
        return ok
    med = np.median(y[ok])
    s = robust_std(y[ok])
    ok &= y - med > -bright_clip * max(s, 1e-4)  # magnitudes: smaller = brighter
    ok &= y - med < faint_cap
    return ok


def freq_grid(t, fmin=None, fmax=2.0, oversample=10, max_n=400_000):
    span = float(np.ptp(t))
    fmin = 1.0 / (1.5 * span) if fmin is None else fmin
    df = 1.0 / (oversample * span)
    n = int((fmax - fmin) / df) + 1
    n = min(n, max_n)
    return np.linspace(fmin, fmax, n)


def lomb_scargle(t, y, dy, freq, nterms=1):
    from astropy.timeseries import LombScargle

    dy = None if dy is None or not np.all(np.isfinite(dy)) else dy
    ls = LombScargle(t, y, dy, nterms=nterms)
    return ls, ls.power(freq)


def spectral_window(t, freq):
    """|sum exp(2 pi i f t)|^2 / N^2: 1 at f = 0, high at the sampling's own periodicities."""
    t = np.asarray(t, float)
    out = np.empty(len(freq))
    step = max(1, int(2e7 // max(len(t), 1)))
    for i in range(0, len(freq), step):
        ph = 2 * np.pi * np.outer(freq[i : i + step], t)
        out[i : i + step] = (np.cos(ph).sum(1) ** 2 + np.sin(ph).sum(1) ** 2) / len(t) ** 2
    return out


def top_peaks(freq, power, n=5, min_sep=None):
    """Highest local maxima, at least ``min_sep`` apart in frequency."""
    freq, power = np.asarray(freq), np.asarray(power)
    if min_sep is None:
        min_sep = 3 * (freq[1] - freq[0]) if len(freq) > 1 else 0
    is_max = np.r_[False, (power[1:-1] >= power[:-2]) & (power[1:-1] >= power[2:]), False]
    idx = np.where(is_max)[0]
    idx = idx[np.argsort(power[idx])[::-1]]
    keep = []
    for i in idx:
        if all(abs(freq[i] - freq[j]) > min_sep for j in keep):
            keep.append(i)
        if len(keep) >= n:
            break
    return [(float(freq[i]), float(power[i])) for i in keep]


def same_period(p1, p2, span, k=1.5) -> bool:
    """Equal within the frequency resolution: |1/p1 - 1/p2| < k / span."""
    if not (np.isfinite(p1) and np.isfinite(p2)) or p1 <= 0 or p2 <= 0:
        return False
    return abs(1 / p1 - 1 / p2) < k / span


def alias_names(period, span, window_freqs=(), k=1.5):
    """Named sampling periods (and window-function peaks) that ``period`` coincides with,
    either directly or as the +-1 alias of a 1-day / 1-year pattern."""
    hits = [name for name, p in ALIAS_PERIODS.items() if same_period(period, p, span, k)]
    for fw in window_freqs:
        if fw > 0 and same_period(period, 1 / fw, span, k):
            hits.append(f"window peak {1 / fw:.3g} d")
    # +-1 c/d and +-1 c/yr aliases of a long period land near 1 d or at 1/|1/P - 1/yr|; the
    # first is caught by the "1 d" entry when P is near 1 d, the second needs the true period,
    # so it is handled by comparing surveys (``same_period`` across surveys), not here.
    return sorted(set(hits))


def design(t, period, nharm=2):
    ph = 2 * np.pi * np.asarray(t, float) / period
    cols = [np.ones_like(ph)]
    for k in range(1, nharm + 1):
        cols += [np.cos(k * ph), np.sin(k * ph)]
    return np.column_stack(cols)


def harmonic_fit(t, y, period, w=None, nharm=2):
    """Least-squares fit of a ``nharm``-harmonic series at a fixed period.

    Returns semi-amplitudes ``amp[k-1]`` of harmonic k (k = 1: at P; k = 2: at P/2), their
    1-sigma errors from the residual scatter (errors rescaled to reduced chi2 = 1), and the
    phase (in cycles) of each harmonic's *minimum brightness* (maximum magnitude).
    """
    X = design(t, period, nharm)
    y = np.asarray(y, float)
    w = np.ones_like(y) if w is None else np.asarray(w, float)
    sw = np.sqrt(w)
    coef, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    res = y - X @ coef
    dof = max(len(y) - X.shape[1], 1)
    s2 = float(np.sum(w * res**2) / dof)
    try:
        cov = np.linalg.inv((X * w[:, None]).T @ X) * s2
    except np.linalg.LinAlgError:
        cov = np.full((X.shape[1], X.shape[1]), np.nan)
    amp, err, ph = [], [], []
    for k in range(nharm):
        a, b = coef[1 + 2 * k], coef[2 + 2 * k]
        A = float(np.hypot(a, b))
        amp.append(A)
        if A > 0:
            g = np.array([a / A, b / A])
            err.append(
                float(np.sqrt(max(g @ cov[1 + 2 * k : 3 + 2 * k, 1 + 2 * k : 3 + 2 * k] @ g, 0)))
            )
        else:
            err.append(float(np.sqrt(cov[1 + 2 * k, 1 + 2 * k])))
        # a cos(kx) + b sin(kx) = A cos(k x - phi), phi = atan2(b, a); max magnitude at k x = phi
        ph.append(float((np.arctan2(b, a) / (2 * np.pi * (k + 1))) % (1 / (k + 1))))
    return {"coef": coef, "amp": amp, "amp_err": err, "phase_max_mag": ph,
            "rms_resid": float(np.sqrt(np.mean(res**2)))}  # fmt: skip


def trial_periods(period, span, n=300, lo=1 / 1.6, hi=1.6, rng=None, exclude=None):
    """Comparison periods log-uniform in [lo P, hi P], avoiding the resolution element of P,
    P/2 and 2P (and any ``exclude`` periods)."""
    rng = np.random.default_rng(12345) if rng is None else rng
    out = []
    avoid = [period, period / 2, 2 * period] + list(exclude or [])
    tries = 0
    while len(out) < n and tries < 50 * n:
        tries += 1
        p = period * np.exp(rng.uniform(np.log(lo), np.log(hi)))
        if all(not same_period(p, a, span, k=2.0) for a in avoid):
            out.append(p)
    if len(out) < n // 3:
        # long periods: P/1.6 ... 1.6 P lies inside P's own resolution element, so compare with
        # the neighbouring independent frequencies instead, f +- (2 ... 8) / span
        f0, out, tries = 1.0 / period, [], 0
        while len(out) < n and tries < 50 * n:
            tries += 1
            f = f0 + rng.choice([-1.0, 1.0]) * rng.uniform(2.0, 8.0) / span
            if f > 1.0 / (3 * span) and all(not same_period(1 / f, a, span, k=2.0) for a in avoid):
                out.append(1.0 / f)
    return np.array(out)


def orbital_test(t, y, period, w=None, n_trials=300, rng=None, min_cycles=3.0):
    """Amplitude at P (harmonic 1) and at P/2 (harmonic 2) with empirical significance and 95%
    upper limits from comparison periods. ``testable_P`` / ``testable_P2`` say whether the data
    span at least ``min_cycles`` cycles of P and of P/2. Three cycles by default: with fewer,
    slow red-noise wanders and trends pass the comparison test far too often (measured on the
    fake-period control: 1.5 cycles gave two-survey false detections, 3 gave none)."""
    t = np.asarray(t, float)
    span = float(np.ptp(t))
    fit = harmonic_fit(t, y, period, w)
    # comparison fits run on the residuals of the fit at P, so a strong signal at P or P/2 does
    # not leak into the comparison amplitudes through the sparse sampling (other variability,
    # including red noise, stays in and is what the orbital amplitude is compared with)
    resid = np.asarray(y, float) - design(t, period) @ fit["coef"]
    trials = trial_periods(period, span, n=n_trials, rng=rng)
    a1 = np.empty(len(trials))
    a2 = np.empty(len(trials))
    for i, p in enumerate(trials):
        f = harmonic_fit(t, resid, p, w)
        a1[i], a2[i] = f["amp"]
    out = {"amp_P": fit["amp"][0], "amp_P_err": fit["amp_err"][0],
           "amp_P2": fit["amp"][1], "amp_P2_err": fit["amp_err"][1],
           "phase_maxmag_P": fit["phase_max_mag"][0], "phase_maxmag_P2": fit["phase_max_mag"][1],
           "n_trials": len(trials), "testable_P": span >= min_cycles * period,
           "testable_P2": span >= min_cycles * period / 2}  # fmt: skip
    for key, obs, arr in (("P", fit["amp"][0], a1), ("P2", fit["amp"][1], a2)):
        if len(arr):
            out[f"p_emp_{key}"] = float((np.sum(arr >= obs) + 1) / (len(arr) + 1))
            out[f"ul95_{key}"] = float(max(obs, np.percentile(arr, 95)))
            out[f"trial_med_{key}"] = float(np.median(arr))
        else:
            out[f"p_emp_{key}"] = np.nan
            out[f"ul95_{key}"] = np.nan
            out[f"trial_med_{key}"] = np.nan
    return out


def dip_test(t, y, period, nbins=40, min_pts=2):
    """Deepest phase-binned dip at a fixed period: depth (mag, positive = fainter) of the faintest
    bin relative to the median, in units of the bin's standard error. Eclipses show up here
    even when they are too narrow for a sine fit."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    ph = (t / period) % 1
    b = np.floor(ph * nbins).astype(int)
    med = np.median(y)
    s = robust_std(y)
    best = (0.0, 0.0, np.nan, 0)
    for k in range(nbins):
        m = b == k
        if m.sum() < min_pts:
            continue
        d = float(np.median(y[m]) - med)
        z = d / (s / np.sqrt(m.sum())) if s > 0 else 0.0
        if z > best[1]:
            best = (d, z, (k + 0.5) / nbins, int(m.sum()))
    return {"dip_depth": best[0], "dip_z": best[1], "dip_phase": best[2], "dip_n": best[3]}


def faint_tail(y, k=4.0):
    """Fraction of points more than k robust sigma fainter vs brighter than the median. A
    detached eclipsing binary has a one-sided faint tail; pulsators and noise are symmetric."""
    y = np.asarray(y, float)
    s = robust_std(y)
    if not np.isfinite(s) or s == 0:
        return 0.0, 0.0
    d = y - np.median(y)
    return float(np.mean(d > k * s)), float(np.mean(d < -k * s))
