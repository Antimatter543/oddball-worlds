"""One file's worth of stars through the search, keeping a few numbers per star.

Steps for a ``golden.Packed`` batch:

1. **Error floor.** Per star, the extra error that would make its single-star fit's reduced
   chi2 equal 1; the *median* of that over stars of similar brightness (0.5 mag bins) is the
   population's noise floor (most stars are single). Every star gets the floor of its bin added
   in quadrature: real wobblers keep their excess, ordinary stars get realistic errors.
2. **Search** (``search.search``) over the period grid, then a local **zoom** (``search.zoom``)
   around the best grid point of every star with dchi2 > 30.
3. **Detection statistic** ``D = min(F, F_drop3)``. ``F``: the orbit's gain per added linear
   parameter over the orbit fit's residual variance,
   F = (dchi2 / 4) / max(chi2_orbit / (N - 9), 1). Dividing by
   the residual variance makes F robust to stars whose noise is simply larger than the floor
   (they gain dchi2 everywhere but do not gain *relative to their own scatter*). The threshold
   on D comes from the null runs in ``bench.py``, not from a formula. ``F_drop3`` is F at the
   same orbit after dropping the 3 transits furthest from the single-star fit: without it, a
   star with two or three bad transits fits them as the periastron spike of a very eccentric
   "orbit" (seen in the shuffled-residual null).
4. **Second peak**: the best dchi2 at frequencies more than 2 grid steps from the best one (a
   simple ambiguity measure).

Kept per star (~80 bytes): source_id, n, G, floor, chi2_5p, dchi2, F, F_drop3, D, P, e, T,
second-peak ratio. Everything else is recomputed for the few stars above threshold.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from search import Backend, fit_5p, fit_at, jitter_for_unit_chi2, search, zoom


def floor_by_mag(p, j_unit, bin_width: float = 0.5, min_stars: int = 30) -> np.ndarray:
    """Median unit-chi2 jitter in G bins, assigned back to every star (global median for sparse
    bins or missing G)."""
    g = np.nan_to_num(p.g_mag, nan=-99)
    edges = np.floor(g / bin_width)
    floor = np.full(len(p), np.median(j_unit))
    for b in np.unique(edges):
        m = edges == b
        if m.sum() >= min_stars and b > -90:
            floor[m] = np.median(j_unit[m])
    return floor


def detection_stats(res: dict, n: np.ndarray, freqs_step_guard: int = 2) -> dict:
    chi_orb = res["chi2_5p"] - res["dchi2"]
    var = np.maximum(chi_orb / np.maximum(n - 9, 1), 1.0)
    F = (res["dchi2"] / 4) / var
    out = {"F": F, "chi2_orbit": chi_orb}
    pg = res.get("periodogram")
    if pg is not None:
        k = np.argmax(pg, 1)
        idx = np.arange(pg.shape[1])[None, :]
        far = np.abs(idx - k[:, None]) > freqs_step_guard
        second = np.where(far, pg, -np.inf).max(1)
        out["second_ratio"] = second / np.maximum(res["dchi2"], 1e-9)
    return out


def f_drop(p, i: int, period: float, e: float, tp: float, floor: float, k: int = 3) -> float:
    """F at a fixed orbit (P, e, T) after removing the ``k`` transits that deviate most from the
    single-star fit. An "orbit" made by a few bad transits (a spike fitted by a very eccentric
    orbit) collapses; a real orbit, spread over many transits, keeps most of its F."""
    q, _ = fit_5p(p, i, floor)
    n = np.flatnonzero(p.wt[i] > 0)
    s, c = np.sin(p.psi[i][n]), np.cos(p.psi[i][n])
    tau = p.t[i][n] / 365.25
    r = p.w[i][n] - np.column_stack([s, c, p.fw[i][n], s * tau, c * tau]) @ q
    r /= np.hypot(p.sig[i][n], floor)
    drop = n[np.argsort(np.abs(r))[::-1][:k]]
    q2 = p.subset([i])
    q2.wt = q2.wt.copy()
    q2.wt[0, drop] = 0.0
    q2.n = q2.wt.sum(1).astype(int)
    chi5 = fit_5p(q2, 0, floor)[1]
    chio = fit_at(q2, 0, period, e, tp, floor)[3]
    var = max(chio / max(int(q2.n[0]) - 9, 1), 1.0)
    return (chi5 - chio) / 4 / var


def run_batch(p, grid, backend: Backend | None = None, floor=None, zoom_min_dchi2=30.0,
              f_drop_min: float = 15.0, **kw) -> pd.DataFrame:  # fmt: skip
    """Floor, search, local zoom, statistics for every star of ``p``. ``floor`` (mas, per star)
    can be passed in (e.g. the floor measured on the real stars, when ``p`` holds injections).
    Stars whose best grid dchi2 exceeds ``zoom_min_dchi2`` get the local zoom before F is
    computed (a coarse grid point leaves large residuals on a strong orbit and would make F
    small exactly for the strongest signals)."""
    if floor is None:
        floor = floor_by_mag(p, jitter_for_unit_chi2(p, backend=backend))
    res = search(p, grid, floor, backend, **kw)
    sel = np.flatnonzero(res["dchi2"] > zoom_min_dchi2)
    res["zoomed"] = np.zeros(len(p), bool)
    if len(sel):
        sub = {k: res[k][sel] for k in ("dchi2", "period", "ecc", "tp")}
        z = zoom(p.subset(sel), sub, grid, np.asarray(floor)[sel], backend)
        for k in ("dchi2", "period", "ecc", "tp"):
            res[k][sel] = z[k]
        res["zoomed"][sel] = True
    st = detection_stats(res, np.asarray(p.n))
    # robustness against a few bad transits, only where it matters (cheap: CPU, few stars)
    f3 = np.full(len(p), np.nan)
    for i in np.flatnonzero(st["F"] > f_drop_min):
        f3[i] = f_drop(p, i, res["period"][i], res["ecc"][i], res["tp"][i], float(floor[i]))
    st["F_drop3"] = f3
    st["D"] = np.where(np.isfinite(f3), np.minimum(st["F"], f3), st["F"])
    return pd.DataFrame({"source_id": p.source_id, "n": p.n, "g_mag": p.g_mag,
                         "floor": floor, "chi2_5p": res["chi2_5p"], "dchi2": res["dchi2"],
                         "F": st["F"], "F_drop3": st["F_drop3"], "D": st["D"],
                         "second_ratio": st.get("second_ratio", np.nan),
                         "period": res["period"], "ecc": res["ecc"], "tp": res["tp"],
                         "zoomed": res["zoomed"]})  # fmt: skip
