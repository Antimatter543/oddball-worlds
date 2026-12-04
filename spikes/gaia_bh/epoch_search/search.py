"""Batched astrometric-orbit periodogram for many stars at once (NumPy or PyTorch, CPU or GPU).

The along-scan model (conventions of ``deepdive_099/model.py``) for one transit is

    w = sin(psi) (da + pmra tau) + cos(psi) (dd + pmdec tau) + plx f_w          [single star]
        + cos(psi) (A X + F Y) + sin(psi) (B X + G Y)                           [orbit]

with X = cos E - e, Y = sqrt(1 - e^2) sin E, and E from Kepler's equation for trial
(period P, eccentricity e, periastron time T). For fixed (P, e, T) both parts are linear in their
coefficients, so the best fit is a weighted linear least-squares solve and only three numbers
need a grid. That makes the search a *periodogram*: for every grid point, how much does adding an
orbit lower the chi-squared?

The trick that makes it fast for many stars at once:

1. whiten each star (divide by its per-transit error) and take a QR decomposition of its 5
   single-star columns, ``Q`` (N x 5, orthonormal). The single-star residual is r = b - Q Q^T b.
2. for a grid point, the 4 orbit columns O (N x 4) enter only through
   O^T r (4 numbers) and O^T O - (Q^T O)^T (Q^T O) (4 x 4). The drop in chi-squared is
   dchi2 = (O^T r)^T [O^T O - (Q^T O)^T Q^T O]^-1 (O^T r), exactly the 9-parameter fit's gain.
3. stars are padded to the same length with zero weight and processed as one array
   (stars x grid chunk x transits), so the work is a handful of big array operations.

The output per star is the best dchi2, the grid point where it happened, and the best dchi2
per trial frequency (the periodogram itself, used for counting rival peaks).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

YR = 365.25


@dataclass
class Grid:
    period: np.ndarray  # (G,) days
    ecc: np.ndarray  # (G,)
    tp: np.ndarray  # (G,) days from J2017.5
    freq_index: np.ndarray  # (G,) index into ``freqs``
    freqs: np.ndarray  # (F,) 1/day

    def __len__(self):
        return len(self.period)


def make_grid(span_days: float = 1900.0, p_min: float = 50.0, p_max: float = 4000.0,
              oversample: float = 4.0, eccs=(0.0, 0.3, 0.6, 0.85),
              n_tp=(1, 8, 12, 16)) -> Grid:  # fmt: skip
    """Frequency step 1/(oversample * span) between 1/p_max and 1/p_min; for each frequency the
    listed eccentricities with ``n_tp`` periastron phases each (one for circular orbits)."""
    df = 1.0 / (oversample * span_days)
    freqs = np.arange(1.0 / p_max, 1.0 / p_min + 0.5 * df, df)
    P, E, T, F = [], [], [], []
    for k, f in enumerate(freqs):
        p = 1.0 / f
        for e, m in zip(eccs, n_tp, strict=True):
            for j in range(m if e > 0 else 1):
                P.append(p)
                E.append(e)
                T.append(j * p / m)
                F.append(k)
    return Grid(np.array(P), np.array(E), np.array(T), np.array(F), freqs)


class Backend:
    """Tiny shim so the same code runs on NumPy (float64) or torch (CPU or CUDA, float32/64)."""

    def __init__(self, kind: str = "numpy", device: str = "cpu", dtype: str = "float64"):
        self.kind, self.device = kind, device
        if kind == "torch":
            import torch

            self.torch = torch
            self.dtype = getattr(torch, dtype)
        else:
            self.dtype = np.dtype(dtype)

    def asarray(self, a):
        if self.kind == "torch":
            a = np.asarray(a)
            if not a.flags.writeable:
                a = a.copy()
            return self.torch.as_tensor(a, dtype=self.dtype, device=self.device)
        return np.asarray(a, dtype=self.dtype)

    def to_numpy(self, a):
        return a.detach().cpu().numpy() if self.kind == "torch" else np.asarray(a)

    def __getattr__(self, name):  # sin, cos, sqrt, einsum, ... from the active library
        lib = self.torch if self.kind == "torch" else np
        return getattr(lib, name)

    def qr(self, a):
        if self.kind == "torch":
            return self.torch.linalg.qr(a)[0]
        return np.linalg.qr(a)[0]

    def solve(self, a, b):
        if self.kind == "torch":
            return self.torch.linalg.solve(a, b.unsqueeze(-1)).squeeze(-1)
        return np.linalg.solve(a, b[..., None])[..., 0]

    def swapaxes(self, a, i, j):
        return a.transpose(i, j) if self.kind == "torch" else np.swapaxes(a, i, j)

    def max(self, a, axis):
        if self.kind == "torch":
            v, i = self.torch.max(a, dim=axis)
            return v, i
        i = np.argmax(a, axis=axis)
        return np.take_along_axis(a, np.expand_dims(i, axis), axis).squeeze(axis), i


def kepler_E(xp, M, e, iters: int = 12):
    """Eccentric anomaly by Newton's method from E0 = M + e sin M (M already in [0, 2 pi)).
    12 iterations reach 1e-12 for e <= 0.9 from this start (tested)."""
    E = M + e * xp.sin(M)
    for _ in range(iters):
        E = E - (E - e * xp.sin(E) - M) / (1.0 - e * xp.cos(E))
    return E


def single_star(xp, t, w, sig, psi, fw, wt, jitter):
    """Whitened single-star pieces per star: Q (S,N,5), residual r (S,N), chi2_5p (S,),
    whitened sin/cos of the scan angle (S,N), and the 5 single-star coefficients."""
    a = wt / xp.sqrt(sig**2 + jitter[:, None] ** 2)
    tau = t / YR
    s, c = xp.sin(psi), xp.cos(psi)
    A5 = xp.stack([s, c, fw, s * tau, c * tau], -1) * a[..., None]
    b = w * a
    Q = xp.qr(A5)
    qb = xp.einsum("snk,sn->sk", Q, b)
    r = b - xp.einsum("snk,sk->sn", Q, qb)
    # coefficients of the 5-parameter fit (R x = Q^T b) for parallax etc.
    return Q, r, (r * r).sum(-1), a * s, a * c, A5, b


def kepler_table(eccs, k: int = 4096):
    """X(M), Y(M) on a uniform mean-anomaly grid (k steps over one orbit, plus the wrap point)
    for each eccentricity: the search interpolates in these instead of solving Kepler's equation
    for every transit and grid point. Linear interpolation error is below ~3e-5 of a0 for
    e <= 0.85 at k = 4096 (tested); the refinement stage uses the exact solution."""
    M = np.linspace(0, 2 * np.pi, k + 1)
    tabs = []
    for e in eccs:
        E = kepler_E(np, M, e, iters=60)
        tabs.append(np.stack([np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)]))
    return np.stack(tabs)  # (n_e, 2, k + 1)


def search(p, grid: Grid, jitter=None, backend: Backend | None = None, star_chunk: int = 512,
           grid_chunk: int = 256, ridge: float = 1e-9, keep_periodogram: bool = True,
           table_k: int = 4096) -> dict:  # fmt: skip
    """Periodogram search over ``grid`` for every star in ``p`` (a ``golden.Packed``).

    ``jitter`` (mas, per star or scalar) is added in quadrature to the per-transit errors.
    Returns numpy arrays: chi2_5p, dchi2 (best), best grid index, and per-frequency best dchi2
    (S, F) when ``keep_periodogram``.

    Per star and grid chunk the work is three batched matrix products, (g x N) @ (N x 12) for
    the X and Y columns and (g x N) @ (N x 3) for their squares, plus one batched 4 x 4 solve."""
    xp = backend or Backend()
    S = len(p)
    jit = np.broadcast_to(np.asarray(0.0 if jitter is None else jitter, float), (S,))
    eccs = np.unique(grid.ecc)
    tab = xp.asarray(kepler_table(eccs, table_k))  # (n_e, 2, k+1)
    tabX, tabY = tab[:, 0].reshape(-1), tab[:, 1].reshape(-1)
    gE_idx = np.searchsorted(eccs, grid.ecc)
    gF, gT, gEi = (xp.asarray(v) for v in (1.0 / grid.period, grid.tp, gE_idx * (table_k + 1)))
    fidx = grid.freq_index
    F = len(grid.freqs)
    eye = xp.asarray(np.eye(4))
    out_chi5, out_best, out_arg = np.zeros(S), np.zeros(S), np.zeros(S, int)
    out_pg = np.zeros((S, F), np.float32) if keep_periodogram else None
    for s0 in range(0, S, star_chunk):
        sl = slice(s0, min(S, s0 + star_chunk))
        t, w, sig, psi, fw, wt = (xp.asarray(getattr(p, k)[sl]) for k in
                                  ("t", "w", "sig", "psi", "fw", "wt"))  # fmt: skip
        Q, r, chi5, sa, ca, _, _ = single_star(xp, t, w, sig, psi, fw, wt, xp.asarray(jit[sl]))
        # right-hand blocks shared by every grid point of this star: (S, N, 12) and (S, N, 3)
        R12 = xp.cat if xp.kind == "torch" else np.concatenate
        rhs = R12([Q * ca[..., None], Q * sa[..., None], (r * ca)[..., None],
                   (r * sa)[..., None]], -1)  # fmt: skip
        U = xp.stack([ca * ca, ca * sa, sa * sa], -1)
        best = arg = None
        pg_parts = []
        for g0 in range(0, len(grid), grid_chunk):
            gs = slice(g0, min(len(grid), g0 + grid_chunk))
            ph = (t[:, None, :] - gT[gs][None, :, None]) * gF[gs][None, :, None]
            u = (ph - xp.floor(ph)) * table_k
            i0 = xp.floor(u)
            fr = u - i0
            ii = i0.long() if xp.kind == "torch" else i0.astype(np.int64)
            ii = (
                ii
                + (gEi[gs].long() if xp.kind == "torch" else gEi[gs].astype(np.int64))[
                    None, :, None
                ]
            )
            X = tabX[ii] * (1 - fr) + tabX[ii + 1] * fr  # (S, g, N)
            Y = tabY[ii] * (1 - fr) + tabY[ii + 1] * fr
            hx = xp.matmul(X, rhs)  # (S, g, 12): Q^T(cX), Q^T(sX), r.cX, r.sX
            hy = xp.matmul(Y, rhs)
            sq = xp.matmul(xp.stack([X * X, X * Y, Y * Y], 1), U[:, None])  # (S, 3, g, 3)
            # columns in the order (A, B, F, G) = (cX, sX, cY, sY)
            QtO = xp.stack([hx[..., 0:5], hx[..., 5:10], hy[..., 0:5], hy[..., 5:10]], -1)
            Otr = xp.stack([hx[..., 10], hx[..., 11], hy[..., 10], hy[..., 11]], -1)
            xx, xy, yy = sq[:, 0], sq[:, 1], sq[:, 2]  # each (S, g, 3): [cc, cs, ss]
            row0 = xp.stack([xx[..., 0], xx[..., 1], xy[..., 0], xy[..., 1]], -1)
            row1 = xp.stack([xx[..., 1], xx[..., 2], xy[..., 1], xy[..., 2]], -1)
            row2 = xp.stack([xy[..., 0], xy[..., 1], yy[..., 0], yy[..., 1]], -1)
            row3 = xp.stack([xy[..., 1], xy[..., 2], yy[..., 1], yy[..., 2]], -1)
            OtO = xp.stack([row0, row1, row2, row3], -2)
            N = OtO - xp.matmul(xp.swapaxes(QtO, -1, -2), QtO)
            tr = N[..., 0, 0] + N[..., 1, 1] + N[..., 2, 2] + N[..., 3, 3]
            N = N + (ridge * tr + 1e-30)[..., None, None] * eye
            q = xp.solve(N, Otr)
            d = (q * Otr).sum(-1)  # (S, g)
            v, i = xp.max(d, 1)
            if best is None:
                best, arg = v, i + g0
            else:
                upd = v > best
                best, arg = xp.where(upd, v, best), xp.where(upd, i + g0, arg)
            if keep_periodogram:
                pg_parts.append(xp.to_numpy(d))
        out_chi5[sl] = xp.to_numpy(chi5)
        out_best[sl] = xp.to_numpy(best)
        out_arg[sl] = xp.to_numpy(arg)
        if keep_periodogram:
            d_all = np.concatenate(pg_parts, 1)  # (s, G)
            pg = np.full((d_all.shape[0], F), -np.inf, np.float32)
            np.maximum.at(pg.T, fidx, d_all.T.astype(np.float32))
            out_pg[sl] = pg
    res = {"chi2_5p": out_chi5, "dchi2": out_best, "arg": out_arg,
           "period": grid.period[out_arg], "ecc": grid.ecc[out_arg], "tp": grid.tp[out_arg]}  # fmt: skip
    if keep_periodogram:
        res["periodogram"] = out_pg
    return res


def dchi2_direct(p, i: int, period: float, e: float, tp: float, jitter: float = 0.0) -> float:
    """Reference: chi2(5p) - chi2(5p + orbit) for one star and one grid point by plain lstsq."""
    return fit_5p(p, i, jitter)[1] - fit_at(p, i, period, e, tp, jitter)[3]


def fit_at(p, i: int, period: float, e: float, tp: float, jitter: float = 0.0):
    """Full 9-parameter weighted fit of star ``i`` at one (P, e, T): returns the 5 single-star
    coefficients, the Thiele-Innes constants (A, B, F, G), their covariance and chi2."""
    n = p.wt[i] > 0
    t, w, sig, psi, fw = (getattr(p, k)[i][n] for k in ("t", "w", "sig", "psi", "fw"))
    s, c = np.sin(psi), np.cos(psi)
    tau = t / YR
    ph = (t - tp) / period
    Ea = kepler_E(np, 2 * np.pi * (ph - np.floor(ph)), e, iters=60)
    X, Y = np.cos(Ea) - e, np.sqrt(1 - e * e) * np.sin(Ea)
    A = np.column_stack([s, c, fw, s * tau, c * tau, c * X, s * X, c * Y, s * Y])
    se = np.hypot(sig, jitter)
    a, b = A / se[:, None], w / se
    q, *_ = np.linalg.lstsq(a, b, rcond=None)
    cov = np.linalg.pinv(a.T @ a)
    res = b - a @ q
    return q[:5], q[5:], cov, float(res @ res)


def fit_5p(p, i: int, jitter: float = 0.0):
    n = p.wt[i] > 0
    t, w, sig, psi, fw = (getattr(p, k)[i][n] for k in ("t", "w", "sig", "psi", "fw"))
    s, c = np.sin(psi), np.cos(psi)
    A = np.column_stack([s, c, fw, s * t / YR, c * t / YR])
    se = np.hypot(sig, jitter)
    a, b = A / se[:, None], w / se
    q, *_ = np.linalg.lstsq(a, b, rcond=None)
    res = b - a @ q
    return q, float(res @ res)


def jitter_for_unit_chi2(p, iters: int = 30, hi: float = 20.0, backend: Backend | None = None):
    """Per star, the extra error (mas) that makes the single-star fit's reduced chi2 equal 1
    (0 if it is already <= 1). Bisection on all stars at once (QR once per step)."""
    xp = backend or Backend()
    t, w, sig, psi, fw, wt = (
        xp.asarray(getattr(p, k)) for k in ("t", "w", "sig", "psi", "fw", "wt")
    )
    dof = np.asarray(p.n, float) - 5
    lo, hi = np.zeros(len(p)), np.full(len(p), hi)

    def chi(j):
        return xp.to_numpy(single_star(xp, t, w, sig, psi, fw, wt, xp.asarray(j))[2])

    ok = chi(lo) > dof
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        big = chi(mid) > dof
        lo, hi = np.where(big, mid, lo), np.where(big, hi, mid)
    return np.where(ok, 0.5 * (lo + hi), 0.0)


def clip_to_orbit(p, res: dict, jitter, nsig: float = 5.0):
    """Zero the weight of transits more than ``nsig`` (error incl. jitter, times a robust
    residual scale if that is above 1) from each star's best grid orbit. Clipping against the orbit, not the single-star model, so a large real orbit is
    not clipped away. Returns (new Packed, number clipped per star)."""
    jit = np.broadcast_to(np.asarray(jitter, float), (len(p),))
    wt = p.wt.copy()
    nclip = np.zeros(len(p), int)
    for i in range(len(p)):
        q5, ti, _, _ = fit_at(p, i, res["period"][i], res["ecc"][i], res["tp"][i], jit[i])
        n = p.wt[i] > 0
        t, psi, fw = p.t[i], p.psi[i], p.fw[i]
        s, c = np.sin(psi), np.cos(psi)
        ph = (t - res["tp"][i]) / res["period"][i]
        e = res["ecc"][i]
        Ea = kepler_E(np, 2 * np.pi * (ph - np.floor(ph)), e, iters=60)
        X, Y = np.cos(Ea) - e, np.sqrt(1 - e * e) * np.sin(Ea)
        model = (np.column_stack([s, c, fw, s * t / YR, c * t / YR]) @ q5
                 + np.column_stack([c * X, s * X, c * Y, s * Y]) @ ti)  # fmt: skip
        z = (p.w[i] - model) / np.hypot(p.sig[i], jit[i])
        # robust scale: a coarse grid orbit leaves extra residuals on a strong real orbit, so
        # measure the spread (MAD) instead of trusting the errors alone
        scale = max(1.0, 1.4826 * float(np.median(np.abs(z[n] - np.median(z[n])))))
        bad = n & (np.abs(z) > nsig * scale)
        wt[i, bad] = 0.0
        nclip[i] = int(bad.sum())
    q = p.subset(np.arange(len(p)))
    q.wt = wt
    q.n = wt.sum(1).astype(int)
    return q, nclip


def _dchi2_star_grid(xp, t, Q, r, ca, sa, freq, tp, ecc, ridge=1e-9):
    """dchi2 for a per-star grid: freq, tp, ecc are (S, g) arrays; exact Kepler (Newton)."""
    ph = (t[:, None, :] - tp[..., None]) * freq[..., None]
    M = 2 * math.pi * (ph - xp.floor(ph))
    ee = ecc[..., None]
    Ea = kepler_E(xp, M, ee, iters=10)
    X = xp.cos(Ea) - ee
    Y = xp.sqrt(1 - ee * ee) * xp.sin(Ea)
    O = xp.stack([ca[:, None] * X, sa[:, None] * X, ca[:, None] * Y, sa[:, None] * Y], -1)
    Otr = xp.einsum("sgnj,sn->sgj", O, r)
    QtO = xp.einsum("snk,sgnj->sgkj", Q, O)
    N = xp.einsum("sgni,sgnj->sgij", O, O) - xp.matmul(xp.swapaxes(QtO, -1, -2), QtO)
    tr = N[..., 0, 0] + N[..., 1, 1] + N[..., 2, 2] + N[..., 3, 3]
    N = N + (ridge * tr + 1e-30)[..., None, None] * xp.asarray(np.eye(4))
    q = xp.solve(N, Otr)
    return (q * Otr).sum(-1)


def zoom(p, res: dict, grid: Grid, jitter=None, backend: Backend | None = None,
         levels: int = 3, star_chunk: int = 128) -> dict:  # fmt: skip
    """Local refinement of each star's best grid point by successively finer per-star grids
    (7 frequencies x 5 eccentricities x 9 periastron times, ranges shrinking 3x per level), on
    the same backend. Cheap compared to the global search and removes the grid mismatch that
    otherwise leaves strong orbits with large residuals. Returns updated copies of dchi2,
    period, ecc, tp."""
    xp = backend or Backend()
    S = len(p)
    jit = np.broadcast_to(np.asarray(0.0 if jitter is None else jitter, float), (S,))
    df0 = float(grid.freqs[1] - grid.freqs[0]) if len(grid.freqs) > 1 else 1e-4
    f_best = 1.0 / res["period"].astype(float)
    e_best = res["ecc"].astype(float).copy()
    t_best = res["tp"].astype(float).copy()
    d_best = res["dchi2"].astype(float).copy()
    uf = np.linspace(-1, 1, 7)
    ue = np.linspace(-1, 1, 5)
    ut = np.linspace(-1, 1, 9)
    FF, EE, TT = (a.ravel() for a in np.meshgrid(uf, ue, ut, indexing="ij"))
    for s0 in range(0, S, star_chunk):
        sl = slice(s0, min(S, s0 + star_chunk))
        t, w, sig, psi, fw, wt = (xp.asarray(getattr(p, k)[sl]) for k in
                                  ("t", "w", "sig", "psi", "fw", "wt"))  # fmt: skip
        Q, r, _, sa, ca, _, _ = single_star(xp, t, w, sig, psi, fw, wt, xp.asarray(jit[sl]))
        hf, he, ht = df0, 0.15, None
        for _ in range(levels):
            fb, eb, tb = f_best[sl], e_best[sl], t_best[sl]
            P = 1.0 / fb
            htp = P / 12 if ht is None else ht
            f = np.clip(fb[:, None] + hf * FF[None], 0.2 * grid.freqs[0], None)
            e = np.clip(eb[:, None] + he * EE[None], 0.0, 0.95)
            tp = tb[:, None] + htp[:, None] * TT[None]
            d = xp.to_numpy(_dchi2_star_grid(xp, t, Q, r, ca, sa, xp.asarray(f), xp.asarray(tp),
                                             xp.asarray(e)))  # fmt: skip
            k = np.argmax(d, 1)
            i = np.arange(d.shape[0])
            better = d[i, k] > d_best[sl]
            idx = np.flatnonzero(better) + s0
            f_best[idx], e_best[idx] = f[i, k][better], e[i, k][better]
            t_best[idx], d_best[idx] = tp[i, k][better], d[i, k][better]
            hf, he, ht = hf / 3, he / 3, htp / 3
    return {**res, "dchi2": d_best, "period": 1.0 / f_best, "ecc": e_best, "tp": t_best,
            "zoomed": True}  # fmt: skip
