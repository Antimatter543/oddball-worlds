"""Are the RV-only (SB1) orbits real? Tests on Gaia DR4's own epoch RVs, with a look-elsewhere null.

For a spectroscopic orbit the epoch RVs ARE the data behind the orbit, so nothing here is
independent evidence that the companion is dark. What it can show is whether the published orbit
is a robust feature of those RVs or something a few bad epochs (or noise plus a search over
thousands of trial periods) can make:

1. **reproduce**: chi2 of the published orbit on the valid epoch RVs (error + 0.5 km/s floor).
2. **period search**: for every trial period (0.5 to 3000 d) and a grid of (e, T_peri) the RV
   curve is linear in (gamma, K cos w, -K sin w), so the best Keplerian is solved exactly; the
   best period, and the largest improvement over a constant velocity (delta chi2).
3. **scrambled null**: the same search on the RVs shuffled among the epochs (values and their
   errors move together, the dates stay). The share of shuffles whose best delta chi2 reaches the
   real one is the false-alarm rate, and it includes the look-elsewhere effect of the search and
   any non-Gaussian outliers (they are shuffled too).
4. **robustness**: K refitted at the published (P, e, T_peri, w) after dropping the two epochs
   furthest from the median velocity, and the drop-one jackknife range of K.

Inputs: valid epoch RVs (``RvsEpochParametersSingle``) cached as ``__beyond`` (start set) and
``__bh126`` (controls). Output: ``<data>/gaia_dr4/beyond/sb1_epochs.parquet``.

    ODDBALL_DATA=... OPENBLAS_NUM_THREADS=1 uv run python -I spikes/gaia_bh/beyond/sb1_epochs.py
"""

from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
from bcommon import SUB, bey
from common import T_PERI_ORIGIN_GAIA
from orbit import eccentric_anomaly

FLOOR = 0.5
ECCS = (0.0, 0.3, 0.6)
N_TP = 8


def true_anomaly(t, period, t_peri, ecc):
    ea = eccentric_anomaly(2 * np.pi * (np.asarray(t, float) - t_peri) / period, ecc)
    return 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(ea / 2), np.sqrt(1 - ecc) * np.cos(ea / 2))


def rv_model(t, period, t_peri, ecc, omega_deg, k, gamma):
    nu = true_anomaly(t, period, t_peri, ecc)
    w = np.radians(omega_deg)
    return gamma + k * (np.cos(nu + w) + ecc * np.cos(w))


def freq_grid(span, pmin=0.5, pmax=3000.0, oversample=3):
    df = 1.0 / (oversample * span)
    return np.arange(1.0 / pmax, 1.0 / pmin, df)


def search(t, v, s, freqs, eccs=ECCS, n_tp=N_TP):
    """Best Keplerian delta chi2 (vs constant) per trial frequency; returns (dchi2, best index)."""
    w = 1.0 / s**2
    vw = v * w
    sw, svw = w.sum(), vw.sum()
    chi_flat = float(np.sum(w * (v - svw / sw) ** 2))
    best = np.full(len(freqs), -np.inf)
    for e in eccs:
        tps = np.arange(n_tp) / n_tp if e > 0 else np.array([0.0])
        for tp in tps:
            # mean anomaly for all freqs at once: (n_f, n_t)
            m = 2 * np.pi * (np.outer(freqs, t) - tp)
            if e > 0:
                ea = eccentric_anomaly(m, e)
                nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(ea / 2), np.sqrt(1 - e) * np.cos(ea / 2))
            else:
                nu = m
            b1, b2 = np.cos(nu) + e, np.sin(nu)
            # normal equations for (gamma, c1, c2), weighted
            s11 = (b1 * b1 * w).sum(1)
            s22 = (b2 * b2 * w).sum(1)
            s12 = (b1 * b2 * w).sum(1)
            s01 = (b1 * w).sum(1)
            s02 = (b2 * w).sum(1)
            r1 = (b1 * vw).sum(1)
            r2 = (b2 * vw).sum(1)
            nmat = np.stack([np.stack([np.full_like(s11, sw), s01, s02], -1),
                             np.stack([s01, s11, s12], -1),
                             np.stack([s02, s12, s22], -1)], -2)  # fmt: skip
            rhs = np.stack([np.full_like(r1, svw), r1, r2], -1)
            try:
                q = np.linalg.solve(nmat, rhs[..., None])[..., 0]
            except np.linalg.LinAlgError:
                continue
            chi = float(np.sum(w * v * v)) - np.einsum("fi,fi->f", q, rhs)
            best = np.maximum(best, chi_flat - chi)
    return best, int(np.argmax(best))


def fit_k(t, v, s, period, t_peri, ecc, omega):
    """K and gamma with the orbit's shape fixed (linear); returns K, K_err, gamma, chi2."""
    nu = true_anomaly(t, period, t_peri, ecc)
    wr = np.radians(omega)
    f = np.cos(nu + wr) + ecc * np.cos(wr)
    x = np.column_stack([np.ones_like(f), f]) / s[:, None]
    q, *_ = np.linalg.lstsq(x, v / s, rcond=None)
    cov = np.linalg.pinv(x.T @ x)
    chi2 = float(np.sum((v / s - x @ q) ** 2))
    return float(q[1]), float(np.sqrt(cov[1, 1])), float(q[0]), chi2


def analyse(t, v, s, orb, n_null=200, seed=0) -> dict:
    """All tests for one source. ``orb``: period, t_peri (Gaia time), ecc, omega, K, gamma."""
    rng = np.random.default_rng(seed)
    n = len(t)
    out = {"n_rv": n, "rv_span_d": float(np.ptp(t)), "rv_med_err": float(np.median(s))}
    if n < 6:
        return out | {"status": "too few epochs"}
    mod = rv_model(t, orb["period"], orb["t_peri"], orb["ecc"], orb["omega"], orb["K"], orb["gamma"])
    out["chi2_published"] = float(np.sum(((v - mod) / s) ** 2))
    g = np.sum(v / s**2) / np.sum(1 / s**2)
    out["chi2_flat"] = float(np.sum(((v - g) / s) ** 2))
    out["K_over_med_err"] = orb["K"] / out["rv_med_err"]
    k, ke, _gam, chi = fit_k(t, v, s, orb["period"], orb["t_peri"], orb["ecc"], orb["omega"])
    out.update(K_refit=k, K_refit_err=ke, chi2_refit=chi)
    # drop the two epochs furthest from the median velocity
    far = np.argsort(np.abs(v - np.median(v)))[:-2]
    k2, k2e, _, _ = fit_k(t[far], v[far], s[far], orb["period"], orb["t_peri"], orb["ecc"],
                          orb["omega"])  # fmt: skip
    out.update(K_drop2=k2, K_drop2_err=k2e, K_drop2_over_K=k2 / orb["K"])
    ks = [fit_k(np.delete(t, i), np.delete(v, i), np.delete(s, i), orb["period"], orb["t_peri"],
                orb["ecc"], orb["omega"])[0] for i in range(n)]  # fmt: skip
    out["K_jack_min_over_K"], out["K_jack_max_over_K"] = min(ks) / orb["K"], max(ks) / orb["K"]
    freqs = freq_grid(max(np.ptp(t), 10.0))
    dchi, i = search(t, v, s, freqs)
    out["search_best_period"] = float(1 / freqs[i])
    out["search_best_dchi2"] = float(dchi[i])
    pub = np.argmin(np.abs(freqs - 1 / orb["period"]))
    lo, hi = max(pub - 3, 0), min(pub + 4, len(freqs))
    out["search_dchi2_at_published"] = float(dchi[lo:hi].max())
    out["search_finds_published"] = bool(abs(out["search_best_period"] / orb["period"] - 1) < 0.02
                                         or abs(1 / out["search_best_period"] - 1 / orb["period"])
                                         < 3 / (3 * max(np.ptp(t), 10)))  # fmt: skip
    nul = null_dist(t, v, s, freqs, n_null, rng)
    obs = out["search_dchi2_at_published"]
    out["null_n"] = n_null
    if n_null:
        out["null_dchi2_q50_q99"] = [float(np.quantile(nul, 0.5)), float(np.quantile(nul, 0.99))]
        out["far"] = float(np.mean(nul >= obs))
    out["status"] = "ok"
    return out


def null_dist(t, v, s, freqs, n, rng) -> np.ndarray:
    """Best delta chi2 of the period search on ``n`` shuffles of the RVs among the epochs."""
    out = []
    for _ in range(n):
        p = rng.permutation(len(t))
        d, j = search(t, v[p], s[p], freqs)
        out.append(d[j])
    return np.array(out)


def _null_chunk(args):
    sid, n, seed = args
    t, v, s = arrays(epochs_for(sid))
    return null_dist(t, v, s, freq_grid(max(np.ptp(t), 10.0)), n, np.random.default_rng(seed))


def precise_far(sid: int, orb: dict, n: int, workers: int) -> dict:
    """A longer scrambled null for one source, split over worker processes."""
    t, v, s = arrays(epochs_for(sid))
    base = analyse(t, v, s, orb, n_null=0)
    chunks = [(sid, n // workers, 1000 + k) for k in range(workers)]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        nul = np.concatenate(list(ex.map(_null_chunk, chunks)))
    obs = base["search_dchi2_at_published"]
    k = int(np.sum(nul >= obs))
    return base | {"null_n": len(nul), "far": k / len(nul), "far_n_exceed": k,
                   "null_dchi2_q50_q99": [float(np.quantile(nul, 0.5)),
                                          float(np.quantile(nul, 0.99))]}  # fmt: skip


def arrays(e: pd.DataFrame):
    e = e[e.rv_validity_flag.fillna(False).astype(bool) & e.radial_velocity.notna()]
    return (e.obs_time_rv.to_numpy(float), e.radial_velocity.to_numpy(float),
            np.hypot(e.radial_velocity_error.to_numpy(float), FLOOR))  # fmt: skip


def epochs_for(sid: int) -> pd.DataFrame:
    for tag in ("beyond", "bh126", "ns_rv"):
        fp = SUB / f"RvsEpochParametersSingle__{tag}.parquet"
        if fp.exists():
            e = pd.read_parquet(fp)
            e = e[e.source_id == sid]
            if len(e):
                return e
    return pd.DataFrame()


def one(args):
    sid, orb = args
    e = epochs_for(sid)
    if not len(e):
        return {"source_id": sid, "status": "no epoch RVs on disk"}
    t, v, s = arrays(e)
    return {"source_id": sid} | analyse(t, v, s, orb, seed=int(sid % 100000))


def orbit_for(r) -> dict:
    """The SB1 orbit to test: the source's own SB1 row (for SB1_M1 and controls)."""
    if r.kind == "sb1":
        return {"period": r.period, "t_peri": r.t_periastron + T_PERI_ORIGIN_GAIA,
                "ecc": r.eccentricity, "omega": r.arg_periastron, "K": r.semi_amplitude_primary,
                "gamma": r.center_of_mass_velocity}  # fmt: skip
    return None


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--precise", type=int, nargs="*", help="longer null for these source_ids")
    ap.add_argument("--null", type=int, default=2000)
    a = ap.parse_args(argv)
    f = pd.read_parquet(bey("funnel.parquet"))
    if a.precise:
        res = {}
        for r in f[f.source_id.isin(a.precise)].itertuples():
            res[int(r.source_id)] = precise_far(int(r.source_id), orbit_for(r), a.null, a.workers)
            print(r.source_id, {k: res[int(r.source_id)][k] for k in ("far", "far_n_exceed",
                                                                     "null_n")}, flush=True)  # fmt: skip
        prev = json.loads(bey("sb1_precise.json").read_text()) if bey("sb1_precise.json").exists() else {}
        prev.update({str(k): v for k, v in res.items()})
        bey("sb1_precise.json").write_text(json.dumps(prev, indent=1, default=float))
        return
    t = pd.read_parquet(bey("stage4_targets.parquet"))
    d = f[f.source_id.isin(t.source_id) & (f.kind == "sb1")]
    jobs = [(int(r.source_id), orbit_for(r)) for r in d.itertuples()]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = list(ex.map(one, jobs))
    out = pd.DataFrame(res).merge(d[["source_id", "set", "label", "confidence_level",
                                     "refute_reason", "G", "period", "semi_amplitude_primary",
                                     "significance"]], on="source_id")  # fmt: skip
    out.to_parquet(bey("sb1_epochs.parquet"), index=False)
    pd.set_option("display.width", 250)
    cols = ["source_id", "set", "label", "G", "period", "semi_amplitude_primary", "n_rv",
            "rv_med_err", "chi2_published", "chi2_flat", "K_refit", "K_drop2_over_K",
            "search_best_period", "search_finds_published", "far", "status"]  # fmt: skip
    print(out[[c for c in cols if c in out]].round(3).to_string())


if __name__ == "__main__":
    main()
