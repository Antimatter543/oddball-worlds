"""Speed, false alarms and detection efficiency of the batched search on real golden-sample stars.

Inputs: the packed files written by ``data_reality.py`` (``<data>/gaia_dr4/epoch_probe/packed``).

* ``speed``: stars per second for NumPy on CPU (1 thread; and 6 single-thread worker processes),
  torch on CPU (6 threads) and torch on the GPU (float32), on the same stars and grid.
* ``stats``: the real stars, two null copies of every star (white noise; own residuals
  shuffled) and injected 3-30 Msun dark companions at 1-10 yr (plus 1-3 Msun for context),
  all through ``pipeline.run_batch`` on the GPU. Thresholds on F are read off the null copies;
  detection efficiency is the share of injections above them.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/epoch_search/bench.py speed
    ... bench.py stats
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pandas as pd
from common import DR4
from golden import Packed

OUT = DR4 / "epoch_probe"
GRID = {"span_days": 1700.0, "p_min": 50.0, "p_max": 4000.0}


def load_packed_files(n_max_files: int = 10):
    ps = []
    for f in sorted((OUT / "packed").glob("*.npz"))[:n_max_files]:
        z = np.load(f)
        ps.append(Packed(z["source_id"], z["n"], z["g_mag"],
                         *(z[k] for k in ("t", "w", "sig", "psi", "fw", "wt"))))  # fmt: skip
    return ps


def concat(ps):
    nmax = max(p.t.shape[1] for p in ps)

    def pad(a, fill=0.0):
        return np.pad(a, ((0, 0), (0, nmax - a.shape[1])), constant_values=fill)

    return Packed(np.concatenate([p.source_id for p in ps]), np.concatenate([p.n for p in ps]),
                  np.concatenate([p.g_mag for p in ps]),
                  *(np.concatenate([pad(getattr(p, k), 1.0 if k == "sig" else 0.0) for p in ps])
                    for k in ("t", "w", "sig", "psi", "fw", "wt")))  # fmt: skip


def sorted_by_length(p):
    """Stars ordered by transit count so each batch is padded only to its own longest star."""
    return p.subset(np.argsort(p.n, kind="stable"))


def trim(p):
    k = int(p.n.max())
    q = p.subset(np.arange(len(p)))
    for f in ("t", "w", "sig", "psi", "fw", "wt"):
        setattr(q, f, getattr(q, f)[:, :k])
    return q


def batches(p, size):
    p = sorted_by_length(p)
    for s0 in range(0, len(p), size):
        yield trim(p.subset(np.arange(s0, min(len(p), s0 + size))))


def run(p, grid, backend, floor=None, batch=512, **kw):
    """run_batch over length-sorted batches; returns a frame in the original star order."""
    from pipeline import run_batch

    order = np.argsort(p.n, kind="stable")
    fl = None if floor is None else np.asarray(floor)[order]
    parts, s0 = [], 0
    for q in batches(p, batch):
        f = None if fl is None else fl[s0 : s0 + len(q)]
        parts.append(run_batch(q, grid, backend, floor=f, star_chunk=batch, **kw))
        s0 += len(q)
    df = pd.concat(parts, ignore_index=True)
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    return df.iloc[inv].reset_index(drop=True)


def cpu_worker(argv):
    """Child process: NumPy, 1 thread, on a slice of stars; prints elapsed seconds."""
    import search as s

    lo, hi = int(argv[0]), int(argv[1])
    p = concat(load_packed_files()).subset(np.arange(lo, hi))
    grid = s.make_grid(**GRID)
    t0 = time.time()
    run(p, grid, s.Backend(), batch=64, keep_periodogram=False, grid_chunk=128)
    print(json.dumps({"stars": hi - lo, "seconds": time.time() - t0}))


def speed(cpu_only: bool = False):
    import search as s
    import torch

    p = concat(load_packed_files())
    rng = np.random.default_rng(5)
    pick = rng.choice(len(p), 3000, replace=False)
    p = p.subset(np.sort(pick))
    grid = s.make_grid(**GRID)
    res = {
        "grid_points": len(grid),
        "freqs": len(grid.freqs),
        "median_transits": float(np.median(p.n)),
    }
    old = OUT / "bench_speed.json"
    if cpu_only and old.exists():
        res = json.loads(old.read_text())
    # GPU float32: a few batch shapes
    gpu = s.Backend("torch", "cuda", "float32")
    run(p.subset(np.arange(64)), grid, gpu, batch=64)
    for batch, gch in () if cpu_only else ((256, 256), (512, 256), (128, 512)):
        torch.cuda.reset_peak_memory_stats()
        torch.cuda.synchronize()
        t0 = time.time()
        run(p, grid, gpu, batch=batch, grid_chunk=gch, keep_periodogram=False)
        torch.cuda.synchronize()
        dt = time.time() - t0
        res[f"gpu_f32_b{batch}_g{gch}"] = {"stars_per_s": len(p) / dt,
                                           "peak_gb": torch.cuda.max_memory_allocated() / 1e9}  # fmt: skip
        print(res, flush=True)
    if not cpu_only:
        t0 = time.time()
        run(p, grid, gpu, batch=256, grid_chunk=256, keep_periodogram=True)
        torch.cuda.synchronize()
        res["gpu_f32_with_periodogram_stars_per_s"] = len(p) / (time.time() - t0)
    # torch on CPU, 6 threads
    torch.set_num_threads(6)
    cpu_t = s.Backend("torch", "cpu", "float32")
    q = p.subset(np.arange(600))
    t0 = time.time()
    run(q, grid, cpu_t, batch=128, grid_chunk=128, keep_periodogram=False)
    res["torch_cpu_f32_6threads_stars_per_s"] = len(q) / (time.time() - t0)
    print(res, flush=True)
    # NumPy: 1 process x 1 thread, then 6 processes x 1 thread
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    me = [sys.executable, "-I", str(Path(__file__).resolve()), "cpu-worker"]
    one = json.loads(subprocess.run(me + ["0", "400"], env=env, capture_output=True, text=True,
                                    check=True).stdout.strip().splitlines()[-1])  # fmt: skip
    res["numpy_1proc_1thread_stars_per_s"] = one["stars"] / one["seconds"]
    procs = [subprocess.Popen(me + [str(k * 400), str((k + 1) * 400)], env=env,
                              stdout=subprocess.PIPE, text=True) for k in range(6)]  # fmt: skip
    secs = [json.loads(pr.communicate()[0].strip().splitlines()[-1])["seconds"] for pr in procs]
    # compute time only (each worker times its own search; start-up and loading excluded)
    res["numpy_6proc_1thread_stars_per_s"] = 6 * 400 / max(secs)
    print(json.dumps(res, indent=1), flush=True)
    (OUT / "bench_speed.json").write_text(json.dumps(res, indent=1))


def stats():
    import search as s
    from forward import m1_from_abs_g
    from inject import draw_companions, fit5, inject_dark, null_permute, null_white
    from search import jitter_for_unit_chi2

    rng = np.random.default_rng(20261204)
    gpu = s.Backend("torch", "cuda", "float32")
    grid = s.make_grid(**GRID)
    ps = load_packed_files()
    real, nw, npm, floors, plx = [], [], [], [], []
    for p in ps:  # floor measured per file, as a bulk run would
        from pipeline import floor_by_mag

        fl = floor_by_mag(p, jitter_for_unit_chi2(p, backend=gpu))
        floors.append(fl)
        real.append(run(p, grid, gpu, floor=fl))
        nw.append(run(null_white(p, fl, rng), grid, gpu, floor=fl))
        npm.append(run(null_permute(p, fl, rng), grid, gpu, floor=fl))
        plx.append(fit5(p, fl)[1])
        print("file done", len(p), flush=True)
    real, nw, npm = (pd.concat(x, ignore_index=True) for x in (real, nw, npm))
    floor, plx = np.concatenate(floors), np.concatenate(plx)
    P = concat(ps)
    out = {"n_stars": len(real), "files": len(ps)}
    qs = [0.5, 0.9, 0.99, 0.999, 0.9999]
    for name, d in (("real", real), ("null_white", nw), ("null_permute", npm)):
        for col in ("F", "D"):
            out[f"{col}_quantiles_{name}"] = dict(zip(map(str, qs),
                                                      np.quantile(d[col], qs).tolist(), strict=True))  # fmt: skip
            out[f"{col}_max_{name}"] = float(d[col].max())
    thr = {
        "fap_1e-3_permute": float(np.quantile(npm.D, 0.999)),
        "fap_1e-4_permute": float(np.quantile(npm.D, 0.9999)),
        "max_of_both_nulls": float(max(npm.D.max(), nw.D.max())),
    }
    thr["adopted"] = 1.5 * thr["max_of_both_nulls"]  # margin: a full-sky run has ~10^4x more stars
    out["thresholds"] = thr
    for k, v in thr.items():
        out[f"frac_real_above_{k}"] = float(np.mean(real.D > v))
        out[f"n_null_above_{k}"] = int((npm.D > v).sum() + (nw.D > v).sum())
    print(json.dumps(out, indent=1), flush=True)
    # injections into ordinary-looking real stars with a usable parallax, main-sequence-ish
    absg = P.g_mag + 5 * np.log10(np.clip(plx, 1e-3, None) / 100)
    host = np.flatnonzero((real.D < real.D.median()) & (plx > 0.1) & (absg > 2.5)
                          & np.isfinite(P.g_mag))  # fmt: skip
    out["n_hosts"] = len(host)
    H = P.subset(host)
    m1 = m1_from_abs_g(absg[host])
    inj_rows = []
    for label, m2r in (("3-30", (3.0, 30.0)), ("1-3", (1.0, 3.0))):
        comp = draw_companions(len(H), rng, m2=m2r)
        Hi, a0 = inject_dark(H, m1, plx[host], comp)
        r = run(Hi, grid, gpu, floor=floor[host])
        inj_rows.append(pd.DataFrame({"set": label, "source_id": H.source_id, "g_mag": H.g_mag,
                                      "plx": plx[host], "m1": m1, "a0_inj": a0, **comp,
                                      "F": r.F.to_numpy(), "D": r.D.to_numpy(),
                                      "P_found": r.period.to_numpy(),
                                      "dchi2": r.dchi2.to_numpy()}))  # fmt: skip
    inj = pd.concat(inj_rows, ignore_index=True)
    inj.to_parquet(OUT / "injections.parquet", index=False)
    real.to_parquet(OUT / "real_stats.parquet", index=False)
    span = 1700.0
    inj["det"] = inj.D > thr["adopted"]
    inj["det_fap1e-4"] = inj.D > thr["fap_1e-4_permute"]
    Pd = inj.p_yr * 365.25
    inj["p_ok"] = np.where(Pd < 0.8 * span, np.abs(inj.P_found / Pd - 1) < 0.2,
                           inj.P_found > 0.6 * span)  # fmt: skip
    eff = {}
    for label, g in inj.groupby("set"):
        for lo, hi in ((1, 2), (2, 3), (3, 4.6), (4.6, 7), (7, 10)):
            m = (g.p_yr >= lo) & (g.p_yr < hi)
            eff[f"{label} Msun, P {lo}-{hi} yr"] = {"n": int(m.sum()),
                                                    "detected": float(g.det[m].mean()),
                                                    "detected_at_fap1e-4": float(g["det_fap1e-4"][m].mean()),
                                                    "detected_and_period_ok": float((g.det & g.p_ok)[m].mean()),
                                                    "median_a0_mas": float(g.a0_inj[m].median())}  # fmt: skip
        for lo, hi in ((0, 1), (1, 2), (2, 4), (4, 100)):
            dist = 1 / g.plx
            m = (dist >= lo) & (dist < hi)
            eff[f"{label} Msun, distance {lo}-{hi} kpc"] = {"n": int(m.sum()),
                                                           "detected": float(g.det[m].mean()),
                                                           "detected_at_fap1e-4": float(g["det_fap1e-4"][m].mean())}  # fmt: skip
    out["efficiency"] = eff
    print(json.dumps(out, indent=1), flush=True)
    (OUT / "bench_stats.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "speed":
        speed(cpu_only="--cpu-only" in sys.argv)
    elif sys.argv[1] == "stats":
        stats()
    elif sys.argv[1] == "cpu-worker":
        cpu_worker(sys.argv[2:])
