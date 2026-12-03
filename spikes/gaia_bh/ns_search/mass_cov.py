"""Dark-companion masses for the refit sources, three ways, so the numbers can be compared.

Why this exists (verification, 2026-12-04). The first write-up quoted two mass ranges per source
that did not agree (e.g. 4483329000943305344: 1.86-2.27-2.77 from the catalogue, 1.96-2.35-2.86
from the refit bootstrap). The two methods differ in three ways:

  * ``catalogue`` (``select_dark.mc_masses``): a0, parallax and P drawn *independently* from
    Gaussians with DR4's published values and errors. DR4's orbit table publishes no correlations
    for these columns, so the a0-parallax correlation is ignored.
  * ``bootstrap`` (``refit.py``): transits resampled with replacement and the whole orbit refitted
    each time. It keeps correlations, but its centre is biased: a0 is a positive quantity, so
    noise pushes resampled a0 values up, and a few resamples land on very eccentric, large-a0
    orbits. Its spread also reflects the jitter-inflated errors used in every refit search.
  * ``covariance`` (this module): the linearised covariance of all 12 orbit parameters
    (5 astrometric + 4 Thiele-Innes + P, e, T_peri) at DR4's published solution, from the
    per-transit data. Draws from that multivariate Gaussian keep every correlation and are centred
    on the published orbit. The error model is chosen so that the linearised errors match DR4's
    published ``semi_major_axis_error`` / ``parallax_error`` (checked and printed per source).

All three use the same m1 (DR4 ``nss_masses``, split-normal between m1_lower and m1_upper), the
same per-source ``tentative_parallax_bias`` and the same 7 uas parallax systematic.

The ``covariance`` numbers are the ones quoted as the primary mass in the write-up and the CSV
(``m2cov_*`` columns); the other two are kept as checks.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/mass_cov.py [ids...]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "deepdive_099"))

import model as m
import numpy as np
import pandas as pd
from amrf import m2_dark
from common import OUT, SUB

OUTD = OUT / "ns_search"
PLX_SYS = 0.007
DEFAULT_BIAS = -0.058


def design(b: pd.DataFrame, period: float, e: float, tp: float) -> np.ndarray:
    t, psi = b.t_jd.to_numpy(), b.psi.to_numpy()
    return np.column_stack([m.basis_5p(t, psi, b.fw.to_numpy()),
                            m.basis_orbit(t, psi, period, e, tp)])  # fmt: skip


def jacobian(b: pd.DataFrame, theta: np.ndarray) -> np.ndarray:
    """d(model w)/d(theta) for theta = (da, dd, plx, pmra, pmdec, A, B, F, G, P, e, T_peri).
    Linear part analytic (the design matrix), (P, e, T_peri) by central differences."""
    lin, (period, e, tp) = theta[:9], theta[9:]
    a = design(b, period, e, tp)
    cols = [a]
    for k, h in enumerate((period * 1e-6, 1e-6, period * 1e-6)):
        up, dn = np.array([period, e, tp]), np.array([period, e, tp])
        up[k] += h
        dn[k] -= h
        cols.append(((design(b, *up) - design(b, *dn)) @ lin / (2 * h))[:, None])
    return np.column_stack(cols)


def covariance(b: pd.DataFrame, theta: np.ndarray, sig: np.ndarray) -> np.ndarray:
    j = jacobian(b, theta) / sig[:, None]
    return np.linalg.inv(j.T @ j)


def split_normal(rng, mid, lo, hi, n):
    z = rng.standard_normal(n)
    return np.maximum(mid + np.where(z < 0, z * (mid - lo), z * (hi - mid)), 0.05)


def a0_error_from_cov(theta: np.ndarray, cov: np.ndarray) -> float:
    """Delta-method error of a0 = campbell(A, B, F, G)[0]."""
    ti = theta[5:9]
    g = np.zeros(len(theta))
    for k in range(4):
        h = 1e-6 * max(abs(ti[k]), 1e-3)
        up, dn = ti.copy(), ti.copy()
        up[k] += h
        dn[k] -= h
        g[5 + k] = (m.campbell(*up)[0] - m.campbell(*dn)[0]) / (2 * h)
    return float(np.sqrt(g @ cov @ g))


def masses_for(sid: int, solution_type: str = "Orbital", n: int = 20000, seed: int = 20261204):
    import refit as rf

    tr, _, _, b, row = rf.load(sid, solution_type)
    p5, ti = m.published_params(row, tr.ra0.iloc[0], tr.dec0.iloc[0])
    theta = np.concatenate([p5, ti, [row.period, row.eccentricity, row.t_periastron]])
    jit = float(row.astrometric_jitter) if np.isfinite(row.astrometric_jitter) else 0.0
    scale = float(row.tuwe) if bool(row.tuwe_uncertainty_rescaled) else 1.0
    out = {"source_id": sid, "solution_type": solution_type}
    covs = {}
    for name, sig in (("formal", b.sig.to_numpy()),
                      ("jitter", np.hypot(b.sig.to_numpy() * scale, jit))):  # fmt: skip
        c = covariance(b, theta, sig)
        covs[name] = c
        out[f"{name}_a0_err"] = a0_error_from_cov(theta, c)
        out[f"{name}_plx_err"] = float(np.sqrt(c[2, 2]))
        out[f"{name}_P_err"] = float(np.sqrt(c[9, 9]))
    out["pub_a0_err"] = float(row.semi_major_axis_error)
    out["pub_plx_err"] = float(row.parallax_error)
    out["pub_P_err"] = float(row.period_error)
    # pick the error model whose linearised errors are closest to the published ones
    score = {k: abs(np.log(out[f"{k}_a0_err"] / out["pub_a0_err"]))
             + abs(np.log(out[f"{k}_plx_err"] / out["pub_plx_err"])) for k in covs}  # fmt: skip
    use = min(score, key=score.get)
    out["error_model"] = use
    cov = covs[use]
    sd = np.sqrt(np.diag(cov))
    corr = cov / np.outer(sd, sd)
    # correlation of a0 with parallax, by sampling (a0 is non-linear in A, B, F, G)
    rng = np.random.default_rng(seed + sid % 100000)
    draws = rng.multivariate_normal(theta, cov, size=n, method="eigh")
    a0 = m.campbell(*draws[:, 5:9].T)[0]
    plx_raw = draws[:, 2]
    out["corr_a0_plx"] = float(np.corrcoef(a0, plx_raw)[0, 1])
    out["corr_P_plx"] = float(corr[9, 2])
    bias = DEFAULT_BIAS
    gs = pd.read_parquet(SUB / "GaiaSource__ns_s5.parquet")
    v = gs.loc[gs.source_id == sid, "tentative_parallax_bias"]
    if len(v) and np.isfinite(v.iloc[0]):
        bias = float(v.iloc[0])
    out["plx_bias"] = bias
    mm = pd.concat([pd.read_parquet(rf.NS / f, filters=[("source_id", "=", sid)])
                    for f in ("NssMasses.parquet", "NssMassesSupp.parquet")]).iloc[0]  # fmt: skip
    m1 = split_normal(rng, mm.m1, mm.m1_lower, mm.m1_upper, n)
    plx = plx_raw - bias + rng.normal(0, PLX_SYS, n)
    per = draws[:, 9]
    ok = (plx > 0) & (per > 0)
    fm = (a0[ok] / plx[ok]) ** 3 / (per[ok] / 365.25) ** 2
    m2 = m2_dark(fm, m1[ok])
    q = np.percentile(m2, [2.3, 16, 50, 84, 97.7])
    out.update({"m2cov_p02": q[0], "m2cov_p16": q[1], "m2cov_p50": q[2], "m2cov_p84": q[3],
                "m2cov_p98": q[4], "m2cov_frac_lt_1p4": float(np.mean(m2 < 1.4)),
                "m2cov_frac_lt_1p35": float(np.mean(m2 < 1.35)), "m1": float(mm.m1)})  # fmt: skip
    # the same draws with m1 fixed: how much of the spread is the visible star's mass
    m2_fix = m2_dark(fm, np.full(ok.sum(), mm.m1))
    out["m2cov_m1fixed_p16_50_84"] = np.percentile(m2_fix, [16, 50, 84]).tolist()
    # the same, ignoring the a0-parallax correlation (shuffle parallax draws): the catalogue MC
    plx_sh = rng.permutation(plx[ok])
    fm_sh = (a0[ok] / plx_sh) ** 3 / (per[ok] / 365.25) ** 2
    out["m2cov_nocorr_p16_50_84"] = np.percentile(m2_dark(fm_sh, m1[ok]), [16, 50, 84]).tolist()
    # point value at the published orbit
    fm0 = (row.semi_major_axis / (row.parallax - bias)) ** 3 / (row.period / 365.25) ** 2
    out["m2_point"] = float(m2_dark(fm0, mm.m1))
    return out


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("ids", nargs="*", type=int)
    a = ap.parse_args(argv)
    st = pd.read_parquet(OUTD / "stage2_vetted_s5.parquet",
                         columns=["source_id", "solution_type", "in_bh_table"])  # fmt: skip
    cand = set(st.source_id[~st.in_bh_table])
    st = dict(zip(st.source_id, st.solution_type, strict=True))
    # default: every refit shortlist source (control refits of BH-table rows are left out)
    ids = a.ids or sorted(int(p.stem) for p in (OUTD / "refit").glob("*.json")
                          if p.stem.isdigit() and int(p.stem) in cand)  # fmt: skip
    rows = [masses_for(s, st.get(s, "Orbital")) for s in ids]
    d = pd.DataFrame(rows)
    d.to_parquet(OUTD / "mass_cov.parquet", index=False)
    (OUTD / "mass_cov.json").write_text(json.dumps(rows, indent=1, default=float))
    pd.set_option("display.width", 250)
    print(d[["source_id", "error_model", "formal_a0_err", "jitter_a0_err", "pub_a0_err",
             "formal_plx_err", "jitter_plx_err", "pub_plx_err", "corr_a0_plx", "m2_point",
             "m2cov_p16", "m2cov_p50", "m2cov_p84", "m2cov_frac_lt_1p4"]].to_string())  # fmt: skip


if __name__ == "__main__":
    main()
