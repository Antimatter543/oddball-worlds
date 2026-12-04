"""Check the batched search against catalogued DR4 orbits and the existing ``ns_search/refit.py``.

Uses the 20 sources whose per-visit astrometry is already on disk (``ns_search/epochs``; no new
downloads). For each, two inputs:

* **nss**: transits binned exactly as DR4's orbit fit used them (``nss_epoch_flags``), errors
  with the published ``astrometric_jitter`` (and TUWE scaling) folded in, as ``refit.py`` does;
* **bulk**: the path a bulk run would take, which has no NSS flags: CCDs that AGIS used, binned
  by ``golden.bin_transits_arrays``, jitter estimated from the data (the extra error that makes
  the best orbit fit's reduced chi2 equal 1).

Each is searched by ``search.search`` (grid), the best grid point refined with the same
non-linear least squares ``refit.py`` uses (``model.refine``), and compared with the published
orbit and with ``refit.search`` run on the nss input. Companion mass: dark-companion mass from
(a0, parallax, P) with DR4's m1, compared with DR4's ``nss_masses`` m2 interval.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/epoch_search/validate.py
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
NS = HERE.parent / "ns_search"
sys.path[:0] = [str(HERE), str(NS), str(HERE.parent), str(HERE.parent / "deepdive_099")]

import epochs as ep
import model as m
import numpy as np
import pandas as pd
import refit
import search as s
from amrf import m2_dark
from common import DR4, SUB
from epochs_fetch import votable_path
from golden import T_REF_JD, bin_transits_arrays, from_votable, pack, table_to_arrays

OUT = DR4 / "epoch_probe"


def packed_from_frame(b: pd.DataFrame, sid: int):
    d = {"source_id": np.full(len(b), sid), "t": b.t_jd.to_numpy() - T_REF_JD,
         "w": b.w.to_numpy(), "sig": b.sig.to_numpy(), "psi": b.psi.to_numpy(),
         "fw": b.fw.to_numpy(), "n_ccd": b.n_ccd.to_numpy(), "g_mag": np.full(len(b), np.nan)}  # fmt: skip
    return pack(d, min_transits=10)


def frame_from_packed(p, i=0, jitter=0.0) -> pd.DataFrame:
    n = p.wt[i] > 0
    return pd.DataFrame({"t_jd": p.t[i][n] + T_REF_JD, "w": p.w[i][n],
                         "sig": np.hypot(p.sig[i][n], jitter), "psi": p.psi[i][n],
                         "fw": p.fw[i][n]})  # fmt: skip


def refine_best(p, res, grid, jitter):
    """Refine the 3 deepest periodogram peaks (frequency bins) with model.refine; keep the best."""
    d = frame_from_packed(p, 0, jitter)
    pg = res["periodogram"][0]
    order = np.argsort(pg)[::-1]
    picks = []
    for k in order:  # distinct peaks: local maxima of the per-frequency curve
        if (k == 0 or pg[k] >= pg[k - 1]) and (k == len(pg) - 1 or pg[k] >= pg[k + 1]):
            picks.append(k)
        if len(picks) == 3:
            break
    best = None
    df = grid.freqs[1] - grid.freqs[0]
    for k in picks:
        sel = np.flatnonzero(grid.freq_index == k)
        j = sel[np.argmax([s.dchi2_direct(p, 0, grid.period[i], grid.ecc[i], grid.tp[i], jitter)
                           for i in sel])]  # fmt: skip
        f0 = grid.freqs[k]
        lo, hi = 1 / (f0 + 2 * df), 1 / max(f0 - 2 * df, 0.5 * grid.freqs[0])
        r = m.refine(d, grid.period[j], grid.ecc[j], grid.tp[j], bounds_p=(lo, hi))
        if best is None or r["chi2"] < best["chi2"]:
            best = r
    a0, _om, _Om, inc = m.campbell(*best["ti"])
    return {"period": float(best["period"]), "ecc": float(best["ecc"]), "a0": float(a0),
            "inc": float(inc), "parallax": float(best["p5"][2]), "chi2": float(best["chi2"])}  # fmt: skip


def jitter_at_orbit(p, period, e, tp, n_par=12):
    """Extra error (mas) that makes this orbit's fit reduced chi2 = 1 (0 if already <= 1)."""
    dof = int(p.n[0]) - n_par
    lo, hi = 0.0, 20.0
    if s.fit_at(p, 0, period, e, tp, 0.0)[3] <= dof:
        return 0.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if s.fit_at(p, 0, period, e, tp, mid)[3] > dof else (lo, mid)
    return 0.5 * (lo + hi)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    flags = pd.read_parquet(SUB / "NssEpochFlags__ns_refit.parquet")
    ids = sorted(flags.source_id.unique())
    nss = DR4 / "ns_search"
    masses = pd.concat([pd.read_parquet(nss / f, filters=[("source_id", "in", ids)])
                        for f in ("NssMasses.parquet", "NssMassesSupp.parquet")])  # fmt: skip
    grid = s.make_grid(span_days=1900, p_min=20, p_max=4000)
    # DR4 tentative_parallax_bias where a cached gaia_source row has it (ns_search subsets)
    bias = {}
    for f in sorted(SUB.glob("GaiaSource__*.parquet")):
        g = pd.read_parquet(f)
        if "tentative_parallax_bias" in g:
            bias.update(dict(zip(g.source_id.astype(int), g.tentative_parallax_bias, strict=True)))
    rows = []
    for sid in ids:
        xml = votable_path(int(sid))
        if xml is None:
            continue
        st = flags[flags.source_id == sid].solution_type.iloc[0]
        tr = ep.read_votable(xml)
        fl = flags[(flags.source_id == sid) & (flags.solution_type == st)]
        row = refit.orbit_row(int(sid), st)
        jit = float(row.astrometric_jitter) if np.isfinite(row.astrometric_jitter) else 0.0
        scale = float(row.tuwe) if bool(row.tuwe_uncertainty_rescaled) else 1.0
        bA = ep.bin_transits(ep.per_ccd(tr), fl)
        bA = bA.assign(sig=np.hypot(bA.sig * scale, jit))
        pA = packed_from_frame(bA, int(sid))
        pB = pack(bin_transits_arrays(table_to_arrays(from_votable(tr))), min_transits=10)
        mm = masses[masses.source_id == sid].iloc[0]
        out = {"source_id": int(sid), "solution_type": st, "P_pub": float(row.period),
               "P_err": float(row.period_error), "e_pub": float(row.eccentricity),
               "a0_pub": float(row.semi_major_axis), "a0_err": float(row.semi_major_axis_error),
               "plx_pub": float(row.parallax), "m1": float(mm.m1), "m2_pub": float(mm.m2),
               "m2_lo": float(mm.m2_lower), "m2_hi": float(mm.m2_upper),
               "n_nss": len(bA), "n_bulk": int(pB.n[0]),
               "plx_bias": float(bias.get(int(sid), np.nan))}  # fmt: skip
        fm_pub = (row.semi_major_axis / row.parallax) ** 3 / (row.period / 365.25) ** 2
        out["m2_from_pub_orbit"] = float(m2_dark(fm_pub, mm.m1))  # same formula, DR4's orbit
        for tag, p, j in (("nss", pA, 0.0), ("bulk", pB, None)):
            t0 = time.time()
            if j is None:  # bulk: search without jitter, fix jitter at the best orbit, clip
                r0 = s.search(p, grid, 0.0)
                j = jitter_at_orbit(p, r0["period"][0], r0["ecc"][0], r0["tp"][0])
                p, nclip = s.clip_to_orbit(p, r0, j, 5.0)
                if nclip[0]:
                    r0 = s.search(p, grid, j)
                    j = jitter_at_orbit(p, r0["period"][0], r0["ecc"][0], r0["tp"][0])
                out["bulk_n_clipped"] = int(nclip[0])
            r = s.search(p, grid, j)
            rb = refine_best(p, r, grid, j)
            fm = (rb["a0"] / rb["parallax"]) ** 3 / (rb["period"] / 365.25) ** 2
            out.update({f"{tag}_{k}": v for k, v in rb.items()})
            out[f"{tag}_jitter"] = j
            out[f"{tag}_grid_P"] = float(r["period"][0])
            out[f"{tag}_dchi2"] = float(r["dchi2"][0])
            out[f"{tag}_m2"] = float(m2_dark(fm, mm.m1)) if fm > 0 else np.nan
            b0 = out["plx_bias"]
            if np.isfinite(b0):  # same, with the parallax corrected by DR4's bias estimate
                fmb = (rb["a0"] / (rb["parallax"] - b0)) ** 3 / (rb["period"] / 365.25) ** 2
                out[f"{tag}_m2_biascorr"] = float(m2_dark(fmb, mm.m1)) if fmb > 0 else np.nan
            out[f"{tag}_seconds"] = time.time() - t0
        t0 = time.time()
        rr, _, _ = refit.search(bA, refit.COARSE)
        out.update(refit_P=float(rr["period"]), refit_a0=float(rr["a0"]),
                   refit_seconds=time.time() - t0)  # fmt: skip
        for tag in ("nss", "bulk"):
            out[f"{tag}_P_dev_sigma"] = (out[f"{tag}_period"] - out["P_pub"]) / out["P_err"]
            out[f"{tag}_P_match_5pct"] = bool(abs(out[f"{tag}_period"] / out["P_pub"] - 1) < 0.05)
            out[f"{tag}_m2_in_pub_interval"] = bool(
                out["m2_lo"] <= out[f"{tag}_m2"] <= out["m2_hi"]
            )
            mb = out.get(f"{tag}_m2_biascorr", np.nan)
            out[f"{tag}_m2bc_in_pub_interval"] = bool(out["m2_lo"] <= mb <= out["m2_hi"])
            out[f"{tag}_m2_rel_to_pub_orbit"] = out[f"{tag}_m2"] / out["m2_from_pub_orbit"] - 1
        print(json.dumps(out, default=float), flush=True)
        rows.append(out)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "validate.csv", index=False)
    cols = [
        "source_id",
        "P_pub",
        "nss_period",
        "bulk_period",
        "refit_P",
        "a0_pub",
        "nss_a0",
        "bulk_a0",
        "m2_pub",
        "m2_lo",
        "m2_hi",
        "m2_from_pub_orbit",
        "nss_m2",
        "bulk_m2",
        "nss_m2_biascorr",
        "bulk_m2_biascorr",
        "bulk_jitter",
        "bulk_n_clipped",
    ]
    print(df[cols].round(3).to_string())
    print(
        "period within 5%: nss",
        df.nss_P_match_5pct.sum(),
        "bulk",
        df.bulk_P_match_5pct.sum(),
        "of",
        len(df),
    )
    print(
        "m2 inside DR4 16-84% interval: nss",
        df.nss_m2_in_pub_interval.sum(),
        "bulk",
        df.bulk_m2_in_pub_interval.sum(),
        "| with bias-corrected parallax (",
        int(np.isfinite(df.plx_bias).sum()),
        "have a bias): nss",
        df.nss_m2bc_in_pub_interval.sum(),
        "bulk",
        df.bulk_m2bc_in_pub_interval.sum(),
    )
    ok = df.bulk_P_match_5pct & df.nss_P_match_5pct
    print(
        "m2 / m2(same formula, DR4 orbit) - 1 where periods match: nss median",
        df.nss_m2_rel_to_pub_orbit[ok].median(),
        "max |.|",
        df.nss_m2_rel_to_pub_orbit[ok].abs().max(),
        "bulk median",
        df.bulk_m2_rel_to_pub_orbit[ok].median(),
        "max |.|",
        df.bulk_m2_rel_to_pub_orbit[ok].abs().max(),
    )


if __name__ == "__main__":
    main()
