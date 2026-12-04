"""Joint fit of Gaia DR4 per-visit astrometry and Gaia epoch RVs (``jointfit.py``) per target.

For every stage-4 target with both per-visit astrometry (DataLink) and valid epoch RVs on disk:

* the astrometry is binned per transit (``deepdive_099/epochs.bin_transits``), keeping only the
  transits and CCDs the published astrometric solution used when there is one; RV-only (SB1)
  targets keep every transit (their NSS flags list RV transits only);
* RVs: valid epochs, error with a 0.5 km/s floor;
* start: the published orbit (Orbital / AstroSpectroSB1 for astrometric targets, SB1 for RV-only
  ones); fit (P, e, T_peri) with every linear part profiled out;
* outputs: the size ratio R = a1 plx / a0 (1 for a dark companion, > 1 when the companion adds
  light or the RV orbit is spurious, < 1 when the astrometric orbit is spurious), the
  parallax-free mass m2 from the RV orbit size and the inclination of the joint fit, the
  astrometric orbit's own delta chi2 (orbit vs 5-parameter single star), a scrambled-RV
  false-alarm rate (``scramble_null``) and an injection-recovery run at the fitted orbit
  (``inject``: dark companion, ratio 1).

Output: ``<data>/gaia_dr4/beyond/joint/<source_id>.json`` and ``joint.parquet``.

    ODDBALL_DATA=... OPENBLAS_NUM_THREADS=1 uv run python -I spikes/gaia_bh/beyond/joint_run.py
"""

from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import bcommon  # noqa: F401  (import path)
import epochs as ep
import jointfit as J
import model as m
import numpy as np
import pandas as pd
from bcommon import BEY, NS, SUB, bey
from common import GAIA_T0_JD
from epochs_fetch import votable_path

OUTD = BEY / "joint"
FLOOR = 0.5
ORBIT_FILES = ("NssTwoBodyOrbit.parquet", "NssTwoBodyOrbitSupp.parquet")


def orbit_rows(sid: int) -> pd.DataFrame:
    return pd.concat([pd.read_parquet(NS / f, filters=[("source_id", "=", sid)])
                      for f in ORBIT_FILES])  # fmt: skip


def rv_frame(sid: int) -> pd.DataFrame:
    for tag in ("beyond", "bh126", "ns_rv"):
        fp = SUB / f"RvsEpochParametersSingle__{tag}.parquet"
        if fp.exists():
            e = pd.read_parquet(fp, filters=[("source_id", "=", sid)])
            if len(e):
                e = e[e.rv_validity_flag.fillna(False).astype(bool) & e.radial_velocity.notna()]
                return pd.DataFrame({"t_jd": e.obs_time_rv.to_numpy(float) + GAIA_T0_JD,
                                     "v": e.radial_velocity.to_numpy(float),
                                     "sig": np.hypot(e.radial_velocity_error.to_numpy(float),
                                                     FLOOR)}).sort_values("t_jd")  # fmt: skip
    return pd.DataFrame(columns=["t_jd", "v", "sig"])


def ast_frame(sid: int, solution_type: str | None) -> pd.DataFrame:
    xml = votable_path(sid)
    if xml is None:
        return pd.DataFrame()
    ccd = ep.per_ccd(ep.read_votable(xml))
    fl = None
    if solution_type and solution_type != "SB1":
        f = pd.read_parquet(SUB / "NssEpochFlags__beyond.parquet",
                            filters=[("source_id", "=", sid)])  # fmt: skip
        f = f[f.solution_type == solution_type]
        fl = f if len(f) else None
    return ep.bin_transits(ccd, fl)


def ast_orbit_dchi2(ast: pd.DataFrame, x) -> float:
    """chi2(5 parameters) - chi2(5 parameters + orbit at the fitted P, e, T_peri)."""
    sig = ast.sig.to_numpy()
    a5 = m.basis_5p(ast.t_jd, ast.psi.to_numpy(), ast.fw) / sig[:, None]
    b = ast.w.to_numpy() / sig
    r5 = b - a5 @ np.linalg.lstsq(a5, b, rcond=None)[0]
    orb = m.basis_orbit(ast.t_jd.to_numpy(), ast.psi.to_numpy(), x[0], x[1], x[2]) / sig[:, None]
    a = np.column_stack([a5, orb])
    r = b - a @ np.linalg.lstsq(a, b, rcond=None)[0]
    return float(r5 @ r5 - r @ r)


def run_one(args) -> dict:
    sid, label, m1, m1_lo, m1_hi, n_null, n_inj = args
    o = orbit_rows(sid)
    types = list(o.solution_type)
    pick = next((t for t in ("AstroSpectroSB1", "Orbital", "SB1") if t in types), None)
    out = {"source_id": sid, "label": label, "solution_used": pick, "solution_types": types}
    if pick is None:
        return out | {"status": "no usable orbit"}
    row = o[o.solution_type == pick].iloc[0]
    ast, rv = ast_frame(sid, pick), rv_frame(sid)
    out.update(n_ast=len(ast), n_rv=len(rv))
    if len(ast) < 20 or len(rv) < 8:
        return out | {"status": f"not enough epochs (astrometry {len(ast)}, RV {len(rv)})"}
    p0, e0, tp0 = float(row.period), float(np.clip(row.eccentricity, 0, 0.9)), float(row.t_periastron)
    try:
        f = J.fit(ast, rv, p0, e0, tp0, p_bounds=(0.8 * p0, 1.25 * p0))
        s = J.summarise(ast, rv, f, m1, m1_lo, m1_hi)
    except Exception as e:  # noqa: BLE001
        return out | {"status": f"fit failed: {e!r}"[:200]}
    out.update(status="ok", p0=p0, e0=e0, **{k: v for k, v in s.items() if k != "best"},
               best=s["best"], ast_orbit_dchi2=ast_orbit_dchi2(ast, f["x"]))  # fmt: skip
    out["null"] = J.scramble_null(ast, rv, f["x"], n=n_null)
    theta, _, _ = J.covariance(ast, rv, f)
    if n_inj:
        # inject the fitted system when it already looks dark; otherwise the dark-companion
        # version of its RV orbit (would a dark companion have been seen and agreed?)
        r50 = s["ratio_p16_50_84"][1]
        dark = 0.7 <= r50 <= 1.4
        out["inject_theta"] = "fitted" if dark else "dark version of the RV orbit (i = 60 deg)"
        th_inj = theta if dark else J.dark_theta(theta)
        try:
            out["inject"] = J.inject(ast, rv, th_inj, m1, m1_lo, m1_hi, n=n_inj)
        except Exception as e:  # noqa: BLE001
            out["inject"] = {"error": repr(e)[:200]}
    OUTD.mkdir(parents=True, exist_ok=True)
    (OUTD / f"{sid}.json").write_text(json.dumps(out, indent=1, default=float))
    return out


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--null", type=int, default=1000)
    ap.add_argument("--inject", type=int, default=30)
    ap.add_argument("--only", type=int, nargs="*")
    a = ap.parse_args(argv)
    t = pd.read_parquet(bey("stage4_targets.parquet"))
    t = t[t.want_astrometry & t.want_rv]
    if a.only:
        t = t[t.source_id.isin(a.only)]
    f = pd.read_parquet(bey("funnel.parquet")).set_index("source_id")
    jobs = []
    for r in t.itertuples():
        x = f.loc[r.source_id]
        m1 = float(x.m1) if np.isfinite(x.m1) else 1.0
        lo = float(x.m1_lower) if np.isfinite(x.m1_lower) else 0.8 * m1
        hi = float(x.m1_upper) if np.isfinite(x.m1_upper) else 1.2 * m1
        jobs.append((int(r.source_id), r.label, m1, lo, hi, a.null, a.inject))
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = list(ex.map(run_one, jobs))
    flat = []
    for r in res:
        d = {k: v for k, v in r.items() if not isinstance(v, (dict, list))}
        for k in ("ratio_p16_50_84", "m2_rv_p16_50_84", "m2_ast_p16_50_84"):
            if k in r:
                d[k.replace("_p16_50_84", "_p16")], d[k.replace("_p16_50_84", "_p50")], \
                    d[k.replace("_p16_50_84", "_p84")] = r[k]  # fmt: skip
        if "null" in r:
            d.update(null_far=r["null"]["far"], null_agrees=r["null"]["observed"]["agrees"],
                     rv_dchi2=r["null"]["observed"]["dchi2"])  # fmt: skip
        if "inject" in r and "coverage_16_84" in r["inject"]:
            d["inject_coverage_m2"] = r["inject"]["coverage_16_84"]
            d["inject_frac_agree"] = r["inject"]["frac_agree"]
        if "best" in r:
            d.update(P_fit=r["best"]["P"], e_fit=r["best"]["e"], inc_fit=r["best"]["inc"],
                     a0_fit=r["best"]["a0"], plx_fit=r["best"]["plx"])  # fmt: skip
        d["solution_types"] = ",".join(r.get("solution_types", []))
        flat.append(d)
    out = pd.DataFrame(flat)
    out.to_parquet(bey("joint.parquet"), index=False)
    pd.set_option("display.width", 250)
    cols = ["source_id", "label", "solution_used", "n_ast", "n_rv", "P_fit", "ratio_p16",
            "ratio_p50", "ratio_p84", "m2_rv_p50", "ast_orbit_dchi2", "rv_dchi2", "null_far",
            "null_agrees", "inject_coverage_m2", "inject_frac_agree", "status"]  # fmt: skip
    print(out[[c for c in cols if c in out]].round(3).to_string())


if __name__ == "__main__":
    main()
