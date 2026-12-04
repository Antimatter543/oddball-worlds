"""What the search finds on real stars: overlap with DR4's own solutions and naive masses.

Reads ``real_stats.parquet`` (``bench.py stats``) and the packed stars. For every real star above
the adopted threshold: is it already a DR4 orbit / acceleration solution; its orbit at the best
(P, e, T) with a0 and parallax from the 9-parameter fit; m1 from absolute G (Mamajek dwarfs,
no extinction); the dark-companion mass m2. Flags the two failure modes that dominate the
heavy-companion tail: periods near Gaia scan-law / half-year aliases, and periods beyond twice
the data span (orbit degenerate with proper motion, a0 unconstrained).

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/epoch_search/real_detections.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "deepdive_099")]

import model as m
import numpy as np
import pandas as pd
import search as s
from bench import OUT, concat, load_packed_files
from forward import m1_from_abs_g, m2_dark_vec
from preselect import nss_orbit_ids

ALIASES = (75.4, 91.2, 100.0, 182.6)  # days: scan-law pile-ups (ns_search) and half a year
SPAN = 1700.0


def main():
    st = json.loads((OUT / "bench_stats.json").read_text())
    thr = st["thresholds"]["adopted"]
    r = pd.read_parquet(OUT / "real_stats.parquet")
    r["orb"] = np.isin(r.source_id, nss_orbit_ids())
    r["acc"] = np.isin(
        r.source_id, pd.read_parquet(OUT / "acc.parquet", columns=["source_id"]).source_id
    )
    r["det"] = r.D > thr
    out = {"threshold_D": thr, "n_stars": len(r), "with_dr4_orbit": int(r.orb.sum()),
           "with_dr4_acceleration": int(r.acc.sum())}  # fmt: skip
    for nm, mm in (("dr4_orbit", r.orb), ("dr4_acc_only", r.acc & ~r.orb),
                   ("no_dr4_solution", ~r.orb & ~r.acc)):  # fmt: skip
        out[f"detected_frac_{nm}"] = float(r.det[mm].mean())
        out[f"detected_n_{nm}"] = int((r.det & mm).sum())
    P = concat(load_packed_files())
    pos = {int(x): i for i, x in enumerate(P.source_id)}
    rows = []
    for x in r[r.det].itertuples():
        i = pos[int(x.source_id)]
        q5, ti, _, _ = s.fit_at(P, i, x.period, x.ecc, x.tp, x.floor)
        a0, plx = float(m.campbell(*ti)[0]), float(q5[2])
        absg = x.g_mag + 5 * np.log10(max(plx, 1e-3) / 100)
        m1 = float(m1_from_abs_g(absg))
        fm = (a0 / plx) ** 3 / (x.period / 365.25) ** 2 if plx > 0 else np.nan
        rows.append({"source_id": x.source_id, "orb": x.orb, "acc": x.acc, "g_mag": x.g_mag,
                     "P": x.period, "ecc": x.ecc, "a0": a0, "plx": plx, "abs_g": absg, "m1": m1,
                     "m2": float(m2_dark_vec(fm, m1)), "D": x.D})  # fmt: skip
    d = pd.DataFrame(rows)
    d["alias"] = np.any([np.abs(d.P / a - 1) < 0.03 for a in ALIASES], 0)
    d["p_unconstrained"] = d.P > 2 * SPAN
    d["giant_or_bad_m1"] = (d.abs_g < 2.5) | (d.m1 <= 0.081)
    d["clean"] = ~d.alias & ~d.p_unconstrained & ~d.giant_or_bad_m1 & (d.plx > 0)
    for nm, mm in (("dr4_orbit", d.orb), ("dr4_acc_only", d.acc & ~d.orb),
                   ("no_dr4_solution", ~d.orb & ~d.acc)):  # fmt: skip
        g = d[mm]
        out[f"{nm}: m2>3 (naive)"] = int((g.m2 > 3).sum())
        out[f"{nm}: m2>3 & alias period"] = int(((g.m2 > 3) & g.alias).sum())
        out[f"{nm}: m2>3 & P>2 span"] = int(((g.m2 > 3) & g.p_unconstrained).sum())
        out[f"{nm}: m2>3 & giant/bad m1"] = int(((g.m2 > 3) & g.giant_or_bad_m1).sum())
        out[f"{nm}: m2>3 & clean"] = int(((g.m2 > 3) & g.clean).sum())
        out[f"{nm}: m2>1.4 & clean"] = int(((g.m2 > 1.4) & g.clean).sum())
    d.to_parquet(OUT / "real_detections.parquet", index=False)
    (OUT / "real_detections.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    print(d[~d.orb & ~d.acc & (d.m2 > 1.4) & d.clean].round(3).to_string())


if __name__ == "__main__":
    main()
