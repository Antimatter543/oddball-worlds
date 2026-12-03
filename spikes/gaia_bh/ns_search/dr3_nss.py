"""Did Gaia DR3 already have an orbit for these sources? (``gaiadr3.nss_two_body_orbit``)

Query: the AIP Gaia TAP mirror (https://gaia.aip.de/tap, anonymous async jobs; the ESA archive's
anonymous queue answered HTTP 429 and VizieR was down on 2026-12-03). Only source ids are sent.
For each DR3 solution: type, period, eccentricity, the photocentre semi-major axis a0 from the
Thiele-Innes constants (``deepdive_099/model.campbell``) and, for joint astrometric + RV
solutions, K1 from the C, H constants (a1 sin i = sqrt(C^2 + H^2) AU).

Output: ``outputs/gaia_bh/ns_search/dr3_nss_<set>.parquet`` (+ ``.json`` provenance).

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/dr3_nss.py [--set s5]
"""

from __future__ import annotations

import datetime as dt
import io
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "deepdive_099")]

import numpy as np
import pandas as pd
import requests
from common import OUT
from model import campbell

from oddball.common.http import ANON_USER_AGENT

TAP = "https://gaia.aip.de/tap/async"
OUTD = OUT / "ns_search"
AU_KM, DAY_S = 1.495978707e8, 86400.0


def query(adql: str, wait_s: float = 300.0) -> pd.DataFrame:
    h = {"User-Agent": ANON_USER_AGENT}
    r = requests.post(TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": adql,
                                 "FORMAT": "csv", "PHASE": "RUN"},
                      headers=h, timeout=60, allow_redirects=False)  # fmt: skip
    job = r.headers.get("Location")
    if r.status_code not in (200, 303) or not job:
        raise RuntimeError(f"AIP TAP: HTTP {r.status_code} {r.text[:200]}")
    t0 = time.time()
    while time.time() - t0 < wait_s:
        try:
            ph = requests.get(job + "/phase", headers=h, timeout=60).text.strip()
            if ph == "COMPLETED":
                res = requests.get(job + "/results/result", headers=h, timeout=180)
                res.raise_for_status()
                return pd.read_csv(io.StringIO(res.text))
        except requests.RequestException as e:  # a slow poll is not a failed job: poll again
            print(f"  poll: {type(e).__name__}", flush=True)
            ph = "?"
        if ph in ("ERROR", "ABORTED"):
            raise RuntimeError(f"AIP TAP job {ph}: {job}")
        time.sleep(3)
    raise RuntimeError(f"AIP TAP job timed out: {job}")


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="s5")
    a = ap.parse_args(argv)
    ids = pd.read_parquet(OUTD / f"stage2_vetted_{a.set}.parquet", columns=["source_id"]).source_id
    cols = ("source_id, nss_solution_type, period, period_error, eccentricity, parallax, "
            "a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes, c_thiele_innes, "
            "h_thiele_innes, significance, goodness_of_fit")  # fmt: skip
    q = f"SELECT {cols} FROM gaiadr3.nss_two_body_orbit WHERE source_id IN ({', '.join(map(str, ids))})"
    d = query(q)
    a0, *_ = campbell(d.a_thiele_innes, d.b_thiele_innes, d.f_thiele_innes, d.g_thiele_innes)
    d["dr3_a0_mas"] = a0
    a1sini_au = np.hypot(d.c_thiele_innes, d.h_thiele_innes)
    d["dr3_k1_kms"] = (2 * np.pi * a1sini_au * AU_KM / (d.period * DAY_S)
                       / np.sqrt(1 - d.eccentricity**2))  # fmt: skip
    d.to_parquet(OUTD / f"dr3_nss_{a.set}.parquet", index=False)
    prov = {"utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"), "service": TAP,
            "table": "gaiadr3.nss_two_body_orbit", "n_queried": len(ids), "n_rows": len(d),
            "n_sources_with_dr3_orbit": int(d.source_id.nunique())}  # fmt: skip
    (OUTD / f"dr3_nss_{a.set}.json").write_text(json.dumps(prov, indent=1))
    print(json.dumps(prov))
    pd.set_option("display.width", 200)
    print(d[["source_id", "nss_solution_type", "period", "eccentricity", "parallax", "dr3_a0_mas",
             "dr3_k1_kms", "significance"]].to_string())  # fmt: skip


if __name__ == "__main__":
    main()
