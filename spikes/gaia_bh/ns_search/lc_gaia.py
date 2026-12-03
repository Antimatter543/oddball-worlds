"""Gaia DR4 G-band epoch photometry for the refit shortlist: is anything else going on?

At the orbital periods of the shortlist (250-1800 d) a dark companion predicts *no* photometric
signal, and Gaia's ~5.5-yr span covers only 1-7 cycles, so the orbital-period test is mostly not
testable (``periodogram.orbital_test`` needs 3 cycles). What the light curve can still show is a
sign of a *hidden inner binary* (the triple loophole): eclipses (one-sided faint tail, dips) or a
short-period signal (ellipsoidal / spots on a tidally spun-up star). Also reported: robust scatter
against the median flux error, so "VARIABLE" in gaia_source can be read as large or small.

Fetch as in ``lightcurves/fetch_gaia_epoch.py`` (``bucket.read_sources``, ~29 MB per source).
Output: ``<data>/gaia_dr4/ns_search/lc_gaia/<source_id>.parquet`` and
``outputs/gaia_bh/ns_search/lc_gaia.json``.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/lc_gaia.py <id> [<id> ...]
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent / "lightcurves")]

import numpy as np
import pandas as pd
from bucket import BYTES, HOST, read_sources
from common import DR4, OUT
from periodogram import (
    clean,
    dedupe,
    dip_test,
    faint_tail,
    freq_grid,
    lomb_scargle,
    orbital_test,  # fmt: skip
    robust_std,
    top_peaks,
)

PRODUCT = "Photometry/EpochPhotometry"
COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error"]
LC = DR4 / "ns_search" / "lc_gaia"
OUTD = OUT / "ns_search"


def fetch(ids):
    LC.mkdir(parents=True, exist_ok=True)
    todo = [s for s in ids if not (LC / f"{s}.parquet").exists()]
    status = {}
    if todo:
        b0 = BYTES["n"]
        try:
            df = read_sources(PRODUCT, todo, columns=COLS, log=print)
        except Exception as e:  # noqa: BLE001 - record and move on
            return {s: f"failed: {e!r}"[:200] for s in todo}
        print(f"fetched {(BYTES['n'] - b0) / 1e6:.0f} MB from {HOST}")
        for s in todo:
            sub = df[df.source_id == s] if len(df) else df
            if len(sub):
                sub.sort_values("g_obs_time").to_parquet(LC / f"{s}.parquet", index=False)
            status[s] = "covered" if len(sub) else "no rows in the region files"
    return status


def analyse(sid, period):
    f = LC / f"{sid}.parquet"
    if not f.exists():
        return None
    d = pd.read_parquet(f)
    ok = (d.g_flux > 0) & np.isfinite(d.g_obs_time)
    t = d.g_obs_time[ok].to_numpy() + 2455197.5  # Gaia TCB days from J2010.0 -> JD
    mag = -2.5 * np.log10(d.g_flux[ok].to_numpy())
    dmag = 1.0857 * d.g_flux_error[ok].to_numpy() / d.g_flux[ok].to_numpy()
    t, mag, dmag = dedupe(t, mag, dmag)
    m = clean(t, mag, dmag)
    t, mag, dmag = t[m], mag[m] - np.median(mag[m]), dmag[m]
    freq = freq_grid(t, fmin=1 / 200.0, fmax=5.0)
    _, pw = lomb_scargle(t, mag, dmag, freq)
    peaks = top_peaks(freq, pw, n=3)
    ft, bt = faint_tail(mag)
    out = {"n": len(t), "span_d": float(np.ptp(t)), "robust_std_mag": robust_std(mag),
           "median_err_mag": float(np.median(dmag)),
           "ls_top_peaks_0p2_200d": [{"period_d": 1 / fr, "power": p} for fr, p in peaks],
           "faint_tail_4sig": ft, "bright_tail_4sig": bt}  # fmt: skip
    out.update({f"orbital_{k}": v for k, v in orbital_test(t, mag, period, 1 / dmag**2,
                                                          rng=np.random.default_rng(1)).items()})  # fmt: skip
    if peaks:
        out["dip_at_top_peak"] = dip_test(t, mag, 1 / peaks[0][0])
    return out


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("ids", nargs="+", type=int)
    a = ap.parse_args(argv)
    st = fetch(a.ids)
    d = pd.read_parquet(OUTD / "stage2_vetted_s5.parquet", columns=["source_id", "period"])
    per = dict(zip(d.source_id, d.period, strict=True))
    res = {"utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"), "product": PRODUCT,
           "fetch_status": {str(k): v for k, v in st.items()}, "sources": {}}  # fmt: skip
    for s in a.ids:
        res["sources"][str(s)] = analyse(s, per[s])
        print(s, json.dumps(res["sources"][str(s)], default=float)[:400])
    (OUTD / "lc_gaia.json").write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
