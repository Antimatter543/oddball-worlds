"""Real-data inputs for the explainer scenes: cached TESS light curves -> small JSON files the scenes read.

    ~/Projects/oddball-worlds/.venv/bin/python -I video/explainer/data/extract.py OUT_DIR

Sources (all already on disk, nothing is downloaded):
- data/planets_spike/lc/tic<TIC>.npz: the gate-1/2 cache (SPOC 2-min PDCSAP, each sector divided by its median, 10-min
  bins; time = (idx + 0.5) * 10 / 1440 in BTJD, the convention of the search and phone_plot.py).
- outputs/planets_spike/gate2/hosts.out.jsonl: the blind search's detected period / epoch / duration per planet
  (records g1host-long-<TIC>).
Detrended flux comes from the frozen gate-2 preprocessing (spikes/mdwarf_stack/gate2/search2.preprocess2 with the
frozen rotation arm), the same input as docs/img/*_fold.png and outputs/planets_spike/visuals/*.png.

Writes OUT_DIR/{flare_star,lhs1140,toi700}.json and OUT_DIR/numbers.json (every derived number the video shows).
"""
from __future__ import annotations

import datetime as dt
import itertools
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
STACK = REPO / "spikes" / "mdwarf_stack"
for p in (STACK, STACK / "gate2", STACK / "survey"):
    sys.path.insert(0, str(p))

from common import BIN_D, DATA, OUT  # noqa: E402

LC = DATA / "lc"
FLARE_TIC, FLARE_SECTOR = 154924886, 53      # a spotted, flaring M dwarf from the gate-1 control set
LHS, TOI700 = 92226327, 150428135
BTJD0 = dt.datetime(2014, 12, 8, 12, 0, tzinfo=dt.timezone.utc)   # BTJD 0 = JD 2457000.0 (TDB ~ UTC to a minute)


def date(btjd: float) -> str:
    return (BTJD0 + dt.timedelta(days=float(btjd))).strftime("%Y-%m-%d")


def load(tic):
    from searchjob import load_npz
    return load_npz(LC / f"tic{tic}.npz")


def detrended(tic):
    from search2 import preprocess2
    rot = json.loads((OUT / "gate2" / "frozen.json").read_text())["rot"]
    lc, meta = load(tic)
    pp, _ = preprocess2(lc, rot)
    return pp, meta


def signal(tic, near_p):
    for line in open(OUT / "gate2" / "hosts.out.jsonl"):
        r = json.loads(line)
        if r["id"] == f"g1host-long-{tic}":
            return min(r["signals"], key=lambda s: abs(s["P"] - near_p))
    raise KeyError(tic)


def binned(x, y, s, lo, hi, step):
    """Inverse-variance weighted means in bins of `step` (phone_plot.py's averaging), 1-sigma errors."""
    out = []
    for a, b in itertools.pairwise(np.arange(lo, hi + 1e-9, step)):
        m = (x >= a) & (x < b)
        if m.sum() < 2:
            continue
        w = 1 / s[m] ** 2
        out.append([round((a + b) / 2, 4), round(float(np.sum(w * y[m]) / np.sum(w)), 5),
                    round(float(1 / np.sqrt(np.sum(w))), 5)])
    return out


def r(a, n=4):
    return [round(float(v), n) for v in a]


def flare_star():
    lc, meta = load(FLARE_TIC)
    m = lc["sector"] == FLARE_SECTOR
    t = (lc["idx"][m] + 0.5) * BIN_D
    y = (lc["flux"][m] - 1) * 100
    k = 72   # 12 h running mean = the slow spot wiggle
    tr = np.convolve(y, np.ones(k) / k, "same")
    res = y - tr
    mad = 1.4826 * np.median(np.abs(res - np.median(res)))
    peaks = [i for i in np.flatnonzero(res > 6 * mad) if i == 0 or res[i - 1] < res[i] >= res[min(i + 1, len(res) - 1)]]
    peaks = sorted(peaks, key=lambda i: -res[i])[:6]
    gaps = np.diff(t)
    g = int(np.argmax(gaps))
    sm = next(s for s in meta["sectors"] if s["sector"] == FLARE_SECTOR)
    return dict(
        tic=FLARE_TIC, sector=FLARE_SECTOR, t0=float(t[0]), start=date(t[0]), end=date(t[-1]),
        teff=sm["teff"], radius_rsun=sm["radius"], tmag=sm["tmag"], product=sm["product"],
        t=r(t - t[0]), y=r(y, 3),
        flares=[dict(t=round(float(t[i] - t[0]), 3), y=round(float(y[i]), 2)) for i in sorted(peaks)],
        gap=[round(float(t[g] - t[0]), 3), round(float(t[g + 1] - t[0]), 3)],
        spot_amp_pct=round(float(np.percentile(tr[k:-k], 98) - np.percentile(tr[k:-k], 2)), 2),
        point_scatter_pct=round(float(mad), 3))


def lhs1140(num):
    lc, meta = load(LHS)
    sig = signal(LHS, 24.74)
    P, t0, dur = sig["P"], sig["t0"], sig["dur_h"]
    t_all = (lc["idx"] + 0.5) * BIN_D
    visits = []
    for s in np.unique(lc["sector"]):
        tt = t_all[lc["sector"] == s]
        visits.append(dict(sector=int(s), t_start=round(float(tt[0]), 2), t_end=round(float(tt[-1]), 2),
                           start=date(tt[0]), end=date(tt[-1])))
    m = lc["sector"] == 3
    t, y = t_all[m], (lc["flux"][m] - 1) * 100
    n = np.round((t - t0) / P)
    tc = float(t0 + P * np.unique(n[np.abs(t - t0 - n * P) < dur / 48])[0])
    pp, _ = detrended(LHS)
    tp = (pp["idx"] + 0.5) * BIN_D
    ph = (tp - t0 + P / 2) % P - P / 2
    w = np.abs(ph) <= 10 / 24
    x, yy, ss = ph[w] * 24, (pp["flux"][w] - 1) * 100, pp["sigma"][w] * 100
    fold = binned(x, yy, ss, -10, 10, 20 / 60)
    core = np.abs(x) < 0.5
    depth = -float(np.average(yy[core], weights=1 / ss[core] ** 2))
    zoom = np.abs(t - tc) <= 10 / 24
    num.update(lhs_P_d=round(P, 4), lhs_dur_h=round(dur, 2), lhs_depth_center_pct=round(depth, 3),
               lhs_box_depth_pct=round(sig["depth"] * 100, 3), lhs_n_transits=sig["n_ep"],
               lhs_transit_dates=[date(e[0]) for e in sig["epochs"]],
               lhs_rstar_rsun=meta["sectors"][0]["radius"],
               lhs_rp_rearth_from_depth=round(float(np.sqrt(depth / 100) * meta["sectors"][0]["radius"] * 109.08), 2))
    return dict(tic=LHS, P=P, t0=t0, dur_h=dur, sector=3, s3_t0=float(t[0]), s3_start=date(t[0]),
                s3_t=r(t - t[0]), s3_y=r(y, 3), transit_s3=round(tc - float(t[0]), 4),
                zoom_x=r((t[zoom] - tc) * 24, 3), zoom_y=r(y[zoom], 3),
                fold_x=r(x, 3), fold_y=r(yy, 3), fold_bins=fold, visits=visits,
                epochs=[round(e[0], 3) for e in sig["epochs"]], epoch_dates=[date(e[0]) for e in sig["epochs"]])


def toi700(num):
    sig = signal(TOI700, 37.42)
    P, t0, dur = sig["P"], sig["t0"], sig["dur_h"]
    pp, meta = detrended(TOI700)
    t = (pp["idx"] + 0.5) * BIN_D
    y, s = (pp["flux"] - 1) * 100, pp["sigma"] * 100
    n = np.round((t - t0) / P)
    ph = (t - t0) - n * P
    win = 10 / 24
    transits = []
    for e in np.unique(n):
        m = (n == e) & (np.abs(ph) <= win)
        inside = (n == e) & (np.abs(ph) <= dur / 48)
        if inside.sum() < 0.5 * dur * 6:     # at least half of the in-transit 10-min bins have data
            continue
        transits.append(dict(epoch=int(e), tc=round(float(t0 + e * P), 4), date=date(t0 + e * P),
                             x=r(ph[m] * 24, 3), y=r(y[m], 4), s=r(s[m], 4)))
    # cumulative averages after 1..N transits (the stacking animation), in date order
    cum = []
    xs, ys, ss = [], [], []
    for tr in transits:
        xs += tr["x"]
        ys += tr["y"]
        ss += tr["s"]
        cum.append(binned(np.array(xs), np.array(ys), np.array(ss), -10, 10, 20 / 60))
    xa, ya, sa = np.array(xs), np.array(ys), np.array(ss)
    core = np.abs(xa) < 1.0
    depth = -float(np.average(ya[core], weights=1 / sa[core] ** 2))
    depth_err = float(1 / np.sqrt(np.sum(1 / sa[core] ** 2)))
    # a year of the light curve (sectors 1-13) at 2-h resolution, for the "cut into pieces" picture
    yr = (t >= 1325) & (t <= 1683)
    tb = np.floor((t[yr] - 1325) / (2 / 24))
    ub, inv = np.unique(tb, return_inverse=True)
    yb = np.bincount(inv, y[yr]) / np.bincount(inv)
    year_epochs = [round(float(t0 + e * P - 1325), 3) for e in range(-1, 12) if 1325 <= t0 + e * P <= 1683]
    sectors = sorted({int(v) for v in pp["sector"]})
    num.update(toi700d_P_d=round(P, 4), toi700d_dur_h=round(dur, 2), toi700d_n_stacked=len(transits),
               toi700d_n_sectors=len(sectors), toi700d_depth_core_pct=round(depth, 4),
               toi700d_depth_core_err_pct=round(depth_err, 4), toi700d_box_depth_pct=round(sig["depth"] * 100, 4),
               toi700d_point_scatter_pct=round(float(np.median(s)), 4),
               toi700d_first=transits[0]["date"], toi700d_last=transits[-1]["date"])
    return dict(tic=TOI700, P=P, t0=t0, dur_h=dur, transits=transits, cum=cum,
                year_t=r((ub + 0.5) * 2 / 24, 3), year_y=r(yb, 4), year_epochs=year_epochs, year_start=date(1325),
                sectors=sectors)


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    num = {}
    fs = flare_star()
    num.update(flare_tic=fs["tic"], flare_sector=fs["sector"], flare_dates=[fs["start"], fs["end"]],
               flare_spot_amp_pct=fs["spot_amp_pct"], flare_teff=fs["teff"], flare_n_marked=len(fs["flares"]))
    for name, obj in (("flare_star", fs), ("lhs1140", lhs1140(num)), ("toi700", toi700(num))):
        (out / f"{name}.json").write_text(json.dumps(obj, separators=(",", ":")))
    (out / "numbers.json").write_text(json.dumps(num, indent=1))
    print(json.dumps(num, indent=1))


if __name__ == "__main__":
    main()
