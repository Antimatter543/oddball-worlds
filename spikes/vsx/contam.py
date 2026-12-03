"""Which star varies? Pixel-level test and dilution for the VSX package.

1. Neighbours: Gaia DR3 within 120" of the target (ESA TAP, `neighbours`), moved to each
   sector's epoch with their proper motions. Flux share in the TESS band approximated by RP.
2. Difference image per sector: TESScut 15x15 FFI cutout (oddball.gallery.pixels.fetch_cube:
   30-min bins, local background removed; the FITS is deleted, a compact .npz is kept under
   data/vsx/cubes). In-eclipse bins: centre within 0.3 h of any primary or secondary minimum of
   the analyse.py ephemeris. Out-of-eclipse bins: 0.10-0.35 d from a minimum, both sides, same
   eclipses. Difference = mean(out) - mean(in), so the eclipsed star lights up.
3. Centroids (flux-weighted, 5x5 px around the target's pixel) of the difference image and of the
   out-of-eclipse image, converted to sky offsets with the cutout WCS. The out-of-eclipse light is
   pulled towards the 14" neighbour by its share of the flux; if the TARGET is the eclipsing star
   the difference centroid moves AWAY from the neighbour (to the target), if the NEIGHBOUR were,
   it would move ~14" TOWARDS it. The shift is projected on the target->neighbour axis. Errors:
   bootstrap over eclipse events (200 resamples).
4. Dilution argument: the largest dip a neighbour can cause in the blended light is its flux share.
Writes <main>/data/vsx/contam_<tic>.json and docs/img/vsx_tic<tic>_contamination.png.

Usage: python -I spikes/vsx/contam.py TIC GAIA_ID [--sectors 26 53 73 86]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / "src")]
import ephem as E

MAIN = Path.home() / "Projects" / "oddball-worlds"
DV = MAIN / "data" / "vsx"
CUBES = DV / "cubes"
PX = 21.0


def sector_epoch(c):
    return 2000.0 + (float(np.median(c.time)) + E.BTJD0 - 2451545.0) / 365.25


def centroid(img, r0, c0, half=2):
    sl = (slice(r0 - half, r0 + half + 1), slice(c0 - half, c0 + half + 1))
    w = np.clip(img[sl], 0, None)
    yy, xx = np.mgrid[sl]
    s = w.sum()
    return float((w * yy).sum() / s), float((w * xx).sum() / s)


def analyse_sector(cube, star, nb, P, tc, ph2, rng):
    from oddball.gallery.pixels import wcs_of

    w = wcs_of(cube)
    ep = sector_epoch(cube)
    pos = {}
    for k, s in (("target", star), ("nb", nb)):
        ra = s["ra"] + s["pmra"] * (ep - 2016) / 3.6e6 / np.cos(np.radians(s["dec"]))
        de = s["dec"] + s["pmdec"] * (ep - 2016) / 3.6e6
        x, y = (float(v) for v in w.world_to_pixel_values(ra, de))
        pos[k] = (y, x, ra, de)
    t, f = cube.time, cube.flux
    # minima in this sector (primary and secondary) and each bin's offset from its nearest one
    mins = []
    for off in (0.0, ph2):
        k0 = np.ceil((t.min() - tc) / P - off - 1)
        k1 = np.floor((t.max() - tc) / P - off + 1)
        mins += [tc + (k + off) * P for k in np.arange(k0, k1 + 1)]
    mins = np.array(sorted(mins))
    j = np.argmin(np.abs(t[:, None] - mins[None, :]), axis=1)
    dt = t - mins[j]
    inn = np.abs(dt) < 0.3 / 24
    out = (np.abs(dt) > 0.10) & (np.abs(dt) < 0.35)
    ev = np.unique(j[inn])
    ev = np.array([e for e in ev if (out & (j == e)).sum() >= 3])
    r0, c0 = int(round(pos["target"][0])), int(round(pos["target"][1]))  # noqa: RUF046

    def measure(events):
        mi = inn & np.isin(j, events)
        mo = out & np.isin(j, events)
        # each event weighted by its own bins; repeated (bootstrapped) events count again
        fi = np.concatenate([f[mi & (j == e)] for e in events])
        fo = np.concatenate([f[mo & (j == e)] for e in events])
        diff = fo.mean(0) - fi.mean(0)
        direct = fo.mean(0)
        return diff, direct, centroid(diff, r0, c0), centroid(direct, r0, c0)

    diff, direct, cd, cs = measure(ev)
    # unit vector target -> neighbour in pixel space; shift = diff centroid - direct centroid
    v = np.array([pos["nb"][0] - pos["target"][0], pos["nb"][1] - pos["target"][1]])
    sep_px = float(np.hypot(*v))
    u = v / sep_px

    def proj(a, b):
        return float(np.dot(np.array(a) - np.array(b), u) * PX)

    boots = []
    for _ in range(200):
        bb = rng.choice(ev, len(ev), replace=True)
        _, _, bcd, bcs = measure(bb)
        boots.append((proj(bcd, bcs), proj(bcd, pos["target"][:2]),
                      float(np.hypot(*(np.array(bcd) - np.array(pos["target"][:2]))) * PX)))  # fmt: skip
    boots = np.array(boots)
    # noise of the difference image: scatter of out-of-eclipse bins
    sd = 1.4826 * np.median(np.abs(np.diff(f[out], axis=0)), axis=0) / np.sqrt(2)
    noise = sd * np.sqrt(1 / inn.sum() + 1 / out.sum())
    return {
        "sector": int(cube.sector), "epoch_yr": ep, "n_events": len(ev),
        "n_in_bins": int(inn.sum()), "n_out_bins": int(out.sum()),
        "sep_nb_arcsec": sep_px * PX,
        "shift_diff_minus_direct_along_nb_arcsec": proj(cd, cs),
        "e_shift": float(np.std(boots[:, 0])),
        "diff_centroid_minus_target_along_nb_arcsec": proj(cd, pos["target"][:2]),
        "e_diff_along": float(np.std(boots[:, 1])),
        "diff_centroid_offset_from_target_arcsec": float(np.hypot(*(np.array(cd) - np.array(pos["target"][:2]))) * PX),
        "e_diff_offset": float(np.std(boots[:, 2])),
        "diff_peak_snr": float(np.nanmax(diff / noise)),
        "_diff": diff, "_noise": noise, "_direct": direct, "_pos": pos, "_cd": cd, "_cs": cs,
    }  # fmt: skip


def neighbours(gaia_id: int, radius_arcsec: float = 120.0) -> Path:
    """Gaia DR3 sources within `radius_arcsec` of the target (ESA TAP, anonymous) -> CSV."""
    from newness import GAIA_TAP, gaia_dr3, tap

    g = gaia_dr3(gaia_id)["rows"][0]
    q = ("SELECT source_id, ra, dec, phot_g_mean_mag AS g, phot_rp_mean_mag AS rp, bp_rp, parallax, "
         "pmra, pmdec, ruwe, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', "
         f"{g['ra']}, {g['dec']}))*3600 AS sep FROM gaiadr3.gaia_source WHERE 1 = CONTAINS("
         f"POINT('ICRS', ra, dec), CIRCLE('ICRS', {g['ra']}, {g['dec']}, {radius_arcsec / 3600})) "
         "ORDER BY sep")  # fmt: skip
    fp = DV / f"gaia_dr3_neighbours_{int(radius_arcsec)}arcsec.csv"
    pd.DataFrame(tap(GAIA_TAP, q)["rows"]).to_csv(fp, index=False)
    return fp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tic", type=int)
    ap.add_argument("gaia_id", type=int)
    ap.add_argument("--sectors", type=int, nargs="+", default=[26, 53, 73, 86])
    a = ap.parse_args()
    from oddball.gallery.pixels import fetch_cube, load_cube, save_cube

    an = json.loads((DV / f"analysis_{a.tic}.json").read_text())
    P, tc, ph2 = an["period"], an["epoch_bjd_tdb"] - E.BTJD0, an["ph2"]
    nbs = pd.read_csv(neighbours(a.gaia_id), dtype={"source_id": "int64"})
    star = nbs[nbs.source_id == a.gaia_id].iloc[0].to_dict()
    star["source_id"] = int(a.gaia_id)  # a row dict is all-float64: 18-digit ids lose precision
    # separations from the target itself (the saved cone was centred on the SIMBAD position)
    dra = (nbs.ra - star["ra"]) * np.cos(np.radians(star["dec"])) * 3600
    nbs["sep_t"] = np.hypot(dra, (nbs.dec - star["dec"]) * 3600)
    nbs["rp_share"] = 10 ** (-0.4 * (nbs.rp - star["rp"]))
    others = nbs[nbs.source_id != a.gaia_id].sort_values("sep_t")
    near = others[others.sep_t <= 60]
    nbrow = others[(others.sep_t < 30) & (others.g < 18)].sort_values("g")
    nb = nbrow.iloc[0].to_dict()
    nb["source_id"] = int(nbrow.source_id.iloc[0])
    rng = np.random.default_rng(7)
    res = {"tic": a.tic, "neighbour": {k: nb[k] for k in ("source_id", "g", "rp", "bp_rp", "parallax",
                                                          "sep_t", "rp_share")},
           "neighbours_60arcsec": near[["source_id", "sep_t", "g", "rp", "bp_rp", "parallax",
                                        "rp_share"]].to_dict("records"),
           "rp_share_within_21arcsec": float(others[others.sep_t <= 21].rp_share.sum()),
           "rp_share_within_42arcsec": float(others[others.sep_t <= 42].rp_share.sum()),
           "rp_share_within_60arcsec": float(near.rp_share.sum()),
           "sectors": []}  # fmt: skip
    per = []
    CUBES.mkdir(parents=True, exist_ok=True)
    for s in a.sectors:
        fp = CUBES / f"tic{a.tic}_s{s:04d}.npz"
        try:
            cube = load_cube(fp) if fp.exists() else fetch_cube(star["ra"], star["dec"], s, size=15)
            if not fp.exists():
                save_cube(cube, fp)
        except Exception as e:  # noqa: BLE001
            res["sectors"].append({"sector": s, "error": repr(e)[:200]})
            print("sector", s, "failed", e, flush=True)
            continue
        r = analyse_sector(cube, star, nb, P, tc, ph2, rng)
        per.append(r)
        res["sectors"].append({k: v for k, v in r.items() if not k.startswith("_")})
        print(json.dumps(res["sectors"][-1], default=float), flush=True)
    ok = [r for r in per]
    if ok:
        w = np.array([1 / r["e_shift"] ** 2 for r in ok])
        x = np.array([r["shift_diff_minus_direct_along_nb_arcsec"] for r in ok])
        res["mean_shift_along_nb_arcsec"] = float((w * x).sum() / w.sum())
        res["e_mean_shift"] = float(1 / np.sqrt(w.sum()))
        # expected shift if the target varies: the direct centroid sits ~share/(1+share) of the
        # way to the neighbour, the difference centroid on the target
        sh = nb["rp_share"]
        res["expected_shift_if_target"] = float(-sh / (1 + sh) * nb["sep_t"])
        res["expected_shift_if_neighbour"] = float(nb["sep_t"] / (1 + sh))
    out = DV / f"contam_{a.tic}.json"
    out.write_text(json.dumps(res, indent=1, default=float))
    print("wrote", out)
    print(json.dumps({k: v for k, v in res.items() if k not in ("sectors", "neighbours_60arcsec")},
                     indent=1, default=float))  # fmt: skip
    import figures

    figures.contamination_plot(a.tic, res, per, star, nb, others, an)


if __name__ == "__main__":
    main()
