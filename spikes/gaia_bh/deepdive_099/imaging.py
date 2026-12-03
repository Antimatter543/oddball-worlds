"""Deep-image check for a neighbour of Gaia-BHOI-099 (Legacy Surveys DR10 cutouts, DECam).

The DR10 catalogue is no help here: this patch lies in a DR10 ``CLUSTER`` mask (maskbit 13,
near the LMC), where only the Gaia stars are listed (6 of 6 in a 40" box, nothing fainter),
although the image clearly shows fainter objects. So this works on the pixels: the residual
cutout (image minus the Tractor model, which includes the target and the Gaia neighbours) is
searched with a PSF-matched filter for anything left within 4" of the target.

Cutouts (anonymous): https://www.legacysurvey.org/viewer/cutout.fits?layer=ls-dr10[-resid]
&bands=griz&pixscale=0.262&size=96 centred on the DR4 position. Fluxes are nanomaggies
(m = 22.5 - 2.5 log10 f). DR10 here: epochs MJD 57436-58793 (2016.1-2019.9), 2-3 exposures per
band, PSF FWHM 1.38/1.26/1.19/1.48" and 5-sigma point-source depth 25.0/24.7/24.1/22.7 (g/r/i/z),
from the target's own catalogue row.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/deepdive_099/imaging.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))

import numpy as np
import requests

from oddball.common.http import ANON_USER_AGENT
from oddball.common.paths import data_root

RA, DEC = 94.48328, -64.87360  # DR4 J2017.5 (DR10 epochs 2016-2019: star moves < 0.15")
PIX = 0.262
SIZE = 96
FWHM = {"g": 1.38, "r": 1.26, "i": 1.19, "z": 1.48}
# Tractor PSF fluxes of the target from the DR10 catalogue (nanomaggies); the model image can't be
# summed for this because the 4.08" Gaia neighbour's wings fall inside any useful aperture
STAR_FLUX = {"g": 2.464175, "r": 11.167457, "i": 62.078045, "z": 132.32753}
BASE = "https://www.legacysurvey.org/viewer"
OUT = HERE.parents[2] / "outputs" / "gaia_bh" / "deepdive_099"
IMG = HERE.parents[2] / "docs" / "img"


def raw_dir() -> Path:
    d = data_root() / "gaia_dr4" / "bhoi099" / "imaging" / "raw"
    d.mkdir(parents=True, exist_ok=True)
    return d


def fetch(layer: str, kind: str) -> Path:
    fp = raw_dir() / f"{layer}.{kind}"
    if fp.exists():
        return fp
    q = f"ra={RA}&dec={DEC}&layer={layer}&pixscale={PIX}&size={SIZE}"
    if kind == "fits":
        q += "&bands=griz"
    r = requests.get(f"{BASE}/cutout.{kind}?{q}", headers={"User-Agent": ANON_USER_AGENT},
                     timeout=120)  # fmt: skip
    r.raise_for_status()
    fp.write_bytes(r.content)
    prov = raw_dir() / "provenance.jsonl"
    with prov.open("a") as f:
        f.write(json.dumps({"url": f"{BASE}/cutout.{kind}?{q}", "bytes": len(r.content),
                            "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")}) + "\n")  # fmt: skip
    return fp


def gauss_kernel(sigma_pix):
    n = int(np.ceil(3 * sigma_pix))
    y, x = np.mgrid[-n : n + 1, -n : n + 1]
    k = np.exp(-(x * x + y * y) / (2 * sigma_pix**2))
    return k / k.sum()


def convolve(a, k):
    from scipy.signal import fftconvolve

    return fftconvolve(a, k, mode="same")


def analyse_band(img, res, band, others=()):
    """Matched-filter search of the residual for a point source near the target.

    Within ~0.6" of the star the residual is dominated by PSF-model mismatch (a +/- pattern
    scaling with the star's flux), so the search for a *separate* source uses 0.8-4"; pixels
    within 1" of another Gaia source are skipped (their own subtraction residuals)."""
    c = (SIZE - 1) / 2  # pixel centre (0-based) = target position
    y, x = np.mgrid[0:SIZE, 0:SIZE]
    rr = np.hypot(x - c, y - c) * PIX
    sp = FWHM[band] / 2.355 / PIX
    k = gauss_kernel(sp)
    # matched filter: point-source flux estimate per pixel and its noise
    fres = convolve(res, k) / np.sum(k * k)
    bg = (rr > 6) & (rr < 12)
    noise = 1.4826 * np.median(np.abs(fres[bg] - np.median(fres[bg])))
    snr = fres / noise
    near = (rr >= 0.8) & (rr <= 4.0)
    for ox, oy in others:  # offsets in arcsec (East, North); image x grows to the West
        near &= np.hypot((c - x) * PIX - ox, (y - c) * PIX - oy) > 1.0
    j = np.argmax(np.where(near, snr, -np.inf))
    jy, jx = np.unravel_index(j, snr.shape)
    core = rr < 0.8
    star = STAR_FLUX[band]
    lim5 = 5 * noise
    return {"star_flux_nmgy": star, "star_mag": 22.5 - 2.5 * np.log10(star),
            "max_snr_0p8_to_4as": float(snr[jy, jx]),
            "at_sep_as": float(rr[jy, jx]),
            "core_resid_abs_frac": float(np.sum(np.abs(res[core])) / star),
            "resid_flux_1as_nmgy": float(np.sum(res[rr < 1.0])),
            "resid_frac_1as": float(np.sum(res[rr < 1.0]) / star),
            "resid_flux_1to3as_nmgy": float(np.sum(res[(rr >= 1.0) & (rr < 3.0)])),
            "pointsource_5sig_limit_mag": float(22.5 - 2.5 * np.log10(lim5)),
            "delta_mag_limit": float(-2.5 * np.log10(lim5 / star)),
            "n_resid_peaks_snr5_in_cutout": int(np.sum((snr > 5) & (snr >= np.roll(snr, 1, 0))
                                                     & (snr >= np.roll(snr, -1, 0))
                                                     & (snr >= np.roll(snr, 1, 1))
                                                     & (snr >= np.roll(snr, -1, 1))))}  # fmt: skip


def near_core(res, band, east=0.0, north=0.0, r_in=0.5, r_out=1.6):
    """Strongest positive and negative matched-filter S/N 0.5-1.6" from a star at (east, north).

    Run on the target and on the 4.08" Gaia neighbour (nearly as bright in i and z) as a
    control: if both show the same +/- pattern, it is the PSF model, not a hidden companion."""
    c = (SIZE - 1) / 2
    y, x = np.mgrid[0:SIZE, 0:SIZE]
    k = gauss_kernel(FWHM[band] / 2.355 / PIX)
    fres = convolve(res, k) / np.sum(k * k)
    rr0 = np.hypot(x - c, y - c) * PIX
    bg = (rr0 > 6) & (rr0 < 12)
    snr = fres / (1.4826 * np.median(np.abs(fres[bg] - np.median(fres[bg]))))
    ex, ny = (c - x) * PIX - east, (y - c) * PIX - north  # image x grows to the West
    rr = np.hypot(ex, ny)
    ring = (rr >= r_in) & (rr <= r_out)
    jp = np.argmax(np.where(ring, snr, -np.inf))
    jn = np.argmin(np.where(ring, snr, np.inf))
    pa = lambda j: float(np.degrees(np.arctan2(ex.flat[j], ny.flat[j])) % 360)
    return {"max_snr": float(snr.flat[jp]), "max_sep_as": float(rr.flat[jp]), "max_pa_deg": pa(jp),
            "min_snr": float(snr.flat[jn]), "min_sep_as": float(rr.flat[jn]), "min_pa_deg": pa(jn)}  # fmt: skip


def figure(gaia_cone):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt

    ims = [mpimg.imread(fetch(l, "jpg")) for l in ("ls-dr10", "ls-dr10-resid")]
    half = SIZE * PIX / 2
    fig, axs = plt.subplots(1, 2, figsize=(5.6, 3.0), dpi=90)
    for ax, im, title in zip(axs, ims, ("DECam g,r,z (DR10, 2016-2019)",
                                        "after subtracting the fitted stars"), strict=True):  # fmt: skip
        ax.imshow(im, extent=[half, -half, -half, half], origin="upper")
        ax.add_patch(plt.Circle((0, 0), 2.0, fill=False, color="w", lw=0.8, ls="--"))
        for r in gaia_cone.itertuples():
            if 0 < r.sep_arcsec < half * 1.4:
                dx = (r.ra - 94.483277) * 3600 * np.cos(np.radians(DEC))
                dy = (r.dec + 64.873597) * 3600
                ax.plot(dx, dy, "+", color="c", ms=6, mew=0.8)
        ax.set_title(title, fontsize=8)
        ax.set_xlabel("East <-  offset (arcsec)", fontsize=7)
        ax.tick_params(labelsize=6)
    axs[0].set_ylabel("North offset (arcsec)", fontsize=7)
    fig.suptitle("Gaia-BHOI-099: dashed circle = 2\" around the star; + = other Gaia DR4 sources",
                 fontsize=7.5)  # fmt: skip
    fig.tight_layout()
    IMG.mkdir(parents=True, exist_ok=True)
    fp = IMG / "gaia_bh_099_cutout.png"
    fig.savefig(fp, dpi=90)
    from PIL import Image

    Image.open(fp).convert("RGB").quantize(colors=96).save(fp, optimize=True)  # keep it small
    return fp


def main():
    import pandas as pd
    from astropy.io import fits

    img = fits.getdata(fetch("ls-dr10", "fits")).astype(float)
    res = fits.getdata(fetch("ls-dr10-resid", "fits")).astype(float)
    cone = pd.read_parquet(data_root() / "gaia_dr4" / "bhoi099" / "gaia_source_cone30.parquet")
    others = [((r.ra - 94.483277) * 3600 * np.cos(np.radians(DEC)), (r.dec + 64.873597) * 3600)
              for r in cone.itertuples() if r.sep_arcsec > 0]  # fmt: skip
    out = {b: analyse_band(img[k], res[k], b, others) for k, b in enumerate("griz")}
    nb = min((o for o in others), key=lambda o: np.hypot(*o))  # the 4.08" neighbour
    out["near_core_control"] = {b: {"target": near_core(res[k], b),
                                    "neighbour_4p08as": near_core(res[k], b, *nb)}
                                for k, b in enumerate("griz")}  # fmt: skip
    out["figure"] = str(figure(cone).relative_to(HERE.parents[2]))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "imaging.json").write_text(json.dumps(out, indent=1))
    for b in "griz":
        print(b, {k: round(v, 3) if isinstance(v, float) else v for k, v in out[b].items()})
        print("  control", {w: {k: round(v, 2) for k, v in d.items()}
                            for w, d in out["near_core_control"][b].items()})  # fmt: skip
    print(out["figure"])


if __name__ == "__main__":
    main()
