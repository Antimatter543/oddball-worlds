"""Minimal nested-scheme HEALPix ``ang2pix`` (no healpy in the env).

Gaia source ids carry the level-12 nested HEALPix pixel of the source in their top bits
(``source_id >> 35``), so a cone search on the DR4 bucket only needs the level-12 pixels that the
cone touches. This is the standard Gorski et al. (2005) algorithm, checked against the source ids
of the 126 black-hole-table rows in ``test_healpix.py``.
"""

from __future__ import annotations

import numpy as np


def _spread_bits(v: np.ndarray) -> np.ndarray:
    """Put bit k of v at bit 2k (interleave with zeros)."""
    v = v.astype(np.int64)
    out = np.zeros_like(v)
    for k in range(30):
        out |= ((v >> k) & 1) << (2 * k)
    return out


def ang2pix_nest(nside: int, ra_deg, dec_deg) -> np.ndarray:
    ra, dec = np.broadcast_arrays(
        np.radians(np.atleast_1d(np.asarray(ra_deg, float))),
        np.radians(np.atleast_1d(np.asarray(dec_deg, float))),
    )
    z = np.sin(dec)
    za = np.abs(z)
    tt = np.mod(ra, 2 * np.pi) / (np.pi / 2)  # in [0, 4)
    face = np.zeros(z.shape, np.int64)
    ix = np.zeros(z.shape, np.int64)
    iy = np.zeros(z.shape, np.int64)

    eq = za <= 2.0 / 3.0
    t1 = nside * (0.5 + tt[eq])
    t2 = nside * z[eq] * 0.75
    jp = (t1 - t2).astype(np.int64)
    jm = (t1 + t2).astype(np.int64)
    ifp, ifm = jp // nside, jm // nside
    face[eq] = np.where(ifp == ifm, ifp | 4, np.where(ifp < ifm, ifp, ifm + 8))
    ix[eq] = jm & (nside - 1)
    iy[eq] = nside - (jp & (nside - 1)) - 1

    po = ~eq
    ntt = np.minimum(3, tt[po].astype(np.int64))
    tp = tt[po] - ntt
    tmp = nside * np.sqrt(3 * (1 - za[po]))
    jp = np.minimum((tp * tmp).astype(np.int64), nside - 1)
    jm = np.minimum(((1 - tp) * tmp).astype(np.int64), nside - 1)
    north = z[po] >= 0
    face[po] = np.where(north, ntt, ntt + 8)
    ix[po] = np.where(north, nside - jm - 1, jp)
    iy[po] = np.where(north, nside - jp - 1, jm)

    return face * nside * nside + _spread_bits(ix) + (_spread_bits(iy) << 1)


def cone_pixels(ra_deg: float, dec_deg: float, radius_arcsec: float, level: int = 12,
                step_arcsec: float = 2.0) -> list[int]:  # fmt: skip
    """Level-``level`` nested pixels touched by a small cone (dense sampling; fine for < 1')."""
    n = int(np.ceil(radius_arcsec / step_arcsec))
    g = np.arange(-n, n + 1) * step_arcsec
    dx, dy = np.meshgrid(g, g)
    keep = np.hypot(dx, dy) <= radius_arcsec + step_arcsec
    dra = dx[keep] / 3600 / np.cos(np.radians(dec_deg))
    ddec = dy[keep] / 3600
    pix = ang2pix_nest(2**level, ra_deg + dra, dec_deg + ddec)
    return sorted({int(p) for p in pix})
