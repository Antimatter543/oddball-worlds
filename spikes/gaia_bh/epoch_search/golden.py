"""Gaia DR4 epoch astrometry in bulk: read, bin per transit, pack per star.

Where the data comes from:

* **Bulk bucket** (``Golden_sample/EpochAstrometryGoldenSample`` at
  https://gaia-dr4.eu-1.cdn77-storage.com, open, no login): only sources with G < 16. 12,435
  Parquet files, 3.53 TB, ~284 MB each, one row per *transit* (one crossing of the focal plane),
  sorted by source_id inside HEALPix regions. Every list column holds 10 values (SM, AF1..AF9).
  The columns a fit needs are about half the bytes, and the server honours Range requests, so
  ``read_file`` fetches only those column chunks.
* **DataLink** (``epochs_fetch.py`` in ``ns_search``): the same columns as a VOTable, one source
  per request, any magnitude.

Both paths go through ``bin_transits_arrays``: inverse-variance mean of the AF CCDs that AGIS
(the single-star astrometric solution) used, per transit, as in the nsstools-dr4 binning but
with ``used_by_agis_al`` instead of ``nss_epoch_flags`` (which exist only for sources DR4's
non-single-star pipeline processed). Times are barycentric days from J2017.5 (``t``), the
reference epoch of the DR4 tables.

The packed form (``pack``) pads every star to the same number of transits with zero weight, so
a whole file's stars can be searched in one batched array operation.
"""

from __future__ import annotations

import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

GAIA_T0_JD = 2455197.5  # J2010.0 (TCB): origin of obs_time_tcb
T_REF_JD = 2457936.875  # J2017.5
NS_PER_DAY = 86400e9
PRODUCT = "Golden_sample/EpochAstrometryGoldenSample"

FIT_COLS = ["source_id", "transit_id", "ra0", "dec0", "obs_time_tcb", "obs_time_bary_corr",
            "scan_pos_angle", "parallax_factor_al", "centroid_pos_al", "centroid_pos_error_al",
            "used_by_agis_al", "g_mag"]  # fmt: skip
LIST_COLS = ["obs_time_tcb", "scan_pos_angle", "centroid_pos_al", "centroid_pos_error_al",
             "used_by_agis_al"]  # fmt: skip


def read_file(key: str, size: int, columns=FIT_COLS) -> pa.Table:
    """Projected columns of one bucket file over HTTP Range requests (footer + column chunks)."""
    from bucket import HOST, HttpFile

    pf = pq.ParquetFile(HttpFile(f"{HOST}/{key}", size))
    return pf.read(columns=columns)


def _list_to_2d(col: pa.ChunkedArray, width: int = 10, fill=np.nan, dtype=float) -> np.ndarray:
    """List column (every list ``width`` long, null lists allowed) -> (n, width) array."""
    col = col.combine_chunks() if isinstance(col, pa.ChunkedArray) else col
    n = len(col)
    out = np.full((n, width), fill, dtype=dtype)
    lens = pc.list_value_length(col).to_numpy(zero_copy_only=False)
    lens = np.nan_to_num(lens.astype(float), nan=0).astype(int)
    flat = pc.list_flatten(col)
    if dtype is bool:
        vals = np.asarray(flat.fill_null(False).to_numpy(zero_copy_only=False), bool)
    else:
        # obs_time_tcb is int64 ns (~2.4e17): float64 keeps 32-ns steps, ample for orbits
        vals = np.asarray(flat.cast(pa.float64(), safe=False).fill_null(np.nan).to_numpy(), float)
    if np.all((lens == width) | (lens == 0)):
        rows = np.flatnonzero(lens == width)
        out[rows] = vals.reshape(-1, width)
        return out
    pos = 0
    for i, k in enumerate(lens):  # ragged fallback (not seen in DR4 files so far)
        m = min(k, width)
        out[i, :m] = vals[pos : pos + m]
        pos += k
    return out


def table_to_arrays(t: pa.Table) -> dict:
    """Transit table (bulk Parquet or DataLink VOTable converted with ``from_votable``) ->
    plain numpy arrays, one row per transit, (n, 10) for the per-CCD columns."""
    d = {c: _list_to_2d(t[c], dtype=bool if c == "used_by_agis_al" else float)
         for c in LIST_COLS}  # fmt: skip
    for c in ("source_id", "transit_id"):
        d[c] = t[c].to_numpy().astype(np.int64)
    for c in ("ra0", "dec0", "obs_time_bary_corr", "parallax_factor_al", "g_mag"):
        d[c] = np.asarray(t[c].cast(pa.float64()).fill_null(np.nan).to_numpy(), float)
    return d


def from_votable(tr) -> pa.Table:
    """``deepdive_099.epochs.read_votable`` frame -> the bulk table layout (same columns)."""
    cols = {"source_id": tr.source_id, "transit_id": tr.transit_id, "ra0": tr.ra0,
            "dec0": tr.dec0, "obs_time_bary_corr": tr.bary_corr_ns,
            "parallax_factor_al": tr.parallax_factor_al, "g_mag": tr.g_mag}  # fmt: skip
    t = {k: pa.array(np.asarray(v)) for k, v in cols.items()}
    for c in LIST_COLS:
        t[c] = pa.array([np.asarray(x).tolist() for x in tr[c]])
    return pa.table(t)


# DR4's orbit fits used no transit before 2014.915 in the 20 sources checked (validate.py); the
# earlier transits (Oct-Nov 2014) that AGIS used are absent from nss_epoch_flags. Empirical cut.
T_MIN_DAYS = (2014.915 - 2017.5) * 365.25


def bin_transits_arrays(d: dict, agis_only: bool = True, t_min: float | None = T_MIN_DAYS) -> dict:
    """Per-transit inverse-variance mean of the AF CCDs (index 1..9). Returns 1-D arrays over the
    transits with at least one good CCD (and, with ``t_min``, not earlier than that many days
    from J2017.5): source_id, t, w, sig, psi, fw, n_ccd, g_mag. Scan angle: circular weighted
    mean."""
    w = d["centroid_pos_al"][:, 1:]
    s = d["centroid_pos_error_al"][:, 1:]
    good = np.isfinite(w) & np.isfinite(s) & (s > 0)
    if agis_only:
        good &= d["used_by_agis_al"][:, 1:]
    bary = np.nan_to_num(d["obs_time_bary_corr"], nan=0.0)
    t_ns = d["obs_time_tcb"][:, 1:] + bary[:, None]
    t_rel = (GAIA_T0_JD - T_REF_JD) + t_ns / NS_PER_DAY  # days from J2017.5
    psi = np.radians(d["scan_pos_angle"][:, 1:])
    wt = np.where(good, 1.0 / np.where(good, s, 1.0) ** 2, 0.0)
    sw = wt.sum(1)
    keep = (sw > 0) & np.isfinite(d["parallax_factor_al"])
    if t_min is not None:
        t_first = np.where(good & np.isfinite(t_rel), t_rel, np.inf).min(1)
        keep &= t_first >= t_min
    wt, sw = wt[keep], sw[keep]
    z = lambda a: np.where(np.isfinite(a[keep]), a[keep], 0.0)
    return {"source_id": d["source_id"][keep],
            "t": (wt * z(t_rel)).sum(1) / sw,
            "w": (wt * z(w)).sum(1) / sw,
            "sig": np.sqrt(1.0 / sw),
            "psi": np.arctan2((wt * np.sin(z(psi))).sum(1), (wt * np.cos(z(psi))).sum(1)),
            "fw": d["parallax_factor_al"][keep],
            "n_ccd": (wt > 0).sum(1),
            "g_mag": d["g_mag"][keep]}  # fmt: skip


@dataclass
class Packed:
    """Stars padded to a common length; padded slots have ``wt = 0``."""

    source_id: np.ndarray  # (S,)
    n: np.ndarray  # (S,) transits per star
    g_mag: np.ndarray  # (S,) median per-transit G
    t: np.ndarray  # (S, N) days from J2017.5
    w: np.ndarray
    sig: np.ndarray
    psi: np.ndarray
    fw: np.ndarray
    wt: np.ndarray  # (S, N) 1 for real transits, 0 for padding

    def __len__(self):
        return len(self.source_id)

    def subset(self, idx):
        idx = np.asarray(idx)
        return Packed(*(getattr(self, f)[idx] for f in
                        ("source_id", "n", "g_mag", "t", "w", "sig", "psi", "fw", "wt")))  # fmt: skip

    def with_w(self, w):
        p = self.subset(np.arange(len(self)))
        p.w = np.where(self.wt > 0, w, 0.0)
        return p


def pack(b: dict, min_transits: int = 20, n_max: int | None = None) -> Packed:
    """Group binned transits by star (time-ordered) and pad to the longest (or ``n_max``)."""
    o = np.lexsort((b["t"], b["source_id"]))
    sid = b["source_id"][o]
    starts = np.flatnonzero(np.r_[True, sid[1:] != sid[:-1]])
    counts = np.diff(np.r_[starts, len(sid)])
    ok = counts >= min_transits
    starts, counts = starts[ok], counts[ok]
    nmax = int(counts.max()) if n_max is None and len(counts) else int(n_max or 1)
    S = len(starts)
    rows = np.repeat(np.arange(S), np.minimum(counts, nmax))
    cols = np.concatenate([np.arange(min(c, nmax)) for c in counts]) if S else np.zeros(0, int)
    src = np.concatenate([o[s : s + min(c, nmax)] for s, c in zip(starts, counts, strict=True)]) \
        if S else np.zeros(0, int)  # fmt: skip

    def grid(key, fill=0.0):
        a = np.full((S, nmax), fill)
        a[rows, cols] = b[key][src]
        return a

    wt = np.zeros((S, nmax))
    wt[rows, cols] = 1.0
    g = np.array([np.nanmedian(b["g_mag"][o[s : s + c]]) for s, c in zip(starts, counts,
                                                                       strict=True)])  # fmt: skip
    return Packed(sid[starts], np.minimum(counts, nmax), g, grid("t"), grid("w"),
                  grid("sig", 1.0), grid("psi"), grid("fw"), wt)  # fmt: skip


def load_packed(key: str, size: int, min_transits: int = 20, raw_cache: Path | None = None):
    """Fetch, bin and pack one bucket file. Returns (Packed, stats dict). With ``raw_cache`` the
    projected columns are kept there as Parquet (and re-used), so a bug downstream does not
    cost a second download; the caller deletes it."""
    from bucket import BYTES

    t0, b0 = time.time(), BYTES["n"]
    if raw_cache is not None and raw_cache.exists():
        tab = pq.read_table(raw_cache)
    else:
        tab = read_file(key, size)
        if raw_cache is not None:
            raw_cache.parent.mkdir(parents=True, exist_ok=True)
            pq.write_table(tab, raw_cache)
    t1 = time.time()
    b = bin_transits_arrays(table_to_arrays(tab))
    p = pack(b, min_transits)
    t2 = time.time()
    return p, {"key": key, "file_bytes": size, "bytes_fetched": BYTES["n"] - b0,
               "transit_rows": tab.num_rows, "stars": len(p),
               "stars_all": len(np.unique(b["source_id"])),
               "fetch_s": t1 - t0, "bin_pack_s": t2 - t1}  # fmt: skip
