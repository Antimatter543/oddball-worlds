"""Fetch everything the open DR4 bucket holds on Gaia-BHOI-099 (and its neighbours).

Single-source rows (all columns) from: gaia_source, spurious_signal, nss_epoch_flags,
all_source_flags, all_source_astrometry, gaia_source_environment, nss_two_body_orbit (every
solution), nss_multiplicity, the NSS alternative-validation table, dr3_neighbourhood. Plus a
gaia_source cone of ``--radius`` arcsec: every source whose id falls in a level-12 HEALPix pixel
the cone touches, then cut by angular distance.

The bucket holds no per-visit astrometry for G > 16 (``epoch_astrometry`` golden sample is
G < 16), so this script cannot get the along-scan measurements themselves; see ``datalink.py``.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/deepdive_099/fetch_bucket.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2] / "src"))

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from bucket import BYTES, HOST, HttpFile, cached_rows, dr4_dir, file_index, locate
from healpix import cone_pixels

SID = 5476577876477650944
RA, DEC = 94.483277, -64.873597  # DR4, J2017.5
OUT = dr4_dir() / "bhoi099"

PRODUCTS = [
    "GaiaSource",
    "SpuriousSignal",
    "Non-single_stars/NssEpochFlags",
    "All-source/AllSourceFlags",
    "All-source/AllSourceAstrometry",
    "Source_environment/GaiaSourceEnvironment",
    "Non-single_stars/NssTwoBodyOrbit",
    "Non-single_stars/NssMultiplicity",
    "Non-single_stars/NssMasses",
    "Performance_verification/NssOrbitalAlternativeValidationCriteriaK1A0",
    "Cross_match/Dr3Neighbourhood",
]


SINGLE_FILE = {"Performance_verification/NssOrbitalAlternativeValidationCriteriaK1A0"}


def read_single_file(product: str) -> pd.DataFrame:
    """Products stored as one unpartitioned file: range-read it, keep this source's rows."""
    fp = dr4_dir() / "subsets" / f"{product.split('/')[-1]}__bhoi099.parquet"
    if fp.exists():
        return pd.read_parquet(fp)
    url = f"{HOST}/Gaia/gdr4/{product}/_data_file_sizes.txt"
    from bucket import SESSION

    line = SESSION.get(url, timeout=60).text.split("\n")[0]
    path, size = line.rsplit(None, 1)
    key = f"Gaia/gdr4/{product}/{path.lstrip('./')}"
    t = pq.ParquetFile(HttpFile(f"{HOST}/{key}", int(size))).read()
    t = t.filter(pa.compute.equal(t["source_id"], SID))
    df = t.to_pandas()
    df.to_parquet(fp, index=False)
    return df


def read_id_ranges(product: str, ranges: list[tuple[int, int]], columns=None) -> pd.DataFrame:
    """Rows with ``lo <= source_id < hi`` for any range (Range-request reads of the bucket)."""
    idx = file_index(product)
    keys = set()
    for lo, _hi in ranges:
        keys |= set(locate(idx, lo).key)
    out = []
    for key in sorted(keys):
        size = int(idx.loc[idx.key == key, "size"].iloc[0])
        pf = pq.ParquetFile(HttpFile(f"{HOST}/{key}", size))
        ci = pf.schema_arrow.names.index("source_id")
        groups = []
        for g in range(pf.metadata.num_row_groups):
            st = pf.metadata.row_group(g).column(ci).statistics
            if st is None or not st.has_min_max or any(st.min < hi and st.max >= lo
                                                       for lo, hi in ranges):  # fmt: skip
                groups.append(g)
        if not groups:
            continue
        t = pf.read_row_groups(groups, columns=columns)
        sid = t["source_id"]
        mask = None
        for lo, hi in ranges:
            m = pa.compute.and_(pa.compute.greater_equal(sid, lo), pa.compute.less(sid, hi))
            mask = m if mask is None else pa.compute.or_(mask, m)
        t = t.filter(mask)
        if t.num_rows:
            out.append(t.to_pandas())
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--radius", type=float, default=30.0, help="neighbour cone radius, arcsec")
    ap.add_argument("--skip-cone", action="store_true")
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)

    for prod in PRODUCTS:
        b0 = BYTES["n"]
        if prod in SINGLE_FILE:
            df = read_single_file(prod)
        else:
            df = cached_rows(prod, [SID], columns=None, id_col="source_id", tag="bhoi099")
        print(f"{prod}: {len(df)} rows, {(BYTES['n'] - b0) / 1e6:.1f} MB", flush=True)

    if a.skip_cone:
        return
    fp = OUT / f"gaia_source_cone{int(a.radius)}.parquet"
    pix = cone_pixels(RA, DEC, a.radius)
    ranges = [(p << 35, (p + 1) << 35) for p in pix]
    b0 = BYTES["n"]
    cone = read_id_ranges("GaiaSource", ranges)
    cone["sep_arcsec"] = sep_arcsec(RA, DEC, cone.ra, cone.dec)
    cone = cone[cone.sep_arcsec <= a.radius].sort_values("sep_arcsec").reset_index(drop=True)
    cone.to_parquet(fp, index=False)
    (OUT / f"gaia_source_cone{int(a.radius)}.json").write_text(json.dumps({
        "product": "Gaia/gdr4/GaiaSource", "host": HOST, "centre": [RA, DEC, "J2017.5"],
        "radius_arcsec": a.radius, "level12_pixels": pix, "rows": len(cone),
        "bytes_fetched": BYTES["n"] - b0,
        "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")}))  # fmt: skip
    print(f"cone {a.radius}\": {len(cone)} sources in {len(pix)} pixels, "
          f"{(BYTES['n'] - b0) / 1e6:.1f} MB")  # fmt: skip
    cols = ["source_id", "sep_arcsec", "phot_g_mean_mag", "bp_rp", "parallax", "pmra", "pmdec",
            "astrometric_params_solved"]  # fmt: skip
    print(cone[[c for c in cols if c in cone]].to_string())


if __name__ == "__main__":
    main()
