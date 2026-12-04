"""Fetch Gaia DR4 RVS spectra (mean and epoch) and GSP-Spec rows from the open DR4 bucket.

The DR4 bucket stores ``Spectroscopy/RvsMeanSpectrum`` (all sources with a published mean RVS
spectrum) and ``Golden_sample/RvsEpochSpectrumGoldenSample`` (per-transit spectra, G_RVS < 14
only). Parquet row groups there hold ~19k spectra (~130 MB) each and are sorted by source_id, so
the smallest unit we can read for one star is its whole row group. That is a feature here: the
neighbours in the same row group are stars on the same patch of sky, observed with the same scan
pattern, and they make the "twin" comparison sample at no extra cost.

``Golden_sample`` products have no ``_data_file_sizes.txt``; their files are listed with the
bucket's S3 listing (``?prefix=``).

Everything is cached under ``<data>/gaia_dr4/ns_search/rvs_spec/`` with a JSON provenance file
per read (product, key, row group, bytes, UTC time).
"""

from __future__ import annotations

import datetime as dt
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import pandas as pd
import pyarrow.parquet as pq
from bucket import BYTES, HOST, SESSION, HttpFile, file_index, region_digits

from oddball.common.paths import data_root

CACHE = data_root() / "gaia_dr4" / "ns_search" / "rvs_spec"
MEAN = "Spectroscopy/RvsMeanSpectrum"
EPOCH = "Golden_sample/RvsEpochSpectrumGoldenSample"
AP = ("Astrophysical_parameters/ApRvs", "Astrophysical_parameters/ApChem",
      "Astrophysical_parameters/ApRvsEpoch")  # fmt: skip
MEAN_COLS = ["source_id", "flux", "flux_error", "index", "combined_transits", "combined_ccds",
             "deblended_ccds", "normalisation_method", "combination_method", "is_contaminated",
             "has_spikes", "invalid_radial_velocity"]  # fmt: skip
EPOCH_COLS = ["source_id", "transit_id", "flux", "flux_error", "index", "obs_time_rv",
              "combined_ccds", "deblended_ccds", "normalisation_method", "is_contaminated"]  # fmt: skip


def s3_listing(prefix: str) -> pd.DataFrame:
    """Keys and sizes under ``prefix`` from the bucket's S3 listing (follows truncation)."""
    rows, marker = [], ""
    while True:
        r = SESSION.get(f"{HOST}/", params={"prefix": prefix, "marker": marker,
                                            "max-keys": 1000}, timeout=60)  # fmt: skip
        r.raise_for_status()
        ks = re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>", r.text)
        rows += [{"key": k, "size": int(s)} for k, s in ks if k.endswith(".parquet")]
        if "<IsTruncated>true" not in r.text or not ks:
            break
        marker = ks[-1][0]
    return pd.DataFrame(rows, columns=["key", "size"])


def region_files(product: str, source_id: int) -> pd.DataFrame:
    """Data files of ``product`` whose region holds ``source_id``."""
    digits = region_digits(source_id)
    if product.startswith("Golden_sample/"):
        # regions are 4-digit prefixes in the golden sample; try the longest that exists
        for n in range(len(digits), 0, -1):
            d = s3_listing(f"Gaia/gdr4/{product}/data/region={digits[:n]}/")
            if len(d):
                return d
        return d
    idx = file_index(product)
    return idx[[digits.startswith(r) for r in idx.region]][["key", "size"]]


def rowgroups(product: str, source_id: int) -> pd.DataFrame:
    """Footer statistics (source_id min/max, rows, bytes) of every row group in the region."""
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"rowgroups__{product.split('/')[-1]}__{region_digits(source_id)[:4]}.csv"
    if f.exists():
        d = pd.read_csv(f)
        if ((d.lo <= source_id) & (source_id <= d.hi)).any():
            return d
    out = []
    for r in region_files(product, source_id).itertuples():
        pf = pq.ParquetFile(HttpFile(f"{HOST}/{r.key}", int(r.size)))
        ci = pf.schema_arrow.names.index("source_id")
        for g in range(pf.metadata.num_row_groups):
            rg = pf.metadata.row_group(g)
            st = rg.column(ci).statistics
            out.append({"key": r.key, "size": int(r.size), "rg": g, "n": rg.num_rows,
                        "cbytes": sum(rg.column(j).total_compressed_size
                                      for j in range(rg.num_columns)),
                        "lo": int(st.min), "hi": int(st.max)})  # fmt: skip
    d = pd.DataFrame(out)
    old = pd.read_csv(f) if f.exists() else pd.DataFrame()
    d = pd.concat([old, d]).drop_duplicates(["key", "rg"])
    d.to_csv(f, index=False)
    return d


def read_rowgroup(product: str, source_id: int, columns: list[str], log=print) -> pd.DataFrame:
    """The whole row group of ``product`` that holds ``source_id`` (cached as Parquet)."""
    rg = rowgroups(product, source_id)
    hit = rg[(rg.lo <= source_id) & (source_id <= rg.hi)]
    if not len(hit):
        log(f"  {product}: no row group brackets {source_id}")
        return pd.DataFrame()
    frames = []
    for r in hit.itertuples():
        name = Path(r.key).stem + f"__rg{r.rg}"
        fp, fm = CACHE / "rg" / f"{name}.parquet", CACHE / "rg" / f"{name}.json"
        if fp.exists() and fm.exists():
            frames.append(pd.read_parquet(fp))
            continue
        fp.parent.mkdir(parents=True, exist_ok=True)
        b0 = BYTES["n"]
        pf = pq.ParquetFile(HttpFile(f"{HOST}/{r.key}", int(r.size)))
        cols = [c for c in columns if c in pf.schema_arrow.names]
        t = pf.read_row_group(int(r.rg), columns=cols)
        t.to_pandas().to_parquet(fp, index=False)
        fm.write_text(json.dumps({"product": f"Gaia/gdr4/{product}", "host": HOST, "key": r.key,
                                  "row_group": int(r.rg), "rows": t.num_rows,
                                  "bytes_fetched": BYTES["n"] - b0, "columns": cols,
                                  "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")}))  # fmt: skip
        log(f"  {name}: {t.num_rows} rows, {(BYTES['n'] - b0) / 1e6:.0f} MB")
        frames.append(pd.read_parquet(fp))
    return pd.concat(frames, ignore_index=True)


def read_region_table(product: str, source_id: int, log=print) -> pd.DataFrame:
    """A small whole-region table (ApRvs / ApChem / ApRvsEpoch: ~1-10 MB per region)."""
    out = []
    for r in region_files(product, source_id).itertuples():
        fp = CACHE / "ap" / (Path(r.key).stem + ".parquet")
        if not fp.exists():
            fp.parent.mkdir(parents=True, exist_ok=True)
            b0 = BYTES["n"]
            pq.ParquetFile(HttpFile(f"{HOST}/{r.key}", int(r.size))).read().to_pandas() \
                .to_parquet(fp, index=False)  # fmt: skip
            fp.with_suffix(".json").write_text(json.dumps({
                "product": f"Gaia/gdr4/{product}", "key": r.key, "bytes_fetched": BYTES["n"] - b0,
                "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")}))  # fmt: skip
            log(f"  {fp.name}: {(BYTES['n'] - b0) / 1e6:.1f} MB")
        out.append(pd.read_parquet(fp))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def bytes_fetched() -> int:
    return BYTES["n"]
