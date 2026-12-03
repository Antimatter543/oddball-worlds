"""Read a few sources' rows from the Gaia DR4 bulk-download bucket without downloading whole files.

The bucket (https://gaia-dr4.eu-1.cdn77-storage.com, open, no login) stores each product as
VOParquet files under ``Gaia/gdr4/<Folder>/<Product>/data/region=<R>/sector_<S>/...parquet``.
``<R>`` is a HEALPix pixel in the nested scheme: the base pixel as one hex digit (0-B) followed by
base-4 digits, one per level (so "0010" is the level-3 pixel 0*4^3 + 0b010). The level-12 pixel
of a source is ``source_id >> 35`` (Gaia convention), so the region holding a source is the one
whose name is a prefix of the source's own digit string. (Inferred from the file names and
checked by finding every target in the region it predicts; see ``locate``.)

The server honours HTTP Range requests, so a Parquet footer plus the row groups whose
``source_id`` statistics bracket a target are all that is fetched.
"""

from __future__ import annotations

import datetime as dt
import io
import json
import threading
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import requests

from oddball.common.http import ANON_USER_AGENT
from oddball.common.paths import data_root

HOST = "https://gaia-dr4.eu-1.cdn77-storage.com"
SESSION = requests.Session()
SESSION.headers["User-Agent"] = ANON_USER_AGENT
BYTES = {"n": 0}  # bytes fetched this process (reported in provenance)
_LOCK = threading.Lock()


def dr4_dir() -> Path:
    return data_root() / "gaia_dr4"


def region_digits(source_id: int) -> str:
    """Nested HEALPix digit string of the source's level-12 pixel: hex base pixel + 12 base-4."""
    hp12 = int(source_id) >> 35
    base, rest = divmod(hp12, 4**12)
    quad = "".join(str((rest >> (2 * k)) & 3) for k in range(11, -1, -1))
    return f"{base:X}" + quad


class HttpFile(io.RawIOBase):
    """Seekable read-only file over HTTP Range requests (enough for pyarrow's Parquet reader)."""

    def __init__(self, url: str, size: int):
        self.url, self.size, self.pos = url, size, 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = {0: off, 1: self.pos + off, 2: self.size + off}[whence]
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        n = min(n, self.size - self.pos)
        if n <= 0:
            return b""
        for attempt in range(4):
            try:
                r = SESSION.get(self.url, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"},
                                timeout=120)  # fmt: skip
                r.raise_for_status()
                break
            except requests.RequestException:
                if attempt == 3:
                    raise
        if r.status_code != 206 or len(r.content) != n:
            raise OSError(f"range read failed for {self.url}: {r.status_code} {len(r.content)}/{n}")
        with _LOCK:
            BYTES["n"] += n
        self.pos += n
        return r.content

    def readinto(self, b):
        data = self.read(len(b))
        b[: len(data)] = data
        return len(data)


@lru_cache(maxsize=None)
def file_index(product: str) -> pd.DataFrame:
    """Every data file of a product (e.g. ``"Spectroscopy/RvsEpochParametersSingle"`` or
    ``"GaiaSource"``) with its size and region, from the bucket's ``_data_file_sizes.txt``."""
    url = f"{HOST}/Gaia/gdr4/{product}/_data_file_sizes.txt"
    r = SESSION.get(url, timeout=60)
    r.raise_for_status()
    rows = []
    for line in r.text.splitlines():
        if not line.strip().endswith(tuple("0123456789")) or ".parquet" not in line:
            continue
        path, size = line.rsplit(None, 1)
        path = path.lstrip("./")
        region = path.split("region=")[1].split("/")[0]
        rows.append({"key": f"Gaia/gdr4/{product}/{path}", "size": int(size),
                     "region": region})  # fmt: skip
    return pd.DataFrame(rows)


def locate(index: pd.DataFrame, source_id: int) -> pd.DataFrame:
    """Files whose region contains the source (all sectors of that region)."""
    digits = region_digits(source_id)
    hit = index[[digits.startswith(r) for r in index.region]]
    return hit


def read_sources(product: str, source_ids, columns=None, id_col="source_id",
                 log=print) -> pd.DataFrame:  # fmt: skip
    """Rows of ``product`` for the given source ids, read with Range requests."""
    idx = file_index(product)
    want = sorted({int(s) for s in source_ids})
    by_key: dict[str, list[int]] = {}
    for s in want:
        hits = locate(idx, s)
        if not len(hits):
            log(f"  {product}: no region file for {s} (region digits {region_digits(s)[:6]}..)")
        for k in hits.key:
            by_key.setdefault(k, []).append(s)
    def one(item):
        key, ids = item
        size = int(idx.loc[idx.key == key, "size"].iloc[0])
        pf = pq.ParquetFile(HttpFile(f"{HOST}/{key}", size))
        names = pf.schema_arrow.names
        ci = names.index(id_col)
        missing = [] if columns is None else [c for c in columns if c not in names]
        if missing:
            log(f"  {product}: columns not in file: {missing}")
        cols = None if columns is None else [c for c in columns if c in names]
        groups = []
        for g in range(pf.metadata.num_row_groups):
            st = pf.metadata.row_group(g).column(ci).statistics
            if st is None or not st.has_min_max or any(st.min <= s <= st.max for s in ids):
                groups.append(g)
        if not groups:
            return None
        t = pf.read_row_groups(groups, columns=cols)
        mask = pa.compute.is_in(t[id_col], value_set=pa.array(ids, type=t[id_col].type))
        t = t.filter(mask)
        return t.to_pandas() if t.num_rows else None

    with ThreadPoolExecutor(max_workers=6) as ex:
        out = [r for r in ex.map(one, by_key.items()) if r is not None]
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def cached_rows(product: str, source_ids, columns=None, id_col="source_id",
                tag: str = "targets", refresh: bool = False, log=print) -> pd.DataFrame:  # fmt: skip
    """``read_sources`` with a cache under ``<data>/gaia_dr4/subsets/`` and a provenance file."""
    d = dr4_dir() / "subsets"
    d.mkdir(parents=True, exist_ok=True)
    name = product.split("/")[-1]
    fp, fm = d / f"{name}__{tag}.parquet", d / f"{name}__{tag}.json"
    ids = sorted({int(s) for s in source_ids})
    if fp.exists() and fm.exists() and not refresh:
        meta = json.loads(fm.read_text())
        if set(meta["source_ids"]) >= set(ids):
            df = pd.read_parquet(fp)
            return df[df[id_col].isin(ids)] if len(df) else df
    b0 = BYTES["n"]
    df = read_sources(product, ids, columns=columns, id_col=id_col, log=log)
    if len(df):
        df.to_parquet(fp, index=False)
    else:
        pd.DataFrame({id_col: pd.Series([], dtype="int64")}).to_parquet(fp, index=False)
    fm.write_text(json.dumps({"product": f"Gaia/gdr4/{product}", "host": HOST,
                              "source_ids": ids, "columns": columns, "rows": len(df),
                              "bytes_fetched": BYTES["n"] - b0,
                              "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")}))  # fmt: skip
    log(f"  {name}: {len(df)} rows for {len(ids)} ids, {(BYTES['n'] - b0) / 1e6:.1f} MB fetched")
    return df
