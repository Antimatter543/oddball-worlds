"""Download the DR4 non-single-star tables the neutron-star search selects from.

Whole files from the open DR4 bucket (no login), streamed one file at a time and written as
column-trimmed Parquet under ``<data>/gaia_dr4/ns_search/``:

* ``nss_two_body_orbit`` + ``_supp`` (2.7 GB transferred; the bulky ``correlations`` column is
  dropped on arrival, everything else kept)
* ``nss_masses`` + ``_supp`` (all columns but ``correlations``; the older ``count_massive.py``
  cache lacks ``fluxratio`` and ``solution_id``)
* the three ``Performance_verification/nss_orbital_alternative_validation_criteria_*`` tables
  (single files, kept whole). Read, then deleted: they are the DR4 team's exoplanet / brown-dwarf
  validation of Orbital solutions (companion masses in Jupiter masses), not a compact-object
  list, and nothing in the search uses them.

A provenance JSON (files, bytes, rows, UTC) is written next to each output.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/ns_search/fetch_nss.py
"""

from __future__ import annotations

import datetime as dt
import io
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import pyarrow as pa
import pyarrow.parquet as pq
from bucket import HOST, SESSION, file_index
from common import DR4

OUT = DR4 / "ns_search"
DROP = {"correlations"}

PARTITIONED = [
    "Non-single_stars/NssMasses",
    "Non-single_stars/NssMassesSupp",
    "Non-single_stars/NssTwoBodyOrbitSupp",
    "Non-single_stars/NssTwoBodyOrbit",
]
SINGLE = [
    "Performance_verification/NssOrbitalAlternativeValidationCriteriaK1A0",
    "Performance_verification/NssOrbitalAlternativeValidationCriteriaK1A23",
    "Performance_verification/NssOrbitalAlternativeValidationCriteriaK2A0",
]


def _get(key: str) -> bytes:
    for attempt in range(10):
        try:
            r = SESSION.get(f"{HOST}/{key}", timeout=300)
            r.raise_for_status()
            return r.content
        except Exception:
            if attempt == 9:
                raise
            time.sleep(min(10 * (attempt + 1), 90))  # the CDN answered 503 under load
    raise RuntimeError("unreachable")


def _trim(t: pa.Table, origin: str) -> pa.Table:
    t = t.select([c for c in t.column_names if c not in DROP])
    return t.append_column("origin_table", pa.array([origin] * t.num_rows, pa.string()))


def fetch_partitioned(product: str) -> None:
    """All files of one partitioned product -> ``<name>.parquet`` (schema of the first file)."""
    name = product.split("/")[-1]
    fp, fm = OUT / f"{name}.parquet", OUT / f"{name}.json"
    if fp.exists() and fm.exists():
        print(f"{fp} present")
        return
    idx = file_index(product)
    tmp = fp.with_suffix(".part")
    writer, schema, nbytes, nrows, t0 = None, None, 0, 0, time.time()

    parts = OUT / f"{name}.parts"  # per-file cache so an interrupted run resumes
    parts.mkdir(exist_ok=True)

    def one(key):
        pp = parts / (key.rsplit("/", 1)[-1])
        if pp.exists():
            return pq.read_table(pp), int(pp.stat().st_size)
        raw = _get(key)
        t = _trim(pq.read_table(io.BytesIO(raw)), name)
        pq.write_table(t, pp.with_suffix(".tmp"), compression="zstd")
        pp.with_suffix(".tmp").rename(pp)
        return t, len(raw)

    with ThreadPoolExecutor(max_workers=6) as ex:
        for i, (t, n) in enumerate(ex.map(one, idx.key)):
            if schema is None:
                schema = t.schema
                writer = pq.ParquetWriter(tmp, schema, compression="zstd")
            writer.write_table(t.select(schema.names).cast(schema))
            nbytes += n
            nrows += t.num_rows
            if i % 300 == 0:
                print(f"  {product}: {i + 1}/{len(idx)} files, {nbytes / 1e6:.0f} MB, "
                      f"{time.time() - t0:.0f} s", flush=True)  # fmt: skip
    writer.close()
    tmp.rename(fp)
    for pp in parts.glob("*"):
        pp.unlink()
    parts.rmdir()
    fm.write_text(json.dumps({"product": f"Gaia/gdr4/{product}", "host": HOST, "files": len(idx),
                              "bytes": nbytes, "rows": nrows, "dropped_columns": sorted(DROP),
                              "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")},
                             indent=1))  # fmt: skip
    print(f"{product}: {nrows} rows, {nbytes / 1e6:.0f} MB, {time.time() - t0:.0f} s", flush=True)


def fetch_single(product: str) -> None:
    name = product.split("/")[-1]
    fp, fm = OUT / f"{name}.parquet", OUT / f"{name}.json"
    if fp.exists() and fm.exists():
        print(f"{fp} present")
        return
    txt = SESSION.get(f"{HOST}/Gaia/gdr4/{product}/_data_file_sizes.txt", timeout=60).text
    line = next(ln for ln in txt.splitlines() if ".parquet" in ln)
    path, size = line.rsplit(None, 1)
    key = f"Gaia/gdr4/{product}/{path.lstrip('./')}"
    raw = _get(key)
    t = pq.read_table(io.BytesIO(raw))
    pq.write_table(t, fp, compression="zstd")
    fm.write_text(json.dumps({"product": f"Gaia/gdr4/{product}", "key": key, "host": HOST,
                              "bytes": len(raw), "listed_size": int(size), "rows": t.num_rows,
                              "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")},
                             indent=1))  # fmt: skip
    print(f"{product}: {t.num_rows} rows, {len(raw) / 1e6:.1f} MB")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for p in SINGLE:
        fetch_single(p)
    for p in PARTITIONED:
        fetch_partitioned(p)


if __name__ == "__main__":
    main()
