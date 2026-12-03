"""SIMBAD look-up for the 126 black-hole-table sources (identifiers, object type, references).

First by identifier (``Gaia DR3 <source_id>``: DR4 keeps most DR3 source ids), then, for sources
SIMBAD does not know by that name, a 3" cone around the position moved to J2000. Only Gaia ids
and coordinates are sent; the User-Agent is the anonymous one in ``oddball.common.http``.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/simbad.py
"""

from __future__ import annotations

import datetime as dt
import io
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pandas as pd
import requests
from common import CACHE, DR4_EPOCH, bh_table
from orbit import propagate

from oddball.common.http import ANON_USER_AGENT

TAPS = ("https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync")  # fmt: skip


def tap(query: str) -> pd.DataFrame:
    err = None
    for url in TAPS:
        try:
            r = requests.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                         "QUERY": query}, headers={"User-Agent": ANON_USER_AGENT},
                              timeout=120)  # fmt: skip
            r.raise_for_status()
            return pd.read_csv(io.StringIO(r.text))
        except Exception as e:  # noqa: BLE001
            err = repr(e)[:200]
    raise RuntimeError(f"SIMBAD TAP failed: {err}")


def run():
    bh = bh_table()
    CACHE.mkdir(parents=True, exist_ok=True)
    ids = ", ".join(f"'Gaia DR3 {s}'" for s in bh.source_id)
    base = tap("SELECT i.id AS qid, b.oid, b.main_id, b.otype, b.sp_type, b.nbref, b.ra, b.dec "
               f"FROM ident AS i JOIN basic AS b ON i.oidref = b.oid WHERE i.id IN ({ids})")  # fmt: skip
    base["source_id"] = base.qid.str.replace("Gaia DR3 ", "", regex=False).astype("int64")
    base["how"] = "id"
    # cone for the rest
    rest = bh[~bh.source_id.isin(base.source_id)]
    ra, dec = propagate(rest.ra, rest.dec, rest.pmra, rest.pmdec, DR4_EPOCH, 2000.0)
    cones = []
    for s, a, d in zip(rest.source_id, ra, dec, strict=True):
        q = ("SELECT b.oid, b.main_id, b.otype, b.sp_type, b.nbref, b.ra, b.dec, "
             f"DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {a:.7f}, {d:.7f})) * 3600 AS sep "
             f"FROM basic AS b WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), "
             f"CIRCLE('ICRS', {a:.7f}, {d:.7f}, {3 / 3600:.7f})) = 1")  # fmt: skip
        c = tap(q)
        if len(c):
            c["source_id"], c["how"] = int(s), "cone3"
            cones.append(c)
        time.sleep(0.3)
    allb = pd.concat([base] + cones, ignore_index=True)
    oids = ", ".join(str(int(o)) for o in allb.oid.unique())
    idents = tap(f"SELECT oidref AS oid, id FROM ident WHERE oidref IN ({oids})")
    otypes = tap(f"SELECT oidref AS oid, otype FROM otypes WHERE oidref IN ({oids})")
    refs = tap("SELECT h.oidref AS oid, r.bibcode, r.title, r.\"year\" AS yr, r.nbobject FROM has_ref AS h "
               f"JOIN ref AS r ON h.oidbibref = r.oidbib WHERE h.oidref IN ({oids})")  # fmt: skip
    allb.to_parquet(CACHE / "simbad_basic.parquet", index=False)
    idents.to_parquet(CACHE / "simbad_ident.parquet", index=False)
    otypes.to_parquet(CACHE / "simbad_otypes.parquet", index=False)
    refs.to_parquet(CACHE / "simbad_refs.parquet", index=False)
    (CACHE / "simbad_provenance.json").write_text(json.dumps(
        {"service": TAPS, "n_sources": len(bh), "n_found_by_id": int((allb.how == "id").sum()),
         "n_cone_rows": int((allb.how == "cone3").sum()),
         "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")}))  # fmt: skip
    print(f"SIMBAD: {base.source_id.nunique()} by id, {len(cones)} more by 3\" cone, "
          f"{len(idents)} identifiers, {len(refs)} references")  # fmt: skip


if __name__ == "__main__":
    run()
