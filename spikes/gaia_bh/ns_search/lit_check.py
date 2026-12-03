"""Literature status of the stage-2 survivors: SIMBAD, plus the lists held locally.

For every non-BH-table source in ``stage2_vetted_<set>.parquet``:

* SIMBAD (CDS, else the CfA mirror; ``simbad.tap``): identifier ``Gaia DR3 <id>`` (DR4 keeps most
  DR3 ids), then a 3" cone at the J2000 position; main id, object type, number of references,
  and the bibcodes. A failed query is recorded as ``simbad_status = failed``, not as "unknown".
* Shahaf et al. 2024 (paper II, arXiv:2309.15143) table I: 9,786 DR3 astrometric binaries whose
  companion is probably a white dwarf (AMRF class II/III with lower masses). A survivor in this
  table has been read as a WD system before.
* the assembled NS / BH candidate lists (``lit_lists``, from ``lit.py``) and the 126-row BH table
  (``in_bh_table``) are already columns.

Output: ``outputs/gaia_bh/ns_search/lit_check_<set>.parquet`` (+ ``.json`` provenance).

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/lit_check.py [--set s5]
"""

from __future__ import annotations

import datetime as dt
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import numpy as np
import pandas as pd
from common import DR4, DR4_EPOCH, OUT
from orbit import propagate
from simbad import TAPS, tap

OUTD = OUT / "ns_search"
LIT = DR4 / "ns_search" / "lit"


def simbad(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    ids = ", ".join(f"'Gaia DR3 {s}'" for s in d.source_id)
    try:
        by_id = tap("SELECT i.id AS qid, b.oid, b.main_id, b.otype, b.nbref FROM ident AS i "
                    f"JOIN basic AS b ON i.oidref = b.oid WHERE i.id IN ({ids})")  # fmt: skip
        by_id["source_id"] = by_id.qid.str.replace("Gaia DR3 ", "", regex=False).astype("int64")
        by_id["how"] = "id"
        rows.append(by_id.drop(columns="qid"))
        id_ok = True
    except RuntimeError as e:
        print("SIMBAD id query failed:", e)
        by_id, id_ok = pd.DataFrame(columns=["source_id"]), False
    status = {}
    ra, dec = propagate(d.ra, d.dec, d.pmra, d.pmdec, DR4_EPOCH, 2000.0)
    for s, a, b in zip(d.source_id, ra, dec, strict=True):
        if s in set(by_id.source_id):
            status[s] = "found by id"
            continue
        q = ("SELECT b.oid, b.main_id, b.otype, b.nbref, "
             f"DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {a:.7f}, {b:.7f})) * 3600 AS sep "
             "FROM basic AS b WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), "
             f"CIRCLE('ICRS', {a:.7f}, {b:.7f}, {3 / 3600:.7f})) = 1")  # fmt: skip
        try:
            c = tap(q)
            status[s] = 'found in 3" cone' if len(c) else 'queried, nothing within 3"'
            if len(c):
                c["source_id"], c["how"] = int(s), "cone3"
                rows.append(c)
        except RuntimeError:
            status[s] = "failed"
        time.sleep(0.3)
    hits = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    refs = pd.DataFrame(columns=["oid", "bibcode"])
    if len(hits):
        oids = ", ".join(str(int(o)) for o in hits.oid.unique())
        try:
            refs = tap("SELECT h.oidref AS oid, r.bibcode FROM has_ref AS h JOIN ref AS r "
                       f"ON h.oidbibref = r.oidbib WHERE h.oidref IN ({oids})")  # fmt: skip
        except RuntimeError as e:
            print("SIMBAD refs failed:", e)
    out = d[["source_id"]].copy()
    out["simbad_status"] = out.source_id.map(status)
    if not id_ok:
        out["simbad_status"] = out.simbad_status.replace("found by id", "failed")
    if len(hits):
        first = hits.sort_values("how").drop_duplicates("source_id")
        bib = refs.groupby("oid").bibcode.apply(lambda b: " ".join(sorted(b)))
        first = first.assign(simbad_bibcodes=first.oid.map(bib))
        out = out.merge(first[["source_id", "main_id", "otype", "nbref", "simbad_bibcodes"]]
                        .rename(columns={"main_id": "simbad_main_id", "otype": "simbad_otype",
                                         "nbref": "simbad_nbref"}), on="source_id", how="left")  # fmt: skip
    return out


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="s5")
    a = ap.parse_args(argv)
    d = pd.read_parquet(OUTD / f"stage2_vetted_{a.set}.parquet")
    d = d[~d.in_bh_table]
    s2 = pd.read_csv(LIT / "shahaf2024_II_nonclassI_tableI.csv", usecols=["source_id"])
    out = simbad(d)
    out["in_shahaf24_wd_table"] = out.source_id.isin(s2.source_id)
    out.to_parquet(OUTD / f"lit_check_{a.set}.parquet", index=False)
    prov = {"utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"), "simbad": TAPS,
            "n": len(out), "status_counts": out.simbad_status.value_counts().to_dict(),
            "n_in_shahaf24_wd_table": int(out.in_shahaf24_wd_table.sum()),
            "shahaf24_table_rows": len(s2)}  # fmt: skip
    (OUTD / f"lit_check_{a.set}.json").write_text(json.dumps(prov, indent=1))
    print(json.dumps(prov, indent=1))
    pd.set_option("display.width", 220)
    x = out[out.simbad_status.str.startswith("found") | out.in_shahaf24_wd_table]
    print(x.drop(columns="simbad_bibcodes", errors="ignore").to_string())
    print("bibcodes:", np.unique(" ".join(out.get("simbad_bibcodes", pd.Series(dtype=str))
                                          .dropna()).split()).tolist())  # fmt: skip


if __name__ == "__main__":
    main()
