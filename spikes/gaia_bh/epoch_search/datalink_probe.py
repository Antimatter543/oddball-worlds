"""How fast can anonymous DataLink deliver epoch astrometry for faint (G > 16) stars?

The ESA archive documents a cap of 50 source ids per DataLink request for anonymous users
(5000 when logged in; we do not log in). This sends a few requests of 1, 10 and 50 ids, one at
a time with a pause between them, and logs status, seconds and bytes per request. It stops a
request size after an HTTP 429 or 5xx (one retry after a long pause), so it never hammers.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/epoch_search/datalink_probe.py ids.txt --sizes 1 10 50
"""

from __future__ import annotations

import datetime as dt
import io
import json
import sys
import time
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import requests
from common import DR4

from oddball.common.http import ANON_USER_AGENT

URL = "https://gea.esac.esa.int/data-server/data"
OUT = DR4 / "epoch_probe" / "datalink"


def request(ids, timeout=900.0):
    params = {"VALID_DATA": "false", "ID": ",".join(str(i) for i in ids), "RELEASE": "Gaia DR4",
              "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "votable",
              "RETRIEVAL_TYPE": "EPOCH_ASTROMETRY", "USE_ZIP_ALWAYS": "true"}  # fmt: skip
    rec = {"utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"), "n_ids": len(ids)}
    t0 = time.time()
    try:
        r = requests.post(URL, data=params, headers={"User-Agent": ANON_USER_AGENT},
                          timeout=timeout)  # fmt: skip
        rec.update(status=r.status_code, bytes=len(r.content))
        if r.status_code == 200 and r.content[:2] == b"PK":
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                names = [n for n in z.namelist() if n.lower().endswith(".xml")]
                rec["files_in_zip"] = len(names)
                d = OUT / f"n{len(ids)}_{int(t0)}"
                d.mkdir(parents=True, exist_ok=True)
                z.extractall(d)
            rec["dir"] = str(d)
        else:
            rec["body_head"] = r.content[:300].decode("utf-8", "replace")
    except requests.RequestException as e:
        rec["error"] = f"{type(e).__name__}: {str(e)[:200]}"
    rec["seconds"] = round(time.time() - t0, 1)
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "attempts.jsonl").open("a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)
    return rec


def count_sources(d: Path) -> dict:
    """Sources and transits in the returned VOTable(s)."""
    from astropy.io.votable import parse

    n_src, n_tr = set(), 0
    for f in d.rglob("*.xml"):
        for t in parse(str(f)).iter_tables():
            a = t.array
            if "source_id" in a.dtype.names:
                n_src.update(int(x) for x in a["source_id"])
                n_tr += len(a)
    return {"sources": len(n_src), "transits": n_tr}


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("ids_file")
    ap.add_argument("--sizes", nargs="+", type=int, default=[1, 10, 50])
    ap.add_argument("--pause", type=float, default=60.0)
    a = ap.parse_args(argv)
    ids = [int(x) for x in Path(a.ids_file).read_text().split()]
    pos = 0
    for k, n in enumerate(a.sizes):
        batch = ids[pos : pos + n]
        pos += n
        if k:
            time.sleep(a.pause)
        rec = request(batch)
        if rec.get("status") in (429, 500, 502, 503, 504) or "error" in rec:
            time.sleep(300)
            rec = request(batch)
        if rec.get("dir"):
            c = count_sources(Path(rec["dir"]))
            rec.update(c)
            print(json.dumps({"n_ids": n, **c, "seconds": rec["seconds"],
                              "s_per_source": rec["seconds"] / max(c["sources"], 1)}), flush=True)  # fmt: skip
            with (OUT / "summary.jsonl").open("a") as f:
                f.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main()
