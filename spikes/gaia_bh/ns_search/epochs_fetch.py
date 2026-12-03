"""Per-visit DR4 astrometry for a short list of sources (anonymous DataLink) + their NSS epoch flags.

Generalises ``deepdive_099/datalink.py`` (one hard-coded source) to any source id:

* ``EPOCH_ASTROMETRY`` from the Gaia archive DataLink service, anonymous POST (no login), one
  zip per source under ``<data>/gaia_dr4/ns_search/epochs/<source_id>/``, every attempt logged
  to ``attempts.jsonl`` there (time, HTTP status, bytes, seconds).
* ``nss_epoch_flags`` rows (which visits / CCDs the published orbit used) from the open bucket
  (``bucket.cached_rows``, tag ``ns_refit``).

A failure is recorded as a failure (status in the attempts log), never as "no data".

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/ns_search/epochs_fetch.py 2820326936759269760 [...]
"""

from __future__ import annotations

import datetime as dt
import json
import sys
import time
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import requests
from bucket import cached_rows
from common import DR4

from oddball.common.http import ANON_USER_AGENT

URL = "https://gea.esac.esa.int/data-server/data"


def epoch_dir(sid: int) -> Path:
    d = DR4 / "ns_search" / "epochs" / str(sid)
    d.mkdir(parents=True, exist_ok=True)
    return d


def fetch_epochs(sid: int, tries: int = 4, timeout: float = 600.0,
                 waits=(60, 180, 300, 600)) -> Path | None:  # fmt: skip
    d = epoch_dir(sid)
    target = d / f"EPOCH_ASTROMETRY_{sid}.zip"
    if target.exists() and zipfile.is_zipfile(target):
        return target
    params = {"VALID_DATA": "false", "ID": str(sid), "RELEASE": "Gaia DR4",
              "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "votable",
              "RETRIEVAL_TYPE": "EPOCH_ASTROMETRY", "USE_ZIP_ALWAYS": "true"}  # fmt: skip
    for k in range(tries):
        t0 = time.time()
        rec = {"utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"), "try": k + 1,
               "url": URL, "source_id": sid}  # fmt: skip
        try:
            r = requests.post(URL, data=params, headers={"User-Agent": ANON_USER_AGENT},
                              timeout=timeout)  # fmt: skip
            rec.update(status=r.status_code, bytes=len(r.content),
                       ctype=r.headers.get("Content-Type"))  # fmt: skip
            ok = r.status_code == 200 and r.content[:2] == b"PK"
            if ok:
                target.write_bytes(r.content)
        except requests.RequestException as e:
            ok = False
            rec.update(error=f"{type(e).__name__}: {str(e)[:200]}")
        rec["seconds"] = round(time.time() - t0, 1)
        with (d / "attempts.jsonl").open("a") as f:
            f.write(json.dumps(rec) + "\n")
        print(json.dumps(rec), flush=True)
        if ok:
            with zipfile.ZipFile(target) as z:
                z.extractall(d / "unz")
            return target
        if k + 1 < tries:
            time.sleep(waits[min(k, len(waits) - 1)])
    return None


def votable_path(sid: int) -> Path | None:
    got = list((epoch_dir(sid) / "unz").rglob("EPOCH_ASTROMETRY*.xml"))
    return got[0] if got else None


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("ids", nargs="+", type=int)
    ap.add_argument("--tries", type=int, default=4)
    a = ap.parse_args(argv)
    cached_rows("Non-single_stars/NssEpochFlags", a.ids, columns=None, tag="ns_refit")
    for sid in a.ids:
        got = fetch_epochs(sid, tries=a.tries)
        print(sid, "OK" if got else "FAILED", votable_path(sid), flush=True)


if __name__ == "__main__":
    main()
