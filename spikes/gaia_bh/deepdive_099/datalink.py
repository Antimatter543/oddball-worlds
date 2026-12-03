"""Anonymous Gaia DR4 DataLink download of one source's epoch astrometry, with polite retries.

The DR4 bulk bucket only carries ``epoch_astrometry`` for G < 16 (the "golden sample"), so a
G = 19 star has to come through the archive's DataLink service. The ESA NSS tools
(``nsstoolsdr4``) log in before calling DataLink, but the service also answers anonymous POSTs
(it names the reply ``anonymous-<uuid>.zip``). On 2026-12-03 it was overloaded, so this retries
with long back-off and records every attempt.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/deepdive_099/datalink.py --tries 6
"""

from __future__ import annotations

import datetime as dt
import json
import sys
import time
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))

import requests

from oddball.common.http import ANON_USER_AGENT
from oddball.common.paths import data_root

URL = "https://gea.esac.esa.int/data-server/data"
SID = 5476577876477650944


def out_dir() -> Path:
    d = data_root() / "gaia_dr4" / "bhoi099" / "datalink"
    d.mkdir(parents=True, exist_ok=True)
    return d


def fetch(retrieval_type: str, tries: int, fmt: str = "votable", timeout: float = 600.0,
          waits=(120, 300, 600, 900, 1200)) -> Path | None:  # fmt: skip
    d = out_dir()
    target = d / f"{retrieval_type}_{SID}.zip"
    log_fp = d / f"{retrieval_type}_attempts.jsonl"
    if target.exists() and zipfile.is_zipfile(target):
        print(f"{target} already present")
        return target
    params = {"VALID_DATA": "false", "ID": str(SID), "RELEASE": "Gaia DR4",
              "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": fmt,
              "RETRIEVAL_TYPE": retrieval_type, "USE_ZIP_ALWAYS": "true"}  # fmt: skip
    for k in range(tries):
        t0 = time.time()
        rec = {"utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"), "try": k + 1,
               "url": URL, "params": params}  # fmt: skip
        try:
            r = requests.post(URL, data=params, headers={"User-Agent": ANON_USER_AGENT},
                              timeout=timeout)  # fmt: skip
            rec.update(status=r.status_code, bytes=len(r.content),
                       ctype=r.headers.get("Content-Type"),
                       disposition=r.headers.get("Content-Disposition"))  # fmt: skip
            ok = r.status_code == 200 and r.content[:2] == b"PK"
            if ok:
                target.write_bytes(r.content)
        except requests.RequestException as e:
            ok = False
            rec.update(error=f"{type(e).__name__}: {str(e)[:200]}")
        rec["seconds"] = round(time.time() - t0, 1)
        with log_fp.open("a") as f:
            f.write(json.dumps(rec) + "\n")
        print(json.dumps({k: v for k, v in rec.items() if k != "params"}), flush=True)
        if ok:
            return target
        if k + 1 < tries:
            time.sleep(waits[min(k, len(waits) - 1)])
    return None


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--tries", type=int, default=5)
    ap.add_argument("--type", default="EPOCH_ASTROMETRY")
    ap.add_argument("--format", default="votable")
    a = ap.parse_args(argv)
    got = fetch(a.type, a.tries, fmt=a.format)
    if got is None:
        print("FAILED: no epoch data after all tries")
        sys.exit(2)
    with zipfile.ZipFile(got) as z:
        print(z.namelist())


if __name__ == "__main__":
    main()
