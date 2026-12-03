"""Coverage check: what other sky surveys list within 10" of Gaia-BHOI-099 (VizieR, anonymous).

For each catalogue this records whether the query worked, how many rows came back, and the
separation of each row from the star *at that survey's epoch* (the star moves 53.5 mas/yr, so
2MASS in 1999 sees it ~0.97" south-west of its 2017.5 position). Raw replies are saved under
data/gaia_dr4/bhoi099/vizier/ with a provenance line each.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/deepdive_099/catalog_cones.py
"""

from __future__ import annotations

import csv
import datetime as dt
import io
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))

import numpy as np
import requests

from oddball.common.http import ANON_USER_AGENT
from oddball.common.paths import data_root

RA, DEC = 94.483277, -64.873597  # DR4, epoch J2017.5
PMRA, PMDEC = 36.820069, 38.816089  # mas/yr
URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"  # CDS main site gave 404 on 2026-12-03
# (label, VizieR table, ra col, dec col (unused: VizieR _RAJ2000/_DEJ2000 are used), epoch, columns)
CATS = [
    ("2MASS", "II/246/out", "RAJ2000", "DEJ2000", "JD", "2MASS,Jmag,Hmag,Kmag,Qflg,Bflg,Cflg,JD"),
    ("VHS DR5", "II/367/vhs_dr5", "RAJ2000", "DEJ2000", 2013.0, "**"),  # approx. epoch
    ("SkyMapper DR4", "II/379/smssdr4", "RAICRS", "DEICRS", 2017.0, "**"),  # approx. epoch
    (
        "CatWISE2020",
        "II/365/catwise",
        "RA_ICRS",
        "DE_ICRS",
        2015.4,
        "Name,W1mproPM,W2mproPM,nW1,nW2",
    ),
    ("unWISE", "II/363/unwise", "RAJ2000", "DEJ2000", 2015.0, "objID,FW1,FW2"),
    ("DES DR2", "II/371/des_dr2", "RAJ2000", "DEJ2000", 2016.0, "**"),
]


def out_dir() -> Path:
    d = data_root() / "gaia_dr4" / "bhoi099" / "vizier"
    d.mkdir(parents=True, exist_ok=True)
    return d


def query(table, cols, radius=10.0):
    params = {"-source": table, "-c": f"{RA} {DEC}", "-c.rs": radius, "-out": cols,
              "-out.add": "_r,_RAJ2000,_DEJ2000", "-out.max": 200, "-oc.form": "d"}  # fmt: skip
    r = requests.get(URL, params=params, headers={"User-Agent": ANON_USER_AGENT}, timeout=90)
    return r


def parse_tsv(text):
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 3:
        return []
    rows = list(csv.reader(io.StringIO("\n".join([lines[0]] + lines[3:])), delimiter="\t"))
    head = [h.strip() for h in rows[0]]
    return [dict(zip(head, [c.strip() for c in r], strict=False)) for r in rows[1:] if r]


def star_at(year):
    tau = year - 2017.5
    return (RA + PMRA * tau / 3.6e6 / np.cos(np.radians(DEC)), DEC + PMDEC * tau / 3.6e6)


def sep_arcsec(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2) * np.cos(np.radians(dec2))
    return 3600 * np.hypot(dra, dec1 - dec2)


def main():
    res = {}
    for label, table, rac, decc, epoch, cols in CATS:
        try:
            r = query(table, cols)
            ok = r.status_code == 200
            text = r.text
        except requests.RequestException as e:
            res[label] = {"ok": False, "error": type(e).__name__}
            continue
        fp = out_dir() / f"{table.replace('/', '_')}.tsv"
        fp.write_text(text)
        with (out_dir() / "provenance.jsonl").open("a") as f:
            f.write(json.dumps({"url": r.url, "status": r.status_code, "bytes": len(text),
                                "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")}) + "\n")  # fmt: skip
        err = [ln for ln in text.splitlines() if ln.startswith(("#***", "#ERROR", "#Warning"))]
        rows = parse_tsv(text) if ok else []
        out = []
        for row in rows:
            try:
                ra, dec = float(row["_RAJ2000"]), float(row["_DEJ2000"])
            except (KeyError, ValueError):
                continue
            yr = epoch
            if epoch == "JD":
                yr = 2000.0 + (float(row["JD"]) - 2451545.0) / 365.25
            sx, sy = star_at(yr if yr else 2017.5)
            out.append({"sep_from_star_at_epoch": round(float(sep_arcsec(ra, dec, sx, sy)), 2),
                        "epoch": yr, **{k: row[k] for k in list(row)[:12]}})  # fmt: skip
        wide = None
        if ok and not out:  # empty: is the catalogue empty here, or is the mirror answering blank?
            time.sleep(2)
            rw = query(table, cols, radius=120.0)
            wide = len(parse_tsv(rw.text)) if rw.status_code == 200 else None
        res[label] = {"ok": ok and not err, "n_rows_within_120as": wide, "status": r.status_code, "n_rows": len(out),
                      "errors": err[:3], "rows": sorted(out, key=lambda o: o["sep_from_star_at_epoch"])}  # fmt: skip
        print(label, res[label]["ok"], res[label]["n_rows"], wide,
              [o["sep_from_star_at_epoch"] for o in res[label]["rows"]], err[:1], flush=True)  # fmt: skip
        time.sleep(2)
    o = HERE.parents[2] / "outputs" / "gaia_bh" / "deepdive_099"
    o.mkdir(parents=True, exist_ok=True)
    (o / "catalog_cones.json").write_text(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
