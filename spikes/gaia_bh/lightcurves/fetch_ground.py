"""Ground-based survey light curves for the 126 BH-table sources (anonymous services only).

  ztf     IRSA ZTF light-curve API (DR as served on the query date), 2.5" cone at the J2020.0
          position, catflags == 0. ZTF covers dec >~ -31 deg; south of -32 the query is not
          sent and the status is ``no_coverage``. ZTF saturates near 12.5-13 mag.
  asas3   ASAS-3 (Pojmanski, Warsaw): catalogue query (15" box, J2000) then the data file of the
          nearest ASAS id. V band, 15" pixels, apertures 2-6 px, so blending is a real risk.
          Covers dec <~ +28 deg, V ~ 8-14.
  asassn  ASAS-SN *variable-star database* light curves (JSON of the public variable pages).
          Only stars already catalogued as ASAS-SN variables have one. The general-purpose
          Sky Patrol v2 server (asassn-lb01.ifa.hawaii.edu:9006) is probed once per run; when it
          does not answer, every other source is recorded as ``failed`` (not "nothing seen").

ATLAS forced photometry needs an account, so it is not used (``skipped``).

    ODDBALL_DATA=... python -I spikes/gaia_bh/lightcurves/fetch_ground.py [--only ztf asas3]
"""

from __future__ import annotations

import argparse
import io
import re
import sys
import time
from pathlib import Path

_H = Path(__file__).resolve().parent
sys.path[:0] = [str(_H), str(_H.parent), str(_H.parents[2] / "src")]  # here, gaia_bh, src

import numpy as np
import pandas as pd
import requests
from common import DR4_EPOCH, bh_table
from lc_common import lc_path, load_status, save_status, targets
from orbit import propagate

from oddball.common.http import ANON_USER_AGENT

S = requests.Session()
S.headers["User-Agent"] = ANON_USER_AGENT

ZTF_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
ASAS_CAT = "https://www.astrouw.edu.pl/cgi-asas/asas_cat_input"
ASAS_DATA = "https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data"
ASASSN_VAR = "https://asas-sn.osu.edu/variables"
SKYPATROL = "http://asassn-lb01.ifa.hawaii.edu:9006/get_current_message"


def positions(epoch: float) -> pd.DataFrame:
    bh = bh_table()
    ra, dec = propagate(bh.ra, bh.dec, bh.pmra, bh.pmdec, DR4_EPOCH, epoch)
    return pd.DataFrame({"source_id": bh.source_id.astype("int64"), "ra": ra, "dec": dec})


def _get(url, tries=3, timeout=120, **kw):
    err = None
    for k in range(tries):
        try:
            r = (
                S.get(url, timeout=timeout, **kw)
                if "data" not in kw
                else S.post(url, timeout=timeout, **kw)
            )
            r.raise_for_status()
            return r
        except requests.RequestException as e:
            err = e
            time.sleep(3 * (k + 1))
    raise RuntimeError(f"{url}: {err!r}"[:300])


# ---------------------------------------------------------------- ZTF
def ztf(sid: int, ra: float, dec: float, radius_arcsec: float = 2.5):
    if dec < -32:
        return save_status("ztf", sid, "no_coverage", note="dec < -32: outside the ZTF sky")
    params = {"POS": f"CIRCLE {ra:.6f} {dec:.6f} {radius_arcsec / 3600:.6f}", "FORMAT": "csv"}
    try:
        r = _get(ZTF_URL, params=params, timeout=180)
        df = pd.read_csv(io.StringIO(r.text))
    except Exception as e:  # noqa: BLE001
        return save_status("ztf", sid, "failed", error=repr(e)[:300])
    if not len(df):
        return save_status("ztf", sid, "no_coverage", note="query answered with 0 rows",
                           radius_arcsec=radius_arcsec)  # fmt: skip
    n_all = len(df)
    df = df[df.catflags == 0]
    keep = ["oid", "hjd", "mjd", "mag", "magerr", "catflags", "filtercode", "ra", "dec", "field",
            "ccdid", "limitmag", "exptime"]  # fmt: skip
    df = df[[c for c in keep if c in df.columns]]
    df.to_parquet(lc_path("ztf", sid), index=False)
    return save_status("ztf", sid, "covered", n_rows_all=n_all, n_catflags0=len(df),
                       oids=sorted(map(int, df.oid.unique())), radius_arcsec=radius_arcsec,
                       service=ZTF_URL)  # fmt: skip


# ---------------------------------------------------------------- ASAS-3
def _sexa(ra, dec):
    from astropy.coordinates import SkyCoord

    c = SkyCoord(ra, dec, unit="deg")
    return c.to_string("hmsdms", sep=":", precision=1).replace(" ", " ")


def parse_asas(text: str) -> pd.DataFrame:
    """ASAS-3 data file -> rows (hjd [HJD-2450000], dataset, mag_0..mag_4, mer_0..mer_4, grade).

    Each dataset block starts with ``#dataset= k ; n FIELD`` and has its own column header
    (``#  HJD  MAG_2 MAG_0 ...``; the aperture order varies), so the header is parsed per block.
    The dataset key is the field name. 29.999 means "not measured" and is turned into NaN.
    """
    rows, ds, order = [], None, None
    for line in text.splitlines():
        if line.startswith("#dataset="):
            ds = line.split(";")[-1].split()[-1] if ";" in line else line
            order = None
            continue
        if line.startswith("#") and "HJD" in line and "MAG_" in line:
            order = line.lstrip("#").split()
            continue
        if not line.strip() or line.startswith("#") or order is None:
            continue
        p = line.split()
        if len(p) < len(order):
            continue
        rec = {"dataset": ds}
        try:
            for name, val in zip(order, p, strict=False):
                rec[name.lower()] = val if name in ("GRADE", "FRAME") else float(val)
        except ValueError:
            continue
        rows.append(rec)
    df = pd.DataFrame(rows)
    if not len(df):
        return df
    for k in range(5):
        for c in (f"mag_{k}", f"mer_{k}"):
            if c in df:
                df.loc[df[c] > 29, c] = np.nan
    return df


def _desig_radec(desig: str) -> tuple[float, float]:
    """ASAS designation hhmmss+ddmm.m -> (ra, dec) in degrees (J2000, 0.1' precision)."""
    hh, mm, ss = int(desig[0:2]), int(desig[2:4]), int(desig[4:6])
    sign = -1.0 if desig[6] == "-" else 1.0
    dd, dm = int(desig[7:9]), float(desig[9:13])
    return 15 * (hh + mm / 60 + ss / 3600), sign * (dd + dm / 60)


def asas3(sid: int, ra: float, dec: float):
    if dec > 29:
        return save_status("asas3", sid, "no_coverage", note="dec > +29: outside the ASAS-3 sky")
    data = {"source": "asas3", "coo": _sexa(ra, dec), "equinox": "2000", "nmin": "4",
            "box": "15", "submit": "Search"}  # fmt: skip
    try:
        html = _get(ASAS_CAT, data=data, timeout=120).text
    except Exception as e:  # noqa: BLE001
        return save_status("asas3", sid, "failed", error=repr(e)[:300])
    ids = re.findall(r">(\d{6}[+-]\d{4}\.\d)</a>\s+([\d.]+)\s+([\d.]+)\s+(\d+)", html)
    if not ids:
        return save_status("asas3", sid, "no_coverage", note='catalogue query: no ASAS id in 15"')

    # nearest designation to the target (designations encode J2000 hhmmss+-ddmm.m, i.e. only
    # to ~6"), most observations on a tie
    def sep(d):
        r2, d2 = _desig_radec(d)
        return np.hypot((r2 - ra) * np.cos(np.radians(dec)), d2 - dec) * 3600

    best = min(ids, key=lambda x: (round(sep(x[0]) / 6), -int(x[3])))[0]
    try:
        txt = _get(f"{ASAS_DATA}?{best},asas3", timeout=120).text
    except Exception as e:  # noqa: BLE001
        return save_status("asas3", sid, "failed", error=repr(e)[:300], asas_id=best)
    df = parse_asas(txt)
    if not len(df):
        return save_status("asas3", sid, "no_coverage", asas_id=best, note="data file empty")
    df.to_parquet(lc_path("asas3", sid), index=False)
    return save_status("asas3", sid, "covered", asas_id=best, n=len(df),
                       candidates=[x[0] for x in ids], service=ASAS_DATA)  # fmt: skip


# ---------------------------------------------------------------- ASAS-SN
def skypatrol_alive() -> bool:
    try:
        S.get(SKYPATROL, timeout=20)
        return True
    except requests.RequestException:
        return False


def asassn_var(sid: int, ra: float, dec: float, sky_alive: bool):
    params = {"ra": f"{ra:.5f}", "dec": f"{dec:.5f}", "radius": "0.25", "show_non_periodic": "true",
              "show_without_class": "true", "asassn_discov_only": "false"}  # fmt: skip
    try:
        html = _get(ASASSN_VAR, params=params, timeout=120).text
    except Exception as e:  # noqa: BLE001
        return save_status("asassn", sid, "failed", error=repr(e)[:300])
    uuids = sorted(set(re.findall(r'href="/variables/([0-9a-f-]{36})"', html)))
    if not uuids:
        if sky_alive:
            return save_status("asassn", sid, "failed", note="not an ASAS-SN catalogued variable; "
                               "Sky Patrol v2 reachable but not queried by this script")  # fmt: skip
        return save_status("asassn", sid, "failed",
                           note="not in the ASAS-SN variable-star database (15\" radius); the "
                                "general Sky Patrol v2 server did not answer, so no light curve")  # fmt: skip
    frames, meta = [], []
    for u in uuids:
        try:
            js = _get(f"{ASASSN_VAR}/{u}.json", timeout=120).json()
            page = _get(f"{ASASSN_VAR}/{u}", timeout=120).text
        except Exception as e:  # noqa: BLE001
            return save_status("asassn", sid, "failed", error=repr(e)[:300], uuid=u)
        res = pd.DataFrame(js.get("results", []))
        m = re.search(r"window\.__period = '([^']*)'", page)
        name = re.search(r"(ASASSN-V J[0-9.+-]+)", page)
        ra_m = re.search(r"window\.__raj2000 = '([^']*)'", page)
        meta.append({"uuid": u, "count": js.get("count"), "n": len(res),
                     "period": m.group(1) if m else None, "name": name.group(1) if name else None,
                     "saturation_warning": "Saturation warning" in page,
                     "ra_page": ra_m.group(1) if ra_m else None})  # fmt: skip
        if len(res):
            res["uuid"] = u
            frames.append(res)
    if not frames:
        return save_status("asassn", sid, "no_coverage", variables=meta,
                           note="catalogued variable but its light curve is empty")  # fmt: skip
    df = pd.concat(frames, ignore_index=True)
    df.to_parquet(lc_path("asassn", sid), index=False)
    return save_status("asassn", sid, "covered", variables=meta, n=len(df),
                       note="ASAS-SN variable-star database light curve (V, 2013-2018)")  # fmt: skip


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=["ztf", "asas3", "asassn"])
    ap.add_argument("--redo-failed", action="store_true")
    a = ap.parse_args(argv)
    t = targets()[["source_id", "label", "grade"]]
    sky = skypatrol_alive() if "asassn" in a.only else False
    print("Sky Patrol v2 reachable:", sky, flush=True)
    pos = {"ztf": positions(2020.0), "asas3": positions(2005.0), "asassn": positions(2016.0)}
    for survey in a.only:
        p = pos[survey].set_index("source_id")
        for r in t.itertuples():
            st = load_status(survey, r.source_id)
            if st and (st["status"] != "failed" or not a.redo_failed):
                continue
            ra, dec = p.loc[r.source_id, ["ra", "dec"]]
            t0 = time.time()
            if survey == "ztf":
                rec = ztf(r.source_id, ra, dec)
            elif survey == "asas3":
                rec = asas3(r.source_id, ra, dec)
            else:
                rec = asassn_var(r.source_id, ra, dec, sky)
            print(f"{survey:6s} {r.label:15s} {rec['status']:12s} {rec.get('n', rec.get('n_catflags0', ''))} "
                  f"({time.time() - t0:.0f} s)", flush=True)  # fmt: skip
            time.sleep(0.5)
    for r in t.itertuples():
        if not load_status("atlas", r.source_id):
            save_status("atlas", r.source_id, "skipped",
                        note="ATLAS forced photometry requires an account (project rule: none)")  # fmt: skip


if __name__ == "__main__":
    main()
