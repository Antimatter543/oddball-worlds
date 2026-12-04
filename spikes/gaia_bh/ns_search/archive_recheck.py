"""Re-check of the archive sweep's spectroscopic "nothing found" results (2026-12-04).

The sweep's ESO query missed every FEROS frame of 6687541573416724608 because ESO lists FEROS
frames at the telescope's coordinates, 50-110" from the star, and it searched 15" (raw) and 5"
(Phase 3) (fixed in ``archive_sweep.check_eso``). This script asks whether any other
spectroscopic "nothing found" rested on the same pattern (a small radius around coordinates
that may be pointing rather than target positions) and re-queries by an independent path:

- all ten: Keck KOA and MAST within 3' (and by Gaia id in the target name), the ESO
  observation log copy at VizieR (B/eso) within 3', and the NOIRLab Astro Data Archive (CTIO /
  SOAR / Kitt Peak instruments incl. CHIRON; not searched by the sweep) within 3'.
- the standout only: the catalogue surveys with a 60" cone instead of 3-5" (GALAH DR4 box,
  APOGEE DR17 box, SDSS DR19 SpecObjAll box, RAVE DR6 and Gaia-ESO DR5.1 VizieR cones).

Rows within the wider radius are listed with their separation and name; a row 15"-3' away
under another name is "possible" and needs a look, not a detection.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/archive_recheck.py

Output: ``results/gaia_bh/gaia_ns_archive_recheck.csv``.
"""

from __future__ import annotations

import json
import sys
import urllib.request
from datetime import UTC, datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import archive_sweep as aw
import numpy as np
import pandas as pd
from common import RESULTS

from oddball.common.http import ANON_USER_AGENT

R_WIDE = 180.0
CTRL_TAUCET = (26.0170, -15.9375)  # tau Ceti: many CHIRON spectra at NOIRLab
STANDOUT = aw.SHORTLIST[0]


def noirlab(ra, dec, r_arcsec=R_WIDE) -> pd.DataFrame:
    lo, hi, dlo, dhi = aw.box(ra, dec, r_arcsec)
    body = json.dumps({"outfields": ["archive_filename", "instrument", "proc_type", "obs_type",
                                     "caldat", "ra_center", "dec_center", "proposal", "exposure"],
                       "search": [["ra_center", lo, hi], ["dec_center", dlo, dhi]]}).encode()  # fmt: skip
    url = "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000"

    def fetch():
        req = urllib.request.Request(url, data=body, headers={
            "User-Agent": ANON_USER_AGENT, "Content-Type": "application/json"})  # fmt: skip
        with urllib.request.urlopen(req, timeout=180) as r:
            return r.read()

    def ok(b):
        j = json.loads(b)
        if not isinstance(j, list) or "META" not in j[0]:
            raise aw.ArchiveError(b[:300].decode("utf-8", "replace"))

    b = aw._cached("noirlab", url + "\n" + body.decode(), fetch, ok)
    d = pd.DataFrame(json.loads(b)[1:])
    if not len(d):
        return pd.DataFrame(columns=["instrument", "obs_type", "caldat", "ra_center", "dec_center",
                                     "sep_arcsec"])  # fmt: skip
    return aw.within(d, ra, dec, r_arcsec, "ra_center", "dec_center")


def rec(sid, archive, status, detail, control="", path=""):
    return {"source_id": sid, "archive": archive, "path": path, "status": status,
            "detail": detail[:900], "control": control}  # fmt: skip


def check_noirlab(targets):
    c = noirlab(*CTRL_TAUCET, 60)
    nch = int((c.instrument.astype(str).str.lower() == "chiron").sum()) if len(c) else 0
    ctrl = f'{"pass" if nch else "FAIL"} (tau Ceti: {len(c)} files within 60", {nch} CHIRON)'
    out = []
    for t in targets.itertuples():
        ra, dec = aw.pos(t, 2020.0)
        d = noirlab(ra, dec)
        spec = d[d.obs_type.astype(str).str.contains("object", case=False)] if len(d) else d
        det = "; ".join(f"{x.instrument} {x.caldat} {x.obs_type} {x.sep_arcsec:.0f}\""
                        for x in spec.head(20).itertuples())  # fmt: skip
        out.append(rec(t.source_id, "NOIRLab Astro Data Archive", "possible" if len(spec)
                       else "not found", det or f"nothing within {R_WIDE:.0f}\"", ctrl,
                       f"{R_WIDE:.0f}\" box on ra_center/dec_center"))  # fmt: skip
    return out


def check_koa_wide(targets):
    q = "SELECT koaid, ra, dec, date_obs, progid, targname FROM {tab} WHERE {cone}"
    out = []
    for t in targets.itertuples():
        if t.dec < -45:
            out.append(rec(t.source_id, "Keck KOA", "not covered", f"Dec {t.dec:.1f}"))
            continue
        ra, dec = aw.pos(t, 2015.0)
        hits = []
        for tab in aw.KOA_TABLES:
            d = aw.tap("koa", q.format(tab=tab, cone=aw.adql_cone("ra", "dec", ra, dec, R_WIDE)))
            if len(d):
                d = aw.within(d, ra, dec, R_WIDE)
                hits += [f"{tab} {str(x.date_obs)[:10]} {x.targname} {x.sep_arcsec:.0f}\""
                         for x in d.itertuples()]  # fmt: skip
        named = []
        if t.source_id == STANDOUT:
            for tab in ("koa_hires", "koa_kpf", "koa_esi", "koa_nirspec"):
                d = aw.tap("koa", f"SELECT koaid, date_obs, targname FROM {tab} WHERE targname "
                                  f"LIKE '%{t.source_id}%'")  # fmt: skip
                named += [f"{tab} {x.koaid} {x.targname}" for x in d.itertuples()]
        st = "found" if named else ("possible" if hits else "not found")
        out.append(rec(t.source_id, "Keck KOA", st, "; ".join(named + hits[:30]) or
                       f"nothing within {R_WIDE:.0f}\" in {len(aw.KOA_TABLES)} tables",
                       path=f"{R_WIDE:.0f}\" cone" + (" + Gaia id in targname (4 tables)"
                                                       if t.source_id == STANDOUT else "")))  # fmt: skip
    return out


def check_mast_wide(targets):
    q = ("SELECT obs_collection, instrument_name, dataproduct_type, t_min, target_name, s_ra, "
         "s_dec FROM dbo.ObsPointing WHERE {w}")  # fmt: skip
    out = []
    for t in targets.itertuples():
        ra, dec = aw.pos(t, 2015.0)
        d = aw.within(aw.tap("mast", q.format(w=aw.adql_cone("s_ra", "s_dec", ra, dec, R_WIDE))),
                      ra, dec, R_WIDE, "s_ra", "s_dec")  # fmt: skip
        n = aw.tap("mast", q.format(w=f"target_name LIKE '%{t.source_id}%'"))
        spec = d[d.dataproduct_type.fillna("").str.contains("spectrum")
                 & ~d.obs_collection.isin(aw.WIDE_FIELD)] if len(d) else d  # fmt: skip
        det = "; ".join(f"{x.obs_collection}/{x.instrument_name} {x.target_name} "
                        f"{x.sep_arcsec:.0f}\"" for x in spec.itertuples())  # fmt: skip
        st = "found" if len(n) else ("possible" if len(spec) else "not found")
        out.append(rec(t.source_id, "MAST", st,
                       (f"{len(n)} by name; " if len(n) else "") + (det or "no pointed spectra "
                       f"within {R_WIDE:.0f}\" (all: {len(d)})"),
                       path=f"{R_WIDE:.0f}\" cone + Gaia id in target_name"))  # fmt: skip
    return out


def check_bvizier_eso(targets):
    out = []
    for t in targets.itertuples():
        ra, dec = aw.pos(t, 2020.0)
        tabs = aw.vizier("B/eso", ra, dec, R_WIDE, out_max=500)
        n = {k: len(d) for k, d in tabs.items() if len(d)}
        spec = any(d.get("ObsTech", pd.Series(dtype=str)).astype(str)
                   .str.contains("ECHELLE|SPECTRUM|IFU|MOS").any() for d in tabs.values())  # fmt: skip
        det = []
        for d in tabs.values():
            if len(d):
                cols = [c for c in d.columns if c.lower() in ("_r", "instrid", "obstech", "obs",
                                                               "target")]  # fmt: skip
                det += [" ".join(" ".join(str(x).split()) for x in r)
                        for r in d[cols].head(10).itertuples(index=False)]  # fmt: skip
        out.append(rec(t.source_id, "VizieR B/eso (ESO observation log)",
                       "possible" if spec else ("not found (imaging only)" if n else "not found"),
                       "; ".join(det) or
                       f"nothing within {R_WIDE:.0f}\"", path=f"{R_WIDE:.0f}\" VizieR cone"))  # fmt: skip
    return out


def check_surveys_standout(t):
    out = []
    ra, dec = aw.pos(t, 2016.0)
    r = 60.0
    lo, hi, dlo, dhi = aw.box(ra, dec, r)
    g = aw.tap("datacentral", f"SELECT sobject_id, gaiadr3_source_id, ra, dec FROM "
                              f"galah_dr4.mainspectable WHERE ra BETWEEN {lo} AND {hi} AND dec "
                              f"BETWEEN {dlo} AND {dhi}")  # fmt: skip
    g = aw.within(g, ra, dec, r)
    out.append(rec(t.source_id, "GALAH DR4", "found" if len(g) else "not found",
                   "; ".join(f"{x.gaiadr3_source_id} {x.sep_arcsec:.0f}\"" for x in g.itertuples())
                   or f"nothing within {r:.0f}\"", path=f"{r:.0f}\" box (sweep: Gaia id + 5\")"))  # fmt: skip
    ra0, dec0 = aw.pos(t, 2000.0)
    lo, hi, dlo, dhi = aw.box(ra0, dec0, r)
    a = aw.skyserver("dr17", f"SELECT apogee_id, ra, dec, nvisits FROM apogeeStar WHERE ra "
                             f"BETWEEN {lo} AND {hi} AND dec BETWEEN {dlo} AND {dhi}")  # fmt: skip
    a = aw.within(a, ra0, dec0, r)
    out.append(rec(t.source_id, "APOGEE DR17", "found" if len(a) else "not found",
                   "; ".join(f"{x.apogee_id} {x.sep_arcsec:.0f}\"" for x in a.itertuples())
                   or f"nothing within {r:.0f}\"", path=f"{r:.0f}\" box (sweep: 5\")"))  # fmt: skip
    ra1, dec1 = aw.pos(t, 2010.0)
    lo, hi, dlo, dhi = aw.box(ra1, dec1, r)
    s = aw.skyserver("dr19", f"SELECT specobjid, ra, dec, survey, class FROM SpecObjAll WHERE "
                             f"ra BETWEEN {lo} AND {hi} AND dec BETWEEN {dlo} AND {dhi}")  # fmt: skip
    s = aw.within(s, ra1, dec1, r)
    out.append(rec(t.source_id, "SDSS DR19 SpecObjAll", "found" if len(s) else "not found",
                   "; ".join(f"{x.survey} {x.sep_arcsec:.0f}\"" for x in s.itertuples())
                   or f"nothing within {r:.0f}\"", path=f"{r:.0f}\" box (sweep: 3\")"))  # fmt: skip
    for cat, name, ep in (
        ("III/283", "RAVE DR6", 2000.0),
        ("J/A+A/676/A129", "Gaia-ESO DR5.1", 2000.0),
    ):
        ra2, dec2 = aw.pos(t, ep)
        tabs = aw.vizier(cat, ra2, dec2, r)
        n = {k: len(d) for k, d in tabs.items() if len(d)}
        out.append(rec(t.source_id, name, "found" if n else "not found",
                       json.dumps(n) if n else f"nothing within {r:.0f}\"",
                       path=f"{r:.0f}\" VizieR cone (sweep: 5\")"))  # fmt: skip
    return out


def eso_offsets() -> dict:
    """How far ESO's listed coordinates sit from the target, per spectrograph: Phase 3 products
    of 2020-23 whose target name is a 2MASS-style designation (hhmmssss+ddmmsss) carry the
    target's own position in the name. (HARPS and XSHOOTER answers hit the 20000-row cap.)"""
    out = {}
    pat = r"(?:^|J|_)(\d{2})(\d{2})(\d{2})(\d{2})([+-])(\d{2})(\d{2})(\d{2})(\d)(?:\D|$)"
    for coll in ("FEROS", "HARPS", "UVES", "ESPRESSO", "XSHOOTER"):
        d = aw.tap("eso", "SELECT target_name, s_ra, s_dec, t_min FROM ivoa.ObsCore WHERE "
                          f"obs_collection='{coll}' AND dataproduct_type='spectrum' AND t_min "
                          "BETWEEN 59000 AND 60400", timeout=600)  # fmt: skip
        m = d.target_name.fillna("").str.extract(pat)
        ok = m.notna().all(axis=1).to_numpy()
        if not ok.any():
            out[coll] = {"n_rows": len(d), "n_named": 0}
            continue
        m = m[ok]
        num = m.drop(columns=4).astype(float)
        ra = 15 * (num[0] + num[1] / 60 + (num[2] + num[3] / 100) / 3600)
        dec = (num[5] + num[6] / 60 + (num[7] + num[8] / 10) / 3600) * np.where(m[4] == "-", -1, 1)
        sep = aw.sep_arcsec(ra.to_numpy(), dec, d.s_ra[ok].to_numpy(), d.s_dec[ok].to_numpy())
        out[coll] = {"n_rows": len(d), "n_named": int(ok.sum()),
                     "sep_p50_p90_p99_max": np.percentile(sep, [50, 90, 99, 100]).round(1).tolist(),
                     "frac_gt_15": float(np.mean(sep > 15)), "frac_gt_5": float(np.mean(sep > 5))}  # fmt: skip
    return out


def main():
    targets = aw.load_targets()
    off = eso_offsets()
    (aw.OUTD / "eso_coordinate_offsets.json").write_text(json.dumps(off, indent=1))
    print(json.dumps(off, indent=1), flush=True)
    rows = []
    for fn in (check_noirlab, check_koa_wide, check_mast_wide, check_bvizier_eso):
        try:
            rows += fn(targets)
        except aw.ArchiveError as e:
            rows += [rec(t.source_id, fn.__name__.removeprefix("check_"), aw.failure_status(e),
                         str(e)[:300]) for t in targets.itertuples()]  # fmt: skip
        print(fn.__name__, "done", flush=True)
    try:
        rows += check_surveys_standout(targets[targets.source_id == STANDOUT].iloc[0])
    except aw.ArchiveError as e:
        rows.append(rec(STANDOUT, "surveys (wide)", aw.failure_status(e), str(e)[:300]))
    d = pd.DataFrame(rows)
    d["queried"] = datetime.now(UTC).strftime("%Y-%m-%d")
    d.to_csv(RESULTS / "gaia_ns_archive_recheck.csv", index=False)
    pd.set_option("display.width", 250, "display.max_colwidth", 140)
    print(d.drop(columns=["queried"]).to_string(index=False))


if __name__ == "__main__":
    np.seterr(all="ignore")
    main()
