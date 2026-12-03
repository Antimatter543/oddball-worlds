"""Is a star already catalogued as variable? Anonymous, dated, fail-closed checks for a VSX submission.

Each check returns {"status": "ok"|"error", "found": [...], "control": ...}. A failed query is
"not checked", never "not found", and every empty cone answer is paired with a positive control
(the same service answering for a known entry), because VizieR mirrors can answer [] silently.

Checks: live VSX (cone + every alias by name), VizieR B/vsx, SIMBAD (aliases, object types,
bibliography, 2' cone), Gaia DR3 (gaia_source flags + vari_* tables, ESA TAP), Gaia DR4 (bucket:
vari_summary, vari_classifier_result, vari_eclipsing_binary, nss_two_body_orbit), VizieR variable
catalogues (Prsa+2022, Kostov+2025, ASAS-SN, ZTF Chen+2020, ATLAS Heinze+2018, WISE Chen+2018,
Gaia DR3 vari), an all-VizieR 15" cone (every catalogue that lists the star), the Villanova TESS EB
live catalogue, ExoFOP (target JSON, TOI and CTOI lists), arXiv (abstract search) and the
Semantic Scholar full-text snippet index.

Usage: python -I spikes/vsx/newness.py TIC GAIA_DR3_ID [--name "LP 13-133"]
Writes <main>/data/vsx/newness_<tic>_<date>.json
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import re
import sys
import time
import traceback
import urllib.parse
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "spikes" / "gaia_bh"))
from oddball.common.http import ANON_USER_AGENT

MAIN = Path.home() / "Projects" / "oddball-worlds"
OUTD = MAIN / "data" / "vsx"
S = requests.Session()
S.headers["User-Agent"] = ANON_USER_AGENT
VIZ_SERVERS = ("vizier.idia.ac.za", "vizier.cfa.harvard.edu")
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def now():
    return dt.datetime.now(dt.UTC).isoformat(timespec="seconds")


def guarded(fn, *a, **k):
    t0 = time.time()
    try:
        r = fn(*a, **k)
        r.setdefault("status", "ok")
    except Exception as e:  # noqa: BLE001  # fail closed: an error is "not checked"
        r = {"status": "error", "error": f"{type(e).__name__}: {e}"[:600],
             "trace": traceback.format_exc()[-800:]}  # fmt: skip
    r["utc"] = now()
    r["seconds"] = round(time.time() - t0, 1)
    print(f"  {fn.__name__}: {r['status']} {json.dumps(r.get('found', ''))[:300]}", flush=True)
    return r


# ----------------------------------------------------------------------------------- positions
def gaia_dr3(source_id: int) -> dict:
    q = ("SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_error, phot_g_mean_mag, "
         "phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe, phot_variable_flag, non_single_star, "
         "radial_velocity, radial_velocity_error, rv_nb_transits, rv_chisq_pvalue, "
         "rv_amplitude_robust, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, "
         "phot_g_n_obs, phot_bp_rp_excess_factor, has_epoch_photometry "
         f"FROM gaiadr3.gaia_source WHERE source_id = {source_id}")  # fmt: skip
    return tap(GAIA_TAP, q)


def tap(url: str, adql: str, timeout=180) -> dict:
    r = S.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
               timeout=timeout)  # fmt: skip
    r.raise_for_status()
    j = r.json()
    cols = [c["name"] for c in j["metadata"]]
    return {"rows": [dict(zip(cols, row)) for row in j["data"]]}


def epoch_pos(g: dict, year: float):
    """Gaia DR3 (J2016.0) position moved linearly to `year` with the proper motion (deg)."""
    import numpy as np

    dyr = year - 2016.0
    dec = g["dec"] + g["pmdec"] * dyr / 3.6e6
    ra = g["ra"] + g["pmra"] * dyr / 3.6e6 / np.cos(np.radians(g["dec"]))
    return float(ra), float(dec)


# ------------------------------------------------------------------------------------- VSX
VSX = "https://vsx.aavso.org/index.php"


def vsx_cone(ra, dec, radius_deg):
    r = S.get(VSX, params={"view": "api.list", "ra": f"{ra:.6f}", "dec": f"{dec:.6f}",
                           "radius": radius_deg, "format": "json"}, timeout=90)  # fmt: skip
    r.raise_for_status()
    if "Just a moment" in r.text[:500]:
        raise RuntimeError("Cloudflare challenge page instead of data")
    j = r.json() if r.text.strip() else {}
    objs = (j.get("VSXObjects") or {}).get("VSXObject") or []
    return objs if isinstance(objs, list) else [objs]


def vsx_live(ra2000, dec2000, aliases):
    found = vsx_cone(ra2000, dec2000, 2 / 60)
    ctrl = vsx_cone(ra2000, dec2000, 0.5)
    by_name = {}
    for a in aliases:
        r = S.get(VSX, params={"view": "api.object", "ident": a, "format": "json"}, timeout=90)
        r.raise_for_status()
        j = r.json() if r.text.strip() else {}
        by_name[a] = j.get("VSXObject") or None
    # control for the name lookup: a well-known star must resolve
    r = S.get(VSX, params={"view": "api.object", "ident": "CM Dra", "format": "json"}, timeout=90)
    ctrl_name = (r.json().get("VSXObject") or {}).get("Name") if r.text.strip() else None
    return {"found": [{k: o.get(k) for k in ("Name", "RA2000", "Declination2000", "VariabilityType",
                                             "Period", "MaxMag", "MinMag", "OID")} for o in found],
            "by_name": {k: (v.get("Name") if v else None) for k, v in by_name.items()},
            "control": {"cone_30arcmin_rows": len(ctrl), "name_lookup_CM_Dra": ctrl_name}}  # fmt: skip


# ----------------------------------------------------------------------------------- VizieR
def viz_cone(cat, ra, dec, radius_arcsec, row_limit=200, timeout=120):
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.vizier import Vizier

    c = SkyCoord(ra * u.deg, dec * u.deg)
    last = None
    for server in VIZ_SERVERS:
        try:
            v = Vizier(columns=["**", "_r"], row_limit=row_limit, timeout=timeout)
            v.VIZIER_SERVER = server
            v._session.headers["User-Agent"] = ANON_USER_AGENT
            res = v.query_region(c, radius=radius_arcsec * u.arcsec, catalog=cat)
            tabs = {k: res[k] for k in res.keys()}  # noqa: SIM118 (TableList iterates tables)
            if tabs or server == VIZ_SERVERS[-1]:
                return tabs, server
        except Exception as e:  # noqa: BLE001  # try the other mirror
            last = e
    if last:
        raise last
    return {}, VIZ_SERVERS[-1]


def viz_control(cat):
    """Positive control: take one row of the catalogue, then cone-search at its own position."""
    from astroquery.vizier import Vizier

    for server in VIZ_SERVERS:
        v = Vizier(columns=["**", "_RAJ2000", "_DEJ2000"], row_limit=1, timeout=120)
        v.VIZIER_SERVER = server
        v._session.headers["User-Agent"] = ANON_USER_AGENT
        try:
            res = v.get_catalogs(cat)
        except Exception:  # noqa: BLE001, S112  # this control table is unavailable: try the next
            continue
        for k in res.keys():  # noqa: SIM118
            t = res[k]
            if len(t) and "_RAJ2000" in t.colnames:
                ra, de = float(t["_RAJ2000"][0]), float(t["_DEJ2000"][0])
                if not (
                    math.isfinite(ra) and math.isfinite(de)
                ):  # masked position in this table: try the next
                    continue
                tabs, srv = viz_cone(cat, ra, de, 5)
                n = sum(len(x) for x in tabs.values())
                return {"table": k, "ra": ra, "dec": de, "rows_in_5arcsec": n, "server": srv}
    return {"error": "no control row"}


def vizier_check(cat, ra, dec, radius):
    tabs, server = viz_cone(cat, ra, dec, radius)
    found = []
    for k, t in tabs.items():
        for row in t:
            d = {}
            for c in t.colnames:
                val = row[c]
                try:
                    val = val.item()
                except Exception:  # noqa: BLE001
                    val = str(val)
                if isinstance(val, bytes):
                    val = val.decode()
                d[c] = val if isinstance(val, (int, float, str)) or val is None else str(val)
            found.append({"table": k, **d})
    out = {"catalogue": cat, "radius_arcsec": radius, "server": server, "found": found}
    if not found:
        out["control"] = viz_control(cat)
    return out


def vizier_all(ra, dec, radius):
    """Every VizieR catalogue with a row within `radius`: names only, to catch catalogues not listed."""
    tabs, server = viz_cone(None, ra, dec, radius, row_limit=5, timeout=600)
    return {"radius_arcsec": radius, "server": server,
            "found": sorted({k for k in tabs}), "n_tables": len(tabs)}  # fmt: skip


# ------------------------------------------------------------------------------------ SIMBAD
def simbad(name, ra, dec):
    q = lambda s: tap(SIMBAD_TAP, s)["rows"]
    oid = q(f"SELECT oidref FROM ident WHERE id = '{name}'")
    if not oid:
        raise RuntimeError(f"SIMBAD does not resolve {name!r}")
    o = int(oid[0]["oidref"])
    basic = q(
        f"SELECT main_id, otype, sp_type, plx_value, ra, dec, nbref FROM basic WHERE oid = {o}"
    )
    ids = [r["id"] for r in q(f"SELECT id FROM ident WHERE oidref = {o}")]
    otypes = [r["otype"] for r in q(f"SELECT otype FROM otypes WHERE oidref = {o}")]
    refs = q('SELECT bibcode, "year", title FROM ref JOIN has_ref ON oidbib = oidbibref '
             f"WHERE oidref = {o}")  # fmt: skip
    cone = q("SELECT main_id, otype, ra, dec, DISTANCE(POINT('ICRS', ra, dec), "
             f"POINT('ICRS', {ra}, {dec}))*3600 AS sep FROM basic WHERE CONTAINS(POINT('ICRS', ra, "
             f"dec), CIRCLE('ICRS', {ra}, {dec}, {2 / 60})) = 1 ORDER BY sep")  # fmt: skip
    ctrl = q("SELECT main_id, otype FROM basic JOIN ident ON oid = oidref WHERE id = 'CM Dra'")
    var_like = [t for t in otypes if t.strip() in VAR_OTYPES]
    return {"found": var_like, "basic": basic, "ids": ids, "otypes": otypes, "refs": refs,
            "cone_2arcmin": cone, "control_CM_Dra": ctrl}  # fmt: skip


# SIMBAD codes for variable / binary classes (condensed: anything that would mean "already known")
VAR_OTYPES = {"V*", "V*?", "EB*", "EB?", "SB*", "El*", "Ro*", "BY*", "Fl*", "RS*", "**", "**?",
              "Pu*", "Ir*", "Er*", "LP*", "PM*V", "ev", "Pl", "Pl?", "dS*", "gD*", "RR*"}  # fmt: skip


# -------------------------------------------------------------------------------------- Gaia
def gaia_dr3_vari(source_id):
    out = {}
    for t in ("vari_summary", "vari_eclipsing_binary", "vari_classifier_result",
              "vari_rotation_modulation", "vari_short_timescale", "nss_two_body_orbit",
              "nss_non_linear_spectro", "nss_acceleration_astro"):  # fmt: skip
        out[t] = tap(GAIA_TAP, f"SELECT * FROM gaiadr3.{t} WHERE source_id = {source_id}")["rows"]
    ctrl = tap(GAIA_TAP, "SELECT TOP 1 source_id FROM gaiadr3.vari_eclipsing_binary")["rows"]
    return {"found": {k: len(v) for k, v in out.items() if v}, "rows": out,
            "control_veb_rows": len(ctrl)}  # fmt: skip


def gaia_dr4(source_id):
    import bucket as B

    out, cols = {}, {}
    for prod in ("GaiaSource", "Variability/VariSummary", "Variability/VariClassifierResult",
                 "Variability/VariEclipsingBinary", "Variability/VariRotationModulation",
                 "Non-single_stars/NssTwoBodyOrbit", "Non-single_stars/NssTwoBodyOrbitSupp",
                 "Variability/VariRadVelStatistics"):  # fmt: skip
        df = B.cached_rows(prod, [source_id], columns=None, tag=f"vsx{source_id}")
        out[prod] = json.loads(df.to_json(orient="records", default_handler=str)) if len(df) else []
        cols[prod] = len(df)
    return {"found": {k: v for k, v in cols.items() if v and k != "GaiaSource"}, "rows": out,
            "note": "GaiaSource row present = the DR3 source id survives in DR4"}  # fmt: skip


# ------------------------------------------------------------------------------- TESS lists
def villanova(tic):
    import html as H

    def text(u):
        r = S.get(u, timeout=60)
        r.raise_for_status()
        s = re.sub(r"<script.*?</script>|<style.*?</style>", "", r.text, flags=re.DOTALL)
        return " ".join(H.unescape(re.sub(r"<[^>]+>", " ", s)).split())

    t = text(f"https://tessebs.villanova.edu/{tic:010d}")
    ctrl = text("https://tessebs.villanova.edu/0199574208")  # CM Dra, a famous M-dwarf EB
    no_eb = "No associated EB entries found" in t
    return {"found": [] if no_eb else [t[-400:]], "page_text": t[-600:],
            "control_CM_Dra_has_EB": "No associated EB entries found" not in ctrl,
            "control_text": ctrl[-300:]}  # fmt: skip


def exofop(tic):
    r = S.get("https://exofop.ipac.caltech.edu/tess/target.php", params={"id": tic, "json": ""},
              timeout=90)  # fmt: skip
    r.raise_for_status()
    j = r.json()
    toi = S.get("https://exofop.ipac.caltech.edu/tess/download_toi.php",
                params={"sort": "toi", "output": "pipe"}, timeout=180)  # fmt: skip
    ctoi = S.get("https://exofop.ipac.caltech.edu/tess/download_ctoi.php",
                 params={"sort": "ctoi", "output": "pipe"}, timeout=180)  # fmt: skip
    toi.raise_for_status()
    ctoi.raise_for_status()
    hit_toi = [ln for ln in toi.text.splitlines()[1:] if ln.split("|")[0:2] and
               ln.split("|")[0].strip() == str(tic)]  # fmt: skip
    hit_ctoi = [ln for ln in ctoi.text.splitlines()[1:] if f"|{tic}|" in f"|{ln}" or
                ln.split("|")[0].strip() == str(tic)]  # fmt: skip
    return {"found": j.get("tois", []) + j.get("ctois", []) + hit_toi + hit_ctoi,
            "star_names": j["basic_info"]["star_names"],
            "contamination_ratio": j["basic_info"].get("tic_contamination_ratio"),
            "control": {"toi_rows": len(toi.text.splitlines()) - 1,
                        "ctoi_rows": len(ctoi.text.splitlines()) - 1},
            "obs_notes": j.get("obsnotes") or j.get("observing_notes") or []}  # fmt: skip


# -------------------------------------------------------------------------------- literature
def arxiv(terms):
    found = {}
    for t in terms:
        q = urllib.parse.quote(f'all:"{t}"')
        for attempt in range(4):
            r = S.get(f"https://export.arxiv.org/api/query?search_query={q}&max_results=20",
                      timeout=60)  # fmt: skip
            if r.status_code != 429:
                break
            time.sleep(20 * (attempt + 1))
        r.raise_for_status()
        found[t] = re.findall(r"<entry>.*?<title>(.*?)</title>", r.text, flags=re.DOTALL)
        time.sleep(5)  # arXiv API etiquette
    return {"found": {k: v for k, v in found.items() if v}, "all": found,
            "note": "arXiv API searches titles/abstracts/metadata, not full text"}  # fmt: skip


def semantic_scholar(terms):
    found = {}
    for t in terms:
        for attempt in range(3):
            r = S.get("https://api.semanticscholar.org/graph/v1/snippet/search",
                      params={"query": f'"{t}"', "limit": 20}, timeout=60)  # fmt: skip
            if r.status_code == 429:
                time.sleep(20 * (attempt + 1))
                continue
            break
        r.raise_for_status()
        data = r.json().get("data", [])
        hits = [{"title": d.get("paper", {}).get("title"),
                 "text": (d.get("snippet", {}) or {}).get("text", "")[:300]} for d in data]  # fmt: skip
        found[t] = [h for h in hits if t.replace(" ", "") in h["text"].replace(" ", "")]
        time.sleep(4)
    return {"found": {k: v for k, v in found.items() if v}, "all": found,
            "note": "Semantic Scholar snippet index: full text of open-access papers only; exact-"
                    "string hits kept"}  # fmt: skip


# ---------------------------------------------------------------------------------------- main
VAR_CATS = {
    "vsx_vizier": ("B/vsx", 120.0),
    "prsa2022_tess_eb": ("J/ApJS/258/16", 42.0),
    "kostov2025_tess_ffi_eb": ("J/ApJS/279/50", 42.0),
    "asassn_variables": ("II/366", 30.0),
    "ztf_chen2020": ("J/ApJS/249/18", 10.0),
    "atlas_heinze2018": ("J/AJ/156/241", 10.0),
    "wise_chen2018": ("J/ApJS/237/28", 10.0),
    "gaia_dr3_vari_vizier": ("I/358", 5.0),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tic", type=int)
    ap.add_argument("gaia", type=int)
    ap.add_argument("--name", default="")
    ap.add_argument("--skip", nargs="*", default=[])
    a = ap.parse_args()
    OUTD.mkdir(parents=True, exist_ok=True)
    out = {"tic": a.tic, "gaia_dr3": a.gaia, "user_agent": ANON_USER_AGENT, "started": now()}
    print("gaia position", flush=True)
    g = guarded(gaia_dr3, a.gaia)
    out["gaia_dr3_source"] = g
    g0 = g["rows"][0]
    ra2000, de2000 = epoch_pos(g0, 2000.0)
    out["pos_j2000_epoch2000"] = [ra2000, de2000]
    ra16, de16 = g0["ra"], g0["dec"]
    name = a.name or f"TIC {a.tic}"
    sim = guarded(simbad, name if a.name else f"Gaia DR3 {a.gaia}", ra16, de16)
    out["simbad"] = sim
    aliases = sim.get("ids", []) or [f"TIC {a.tic}", f"Gaia DR3 {a.gaia}"]
    aliases = [re.sub(r"\s+", " ", x).strip() for x in aliases]
    out["aliases"] = aliases
    checks = {
        "vsx_live": (vsx_live, ra2000, de2000, aliases),
        "gaia_dr3_vari": (gaia_dr3_vari, a.gaia),
        "gaia_dr4": (gaia_dr4, a.gaia),
        "villanova_tess_eb": (villanova, a.tic),
        "exofop": (exofop, a.tic),
        "vizier_all_15arcsec_epoch2000": (vizier_all, ra2000, de2000, 15.0),
        "arxiv": (arxiv, [x for x in aliases if not x.startswith(("Gaia DR2",))]),
        "semantic_scholar": (semantic_scholar, [x for x in aliases]),
    }
    for k, (cat, rad) in VAR_CATS.items():
        # catalogues of ground surveys hold the star near its 2000-2020 position; Gaia DR3 at 2016
        checks[k] = (vizier_check, cat, ra16 if k.startswith("gaia") else ra2000,
                     de16 if k.startswith("gaia") else de2000, rad)  # fmt: skip
    for k, (fn, *args) in checks.items():
        if k in a.skip:
            continue
        print(k, flush=True)
        out[k] = guarded(fn, *args)
    out["finished"] = now()
    fp = OUTD / f"newness_{a.tic}_{dt.date.today().isoformat()}.json"
    if fp.exists():  # merge with an earlier run today (e.g. a --skip re-run)
        old = json.loads(fp.read_text())
        old.update(
            {
                k: v
                for k, v in out.items()
                if not (isinstance(v, dict) and v.get("status") == "error" and k in old)
            }
        )
        out = old
    txt = json.dumps(out, indent=1, default=str)
    fp.write_text(txt)
    print("wrote", fp)
    summary = {k: (v.get("status"), v.get("found")) for k, v in out.items()
               if isinstance(v, dict) and "status" in v}  # fmt: skip
    print(json.dumps(summary, indent=1, default=str)[:6000])


if __name__ == "__main__":
    main()
