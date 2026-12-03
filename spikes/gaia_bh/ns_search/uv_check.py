"""Is any shortlist star brighter in the near-UV than a normal star of its colour? (hot white dwarf)

Verification pass, 2026-12-04. A hot white-dwarf companion adds light in GALEX's NUV (and FUV)
bands while leaving the optical almost unchanged. A cool neutron star adds nothing. So a star
that is too bright in NUV for its optical colour points to a white dwarf.

Comparison set: El-Badry et al. 2024's 21 neutron-star candidates (similar G/K dwarfs with dark
~1.4 Msun companions). Their paper shows GALEX NUV for most of them rules out an excess of
more than ~0.2 mag, so they trace where a normal star of each colour sits. For every star:
GALEX GUVcat AIS (VizieR II/335/galex_ais) and Gaia DR3 photometry with GSP-Phot extinction
(I/355/gaiadr3), 5" cones at the GALEX epoch (proper motion applied), then

    (NUV - G)_0 = NUV - G - (A_NUV - A_G),   A_NUV = 7.24 E(B-V),  E(B-V) = E(BP-RP) / 1.339

and a straight-line fit of (NUV - G)_0 against (BP - RP)_0 for the comparison set. Each
shortlist star's offset from that line is reported in magnitudes and in units of the
comparison scatter (negative = brighter in the UV = possible excess).

Queries are anonymous (``ANON_USER_AGENT``), IDIA mirror first, then CfA; answers are cached
under ``<data>/gaia_dr4/ns_search/uv_check/``. A query that fails is reported, not dropped.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/uv_check.py
"""

from __future__ import annotations

import io
import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pandas as pd
from common import DR4, OUT, RESULTS

from oddball.common.http import ANON_USER_AGENT

CACHE = DR4 / "ns_search" / "uv_check"
OUTD = OUT / "ns_search"
HOSTS = ("vizier.idia.ac.za", "vizier.cfa.harvard.edu")
SHORTLIST = [6687541573416724608, 3723361785181985280, 5256040690352632064,
             4483329000943305344, 1850894135919411840, 1826472402163269120,
             5805568321200905728, 1339962382546739072, 1319279645410447744,
             2820326936759269760]  # fmt: skip
A_NUV_PER_EBV = 7.24  # Yuan, Liu & Xiang 2013
EBV_PER_EBPRP = 1 / 1.339


def vizier(cat: str, ra: float, dec: float, radius_arcsec: float, cols: str) -> pd.DataFrame:
    """One cone, tab-separated; IDIA then CfA. Raises if both fail."""
    p = {"-source": cat, "-c": f"{ra:.7f} {dec:+.7f}", "-c.rs": str(radius_arcsec),
         "-out": cols, "-out.add": "_r", "-sort": "_r", "-out.max": "5", "-mime": "tsv"}  # fmt: skip
    err = []
    for host in HOSTS:
        url = f"https://{host}/viz-bin/asu-tsv?" + urllib.parse.urlencode(p)
        req = urllib.request.Request(url, headers={"User-Agent": ANON_USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                txt = r.read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001 - try the next mirror, report if all fail
            err.append(f"{host}: {type(e).__name__}")
            continue
        lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
        if len(lines) < 3:  # header, units, dashes: no rows
            return pd.DataFrame()
        d = pd.read_csv(io.StringIO("\n".join([lines[0], *lines[3:]])), sep="\t")
        return d.apply(lambda c: pd.to_numeric(c, errors="coerce") if c.dtype == object else c)
    raise RuntimeError("; ".join(err))


def targets() -> pd.DataFrame:
    lit = pd.read_csv(RESULTS / "ns_literature_lists.csv", dtype={"dr4_source_id": "Int64"})
    eb = lit[(lit.list == "ElBadry24_NS21") & lit.dr4_source_id.notna()].dr4_source_id
    ids = SHORTLIST + [int(i) for i in eb]
    o = pd.concat([pd.read_parquet(DR4 / "ns_search" / f, columns=["source_id", "ra", "dec",
                                                                   "pmra", "pmdec"],
                                   filters=[("source_id", "in", ids)])
                   for f in ("NssTwoBodyOrbit.parquet", "NssTwoBodyOrbitSupp.parquet")])  # fmt: skip
    o = o.drop_duplicates("source_id")
    o["set"] = np.where(o.source_id.isin(SHORTLIST), "shortlist", "ElBadry24_NS21")
    return o


def at_epoch(r, year: float):
    dt = year - 2017.5
    dec = r.dec + r.pmdec * dt / 3.6e6
    ra = r.ra + r.pmra * dt / 3.6e6 / np.cos(np.radians(r.dec))
    return ra, dec


def fetch(r) -> dict:
    f = CACHE / f"{r.source_id}.json"
    if f.exists():
        return json.loads(f.read_text())
    rec = {"source_id": int(r.source_id)}
    try:
        ra, dec = at_epoch(r, 2016.0)
        g = vizier("I/355/gaiadr3", ra, dec, 2,
                   "Source,Gmag,BPmag,RPmag,BP-RP,AG,E(BP-RP)")  # fmt: skip
        g = g[g.Source == r.source_id] if len(g) else g
        if len(g):
            rec.update({k: float(g.iloc[0][k]) for k in ("Gmag", "BP-RP", "AG", "E(BP-RP)")})
        ra, dec = at_epoch(r, 2007.0)
        u = vizier("II/335/galex_ais", ra, dec, 5, "NUVmag,e_NUVmag,FUVmag,e_FUVmag,NUVexp,FUVexp")
        rec["galex_rows"] = len(u)
        if len(u):
            rec.update({k: (None if pd.isna(u.iloc[0][k]) else float(u.iloc[0][k]))
                        for k in ("_r", "NUVmag", "e_NUVmag", "FUVmag", "e_FUVmag",
                                  "NUVexp", "FUVexp")})  # fmt: skip
        rec["status"] = "ok"
    except RuntimeError as e:
        rec["status"] = f"failed: {e}"
        return rec  # not cached, so a rerun retries
    CACHE.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(rec))
    return rec


def main():
    t = targets()
    d = t.merge(pd.DataFrame([fetch(r) for r in t.itertuples()]), on="source_id")
    ebv = d["E(BP-RP)"].fillna(0) * EBV_PER_EBPRP
    d["bp_rp0"] = d["BP-RP"] - d["E(BP-RP)"].fillna(0)
    d["nuv_g0"] = d.NUVmag - d.Gmag - (A_NUV_PER_EBV * ebv - d.AG.fillna(0))
    ref = d[(d.set == "ElBadry24_NS21") & d.nuv_g0.notna()]
    k = np.polyfit(ref.bp_rp0, ref.nuv_g0, 1)
    sd = float(np.std(ref.nuv_g0 - np.polyval(k, ref.bp_rp0), ddof=2))
    d["nuv_offset_mag"] = d.nuv_g0 - np.polyval(k, d.bp_rp0)
    d["nuv_offset_sigma"] = d.nuv_offset_mag / sd
    out = d[["set", "source_id", "status", "galex_rows", "Gmag", "bp_rp0", "NUVmag", "e_NUVmag",
             "FUVmag", "NUVexp", "FUVexp", "nuv_g0", "nuv_offset_mag", "nuv_offset_sigma"]]  # fmt: skip
    out.to_csv(RESULTS / "gaia_ns_uv_check.csv", index=False, float_format="%.4g")
    (OUTD / "uv_check_fit.json").write_text(json.dumps(
        {"slope_intercept": k.tolist(), "scatter_mag": sd, "n_ref": len(ref),
         "n_ref_total": int((d.set == "ElBadry24_NS21").sum())}))  # fmt: skip
    pd.set_option("display.width", 250)
    print(f"reference line (NUV-G)0 = {k[0]:.2f} (BP-RP)0 + {k[1]:.2f}, scatter {sd:.2f} mag, "
          f"{len(ref)} El-Badry stars with NUV")  # fmt: skip
    print(out.sort_values(["set", "nuv_offset_sigma"]).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
