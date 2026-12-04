"""What public archives already hold on the ten DR4 neutron-star candidates (2026-12-04).

Before asking for telescope time: which spectra, X-ray, radio and gamma-ray observations of the
ten shortlist stars (tiers A-C of ``gaia_ns_candidates.csv``) already exist, and does any of them
tell a neutron star from a white dwarf or a hidden pair of normal stars?

Archives (one row per target x archive in ``results/gaia_bh/gaia_ns_archives.csv``):

- spectroscopic surveys: GALAH DR4 (Data Central TAP), APOGEE DR17 (SkyServer DR17), SDSS-V
  DR19 APOGEE/BOSS visits and SDSS optical spectra (SkyServer DR19), LAMOST DR11 (VizieR V/162),
  RAVE DR6 (III/283), Gaia-ESO DR5.1 (J/A+A/676/A129), and an all-VizieR 3" cone;
- spectrum archives: ESO (TAP: Phase 3 ObsCore and raw frames, 3' cone plus Gaia id in the object
  name; see ``ESO_R_WIDE``), MAST (CAOM TAP), Keck KOA (TAP),
  Gemini (tested; refuses anonymous access);
- X-ray (HEASARC TAP): eRASS1 main, Swift 2SXPS + LSXPS + Swift pointings (XRT and UVOT),
  5XMM-DR15 + XMM pointings + XMM slew, Chandra CSC 2.2 + Chandra pointings, ROSAT 2RXS + ROSAT
  pointed observations;
- radio and gamma: ATNF pulsars (HEASARC copy and the live ATNF form), Fermi 4FGL-DR4 95%
  ellipses, NVSS, SUMSS, FIRST (HEASARC), RACS-low/mid/high (CASDA TAP), VLASS epoch 1 (VizieR
  J/ApJS/255/30), LoTSS DR2 (J/A+A/659/A1);
- SIMBAD (Harvard mirror TAP): object type and number of references.

Every archive has a control so that "nothing found" means something: a row read from the same
table must come back from a cone at its own position (catches wrong column names and broken
services), plus a named object where one exists (PSR J0437-4715 for the pulsar and Fermi
catalogues, HD 10180 for ESO/HARPS plus 6687541573416724608 and three El-Badry FEROS
targets for ESO's offset FEROS coordinates, HD 209458 for MAST and KOA, 1850894135919411840's known
LAMOST spectrum). A failed query is reported as unreachable, never as "no data". For surveys
with a sky footprint the count of catalogue sources within 20' says whether the position is
covered at all.

Independent RVs found at new dates are compared with the RV the catalogued orbit predicts on
that date (``compare_rvs``; ``orbit.rv_shape`` / ``orbit.fit_amplitude``, the same curve as
``rv_epochs.py``). Answers are cached under ``<data>/gaia_dr4/ns_search/archive_sweep/``.

    ODDBALL_DATA=... uv run python -I spikes/gaia_bh/ns_search/archive_sweep.py [--only galah,...]
"""

from __future__ import annotations

import hashlib
import io
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import warnings
from datetime import UTC, datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pandas as pd
from common import DR4, OUT, RESULTS, SUB, T_PERI_ORIGIN_GAIA
from orbit import fit_amplitude, k1_from_astrometry, orbital_phase, propagate, rv_shape

from oddball.common.http import ANON_USER_AGENT

CACHE = DR4 / "ns_search" / "archive_sweep"
OUTD = OUT / "ns_search"
SHORTLIST = [6687541573416724608, 3723361785181985280, 5256040690352632064,
             4483329000943305344, 1850894135919411840, 1826472402163269120,
             5805568321200905728, 1339962382546739072, 1319279645410447744,
             2820326936759269760]  # fmt: skip
DR4_EPOCH = 2017.5
MJD_GAIA0 = 55197.0  # Gaia time origin JD 2455197.5 as MJD: t_gaia = MJD - 55197
RV_FLOOR = 0.5  # km/s floor on Gaia epoch RV errors, as in rv_epochs.py
RING_ARCMIN = 20.0

VIZIER_HOSTS = ("vizier.idia.ac.za", "vizier.cfa.harvard.edu")
TAP = {
    "datacentral": "https://datacentral.org.au/vo/tap",
    "heasarc": "https://heasarc.gsfc.nasa.gov/xamin/vo/tap",
    "eso": "https://archive.eso.org/tap_obs",
    "mast": "https://mast.stsci.edu/vo-tap/api/v0.1/caom",
    "koa": "https://koa.ipac.caltech.edu/TAP",
    "casda": "https://casda.csiro.au/casda_vo_tools/tap",
    "simbad": "https://simbad.cfa.harvard.edu/simbad/sim-tap",
}  # fmt: skip
SKYSERVER = "https://skyserver.sdss.org/{rel}/SkyServerWS/SearchTools/SqlSearch"

# survey RV zero-point uncertainty (km/s) added in quadrature when comparing with Gaia's scale.
# Rough literature-level values; LAMOST LRS and BOSS are low resolution with known offsets of a
# few km/s, so their single epochs cannot test a ~20 km/s swing finely.
RV_ZP = {"GALAH DR4": 0.5, "APOGEE DR17": 0.5, "SDSS-V DR19 APOGEE": 0.5, "SDSS-V DR19 BOSS": 5.0,
         "LAMOST DR11 LRS": 5.0, "LAMOST DR11 MRS": 1.0, "RAVE DR6": 1.5, "Gaia-ESO DR5.1": 0.5}  # fmt: skip

# named controls (ICRS, J2000-ish positions; proper motions small or radii generous)
CTRL_J0437 = (69.3158, -47.2525)  # PSR J0437-4715, in ATNF and 4FGL (4FGL J0437.2-4715)
CTRL_HD10180 = (24.4733, -60.5115)  # HARPS planet host, many ESO spectra
CTRL_HD209458 = (330.7950, 18.8843)  # HST/STIS and Keck/HIRES target
CTRL_ABDOR = (82.18679, -65.44858)  # AB Dor: bright active star in eRASS1, 2RXS, Swift, XMM
CTRL_TH1ORIC = (83.81860, -5.38968)  # theta1 Ori C: deep ACIS-I (COUP); AB Dor has only
# Chandra grating data, which the CSC leaves out
WIDE_FIELD = ("GALEX", "TESS", "PS1", "SDSS", "HLSP", "SWIFT", "Kepler", "K2", "SPHEREx")


# --------------------------------------------------------------------------- pure helpers
def sep_arcsec(ra1, dec1, ra2, dec2):
    """Great-circle separation (haversine), degrees in, arcsec out; broadcasts."""
    ra1, dec1, ra2, dec2 = (np.radians(np.asarray(x, float)) for x in (ra1, dec1, ra2, dec2))
    h = (np.sin((dec2 - dec1) / 2) ** 2
         + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2)  # fmt: skip
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600


def within(df: pd.DataFrame, ra: float, dec: float, radius_arcsec: float, ra_col="ra",
           dec_col="dec") -> pd.DataFrame:  # fmt: skip
    """Rows of ``df`` within the radius, nearest first, with a ``sep_arcsec`` column."""
    if df is None or len(df) == 0:
        return pd.DataFrame(columns=[*(df.columns if df is not None else []), "sep_arcsec"])
    d = df.copy()
    d["sep_arcsec"] = sep_arcsec(ra, dec, pd.to_numeric(d[ra_col], errors="coerce"),
                                 pd.to_numeric(d[dec_col], errors="coerce"))  # fmt: skip
    return d[d.sep_arcsec <= radius_arcsec].sort_values("sep_arcsec")


def box(ra: float, dec: float, radius_arcsec: float):
    """RA/Dec limits of a box enclosing the cone (for services without ADQL geometry)."""
    dd = radius_arcsec / 3600
    dr = dd / max(np.cos(np.radians(dec)), 1e-6)
    return ra - dr, ra + dr, dec - dd, dec + dd


def in_error_ellipse(ra, dec, ra0, dec0, semi_major_deg, semi_minor_deg, pa_deg) -> bool:
    """Is (ra, dec) inside the ellipse centred on (ra0, dec0)? PA east of north (4FGL).

    Flat-sky offsets, fine for ellipses of a few tenths of a degree away from the poles."""
    if not (np.isfinite(semi_major_deg) and np.isfinite(semi_minor_deg)):
        return False
    dx = (ra - ra0 + 180) % 360 - 180
    dx *= np.cos(np.radians(dec0))  # east
    dy = dec - dec0  # north
    t = np.radians(pa_deg if np.isfinite(pa_deg) else 0.0)
    u = dx * np.sin(t) + dy * np.cos(t)  # along the major axis
    v = dx * np.cos(t) - dy * np.sin(t)
    return bool((u / semi_major_deg) ** 2 + (v / semi_minor_deg) ** 2 <= 1.0)


def in_erass1_de(l_deg: float) -> bool:
    """eRASS1 public data (eROSITA-DE) covers 179.9442 < l < 359.9442 deg (Merloni+ 2024)."""
    return bool(179.9442 < (l_deg % 360) < 359.9442)


def footprint_from_ring(n_ring: int, density_per_deg2: float,
                        ring_arcmin: float = RING_ARCMIN) -> str:  # fmt: skip
    """'in' if the survey has sources around the target, 'out' if none where >= 8 are expected,
    else 'unclear' (sparse survey, or few expected)."""
    if n_ring > 0:
        return "in"
    expected = density_per_deg2 * np.pi * (ring_arcmin / 60) ** 2
    return "out" if expected >= 8 else "unclear"


def mjd_to_gaia(mjd):
    """MJD (UTC/TDB; the difference is irrelevant for ~1000-d orbits) to Gaia obs time (days
    since JD 2455197.5)."""
    return np.asarray(mjd, float) - MJD_GAIA0


def compare_rvs(t_gaia, v, err, zp, period, t_peri, ecc, omega, *, gamma=None, gamma_err=0.0,
                amp=None, amp_err=0.0, k_pred=None) -> dict:  # fmt: skip
    """Compare external RVs with the orbit's predicted curve.

    Full prediction (``gamma`` and signed ``amp`` known, e.g. from Gaia's own epoch RVs):
    residual, its significance (errors: measurement, survey zero point ``zp``, prediction) and
    chi2 over all epochs; a constant at gamma is given for contrast. Without gamma (no Gaia
    epochs), only the swing between external epochs is testable: gamma is fitted for either
    node (amp = +/- k_pred) and for a constant, and the chi2s are compared; one epoch tests
    nothing. Returns a dict with ``mode``, chi2s and per-epoch ``pred``/``resid``/``z``."""
    t, v = np.atleast_1d(np.asarray(t_gaia, float)), np.atleast_1d(np.asarray(v, float))
    s_meas = np.hypot(np.atleast_1d(np.asarray(err, float)), np.asarray(zp, float))
    n = len(t)
    shape = rv_shape(t, period, t_peri, ecc, omega)
    out = {"n": n, "phase": orbital_phase(t, period, t_peri).tolist()}
    if gamma is not None and amp is not None:
        pred = gamma + amp * shape
        s = np.sqrt(s_meas**2 + gamma_err**2 + (shape * amp_err) ** 2)
        z = (v - pred) / s
        z_flat = (v - gamma) / np.sqrt(s_meas**2 + gamma_err**2)
        out.update({"mode": "full prediction", "pred": pred.tolist(), "pred_sigma": s.tolist(),
                    "resid": (v - pred).tolist(), "z": z.tolist(), "chi2": float(np.sum(z**2)),
                    "dof": n, "chi2_constant_at_gamma": float(np.sum(z_flat**2))})  # fmt: skip
        return out
    if k_pred is None or n < 2:
        out.update({"mode": "untestable (one epoch, no systemic velocity)" if n < 2
                    else "untestable (no amplitude)"})  # fmt: skip
        return out
    w = 1 / s_meas**2
    res = {}
    for name, sgn in (("omega_as_published", 1.0), ("omega_plus_180", -1.0)):
        model = sgn * k_pred * shape
        g = float(np.sum(w * (v - model)) / np.sum(w))
        res[name] = {"gamma": g, "chi2": float(np.sum(w * (v - g - model) ** 2))}
    g0 = float(np.sum(w * v) / np.sum(w))
    best = min(res, key=lambda k: res[k]["chi2"])
    sgn = 1.0 if best == "omega_as_published" else -1.0
    pred = res[best]["gamma"] + sgn * k_pred * shape
    out.update({"mode": "gamma fitted", "nodes": res, "better_node": best,
                "chi2": res[best]["chi2"], "dof": n - 1,
                "chi2_constant": float(np.sum(w * (v - g0) ** 2)),
                "predicted_swing_kms": float(k_pred * (shape.max() - shape.min())),
                "pred": pred.tolist(), "resid": (v - pred).tolist(),
                "z": ((v - pred) / s_meas).tolist()})  # fmt: skip
    return out


# rough declination limits of the targeted spectroscopic surveys (a "not found" outside them
# means "never pointed there", not "observed and missed")
SURVEY_DEC = {"LAMOST DR11": (-10.0, 90.0), "RAVE DR6": (-90.0, 5.0), "GALAH DR4": (-90.0, 10.0)}


def survey_status(survey: str, dec: float) -> str:
    lo, hi = SURVEY_DEC.get(survey, (-90.0, 90.0))
    return "not found" if lo <= dec <= hi else "not in footprint"


def row(target, archive, status, **kw) -> dict:
    """One output row. status: found / not found / detected / covered, not detected /
    not in footprint / not covered / unreachable / not queried."""
    return {"source_id": int(target), "archive": archive, "status": status, **kw}


# --------------------------------------------------------------------------- network helpers
class ArchiveError(RuntimeError):
    pass


def _http(url: str, data: bytes | None = None, timeout: float = 120, tries: int = 2) -> bytes:
    err = None
    for k in range(tries):
        req = urllib.request.Request(url, data=data, headers={"User-Agent": ANON_USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            body = e.read()[:4000].decode("utf-8", "replace") if hasattr(e, "read") else ""
            if "QUERY_STATUS" in body:  # TAP error: keep the message, not the XML preamble
                body = body[body.find("QUERY_STATUS") :]
            err = f"HTTP {e.code} {body[:240]!r}"
            if e.code in (400, 403, 404):
                break
        except Exception as e:  # noqa: BLE001 - network failures are reported, not hidden
            err = f"{type(e).__name__}: {e}"
        time.sleep(3 * (k + 1))
    raise ArchiveError(err)


def _cached(tag: str, key: str, fetch, validate) -> bytes:
    """Return cached bytes for ``key`` or fetch, validate (raises on a bad answer) and cache."""
    h = hashlib.sha1(key.encode()).hexdigest()[:20]
    f = CACHE / tag / f"{h}.bin"
    if f.exists():
        return f.read_bytes()
    b = fetch()
    validate(b)
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_bytes(b)
    (CACHE / tag / f"{h}.query.txt").write_text(f"{datetime.now(UTC).isoformat()}\n{key}\n")
    return b


def _votable_ok(b: bytes):
    head = b[:4000].decode("utf-8", "replace")
    if 'QUERY_STATUS" value="ERROR"' in head or "QUERY_STATUS' value='ERROR'" in head:
        raise ArchiveError(head[head.find("QUERY_STATUS") :][:300])


def tap(service: str, adql: str, timeout: float = 180) -> pd.DataFrame:
    """Synchronous ADQL query, VOTable answer as a DataFrame (bytes columns decoded)."""
    base = TAP[service]
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": adql}).encode()
    b = _cached(service, base + "\n" + adql,
                lambda: _http(base + "/sync", data, timeout=timeout), _votable_ok)  # fmt: skip
    from astropy.io.votable import parse_single_table

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = parse_single_table(io.BytesIO(b)).to_table()
    d = t.to_pandas()
    for c in d.columns:
        if d[c].dtype == object:
            d[c] = d[c].map(lambda x: x.decode() if isinstance(x, bytes) else x)
    return d


def skyserver(rel: str, sql: str) -> pd.DataFrame:
    url = SKYSERVER.format(rel=rel) + "?" + urllib.parse.urlencode({"cmd": sql, "format": "csv"})

    def ok(b):
        if not b.lstrip().startswith(b"#Table"):
            raise ArchiveError(b[:300].decode("utf-8", "replace"))

    b = _cached(f"skyserver_{rel}", url, lambda: _http(url), ok)
    txt = b.decode("utf-8", "replace").split("\n", 1)[1]
    return pd.read_csv(io.StringIO(txt)) if txt.strip() else pd.DataFrame()


def parse_vizier_tsv(txt: str) -> dict[str, pd.DataFrame]:
    """asu-tsv answer -> {table name: rows}. Header, units and dashes lines precede the rows."""
    out, name, block, titles = {}, None, [], {}

    def numeric(c: pd.Series) -> pd.Series:
        x = pd.to_numeric(c.str.strip(), errors="coerce")
        filled = c.fillna("").str.strip() != ""
        return x if (x.notna() | ~filled).all() else c

    def flush():
        if name is None:
            return
        if len(block) >= 3:
            d = pd.read_csv(io.StringIO("\n".join([block[0], *block[3:]])), sep="\t", dtype=str,
                            keep_default_na=False, na_values=[""])  # fmt: skip
            d.columns = [c.strip() for c in d.columns]
            out[name] = d.apply(numeric)
        else:
            out[name] = pd.DataFrame()
        out[name].attrs["title"] = titles.get(name, "")

    for ln in txt.splitlines():
        if ln.startswith("#Table"):
            flush()
            name, block = ln.split("\t")[1].rstrip(":").strip(), []
        elif ln.startswith("#Title:") and name is not None and name not in titles:
            titles[name] = ln[7:].strip()
        elif ln.startswith("#") or not ln.strip():
            continue
        elif name is not None:
            block.append(ln)
    flush()
    return out


class VizierAnswer(dict):
    """Tables by name; ``complete`` is False when the server's stream stopped part-way."""

    complete = True


def tsv_complete(b: bytes) -> bool:
    """A VizieR asu-tsv answer ends with a newline. The mirrors sometimes close a long
    all-catalogue stream mid-line (seen at exact multiples of 4096 bytes), with no error."""
    return len(b) > 0 and b.endswith(b"\n")


def vizier(cat: str | None, ra: float | None, dec: float | None, radius_arcsec: float | None,
           out_max: int = 200, extra: dict | None = None, *, all_cols: bool = True,
           timeout: float = 150, allow_cut: bool = False) -> VizierAnswer:  # fmt: skip
    """VizieR asu-tsv, IDIA then CfA, plus _r. Raises if both mirrors fail. A cut-off answer
    is a failure unless ``allow_cut`` (then it is returned, and cached, with complete=False)."""
    p = {"-out.max": str(out_max), "-out.add": "_r,_RAJ,_DEJ"}  # order = cache key: keep it
    if all_cols:
        p["-out.all"] = "1"
    p["-mime"] = "tsv"
    if cat:
        p["-source"] = cat
    if ra is not None:
        p.update({"-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": f"{radius_arcsec:g}", "-sort": "_r"})
    if extra:
        p.update(extra)
    errs = []
    # wildcard groups: CfA first (it answered J/AJ/* in ~1 min; IDIA gave nothing in 4 min)
    hosts = VIZIER_HOSTS[::-1] if cat and "*" in cat else VIZIER_HOSTS
    for host in hosts:
        # a wildcard source (J/AJ/*) only works with '/' and '*' left unescaped
        url = f"https://{host}/viz-bin/asu-tsv?" + (
            urllib.parse.urlencode(p, safe="/*")
            if cat and "*" in cat
            else urllib.parse.urlencode(p)
        )

        def ok(b):
            t = b[:20000].decode("utf-8", "replace")
            if "#***" in t or "<html" in t[:500].lower():
                raise ArchiveError(t[t.find("#***") :][:200] if "#***" in t else "html answer")
            if not allow_cut and not tsv_complete(b):
                raise ArchiveError(f"answer cut off after {len(b)} bytes")

        try:
            b = _cached("vizier", url.replace(host, "VIZIER"),
                        lambda url=url: _http(url, timeout=timeout), ok)  # fmt: skip
        except ArchiveError as e:
            errs.append(f"{host}: {e}")
            continue
        ans = VizierAnswer(parse_vizier_tsv(b.decode("utf-8", "replace")))
        ans.complete = tsv_complete(b)
        if ans.complete or host == hosts[-1]:
            return ans
        errs.append(f"{host}: answer cut off after {len(b)} bytes")
    raise ArchiveError("; ".join(errs))


def adql_cone(ra_col, dec_col, ra, dec, r_arcsec):
    return (f"CONTAINS(POINT('ICRS', {ra_col}, {dec_col}), "
            f"CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {r_arcsec / 3600:.7f}))=1")  # fmt: skip


# --------------------------------------------------------------------------- targets
def load_targets() -> pd.DataFrame:
    o = pd.read_parquet(DR4 / "ns_search" / "NssTwoBodyOrbit.parquet",
                        filters=[("source_id", "in", SHORTLIST)])  # fmt: skip
    o = o[o.solution_type.isin(["Orbital", "AstroSpectroSB1"])].drop_duplicates("source_id")
    gs = pd.read_parquet(SUB / "GaiaSource__ns_s5.parquet")
    gs = gs[gs.source_id.isin(SHORTLIST)][["source_id", "tentative_parallax_bias",
                                           "phot_g_mean_mag"]]  # fmt: skip
    t = o.merge(gs, on="source_id", how="left")
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    gal = SkyCoord(t.ra.to_numpy() * u.deg, t.dec.to_numpy() * u.deg).galactic
    t["l"], t["b"] = gal.l.deg, gal.b.deg
    cand = pd.read_csv(RESULTS / "gaia_ns_candidates.csv", usecols=["source_id", "tier"])
    t = t.merge(cand, on="source_id", how="left")
    t["k_pred"] = k1_from_astrometry(t.semi_major_axis, t.parallax - t.tentative_parallax_bias,
                                     t.period, t.inclination, t.eccentricity)  # fmt: skip
    t["t_peri_gaia"] = t.t_periastron + T_PERI_ORIGIN_GAIA
    t["order"] = t.source_id.map({s: i for i, s in enumerate(SHORTLIST)})
    return t.sort_values("order").reset_index(drop=True)


def pos(t, epoch: float):
    """Target position at a Julian-year epoch (DR4 positions are J2017.5)."""
    return propagate(t.ra, t.dec, t.pmra, t.pmdec, DR4_EPOCH, epoch)


def gaia_epoch_fit(t) -> dict | None:
    """gamma and signed amplitude from Gaia's own epoch RVs with the orbit's shape fixed."""
    ep = pd.read_parquet(SUB / "RvsEpochParametersSingle__ns_rv.parquet")
    ep = ep[(ep.source_id == t.source_id) & ep.rv_validity_flag.fillna(False).astype(bool)
            & ep.radial_velocity.notna()]  # fmt: skip
    if len(ep) < 5:
        return None
    s = np.hypot(ep.radial_velocity_error, RV_FLOOR)
    f = fit_amplitude(ep.obs_time_rv, ep.radial_velocity, s, t.period, t.t_peri_gaia,
                      t.eccentricity, t.arg_periastron)  # fmt: skip
    # covariance of (gamma, A) for the prediction error; inflate by sqrt(chi2/dof) if poor
    shape = rv_shape(ep.obs_time_rv, t.period, t.t_peri_gaia, t.eccentricity, t.arg_periastron)
    x = np.column_stack([np.ones(len(ep)), shape])
    cov = np.linalg.pinv(x.T @ (x / s.to_numpy()[:, None] ** 2))
    infl = max(1.0, np.sqrt(f["chi2_orbit"] / max(len(ep) - 2, 1)))
    return {"gamma": f["gamma"], "gamma_err": float(np.sqrt(cov[0, 0]) * infl), "amp": f["A"],
            "amp_err": float(np.sqrt(cov[1, 1]) * infl), "n": len(ep),
            "t_range": [float(ep.obs_time_rv.min()), float(ep.obs_time_rv.max())]}  # fmt: skip


def rv_forecast(
    t,
    mjds,
    n_draw: int = 400,
    seed: int = 20261204,
    return_draws: bool = False,
    fit_noise: bool = True,
):
    """Predicted RV (Gaia's scale) at future dates for a star with Gaia epoch RVs.

    Monte Carlo over the orbit's P, T_peri, e and omega (DR4 errors, independent: the
    covariance is ignored) with gamma and the amplitude refitted to Gaia's epochs for each draw,
    so the spread includes how well Gaia's own RVs pin the curve. Median and 16-84% range.
    With ``fit_noise`` (default since 2026-12-04) each draw also samples gamma and the amplitude
    from their least-squares covariance (inflated by sqrt(chi2/dof) when above 1); before, the
    band held only the orbital-element spread and was several times too narrow far from the
    epochs Gaia sampled (the amplitude alone is uncertain by ~7% for 6687541573416724608).
    ``t`` needs source_id, period, t_peri_gaia, eccentricity, arg_periastron and their
    ``*_error`` (``t_periastron_error`` for T_peri). With ``return_draws`` also returns the
    (n_draw, len(mjds)) array of curves (row 0 is the nominal orbit)."""
    ep = pd.read_parquet(SUB / "RvsEpochParametersSingle__ns_rv.parquet")
    ep = ep[(ep.source_id == t.source_id) & ep.rv_validity_flag.fillna(False).astype(bool)
            & ep.radial_velocity.notna()]  # fmt: skip
    s = np.hypot(ep.radial_velocity_error, RV_FLOOR)
    rng = np.random.default_rng(seed)
    tg = mjd_to_gaia(mjds)
    draws = []
    for k in range(n_draw):
        z = rng.standard_normal(4) if k else np.zeros(4)
        p = t.period + z[0] * t.period_error
        tp = t.t_peri_gaia + z[1] * t.t_periastron_error
        e = float(np.clip(t.eccentricity + z[2] * t.eccentricity_error, 0, 0.98))
        w = t.arg_periastron + z[3] * t.arg_periastron_error
        f = fit_amplitude(ep.obs_time_rv, ep.radial_velocity, s, p, tp, e, w)
        g, a = f["gamma"], f["A"]
        if fit_noise and k:
            x = np.column_stack([np.ones(len(ep)), rv_shape(ep.obs_time_rv, p, tp, e, w)])
            cov = np.linalg.pinv(x.T @ (x / s.to_numpy()[:, None] ** 2))
            cov *= max(1.0, f["chi2_orbit"] / max(len(ep) - 2, 1))
            g, a = rng.multivariate_normal([g, a], cov)
        draws.append(g + a * rv_shape(tg, p, tp, e, w))
    d = np.array(draws)
    lo, med, hi = np.percentile(d, [16, 50, 84], axis=0)
    out = pd.DataFrame({"source_id": t.source_id, "mjd": mjds,
                         "date": [(pd.Timestamp("1858-11-17") + pd.Timedelta(days=float(m))).date()
                                  for m in mjds],
                         "phase": orbital_phase(tg, t.period, t.t_peri_gaia),
                         "rv_nominal": d[0], "rv_p16": lo, "rv_p50": med, "rv_p84": hi})  # fmt: skip
    return (out, d) if return_draws else out


LA_SILLA = (-70.7346, -29.2584, 2400.0)  # lon, lat (deg), height (m)


def dark_hours(
    ra: float, dec: float, mjds, site=LA_SILLA, alt_min: float = 30.0, step_min: float = 10.0
) -> np.ndarray:
    """Hours per night with the Sun below -18 deg and the target above ``alt_min``.

    Night of date D = 12:00 UTC on D to 12:00 UTC on D+1 (local morning to morning in Chile).
    Uses astropy offline (no IERS download; polar motion is irrelevant at this precision)."""
    import astropy.units as u
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download, iers.conf.auto_max_age = False, None
    loc = EarthLocation.from_geodetic(site[0] * u.deg, site[1] * u.deg, site[2] * u.m)
    grid = np.arange(0.5, 1.5, step_min / 1440.0)
    mj = (np.asarray(mjds, float)[:, None] + grid[None, :]).ravel()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tt = Time(mj, format="mjd", scale="utc")
        frame = AltAz(obstime=tt, location=loc)
        sun = get_sun(tt).transform_to(frame).alt.deg
        tgt = SkyCoord(ra * u.deg, dec * u.deg).transform_to(frame).alt.deg
    good = ((sun < -18.0) & (tgt > alt_min)).reshape(len(mjds), len(grid))
    return good.sum(axis=1) * step_min / 60.0


# --------------------------------------------------------------------------- controls
def self_control_tap(service, table, ra_col, dec_col, r_arcsec, where="") -> str:
    """Read one row of ``table``, then a cone at its own position must return it."""
    try:
        w = f"WHERE {where}" if where else ""
        d = tap(service, f"SELECT TOP 1 {ra_col} AS ra, {dec_col} AS dec FROM {table} {w}")
        ra, dec = float(d.ra.iloc[0]), float(d.dec.iloc[0])
        c = tap(service, f"SELECT TOP 5 {ra_col} AS ra, {dec_col} AS dec FROM {table} WHERE "
                         + adql_cone(ra_col, dec_col, ra, dec, r_arcsec))  # fmt: skip
        return (
            f"pass (row at {ra:.4f},{dec:+.4f} returned)"
            if len(c)
            else f"FAIL (row at {ra:.4f},{dec:+.4f} not returned)"
        )
    except ArchiveError as e:
        return f"FAIL ({e})"


def self_control_vizier(cat, r_arcsec=3) -> str:
    try:
        t = vizier(cat, None, None, None, out_max=1)
        first = next((d for d in t.values() if len(d)), None)
        if first is None:
            return "FAIL (catalogue returned no rows)"
        ra, dec = float(first["_RAJ2000"].iloc[0]), float(first["_DEJ2000"].iloc[0])
        c = vizier(cat, ra, dec, r_arcsec, out_max=5)
        n = sum(len(d) for d in c.values())
        return (
            f"pass (row at {ra:.4f},{dec:+.4f} returned)"
            if n
            else f"FAIL (row at {ra:.4f},{dec:+.4f} not returned)"
        )
    except ArchiveError as e:
        return f"FAIL ({e})"


def failure_status(e: Exception) -> str:
    """'unreachable' for network trouble, refusals and rate limits; 'query failed' when the
    service answered with an error about the query itself."""
    s = str(e)
    if any(k in s for k in ("HTTP 429", "HTTP 403", "HTTP 503", "HTTP 502", "HTTP 504",
                            "URLError", "timed out", "Timeout", "html answer")):  # fmt: skip
        return "unreachable"
    return "query failed"


def ok(ctrl: str) -> bool:
    return ctrl.startswith("pass")


def guard(fn):
    """Run one archive check; on a network failure mark every target unreachable."""

    def run(targets, *a, **kw):
        try:
            return fn(targets, *a, **kw)
        except ArchiveError as e:
            name = fn.__name__.removeprefix("check_")
            return [row(t.source_id, name, failure_status(e), detail=str(e)[:300])
                    for t in targets.itertuples()]  # fmt: skip

    run.__name__ = fn.__name__
    return run


# --------------------------------------------------------------------------- spectroscopy
RV_ROWS: list[dict] = []  # independent RVs found, for the orbit comparison


def add_rv(sid, survey, mjd, rv, err, note=""):
    if np.isfinite(rv) and np.isfinite(mjd):
        RV_ROWS.append({"source_id": int(sid), "survey": survey, "mjd": float(mjd),
                        "rv": float(rv), "rv_err": float(err) if np.isfinite(err) else np.nan,
                        "note": note})  # fmt: skip


GALAH_COLS = ("sobject_id, gaiadr3_source_id, ra, dec, mjd, rv_comp_1, e_rv_comp_1, rv_comp_2, "
              "sb2_rv_50, teff, logg, fe_h, e_fe_h, flag_fe_h, ba_fe, e_ba_fe, flag_ba_fe, y_fe, "
              "e_y_fe, flag_y_fe, la_fe, e_la_fe, flag_la_fe, ce_fe, e_ce_fe, flag_ce_fe, li_fe, "
              "e_li_fe, flag_li_fe, flag_sp, snr_px_ccd2")  # fmt: skip


@guard
def check_galah_dr4(targets):
    ids = ",".join(str(s) for s in targets.source_id)
    by_id = tap("datacentral", f"SELECT {GALAH_COLS} FROM galah_dr4.mainspectable "
                               f"WHERE gaiadr3_source_id IN ({ids})")  # fmt: skip
    ctrl_id, ctrl_pos = 6664668364304935552, (290.44995, -44.324554)
    c1 = tap("datacentral", f"SELECT sobject_id FROM galah_dr4.mainspectable "
                            f"WHERE gaiadr3_source_id = {ctrl_id}")  # fmt: skip
    lo, hi, dlo, dhi = box(*ctrl_pos, 5)
    c2 = tap("datacentral", f"SELECT sobject_id, ra, dec FROM galah_dr4.mainspectable WHERE ra "
                            f"BETWEEN {lo} AND {hi} AND dec BETWEEN {dlo} AND {dhi}")  # fmt: skip
    ctrl = (f"{'pass' if len(c1) and len(c2) else 'FAIL'} (Gaia DR3 {ctrl_id}: {len(c1)} by id, "
            f"{len(c2)} by 5\" box)")  # fmt: skip
    out = []
    for t in targets.itertuples():
        ra, dec = pos(t, 2016.0)
        lo, hi, dlo, dhi = box(ra, dec, 5)
        b = tap("datacentral", f"SELECT {GALAH_COLS} FROM galah_dr4.mainspectable WHERE ra "
                               f"BETWEEN {lo} AND {hi} AND dec BETWEEN {dlo} AND {dhi}")  # fmt: skip
        b = within(b, ra, dec, 5)
        m = pd.concat([by_id[by_id.gaiadr3_source_id == t.source_id], b]).drop_duplicates(
            "sobject_id"
        )
        if not len(m):
            out.append(row(t.source_id, "GALAH DR4", survey_status("GALAH DR4", t.dec),
                           control=ctrl,
                           detail="not by Gaia DR3 id, nothing within 5\""))  # fmt: skip
            continue
        for r in m.itertuples():
            add_rv(t.source_id, "GALAH DR4", r.mjd, r.rv_comp_1, r.e_rv_comp_1,
                   f"sobject {r.sobject_id}")  # fmt: skip
        r = m.iloc[0]
        vals = {k: r[k] for k in ("teff", "logg", "fe_h", "ba_fe", "flag_ba_fe", "y_fe",
                                  "flag_y_fe", "la_fe", "flag_la_fe", "ce_fe", "flag_ce_fe",
                                  "li_fe", "flag_li_fe", "flag_sp", "rv_comp_2", "sb2_rv_50")}  # fmt: skip
        out.append(row(t.source_id, "GALAH DR4", "found", n=len(m), control=ctrl,
                       detail=json.dumps({k: (None if pd.isna(v) else v if isinstance(v, str)
                                              else float(v)) for k, v in vals.items()})))  # fmt: skip
    return out


@guard
def check_apogee_dr17(targets):
    q = ("SELECT s.apogee_id, s.apstar_id, s.ra, s.dec, s.nvisits, s.vhelio_avg, s.vscatter, "
         "s.verr, a.fe_h, a.fe_h_flag, a.ce_fe, a.ce_fe_flag, a.aspcapflag FROM apogeeStar s "
         "LEFT JOIN aspcapStar a ON a.apstar_id = s.apstar_id WHERE s.ra BETWEEN {lo} AND {hi} "
         "AND s.dec BETWEEN {dlo} AND {dhi}")  # fmt: skip
    lo, hi, dlo, dhi = box(288.5113798, -15.9017081, 5)
    c = skyserver("dr17", q.format(lo=lo, hi=hi, dlo=dlo, dhi=dhi))
    ctrl = f'{"pass" if len(c) else "FAIL"} (APOGEE 19140272-1554055 by 5" box: {len(c)} rows)'
    out = []
    for t in targets.itertuples():
        ra, dec = pos(t, 2000.0)
        lo, hi, dlo, dhi = box(ra, dec, 5)
        m = within(skyserver("dr17", q.format(lo=lo, hi=hi, dlo=dlo, dhi=dhi)), ra, dec, 5)
        if not len(m):
            out.append(row(t.source_id, "APOGEE DR17", "not found", control=ctrl,
                           detail="nothing within 5\" of the J2000 position"))  # fmt: skip
            continue
        ids = ",".join(f"'{a}'" for a in m.apogee_id.unique())
        v = skyserver("dr17", "SELECT apogee_id, mjd, jd, vhelio, vrelerr, snr, starflags FROM "
                              f"apogeeVisit WHERE apogee_id IN ({ids})")  # fmt: skip
        for r in v.itertuples():
            add_rv(t.source_id, "APOGEE DR17", r.jd - 2400000.5, r.vhelio, r.vrelerr)
        r = m.iloc[0]
        out.append(row(t.source_id, "APOGEE DR17", "found", n=int(r.nvisits), control=ctrl,
                       sep_arcsec=float(r.sep_arcsec),
                       detail=f"{r.apogee_id}: {int(r.nvisits)} visits, vhelio_avg "
                              f"{r.vhelio_avg:.2f}, vscatter {r.vscatter:.2f}, [Fe/H] {r.fe_h}, "
                              f"[Ce/Fe] {r.ce_fe}"))  # fmt: skip
    return out


@guard
def check_sdss_dr19(targets):
    # one id per query: a list of 19-digit literals in IN (...) overflows on this server
    apq = (
        "SELECT gaia_dr3_source_id, mjd, v_rad, e_v_rel AS e_v_rad, snr, telescope FROM "
        "mwm_apogee_allvisit WHERE gaia_dr3_source_id = {}"
    )
    boq = (
        "SELECT gaia_dr3_source_id, mjd, xcsao_v_rad AS v_rad, xcsao_e_v_rad AS e_v_rad, snr "
        "FROM mwm_boss_allvisit WHERE gaia_dr3_source_id = {}"
    )
    ap = pd.concat([skyserver("dr19", apq.format(s)) for s in targets.source_id])
    bo = pd.concat([skyserver("dr19", boq.format(s)) for s in targets.source_id])
    c = skyserver("dr19", "SELECT TOP 1 gaia_dr3_source_id FROM mwm_apogee_allvisit WHERE "
                          "gaia_dr3_source_id > 0")  # fmt: skip
    cid = int(c.gaia_dr3_source_id.iloc[0])
    c2 = skyserver("dr19", apq.format(cid))
    ctrl = f"{'pass' if len(c2) else 'FAIL'} (Gaia DR3 {cid} from the table: {len(c2)} visits)"
    sq = (
        "SELECT specobjid, ra, dec, mjd, plate, class, subclass, z, zerr, survey FROM "
        "SpecObjAll WHERE ra BETWEEN {lo} AND {hi} AND dec BETWEEN {dlo} AND {dhi}"
    )
    s0 = skyserver("dr19", "SELECT TOP 1 ra, dec FROM SpecObjAll WHERE class='STAR'")
    lo, hi, dlo, dhi = box(float(s0.ra.iloc[0]), float(s0.dec.iloc[0]), 3)
    s1 = skyserver("dr19", sq.format(lo=lo, hi=hi, dlo=dlo, dhi=dhi))
    sctrl = f"{'pass' if len(s1) else 'FAIL'} (a SpecObjAll star row returned by its own box)"
    out = []
    for t in targets.itertuples():
        a, b = ap[ap.gaia_dr3_source_id == t.source_id], bo[bo.gaia_dr3_source_id == t.source_id]
        for r in a.itertuples():
            add_rv(t.source_id, "SDSS-V DR19 APOGEE", r.mjd, r.v_rad, r.e_v_rad)
        for r in b.itertuples():
            add_rv(t.source_id, "SDSS-V DR19 BOSS", r.mjd, r.v_rad, r.e_v_rad)
        n = len(a) + len(b)
        out.append(row(t.source_id, "SDSS-V DR19 (APOGEE/BOSS visits)",
                       "found" if n else "not found", n=n, control=ctrl,
                       detail=f"{len(a)} APOGEE + {len(b)} BOSS visits by Gaia DR3 id"))  # fmt: skip
        ra, dec = pos(t, 2010.0)
        lo, hi, dlo, dhi = box(ra, dec, 3)
        s = within(skyserver("dr19", sq.format(lo=lo, hi=hi, dlo=dlo, dhi=dhi)), ra, dec, 3)
        out.append(row(t.source_id, "SDSS optical spectra (DR19 SpecObjAll)",
                       "found" if len(s) else "not found", n=len(s), control=sctrl,
                       detail="; ".join(f"{r.survey} MJD {r.mjd} {r['class']} {r.subclass} "
                                        f"cz {r.z * 299792.458:.1f}+-{r.zerr * 299792.458:.1f}"
                                        for _, r in s.iterrows()) or "nothing within 3\""))  # fmt: skip
    return out


def _vizier_survey(targets, cat, name, radius, epoch, ctrl, handle=None, skip=()):
    """``skip``: tables that are not observations (e.g. LAMOST's input catalogue)."""
    out = []
    for t in targets.itertuples():
        ra, dec = pos(t, epoch)
        tabs = {k: d for k, d in vizier(cat, ra, dec, radius).items() if not k.endswith(skip)}
        n = {k: len(d) for k, d in tabs.items() if len(d)}
        if not n:
            out.append(row(t.source_id, name, survey_status(name, t.dec), control=ctrl,
                           detail=f"nothing within {radius}\" (Dec {t.dec:+.1f})"))  # fmt: skip
            continue
        det = handle(t, tabs) if handle else ""
        out.append(row(t.source_id, name, "found", n=sum(n.values()), control=ctrl,
                       detail=(json.dumps(n) + (" " + det if det else ""))[:900]))  # fmt: skip
    return out


@guard
def check_lamost_dr11(targets):
    ctrl = self_control_vizier("V/162")
    t1850 = targets[targets.source_id == 1850894135919411840].iloc[0]
    k = vizier("V/162", *pos(t1850, 2016.0), 5)
    n = sum(len(d) for d in k.values())
    ctrl += f"; known LAMOST star 1850894135919411840: {'pass' if n else 'FAIL'} ({n} rows)"

    def handle(t, tabs):
        parts = []
        for name, d in tabs.items():
            if not len(d):
                continue
            for _, r in d.iterrows():
                mjd = r.get("MJD", np.nan)
                rv = next((r[c] for c in ("RV", "rv", "HRV") if c in r and pd.notna(r[c])), np.nan)
                erv = next((r[c] for c in ("e_RV", "e_rv") if c in r and pd.notna(r[c])), np.nan)
                kind = (
                    "LAMOST DR11 MRS" if "dr11m" in name and "ml" not in name else "LAMOST DR11 LRS"
                )
                if name.endswith(("dr11sl", "dr11ms", "dr11sm")) and pd.notna(rv):
                    add_rv(t.source_id, kind, float(mjd), float(rv), float(erv),
                           f"{name} ObsID {r.get('ObsID')}")  # fmt: skip
                feh = r.get("[Fe/H]", np.nan)
                parts.append(f"{name}: MJD {mjd} RV {rv} [Fe/H] {feh} "
                             f"SpT {r.get('SpType', r.get('Class', ''))}")  # fmt: skip
        return "; ".join(dict.fromkeys(parts))

    # dr11il = input catalogue, dr11pl = plate list: targets/plates, not spectra
    return _vizier_survey(targets, "V/162", "LAMOST DR11", 5, 2016.0, ctrl, handle,
                          skip=("dr11il", "dr11pl"))  # fmt: skip


@guard
def check_rave_dr6(targets):
    def handle(t, tabs):
        d = tabs.get("III_283_ravedr6", pd.DataFrame())
        for _, r in d.iterrows():
            when = pd.to_datetime(
                f"{r.get('Obs.date', '')} {r.get('Obs.st', '')}".replace(":", "-", 2),
                errors="coerce",
            )  # "Y:M:D h:m:s"
            mjd = (when - pd.Timestamp("1858-11-17")) / pd.Timedelta(days=1) if pd.notna(when) \
                else np.nan  # fmt: skip
            add_rv(t.source_id, "RAVE DR6", mjd, r.get("HRV", np.nan), r.get("e_HRV", np.nan),
                   f"RAVE {r.get('ID', '')}")  # fmt: skip
        return f"RV {d.HRV.tolist()} on {d['Obs.date'].tolist()}" if len(d) else ""

    return _vizier_survey(targets, "III/283", "RAVE DR6", 5, 2000.0,
                          self_control_vizier("III/283"), handle)  # fmt: skip


@guard
def check_gaia_eso(targets):
    return _vizier_survey(targets, "J/A+A/676/A129", "Gaia-ESO DR5.1", 5, 2000.0,
                          self_control_vizier("J/A+A/676/A129"))  # fmt: skip


# For cones the mirrors cut off: VizieR refuses top-level wildcards (J/*, B/*), so journal
# catalogues go one journal at a time (split by first volume digit if that is cut off too),
# and the B/ section by name.
VIZ_JOURNALS = ("A+A", "A+AS", "ApJ", "ApJS", "AJ", "MNRAS", "PASP", "PASJ", "AcA", "AN", "other",
                "RAA", "BaltA", "Ap&SS", "NewA", "ARep", "AZh", "PAZh")  # fmt: skip
VIZ_B = ("B/sb9", "B/pastel", "B/vsx", "B/gcvs", "B/wds", "B/mk", "B/cb", "B/eso", "B/hst", "B/chandra",
         "B/xmm", "B/swift")  # fmt: skip


def split_group(g: str) -> list[str]:
    """'J/A+A/*' -> 'J/A+A/1*' ... 'J/A+A/9*' (volumes never start with 0); else no split."""
    return (
        [g[:-1] + f"{d}*" for d in range(1, 10)] if g.endswith("/*") and g.count("/") == 2 else []
    )


def vizier_groups(ra, dec, r, workers: int = 4):
    """Query each group (4 at a time); split a group that fails, record leaves that fail."""
    from concurrent.futures import ThreadPoolExecutor

    def one(g):
        try:
            return vizier(g, ra, dec, r, out_max=1, all_cols=False, timeout=300), None
        except ArchiveError as e:
            return None, e

    tabs, failed, groups = {}, [], [f"J/{j}/*" for j in VIZ_JOURNALS] + list(VIZ_B)
    while groups:
        with ThreadPoolExecutor(workers) as ex:
            res = list(ex.map(one, groups))
        nxt = []
        for g, (ans, err) in zip(groups, res, strict=True):
            if err is None:
                tabs.update(ans)
            elif split_group(g):
                nxt += split_group(g)
            else:
                failed.append(g)
        groups = nxt
    return tabs, failed


@guard
def check_vizier_all(targets):
    """All VizieR catalogues within 3" (catalogue list only).

    The full answer (all columns) is long, and the mirrors cut some off part-way through the
    B/ section, before the journal (J/) catalogues that come last. For those, the J/ section is
    queried journal by journal and the main B/ catalogues by name ("complete" then means: the
    cut answer up to the cut, plus every journal group and named B/ catalogue)."""
    out, label, own_gaia = [], 'VizieR (all catalogues, 3")', []
    for t in targets.itertuples():
        ra, dec = pos(t, 2000.0)
        try:
            tabs = vizier(None, ra, dec, 3, out_max=3, allow_cut=True)
        except ArchiveError as e:
            out.append(row(t.source_id, label, failure_status(e), detail=str(e)[:300]))
            continue
        g = tabs.get("I_355_gaiadr3", pd.DataFrame())
        own_gaia.append(
            bool(len(g))
            and g.get("DR3Name", pd.Series(dtype=str))
            .astype(str)
            .str.endswith(f" {t.source_id}")
            .any()
        )
        complete, note = tabs.complete, "full answer"
        if not complete:
            last = list(tabs)[-1] if tabs else "none"
            more, failed = vizier_groups(ra, dec, 3)
            tabs = {**tabs, **more}
            complete = not failed
            note = (f"full answer cut off after {last}; J/ by journal and {len(VIZ_B)} B/ "
                    "catalogues queried separately" + (f"; FAILED: {' '.join(failed)}" if failed
                                                       else ""))  # fmt: skip
        names = sorted(k for k, d in tabs.items() if len(d))
        status = ("found" if names else "not found") if complete else "partial (cut off)"
        det = f"{note}; {len(tabs)} tables listed; with rows: " + "; ".join(
            f"{k} ({tabs[k].attrs.get('title', '')[:70]})" for k in names)  # fmt: skip
        out.append(row(t.source_id, label, status, n=len(names), detail=det[:6000]))
    # controls: every cone returns the star's own Gaia DR3 row; and the journal-by-journal
    # path finds a known journal table (Mueller-Horn et al. 2026 lists 6687541573416724608)
    c1 = f"own Gaia DR3 row in {sum(own_gaia)} of {len(own_gaia)} cones"
    t0 = targets[targets.source_id == SHORTLIST[0]].iloc[0]
    try:
        jt = vizier("J/A+A/*", *pos(t0, 2000.0), 3, out_max=1, all_cols=False, timeout=300)
        hit = len(jt.get("J_A_A_709_A62_table2", [])) > 0
        c2 = f"J/A+A/* cone at {t0.source_id} {'finds' if hit else 'MISSES'} J/A+A/709/A62"
    except ArchiveError as e:
        hit, c2 = False, f"J/A+A/* group control failed ({str(e)[:80]})"
    ok_all = hit and len(own_gaia) == len(targets) and all(own_gaia)
    for r in out:
        r["control"] = f"{'pass' if ok_all else 'FAIL'} ({c1}; {c2})"
    return out


# --------------------------------------------------------------------------- spectrum archives
# ESO header coordinates are the telescope's, not the target's. For FEROS (MPG/ESO 2.2 m) they
# sit typically about a minute of arc from the star (6687541573416724608: 70-95"; median and 99th
# percentile over 2022-23 FEROS products in eso_pointing.py), so the first sweep's 15" (raw) and
# 5" (Phase 3) radii missed every FEROS frame of the standout while the HARPS control passed.
# The search radius is now 3', and a second query matches the Gaia id in the object name
# (programmes such as El-Badry et al.'s name targets DR3_TARG<id> / ORBIT_TARG<id>).
ESO_R_EXACT = 15.0  # arcsec: a frame centred this close is taken to be the star
ESO_R_WIDE = 180.0  # arcsec: frames this close with another name are listed as "possible"
ESO_SPEC_RAW = "SPECTRUM|ECHELLE|IFU"
ESO_SPEC_P3 = "spectrum|cube"


def eso_name_like(ids, col: str) -> str:
    """ADQL clause matching any Gaia id inside a free-text name column."""
    return "(" + " OR ".join(f"{col} LIKE '%{int(i)}%'" for i in ids) + ")"


def eso_classify(df: pd.DataFrame, ra: float, dec: float, sid: int, *, ra_col="ra",
                 dec_col="dec", name_col="object", r_exact=ESO_R_EXACT,
                 r_wide=ESO_R_WIDE) -> pd.DataFrame:  # fmt: skip
    """Label archive rows for one target: ``name`` (the Gaia id is in the object name, at any
    separation), ``position`` (within ``r_exact``) or ``nearby`` (within ``r_wide``, other
    name). Rows that are none of these are dropped. Adds ``sep_arcsec`` and ``match``."""
    if df is None or len(df) == 0:
        return pd.DataFrame(columns=[*(df.columns if df is not None else []), "sep_arcsec",
                                     "match"])  # fmt: skip
    d = df.copy()
    d["sep_arcsec"] = sep_arcsec(ra, dec, pd.to_numeric(d[ra_col], errors="coerce"),
                                 pd.to_numeric(d[dec_col], errors="coerce"))  # fmt: skip
    named = d[name_col].fillna("").astype(str).str.contains(str(int(sid)), regex=False)
    d["match"] = np.where(named, "name", np.where(d.sep_arcsec <= r_exact, "position",
                                                  np.where(d.sep_arcsec <= r_wide, "nearby", "")))  # fmt: skip
    d = d[d.match != ""]
    return d.drop_duplicates().sort_values("sep_arcsec")


def eso_status(spec: pd.DataFrame) -> str:
    """found if any spectrum is named for the star or centred within ``ESO_R_EXACT``;
    possible if spectra lie only within ``ESO_R_WIDE`` under other names; else not found."""
    if len(spec) and spec.match.isin(["name", "position"]).any():
        return "found"
    return "possible (nearby, other name)" if len(spec) else "not found"


RAW_COLS = (
    "dp_id, instrument, dp_cat, dp_tech, date_obs, mjd_obs, exposure, prog_id, object, ra, dec"
)
P3_COLS = ("dp_id, obs_collection, instrument_name, dataproduct_type, t_min, t_exptime, "
           "proposal_id, target_name, s_ra, s_dec, snr, em_res_power")  # fmt: skip


def _eso(ra, dec, r_arcsec=ESO_R_WIDE):
    """ESO raw science frames and Phase 3 products within ``r_arcsec`` (box query, then exact
    separations in ``eso_classify``): ADQL CONTAINS fails on ``dbo.raw`` because some rows carry
    invalid declinations (SQL Server geography error)."""
    lo, hi, dlo, dhi = box(ra, dec, r_arcsec)
    raw = tap("eso", f"SELECT {RAW_COLS} FROM dbo.raw WHERE dp_cat = 'SCIENCE' AND ra BETWEEN "
                     f"{lo} AND {hi} AND dec BETWEEN {dlo} AND {dhi}", timeout=300)  # fmt: skip
    p3 = tap("eso", f"SELECT {P3_COLS} FROM ivoa.ObsCore WHERE s_ra BETWEEN {lo} AND {hi} AND "
                    f"s_dec BETWEEN {dlo} AND {dhi}", timeout=300)  # fmt: skip
    return raw, p3


def _eso_by_name(ids):
    """Raw science frames and Phase 3 products whose object / target name contains a Gaia id."""
    raw = tap("eso", f"SELECT {RAW_COLS} FROM dbo.raw WHERE dp_cat = 'SCIENCE' AND "
                     + eso_name_like(ids, "object"), timeout=600)  # fmt: skip
    p3 = tap("eso", f"SELECT {P3_COLS} FROM ivoa.ObsCore WHERE "
                    + eso_name_like(ids, "target_name"), timeout=600)  # fmt: skip
    return raw, p3


def eso_target(sid, ra, dec, by_name=(None, None)):
    """Classified spectra (raw, Phase 3) for one target from the cone and the name answers."""
    raw, p3 = _eso(ra, dec)
    nr, np3 = by_name
    if nr is not None and len(nr):
        raw = pd.concat([raw, nr], ignore_index=True)
    if np3 is not None and len(np3):
        p3 = pd.concat([p3, np3], ignore_index=True)
    r = eso_classify(raw, ra, dec, sid)
    p = eso_classify(p3, ra, dec, sid, ra_col="s_ra", dec_col="s_dec", name_col="target_name")
    r = r.drop_duplicates("dp_id")
    p = p.drop_duplicates("dp_id")
    sr = r[r.dp_tech.fillna("").str.contains(ESO_SPEC_RAW, case=False)]
    sp = p[p.dataproduct_type.fillna("").str.contains(ESO_SPEC_P3, case=False)]
    return r, p, sr, sp


# controls: the standout itself (FEROS, offset header coordinates; the case the first sweep
# missed), three tier-D rows of gaia_ns_candidates.csv that El-Badry et al. observed with
# FEROS, and HD 10180 (HARPS, accurate coordinates).
ESO_CTRL_FEROS = {6687541573416724608: 3, 4637171465304969216: 1, 5580526947012630912: 1,
                  4524807699152454144: 1}  # minimum FEROS science frames expected  # fmt: skip


def eso_controls() -> str:
    cand = pd.read_csv(RESULTS / "gaia_ns_candidates.csv", usecols=["source_id", "ra", "dec"])
    cand = cand.set_index("source_id")
    ids = list(ESO_CTRL_FEROS)
    nr, np3 = _eso_by_name(ids)
    parts, good = [], True
    for sid, need in ESO_CTRL_FEROS.items():
        ra, dec = cand.loc[sid, ["ra", "dec"]]
        r, _, _, _ = eso_target(sid, float(ra), float(dec))  # by position alone
        f = r[r.instrument == "FEROS"]
        byname = nr[nr.object.fillna("").str.contains(str(sid), regex=False)]
        p3name = np3[np3.target_name.fillna("").str.contains(str(sid), regex=False)]
        ok_ = len(f) >= need and len(byname) >= need
        good &= ok_
        parts.append(f"{sid}: {len(f)} FEROS by 3' position (max sep "
                     f"{f.sep_arcsec.max() if len(f) else float('nan'):.0f}\"), {len(byname)} by name, "
                     f"{len(p3name)} Phase 3 by name")  # fmt: skip
    c, c3 = _eso(*CTRL_HD10180, r_arcsec=15)
    c, c3 = within(c, *CTRL_HD10180, 15), within(c3, *CTRL_HD10180, 5, "s_ra", "s_dec")
    nh = int((c.instrument == "HARPS").sum())
    good &= nh > 0
    parts.append(f'HD 10180: {len(c)} raw science frames within 15", {nh} HARPS; {len(c3)} Phase 3')
    return f"{'pass' if good else 'FAIL'} ({'; '.join(parts)})"


@guard
def check_eso(targets):
    ctrl = eso_controls()
    by_name = _eso_by_name(targets.source_id)
    out = []
    for t in targets.itertuples():
        ra, dec = pos(t, 2020.0)  # header epochs 2000-2025; 5" of proper motion is irrelevant
        nr, np3 = (d[d[c].fillna("").str.contains(str(t.source_id), regex=False)]
                   for d, c in zip(by_name, ("object", "target_name"), strict=True))  # fmt: skip
        r, p, sr, sp = eso_target(t.source_id, ra, dec, (nr, np3))
        spec = pd.concat([sr.assign(kind="raw"), sp.assign(kind="P3")], ignore_index=True)
        parts = [f"{x.instrument} {str(x.date_obs)[:10]} {x.prog_id} {x.exposure:.0f}s "
                 f"[{x.match}, {x.sep_arcsec:.0f}\", {x.object}]" for x in sr.itertuples()]  # fmt: skip
        parts += [f"P3 {x.dp_id} {x.obs_collection}/{x.instrument_name} MJD {x.t_min:.2f} "
                  f"{x.proposal_id} S/N {x.snr} [{x.match}, {x.sep_arcsec:.0f}\", {x.target_name}]"
                  for x in sp.itertuples()]  # fmt: skip
        other = len(r) - len(sr) + len(p) - len(sp)
        out.append(row(t.source_id, f"ESO archive (raw + Phase 3, {ESO_R_WIDE:.0f}\" + Gaia id in name)",
                       eso_status(spec), n=len(parts), control=ctrl,
                       sep_arcsec=float(spec.sep_arcsec.min()) if len(spec) else np.nan,
                       detail=("; ".join(parts) if parts else "no spectra")
                              + (f"; {other} non-spectral frames/products" if other else "")))  # fmt: skip
    return out


@guard
def check_mast(targets):
    q = (
        "SELECT obs_collection, instrument_name, dataproduct_type, t_min, t_exptime, "
        "proposal_id, target_name, s_ra, s_dec FROM dbo.ObsPointing WHERE {cone}"
    )
    c = tap("mast", q.format(cone=adql_cone("s_ra", "s_dec", *CTRL_HD209458, 10)))
    nh = int((c.obs_collection == "HST").sum())
    ctrl = f"{'pass' if nh else 'FAIL'} (HD 209458: {len(c)} observations, {nh} HST)"
    out = []
    for t in targets.itertuples():
        ra, dec = pos(t, 2015.0)
        d = tap("mast", q.format(cone=adql_cone("s_ra", "s_dec", ra, dec, 10)))
        coll = d.groupby(["obs_collection", "dataproduct_type"]).size().to_dict() if len(d) else {}
        # wide-field collections: the centre of a field is not a pointing at the star
        spec = d[d.dataproduct_type.fillna("").str.contains("spectrum")
                 & ~d.obs_collection.isin(WIDE_FIELD)] if len(d) else d  # fmt: skip
        out.append(row(t.source_id, "MAST (pointed spectra, centre within 10\")",
                       "found" if len(spec) else "not found", n=len(spec), control=ctrl,
                       detail=(f"spectra: {len(spec)}; all: "
                               + json.dumps({f"{a}/{b}": int(v) for (a, b), v in coll.items()}))))  # fmt: skip
    return out


KOA_TABLES = ("koa_hires", "koa_kpf", "koa_esi", "koa_nirspec", "koa_lris", "koa_deimos",
              "koa_mosfire", "koa_nires", "koa_osiris", "koa_kcwi")  # fmt: skip


@guard
def check_koa(targets):
    q = "SELECT koaid, ra, dec, date_obs, progid, elaptime, targname FROM {tab} WHERE {cone}"
    c = tap("koa", q.format(tab="koa_hires", cone=adql_cone("ra", "dec", *CTRL_HD209458, 15)))
    ctrl = f"{'pass' if len(c) else 'FAIL'} (HD 209458 in koa_hires: {len(c)} frames)"
    out = []
    for t in targets.itertuples():
        if t.dec < -45:
            out.append(row(t.source_id, "Keck KOA", "not covered", control=ctrl,
                           detail=f"Dec {t.dec:.1f} is below Keck's limit"))  # fmt: skip
            continue
        ra, dec = pos(t, 2015.0)
        hits = {}
        for tab in KOA_TABLES:
            d = tap("koa", q.format(tab=tab, cone=adql_cone("ra", "dec", ra, dec, 15)))
            if len(d):
                hits[tab] = f"{len(d)} frames " + ",".join(
                    sorted({str(x)[:10] for x in d.date_obs})
                )
        out.append(row(t.source_id, "Keck KOA", "found" if hits else "not found",
                       n=len(hits), control=ctrl, detail=json.dumps(hits) if hits else
                       f"nothing within 15\" in {len(KOA_TABLES)} instrument tables"))  # fmt: skip
    return out


@guard
def check_gemini(targets):
    t0 = targets.iloc[0]
    url = f"https://archive.gemini.edu/jsonsummary/notengineering/ra={t0.ra:.5f}/dec={t0.dec:.5f}/sr=10"
    try:
        _http(url, timeout=60, tries=1)
        st, why = "not queried", "anonymous access worked at test time but was not used"
    except ArchiveError as e:
        st, why = "unreachable", f"anonymous JSON API refused: {e}"[:300]
    return [row(t.source_id, "Gemini archive", st, detail=why) for t in targets.itertuples()]


# --------------------------------------------------------------------------- X-ray
XRAY_CATS = [  # (label, table, match radius arcsec, columns)
    ("eRASS1 main (0.2-2.3 keV)", "erass1main", 15, "name, ra, dec, error_radius, b1_flux"),
    ("Swift 2SXPS", "swift2sxps", 10, "name, ra, dec, error_radius, count_rate_fb"),
    ("Swift LSXPS", "swiftlsxps", 10, "name, ra, dec, error_radius, count_rate_fb"),
    ("XMM 5XMM-DR15", "xmmssc", 10, "name, ra, dec, error_radius, ep_flux"),
    ("XMM slew (full)", "xmmslewful", 30, "name, ra, dec, flux_b8"),
    ("Chandra CSC 2.2", "csc", 5, "name, ra, dec, significance, b_flux_ap"),
    ("ROSAT 2RXS", "rass2rxs", 30, "name, ra, dec, count_rate, exposure"),
]  # fmt: skip
POINTINGS = [  # (label, table, field radius arcmin, columns, exposure column)
    ("Swift XRT pointings", "swiftmastr", 12, "obsid, ra, dec, start_time, xrt_exposure",
     "xrt_exposure"),
    ("Swift UVOT pointings", "swiftmastr", 8, "obsid, ra, dec, start_time, uvot_exposure",
     "uvot_exposure"),
    ("XMM pointings", "xmmmaster", 15, "obsid, ra, dec, time, duration", "duration"),
    ("Chandra pointings", "chanmaster", 10, "obsid, ra, dec, time, exposure, detector",
     "exposure"),
    ("ROSAT pointings (PSPC 50', HRI 15')", "rosmaster", 50,
     "seq_id, instrument, ra, dec, start_time, exposure", "exposure"),
]  # fmt: skip


COVERED_BY = {"swift2sxps": "Swift XRT pointings", "swiftlsxps": "Swift XRT pointings",
              "xmmssc": "XMM pointings", "csc": "Chandra pointings"}  # fmt: skip


@guard
def check_xray(targets):
    """Pointed coverage first, so that a serendipitous catalogue's silence can be labelled
    'not covered' (no pointing there) or 'covered, not detected'."""
    out, covered = [], {}
    for label, tab, rmin, cols, ecol in POINTINGS:
        ctrl = self_control_tap("heasarc", tab, "ra", "dec", 5)
        for t in targets.itertuples():
            ra, dec = pos(t, 2010.0)
            d = tap("heasarc", f"SELECT {cols} FROM {tab} WHERE "
                               + adql_cone("ra", "dec", ra, dec, rmin * 60))  # fmt: skip
            d = within(d, ra, dec, rmin * 60)
            if tab == "rosmaster" and len(d):
                d = d[d.instrument.str.upper().str.startswith("P") | (d.sep_arcsec <= 15 * 60)]
            d = d[pd.to_numeric(d[ecol], errors="coerce").fillna(0) > 0]
            exp = float(pd.to_numeric(d[ecol], errors="coerce").sum()) if len(d) else 0.0
            covered[(label, t.source_id)] = len(d) > 0
            out.append(row(t.source_id, label, "covered" if len(d) else "not covered", n=len(d),
                           control=ctrl,
                           detail=(f"{len(d)} pointings, {exp / 1000:.1f} ks total, nearest "
                                   f"{d.sep_arcsec.min() / 60:.1f}' off-axis" if len(d)
                                   else f"no pointing within {rmin}'")))  # fmt: skip
    for label, tab, r, cols in XRAY_CATS:
        ctrl = self_control_tap("heasarc", tab, "ra", "dec", 5)
        name, cpos = ("theta1 Ori C", CTRL_TH1ORIC) if tab == "csc" else ("AB Dor", CTRL_ABDOR)
        c = within(tap("heasarc", f"SELECT {cols} FROM {tab} WHERE "
                                  + adql_cone("ra", "dec", *cpos, 30)), *cpos, 30)  # fmt: skip
        ctrl = ("pass" if ok(ctrl) and len(c) else "FAIL") + ctrl[ctrl.find(" "):] + (
            f"; {name}: {f'matched at {c.sep_arcsec.iloc[0]:.1f}' if len(c) else 'NOT matched'}"
            + ('"' if len(c) else ""))  # fmt: skip
        for t in targets.itertuples():
            ra, dec = pos(t, 2010.0)
            d = tap("heasarc", f"SELECT {cols} FROM {tab} WHERE "
                               + adql_cone("ra", "dec", ra, dec, r))  # fmt: skip
            d = within(d, ra, dec, r)
            if tab == "erass1main" and not in_erass1_de(t.l):
                out.append(row(t.source_id, label, "not covered", control=ctrl,
                               detail=f"l = {t.l:.2f}: outside the public eROSITA-DE half "
                                      "(179.94 < l < 359.94)"))  # fmt: skip
                continue
            if len(d):
                out.append(row(t.source_id, label, "detected", n=len(d), control=ctrl,
                               sep_arcsec=float(d.sep_arcsec.iloc[0]),
                               detail=d.drop(columns=["ra", "dec"]).iloc[0].to_json()))  # fmt: skip
            elif tab in ("erass1main", "rass2rxs"):
                out.append(row(t.source_id, label, "covered, not detected", control=ctrl,
                               detail=f"nothing within {r}\"; all-sky survey"))  # fmt: skip
            elif tab in COVERED_BY:
                cov = covered[(COVERED_BY[tab], t.source_id)]
                out.append(row(t.source_id, label, "covered, not detected" if cov else
                               "not covered", control=ctrl,
                               detail=f"nothing within {r}\"; {COVERED_BY[tab]}: "
                                      + ("target in a field (chip coverage not checked)" if cov
                                         else "none near the target")))  # fmt: skip
            else:  # XMM slew: ~85% of the sky, no per-position exposure checked here
                out.append(row(t.source_id, label, "not detected", control=ctrl,
                               detail=f"nothing within {r}\"; slew coverage not checked"))  # fmt: skip
    return out


# --------------------------------------------------------------------------- radio / gamma
@guard
def check_pulsars(targets):
    d = tap("heasarc", "SELECT name, ra, dec, period, dm, pulsar_type FROM atnfpulsar")
    near = within(d, *CTRL_J0437, 10)
    ctrl = (f"{'pass' if len(near) and 'J0437-4715' in str(near.name.iloc[0]) else 'FAIL'} "
            f"(PSR J0437-4715 position -> {near.name.iloc[0] if len(near) else 'nothing'}; "
            f"{len(d)} pulsars in HEASARC atnfpulsar)")  # fmt: skip
    live = _atnf_live()
    if isinstance(live, pd.DataFrame):
        lc = within(live, *CTRL_J0437, 10)
        ctrl += (f"; live ATNF: {'pass' if len(lc) and lc.JName.iloc[0] == 'J0437-4715' else 'FAIL'}"
                 f" ({len(live)} pulsars)")  # fmt: skip
    out = []
    for t in targets.itertuples():
        dd = within(d, t.ra, t.dec, 1e9)
        r = dd.iloc[0]
        det = f"HEASARC copy: nearest {r['name']} at {r.sep_arcsec / 3600:.2f} deg"
        if isinstance(live, pd.DataFrame):
            lv = within(live, t.ra, t.dec, 1e9).iloc[0]
            det += f"; live ATNF ({len(live)} pulsars): nearest {lv.JName} at {lv.sep_arcsec / 3600:.2f} deg"
        else:
            det += f"; live ATNF form: {live}"
        out.append(row(t.source_id, "ATNF pulsar catalogue", "detected" if r.sep_arcsec < 60
                       else "not detected", sep_arcsec=float(r.sep_arcsec), control=ctrl,
                       detail=det))  # fmt: skip
    return out


def _atnf_live():
    """All pulsars (JName, RAJD, DecJD) from the live ATNF psrcat form; a string on failure."""
    p = {"JName": "JName", "RaJD": "RaJD", "DecJD": "DecJD", "startUserDefined": "true",
         "sort_attr": "jname", "sort_order": "asc", "condition": "", "pulsar_names": "",
         "ephemeris": "short", "coords_unit": "raj/decj", "style": "Short csv without errors",
         "no_value": "*", "fsize": "3", "x_axis": "", "x_scale": "linear", "y_axis": "",
         "y_scale": "linear", "state": "query", "table_bottom.x": "0", "table_bottom.y": "0"}  # fmt: skip
    url = (
        "https://www.atnf.csiro.au/research/pulsar/psrcat/proc_form.php?"
        + urllib.parse.urlencode(p)
    )

    def ok(b):
        if b"JNAME" not in b.upper():
            raise ArchiveError("no JNAME table in the answer")

    try:
        txt = _cached("atnf", url, lambda: _http(url, timeout=120), ok).decode("latin-1")
    except ArchiveError as e:
        return f"unreachable ({e})"[:200]
    return parse_psrcat(txt)


def parse_psrcat(txt: str):
    """The form's "short csv" block: '#;PSRJ;RAJD;DECJD;' header, a units line, then
    'n;Jname;ra;dec;' rows. A DataFrame (JName, ra, dec) or a string saying what went wrong."""
    i, j = txt.lower().find("<pre>"), txt.lower().find("</pre>")
    body = txt[i + 5 : j] if 0 <= i < j else txt
    rows = [[c.strip() for c in ln.split(";")] for ln in body.splitlines() if ln.count(";") >= 3]
    if not rows or "PSRJ" not in rows[0]:
        return "unparsed answer"
    k = {h: n for n, h in enumerate(rows[0])}
    d = pd.DataFrame([{"JName": r[k["PSRJ"]], "ra": r[k["RAJD"]], "dec": r[k["DECJD"]]}
                      for r in rows[1:] if r[0].isdigit()])  # fmt: skip
    d["ra"], d["dec"] = pd.to_numeric(d.ra, errors="coerce"), pd.to_numeric(d.dec, errors="coerce")
    return d.dropna(subset=["ra", "dec"]).reset_index(drop=True)


@guard
def check_fermi(targets):
    q = (
        "SELECT name, ra, dec, semi_major_axis_95, semi_minor_axis_95, position_angle_95, "
        "assoc_name, source_type FROM fermilpsc WHERE {cone}"
    )
    c = tap("heasarc", q.format(cone=adql_cone("ra", "dec", *CTRL_J0437, 7200)))
    cin = [
        r["name"]
        for _, r in c.iterrows()
        if in_error_ellipse(
            *CTRL_J0437,
            r.ra,
            r.dec,
            r.semi_major_axis_95,
            r.semi_minor_axis_95,
            r.position_angle_95,
        )
    ]
    ctrl = f"{'pass' if cin else 'FAIL'} (PSR J0437-4715 inside the 95% ellipse of {cin})"
    out = []
    for t in targets.itertuples():
        d = within(tap("heasarc", q.format(cone=adql_cone("ra", "dec", t.ra, t.dec, 7200))),
                   t.ra, t.dec, 7200)  # fmt: skip
        inside = [r["name"] for _, r in d.iterrows() if in_error_ellipse(
            t.ra, t.dec, r.ra, r.dec, r.semi_major_axis_95, r.semi_minor_axis_95,
            r.position_angle_95)]  # fmt: skip
        near = (f"nearest {d.name.iloc[0]} at {d.sep_arcsec.iloc[0] / 3600:.2f} deg "
                f"(95% semi-major {d.semi_major_axis_95.iloc[0]:.3f} deg)" if len(d)
                else "no 4FGL source within 2 deg")  # fmt: skip
        out.append(row(t.source_id, "Fermi 4FGL-DR4 (95% ellipse)",
                       "detected" if inside else "not detected", control=ctrl,
                       detail=(f"inside {inside}; " if inside else "") + near))  # fmt: skip
    return out


RADIO = [  # (label, kind, table/catalogue, match radius ", density /deg2, columns)
    ("NVSS 1.4 GHz", "heasarc", "nvss", 15, 50, "name, ra, dec, flux_20_cm"),
    ("SUMSS 843 MHz", "heasarc", "sumss", 15, 25, "name, ra, dec, flux_36_cm"),
    ("FIRST 1.4 GHz", "heasarc", "first", 5, 90, "name, ra, dec, flux_20_cm"),
    ("RACS-low DR1 888 MHz (|b|>5)", "casda", "AS110.racs_dr1_sources_galacticcut_v2021_08_v02",
     10, 50, "*"),
    ("RACS-low DR1 888 MHz (|b|<5)", "casda",
     "AS110.racs_dr1_sources_galacticregion_v2021_08_v02", 10, 50, "*"),
    ("RACS-mid 1367 MHz", "casda", "AS110.racs_mid_sources_v01", 10, 40, "*"),
    ("RACS-high 1655 MHz", "casda", "AS110.racs_high_sources_v01", 10, 40, "*"),
    ("VLASS epoch 1 QL 3 GHz", "vizier", "J/ApJS/255/30", 5, 60, None),
    ("LoTSS DR2 144 MHz", "vizier", "J/A+A/659/A1", 6, 600, None),
]  # fmt: skip


@guard
def check_radio(targets):
    out = []
    for label, kind, tab, r, dens, cols in RADIO:
        try:
            if kind == "vizier":
                ctrl = self_control_vizier(tab)
            else:
                ctrl = self_control_tap(kind, tab, "ra", "dec", 5)
            for t in targets.itertuples():
                ra, dec = pos(t, 2016.0)
                if kind == "vizier":
                    tabs = vizier(tab, ra, dec, RING_ARCMIN * 60, out_max=5000)
                    d = next(iter(tabs.values()), pd.DataFrame())
                    d = d.rename(columns={"_RAJ2000": "ra", "_DEJ2000": "dec"}) if len(d) else d
                else:
                    d = tap(kind, f"SELECT {cols} FROM {tab} WHERE "
                                  + adql_cone("ra", "dec", ra, dec, RING_ARCMIN * 60))  # fmt: skip
                n_ring = len(d)
                m = within(d, ra, dec, r) if n_ring else d
                fp = footprint_from_ring(n_ring, dens)
                if len(m):
                    out.append(row(t.source_id, label, "detected", n=len(m), control=ctrl,
                                   sep_arcsec=float(m.sep_arcsec.iloc[0]),
                                   detail=m.iloc[0].to_json()[:400]))  # fmt: skip
                else:
                    st = {"in": "covered, not detected", "out": "not in footprint",
                          "unclear": "not detected (coverage unclear)"}[fp]  # fmt: skip
                    out.append(row(t.source_id, label, st, control=ctrl,
                                   detail=f"nothing within {r}\"; {n_ring} catalogue sources "
                                          f"within {RING_ARCMIN:.0f}'"))  # fmt: skip
        except ArchiveError as e:
            out += [row(t.source_id, label, failure_status(e), detail=str(e)[:300])
                    for t in targets.itertuples()]  # fmt: skip
    return out


# --------------------------------------------------------------------------- SIMBAD
@guard
def check_simbad(targets):
    ids = ",".join(f"'Gaia DR3 {s}'" for s in targets.source_id)
    d = tap("simbad", "SELECT i.id, b.main_id, b.otype, b.nbref FROM ident AS i JOIN basic AS b "
                      f"ON b.oid = i.oidref WHERE i.id IN ({ids})")  # fmt: skip
    c = tap("simbad", "SELECT b.main_id, b.nbref FROM ident AS i JOIN basic AS b ON "
                      "b.oid = i.oidref WHERE i.id = 'HD 10180'")  # fmt: skip
    ctrl = (f"{'pass' if len(c) and c.nbref.iloc[0] > 10 else 'FAIL'} (HD 10180: "
            f"{c.nbref.iloc[0] if len(c) else 'no row'} refs)")  # fmt: skip
    out = []
    for t in targets.itertuples():
        m = d[d.id == f"Gaia DR3 {t.source_id}"]
        ra, dec = pos(t, 2000.0)
        cone = tap("simbad", "SELECT main_id, otype, nbref, ra, dec FROM basic WHERE "
                             + adql_cone("ra", "dec", ra, dec, 5))  # fmt: skip
        cone = within(cone, ra, dec, 5)
        if len(m):
            r = m.iloc[0]
            out.append(row(t.source_id, "SIMBAD", "found", n=int(r.nbref), control=ctrl,
                           detail=f"{r.main_id}; otype {r.otype}; {int(r.nbref)} refs"))  # fmt: skip
        elif len(cone):
            r = cone.iloc[0]
            out.append(row(t.source_id, "SIMBAD", "found", n=int(r.nbref), control=ctrl,
                           sep_arcsec=float(r.sep_arcsec),
                           detail=f"by position only: {r.main_id}; otype {r.otype}; "
                                  f"{int(r.nbref)} refs"))  # fmt: skip
        else:
            out.append(row(t.source_id, "SIMBAD", "not found", n=0, control=ctrl,
                           detail="no Gaia DR3 identifier, nothing within 5\""))  # fmt: skip
    return out


# --------------------------------------------------------------------------- RV comparison
def rv_comparison(targets) -> pd.DataFrame:
    if not RV_ROWS:
        return pd.DataFrame()
    rv = pd.DataFrame(RV_ROWS).drop_duplicates(["source_id", "survey", "mjd", "rv"])
    out = []
    for sid, g in rv.groupby("source_id"):
        t = targets[targets.source_id == sid].iloc[0]
        g = g[np.isfinite(g.mjd)].sort_values("mjd")
        if not len(g):
            continue
        fit = gaia_epoch_fit(t)
        zp = g.survey.map(RV_ZP).fillna(5.0).to_numpy()
        err = g.rv_err.fillna(5.0).to_numpy()
        kw = {
            "t_gaia": mjd_to_gaia(g.mjd),
            "v": g.rv,
            "err": err,
            "zp": zp,
            "period": t.period,
            "t_peri": t.t_peri_gaia,
            "ecc": t.eccentricity,
            "omega": t.arg_periastron,
        }
        if fit:
            c = compare_rvs(**kw, gamma=fit["gamma"], gamma_err=fit["gamma_err"], amp=fit["amp"],
                            amp_err=fit["amp_err"])  # fmt: skip
        else:
            c = compare_rvs(**kw, k_pred=float(t.k_pred))
        for i, r in enumerate(g.itertuples()):
            out.append({"source_id": sid, "survey": r.survey, "mjd": r.mjd,
                        "date": (pd.Timestamp("1858-11-17") + pd.Timedelta(days=r.mjd)).date(),
                        "rv": r.rv, "rv_err": r.rv_err, "zp_err": zp[i],
                        "phase": c["phase"][i], "mode": c["mode"],
                        "pred": c.get("pred", [np.nan] * len(g))[i],
                        "pred_sigma": c.get("pred_sigma", [np.nan] * len(g))[i],
                        "resid": c.get("resid", [np.nan] * len(g))[i],
                        "z": c.get("z", [np.nan] * len(g))[i], "chi2": c.get("chi2"),
                        "dof": c.get("dof"), "chi2_constant": c.get("chi2_constant",
                                                                    c.get("chi2_constant_at_gamma")),
                        "gaia_gamma": fit["gamma"] if fit else np.nan,
                        "gaia_amp": fit["amp"] if fit else np.nan, "k_pred": t.k_pred,
                        "note": r.note})  # fmt: skip
    return pd.DataFrame(out)


# --------------------------------------------------------------------------- main
CHECKS = {"simbad": check_simbad, "galah": check_galah_dr4, "apogee": check_apogee_dr17,
          "sdss19": check_sdss_dr19, "lamost": check_lamost_dr11, "rave": check_rave_dr6,
          "ges": check_gaia_eso, "vizall": check_vizier_all, "eso": check_eso,
          "mast": check_mast, "koa": check_koa, "gemini": check_gemini, "xray": check_xray,
          "pulsars": check_pulsars, "fermi": check_fermi, "radio": check_radio}  # fmt: skip


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="", help="comma list of " + ",".join(CHECKS))
    a = ap.parse_args(argv)
    parts = OUTD / "archive_parts"
    parts.mkdir(parents=True, exist_ok=True)
    targets = load_targets()
    names = [n for n in a.only.split(",") if n] or list(CHECKS)
    cols = ["source_id", "tier", "archive", "status", "n", "sep_arcsec", "detail", "control",
            "control_ok", "queried"]  # fmt: skip
    for n in names:  # each check writes its own part (safe to run checks in parallel)
        t0 = time.time()
        RV_ROWS.clear()
        d = pd.DataFrame(CHECKS[n](targets))
        d["queried"] = datetime.now(UTC).strftime("%Y-%m-%d")
        d["tier"] = d.source_id.map(dict(zip(targets.source_id, targets.tier, strict=True)))
        d["control_ok"] = (
            d.reindex(columns=["control"]).control.fillna("").map(lambda c: ok(c) if c else np.nan)
        )
        d.reindex(columns=cols).to_csv(parts / f"{n}.csv", index=False, float_format="%.4g")
        pd.DataFrame(RV_ROWS, columns=["source_id", "survey", "mjd", "rv", "rv_err", "note"]) \
            .to_csv(parts / f"{n}.rv.csv", index=False)  # fmt: skip
        print(f"{n}: {len(d)} rows in {time.time() - t0:.0f} s", flush=True)
    # assemble everything checked so far
    d = pd.concat([pd.read_csv(f) for f in sorted(parts.glob("*.csv"))
                   if not f.name.endswith(".rv.csv")])  # fmt: skip
    d["order"] = d.source_id.map({s: i for i, s in enumerate(SHORTLIST)})
    d = d.sort_values(["order", "archive"], kind="stable").drop(columns="order")
    d.to_csv(RESULTS / "gaia_ns_archives.csv", index=False, float_format="%.4g")
    rvf = [pd.read_csv(f) for f in parts.glob("*.rv.csv")]
    RV_ROWS[:] = pd.concat(rvf).to_dict("records") if rvf else []
    rv = rv_comparison(targets)
    if len(rv):
        rv.to_csv(RESULTS / "gaia_ns_archive_rvs.csv", index=False, float_format="%.5g")
    # the standout's predicted curve over the next months (periastron is due in late 2026)
    t0 = targets[targets.source_id == SHORTLIST[0]].iloc[0]
    fc = rv_forecast(t0, np.arange(61345.0, 61345.0 + 1300, 15.0))  # from 2026-11-01
    fc["hours_dark_alt30_lasilla"] = dark_hours(t0.ra, t0.dec, fc.mjd.to_numpy())
    fc.to_csv(RESULTS / f"gaia_ns_rv_forecast_{t0.source_id}.csv", index=False, float_format="%.2f")
    print(fc.round(2).to_string(index=False))
    (OUTD / "archive_sweep_provenance.json").write_text(json.dumps(
        {"run_utc": datetime.now(UTC).isoformat(), "checks": names, "tap": TAP,
         "vizier_hosts": VIZIER_HOSTS, "skyserver": SKYSERVER, "cache": str(CACHE)}, indent=1))  # fmt: skip
    pd.set_option("display.width", 250, "display.max_colwidth", 90)
    print(d.drop(columns=["detail", "control", "queried"]).to_string(index=False))
    if len(rv):
        print(rv.drop(columns=["note"]).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
