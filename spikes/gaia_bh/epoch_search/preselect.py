"""Which stars are worth an orbit search? Counts from catalogue columns only (no epoch data).

Sets (all exclude stars that already have a DR4 orbit in ``nss_two_body_orbit`` or its _supp):

* **ACC**: DR4 acceleration solutions (``nss_acceleration_astro`` + _supp): the star's motion
  curves, but DR4 fitted no orbit. In DR4 these are 9-parameter "JerkColour" solutions (plus a
  few hundred VIM rows); there is no 7-parameter type in the files. Read in full; but the table
  has no usable magnitude for JerkColour rows (``ref_flux_g`` is empty), so the physical
  restrictions use the ``GaiaSource`` sample below, joined by source_id, and are scaled up.
* **RUWE**: single-star solutions with a poor fit (RUWE > 1.4) and no NSS solution of any
  astrometric kind. Counted on a random sample of ``GaiaSource`` files and scaled to the sky by
  bytes (a ratio estimator; a bootstrap over files gives the uncertainty). Also split by whether
  the star was in DR4's own NSS input lists (``in_dr4_nss_input``): the ones that were not were
  never searched for an orbit by DR4.

Then two physical restrictions, per star:

* **measurable**: the orbit a 3 Msun dark companion at P = 1 yr would give the star (a0 from
  its m1 and parallax) is >= 10 x parallax_error. The orbit size is measured about as well as
  the parallax (both are one amplitude in the same linear fit), and a0 / sigma_a0 ~ 10 is
  comfortably above the detection thresholds found in ``bench.py``.
* **heavy-dark possible**: the minimum dark-companion mass that explains the catalogue signal
  over 1-10 yr is >= 1.4 Msun (heavier than any white dwarf) and <= 50 Msun. For RUWE the signal
  is the excess noise (``forward.kappa_table`` on real sampling); the minimum over 1-10 yr is
  used. For ACC it is the acceleration g: a circular orbit of period P with that acceleration
  has a0 = g P^2 / (4 pi^2), so the implied mass *rises* with P and the useful number is the
  mass at the longest period an orbit fit on ~5 yr of data can still pin down, P = 10 yr
  (``m2_acc_10yr``): if even that is below 1.4 Msun, a heavy companion needs P > 10 yr.
  Stars whose minimum mass also exceeds their own m1 cannot be explained by a normal
  main-sequence companion at all ("class III"-like, the strongest ranking).

m1 comes from absolute G on Mamajek's dwarf sequence, so giants get wrong masses; stars with
M_G < 2.5 and BP-RP > 0.9 (likely giants) are counted separately and left out of the ranked
sets. No extinction correction (makes stars look fainter, so m1 too low).

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/epoch_search/preselect.py fetch-acc
    ... preselect.py fetch-gs --n 40
    ... preselect.py count
    ... preselect.py reasons
"""

from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from bucket import _LOCK, BYTES, HOST, HttpFile, file_index
from common import DR4

OUT = DR4 / "epoch_probe"
ACC_COLS = ["source_id", "solution_type", "significance", "parallax", "parallax_error",
            "ref_flux_g", "ruwe", "astrometric_excess_noise", "acceleration_ra",
            "acceleration_ra_error", "acceleration_dec", "acceleration_dec_error",
            "derivative_acceleration_ra", "derivative_acceleration_dec",
            "astrometric_n_good_obs_al", "flags"]  # fmt: skip
GS_COLS = ["source_id", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "ruwe",
           "astrometric_excess_noise", "astrometric_gof_al", "astrometric_n_good_obs_al",
           "visibility_periods_used", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude"]  # fmt: skip
G_ZP = 25.6874  # DR3 G zero point (mag for 1 e-/s); used to turn ref_flux_g into G (approx.)
SPAN_YR = 4.6  # median data span of the DR4 epoch files read (data_reality.py)


def read_projected(key, size, cols):
    """Projected columns over Range requests (one request per column chunk: good for big files)."""
    pf = pq.ParquetFile(HttpFile(f"{HOST}/{key}", size))
    names = pf.schema_arrow.names
    return pf.read(columns=[c for c in cols if c in names]).to_pandas()


def read_whole(key, size, cols):
    """Whole small file in one GET, then project (the acceleration files are ~0.7 MB each, where
    one request per column chunk costs far more in round trips than in bytes)."""
    import io

    from bucket import SESSION

    for attempt in range(4):
        try:
            r = SESSION.get(f"{HOST}/{key}", timeout=120)
            r.raise_for_status()
            break
        except Exception:
            if attempt == 3:
                raise
            time.sleep(5 * (attempt + 1))
    with _LOCK:
        BYTES["n"] += len(r.content)
    pf = pq.ParquetFile(io.BytesIO(r.content))
    names = pf.schema_arrow.names
    return pf.read(columns=[c for c in cols if c in names]).to_pandas()


def fetch_acc():
    t0, b0 = time.time(), BYTES["n"]
    parts = []
    for prod in (
        "Non-single_stars/NssAccelerationAstro",
        "Non-single_stars/NssAccelerationAstroSupp",
    ):
        idx = file_index(prod)
        with ThreadPoolExecutor(6) as ex:
            parts += list(ex.map(lambda kv: read_whole(kv[0], kv[1], ACC_COLS),
                                 zip(idx.key, idx["size"], strict=True)))  # fmt: skip
        print(prod, len(idx), "files", flush=True)
    d = pd.concat(parts, ignore_index=True)
    d.to_parquet(OUT / "acc.parquet", index=False)
    meta = {"rows": len(d), "bytes": BYTES["n"] - b0, "seconds": time.time() - t0,
            "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}  # fmt: skip
    (OUT / "acc.json").write_text(json.dumps(meta))
    print(meta)


def fetch_gs(n: int, seed: int = 20261204):
    idx = file_index("GaiaSource")
    rng = np.random.default_rng(seed)
    pick = idx.iloc[np.sort(rng.choice(len(idx), n, replace=False))]
    d = OUT / "gs_sample"
    d.mkdir(parents=True, exist_ok=True)
    t0, b0 = time.time(), BYTES["n"]

    def one(kv):
        key, size = kv
        f = d / (Path(key).stem + ".parquet")
        if not f.exists():
            read_projected(key, size, GS_COLS).to_parquet(f, index=False)
        return {"key": key, "size": int(size), "file": f.name}

    with ThreadPoolExecutor(6) as ex:
        files = list(ex.map(one, zip(pick.key, pick["size"], strict=True)))
    meta = {"files": files, "n_files_total": len(idx), "bytes_total": int(idx["size"].sum()),
            "bytes_fetched": BYTES["n"] - b0, "seconds": time.time() - t0,
            "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}  # fmt: skip
    (OUT / "gs_sample.json").write_text(json.dumps(meta))
    print({k: v for k, v in meta.items() if k != "files"})


def nss_orbit_ids() -> np.ndarray:
    ns = DR4 / "ns_search"
    ids = [pd.read_parquet(ns / f, columns=["source_id"]).source_id.to_numpy()
           for f in ("NssTwoBodyOrbit.parquet", "NssTwoBodyOrbitSupp.parquet")]  # fmt: skip
    return np.unique(np.concatenate(ids))


def physical_columns(d: pd.DataFrame, g: np.ndarray, bp_rp=None) -> pd.DataFrame:
    """m1, likely-giant flag, measurability and the a0 of a 3 Msun dark companion at 1 yr."""
    from forward import a0_dark, m1_from_abs_g

    plx = d.parallax.to_numpy()
    absg = g + 5 * np.log10(np.clip(plx, 1e-6, None) / 100)
    m1 = m1_from_abs_g(absg)
    giant = (
        (absg < 2.5) & (np.asarray(bp_rp) > 0.9) if bp_rp is not None else np.zeros(len(d), bool)
    )
    a0_3 = a0_dark(m1, 3.0, 1.0, plx)
    meas = (plx > 0) & (a0_3 >= 10 * d.parallax_error.to_numpy())
    return d.assign(G=g, abs_g=absg, m1=m1, likely_giant=giant, a0_3msun_1yr=a0_3,
                    measurable=meas)  # fmt: skip


def in_dr4_nss_input(d: pd.DataFrame) -> np.ndarray:
    """Emulates DR4's astrometric-binary input lists (DR4 documentation, section 11.2, "Properties
    of the input list") from gaia_source columns. Not emulated: astrometric_params = 95 (column
    not fetched), the AGIS acceleration list (needs AGIS acceleration significances) and the
    40,692 added black-hole candidates; so this slightly *under*-counts what DR4 processed."""
    g, plx, e = d.phot_g_mean_mag, d.parallax, d.parallax_error
    vp = d.visibility_periods_used
    maglim = (g < 16.5) & (d.astrometric_gof_al > 0) & (plx > 0.1) & (vp > 12)
    distlim = (plx + 2 * e > 2) & (plx > 3 * e) & (vp > 12)
    special = ((d.ruwe > 1.15) & (g > 16.5) & (g < 19) & (plx + 2 * e < 2)
               & (d.ipd_gof_harmonic_amplitude < 0.2) & (d.ipd_frac_multi_peak <= 1))  # fmt: skip
    return np.asarray(maglim | distlim | special, bool)


def scaled(per_file: dict, files: pd.DataFrame, bytes_total: int, n_boot: int = 1000) -> dict:
    """Sky estimate (ratio estimator by bytes) and 16/84th percentiles from a bootstrap over files
    of per-file count dicts."""
    per = pd.DataFrame(per_file).T.reindex(files.file).fillna(0).astype(float)  # int64 overflows
    sizes = files.set_index("file")["size"].reindex(per.index).to_numpy()
    est = per.sum(0) * bytes_total / sizes.sum()
    rng = np.random.default_rng(1)
    boots = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(per), len(per))
        boots.append(per.iloc[pick].sum(0) * bytes_total / sizes[pick].sum())
    b = pd.DataFrame(boots)
    return {c: {"estimate": float(est[c]), "p16": float(b[c].quantile(0.16)),
                "p84": float(b[c].quantile(0.84)), "in_sample": int(per[c].sum())}
            for c in per.columns}  # fmt: skip


def count():
    import forward as fw
    from bench import concat, load_packed_files

    res = {}
    orb = nss_orbit_ids()
    res["nss_orbit_sources"] = len(orb)
    acc = pd.read_parquet(OUT / "acc.parquet")
    res["acc_rows"] = len(acc)
    res["acc_by_type"] = acc.solution_type.value_counts().to_dict()
    res["acc_with_ref_flux_g"] = int(acc.ref_flux_g.notna().sum())
    acc = acc.drop_duplicates("source_id")
    acc = acc[~np.isin(acc.source_id, orb)]
    res["acc_without_orbit"] = len(acc)
    res["acc_significance_p16_50_84"] = np.nanpercentile(acc.significance, [16, 50, 84]).tolist()
    meta = json.loads((OUT / "gs_sample.json").read_text())
    kt = fw.kappa_table(concat(load_packed_files()), [1, 1.5, 2, 3, 4.6, 7, 10], n_draw=300)
    res["kappa"] = {f"{p:g} yr": [float(a), float(b), float(c)] for p, a, b, c in
                    zip(kt["period_yr"], kt["q16"], kt["q50"], kt["q84"], strict=True)}  # fmt: skip
    acc_cols = ["source_id", "acceleration_ra", "acceleration_dec", "significance"]
    per_acc, per_ru, per_ru_new, per_all, ru_frames, acc_frames = {}, {}, {}, {}, [], []
    for f in meta["files"]:
        d = pd.read_parquet(OUT / "gs_sample" / f["file"])
        fn = f["file"]
        per_all[fn] = {"rows": len(d), "nan_ruwe": int(d.ruwe.isna().sum()),
                       "G<16": int((d.phot_g_mean_mag < 16).sum()),
                       "in_dr4_nss_input": int(in_dr4_nss_input(d).sum())}  # fmt: skip
        # ---- ACC: acceleration solutions in this file, with gaia_source G / colour
        a = d.merge(
            acc[acc_cols + ["parallax", "parallax_error"]].rename(
                columns={"parallax": "plx_acc", "parallax_error": "plx_err_acc"}
            ),
            on="source_id",
        )
        a = a.assign(parallax=a.plx_acc, parallax_error=a.plx_err_acc)
        a = physical_columns(a, a.phot_g_mean_mag.to_numpy(), a.bp_rp.to_numpy())
        gtot = np.hypot(a.acceleration_ra, a.acceleration_dec)
        a["m2_min_acc"] = fw.m2_from_acceleration(gtot, a.parallax, a.m1, SPAN_YR)
        a["m2_acc_10yr"] = fw.m2_from_acceleration(gtot, a.parallax, a.m1, 10.0)
        a["file"] = fn
        acc_frames.append(a)
        per_acc[fn] = summarise(a, "m2_acc_10yr")
        # ---- RUWE > 1.4, no NSS solution of any astrometric kind
        d = d[~np.isin(d.source_id, orb) & ~np.isin(d.source_id, acc.source_id)]
        sel = d[(d.ruwe > 1.4) & (d.parallax > 0)].copy()
        sel = physical_columns(sel, sel.phot_g_mean_mag.to_numpy(), sel.bp_rp.to_numpy())
        eps = sel.astrometric_excess_noise.to_numpy()
        m2p = np.stack([fw.m2_from_excess_noise(eps, sel.parallax, sel.m1, p, k)
                        for p, k in zip(kt["period_yr"], kt["q50"], strict=True)])  # fmt: skip
        sel["m2_min_aen"] = np.nanmin(m2p, 0)
        sel["in_dr4_nss_input"] = in_dr4_nss_input(sel)
        sel["file"] = fn
        ru_frames.append(sel)
        per_ru[fn] = summarise(sel, "m2_min_aen")
        per_ru_new[fn] = summarise(sel[~sel.in_dr4_nss_input], "m2_min_aen")
    files = pd.DataFrame(meta["files"])
    bt = meta["bytes_total"]
    res["gs_files_sampled"] = len(files)
    res["gs_scale_to_sky"] = bt / files["size"].sum()
    res["gs_all"] = scaled(per_all, files, bt)
    res["acc_sets_sky"] = scaled(per_acc, files, bt)
    res["ruwe_sets_sky"] = scaled(per_ru, files, bt)
    res["ruwe_not_in_dr4_nss_input_sky"] = scaled(per_ru_new, files, bt)
    pd.concat(ru_frames, ignore_index=True).to_parquet(
        OUT / "ruwe_sample_ranked.parquet", index=False
    )
    pd.concat(acc_frames, ignore_index=True).to_parquet(
        OUT / "acc_sample_ranked.parquet", index=False
    )
    (OUT / "preselect_counts.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


def summarise(d: pd.DataFrame, mcol: str) -> dict:
    """Counts for the nested restrictions, split at G = 16 (bulk golden sample vs DataLink)."""
    out = {}
    m2 = d[mcol]
    base = ~d.likely_giant
    for gname, gm in (("G<16", d.G < 16), ("16<=G<19", (d.G >= 16) & (d.G < 19)),
                      ("G>=19", d.G >= 19)):  # fmt: skip
        out[f"{gname}: all"] = int(gm.sum())
        out[f"{gname}: likely giants"] = int((gm & d.likely_giant).sum())
        s1 = gm & base & d.measurable
        out[f"{gname}: measurable"] = int(s1.sum())
        s2 = s1 & (m2 >= 1.4) & (m2 <= 50)
        out[f"{gname}: measurable, heavy-dark possible"] = int(s2.sum())
        s3 = s2 & (m2 > d.m1)
        out[f"{gname}: ... and m2_min > m1"] = int(s3.sum())
        s4 = s2 & (m2 >= 3)
        out[f"{gname}: ... and m2_min >= 3"] = int(s4.sum())
    return out


def reasons():
    """Why the faint heavy-dark-possible RUWE stars were not in DR4's input lists (first failing
    criterion of the 'special' list, in its published order), from ``ruwe_sample_ranked``."""
    d = pd.read_parquet(OUT / "ruwe_sample_ranked.parquet")
    m2 = d.m2_min_aen
    sel = (~d.in_dr4_nss_input & ~d.likely_giant & d.measurable & (m2 >= 1.4) & (m2 <= 50)
           & (d.G >= 16) & (d.G < 19))  # fmt: skip
    d = d[sel]
    tests = [("G <= 16.5", d.G <= 16.5),
             ("parallax + 2 sigma >= 2 mas (nearby, but not in the distance list)",
              d.parallax + 2 * d.parallax_error >= 2),
             ("ipd_gof_harmonic_amplitude >= 0.2", ~(d.ipd_gof_harmonic_amplitude < 0.2)),
             ("ipd_frac_multi_peak > 1", ~(d.ipd_frac_multi_peak <= 1))]  # fmt: skip
    left = np.ones(len(d), bool)
    out = {"n_sample": len(d)}
    for name, t in tests:
        t = np.asarray(t, bool)
        out[f"first failing: {name}"] = int((left & t).sum())
        out[f"any: {name}"] = int(t.sum())
        left &= ~t
    out["none of these (other criterion)"] = int(left.sum())
    out["m2_min >= 3"] = int((d.m2_min_aen >= 3).sum())
    print(json.dumps(out, indent=1))
    (OUT / "not_in_input_reasons.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "fetch-acc":
        fetch_acc()
    elif cmd == "fetch-gs":
        fetch_gs(int(sys.argv[sys.argv.index("--n") + 1]) if "--n" in sys.argv else 40)
    elif cmd == "count":
        count()
    elif cmd == "reasons":
        reasons()
