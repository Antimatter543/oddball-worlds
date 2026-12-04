"""Figures for docs/spikes/gaia_bh_beyond.md (called from ``assess.py``).

* ``gaia_bh_beyond_rv.png``: Gaia epoch RVs of the start-set survivors of stages 1-3 folded on
  their published SB1 orbits, with the published RV curve and any ground-survey RVs (offset to
  the Gaia zero point), ordered by stage-4 verdict; one known-good control for comparison.
* ``gaia_bh_beyond_lc.png``: Gaia G (and ZTF) folded on the orbit for the same sources, with the
  smallest ellipsoidal signal the orbit allows.
* ``gaia_bh_beyond_joint.png``: the light-centre-to-RV orbit size ratio R from the joint fit,
  start set against controls.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import bcommon  # noqa: F401  (import path)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from bcommon import IMG, bey
from common import T_PERI_ORIGIN_GAIA

ORDER = {"A": 0, "B": 1, "C": 2, "rejected": 3}


def _orbit(f, sid):
    r = f[f.source_id == sid].iloc[0]
    return r, r.t_periastron + T_PERI_ORIGIN_GAIA


def rv_panel(ax, f, sid, title, ext=None):
    import sb1_epochs as S

    r, tp = _orbit(f, sid)
    e = S.epochs_for(sid)
    if len(e):
        e = e[e.rv_validity_flag.fillna(False).astype(bool) & e.radial_velocity.notna()]
        ph = ((e.obs_time_rv - tp) / r.period) % 1
        ax.errorbar(ph, e.radial_velocity, np.hypot(e.radial_velocity_error, 0.5), fmt="o", ms=3,
                    color="#2a6fb0", ecolor="#9cbbd8", lw=0.8, label="Gaia epoch RV")  # fmt: skip
    g = np.linspace(0, 1, 400)
    mod = S.rv_model(tp + g * r.period, r.period, tp, r.eccentricity, r.arg_periastron,
                     r.semi_amplitude_primary, r.center_of_mass_velocity)  # fmt: skip
    ax.plot(g, mod, color="#c0392b", lw=1.2, label="published SB1 orbit")
    if ext is not None and len(ext):
        x = ext[ext.source_id == sid]
        if len(x):
            ph = ((x.t - tp) / r.period) % 1
            ax.errorbar(ph, x.rv, x.err, fmt="s", ms=4, color="#27ae60", label="survey RV")
    ax.set_title(title, fontsize=7.5)
    ax.set_xlim(0, 1)
    ax.tick_params(labelsize=7)


def lc_panel(ax, f, sid, title, pred_mag):
    import series

    r, tp = _orbit(f, sid)
    got = False
    for s, c in [(s, "#2a6fb0") for s in series.gaia(sid) if s.band == "G"] + \
            [(s, "#8e44ad") for s in series.ztf(sid) if s.band in ("zg", "zr")]:  # fmt: skip
        ph = ((s.t - (tp + 2455197.5 - 2457000.0)) / r.period) % 1  # BTJD vs Gaia time
        ax.plot(ph, s.y - np.nanmedian(s.y), ".", ms=2, color=c, alpha=0.6,
                label=f"{s.survey} {s.band}")  # fmt: skip
        got = True
    if np.isfinite(pred_mag):
        g = np.linspace(0, 1, 300)
        ax.plot(g, -pred_mag * np.cos(4 * np.pi * g), color="#c0392b", lw=1.2,
                label="min. ellipsoidal")  # fmt: skip
    if got:
        ax.invert_yaxis()
    ax.set_title(title, fontsize=7.5)
    ax.tick_params(labelsize=7)


def make(out: pd.DataFrame, ext: pd.DataFrame | None = None):
    from assess import predicted_ellipsoidal

    IMG.mkdir(parents=True, exist_ok=True)
    f = pd.read_parquet(bey("funnel.parquet"))
    st = out[(out.set == "start") & (out.kind == "sb1")].copy()
    st["o"] = st.stage4_verdict.map(ORDER)
    st = st.sort_values(["o", "K_sig"], ascending=[True, False]).head(8)
    ctl = out[(out.set == "control") & (out.kind == "sb1") & (out.grade == 1)]
    pick = list(st.source_id) + list(ctl.source_id[:1])
    n = len(pick)
    if n:
        cols = 3
        rows = int(np.ceil(n / cols))
        fig, axs = plt.subplots(rows, cols, figsize=(10, 2.6 * rows), squeeze=False)
        for ax, sid in zip(axs.flat, pick, strict=False):
            o = out[out.source_id == sid].iloc[0]
            lab = o.label if isinstance(o.label, str) else str(sid)
            rv_panel(ax, f, sid, f"{lab}  P={o.period_d:.2f} d  K={o.K_kms:.0f}  "
                                 f"[{o.stage4_verdict}]", ext)  # fmt: skip
        for ax in list(axs.flat)[n:]:
            ax.axis("off")
        axs[0, 0].legend(fontsize=6)
        fig.supxlabel("orbital phase (from periastron)", fontsize=8)
        fig.supylabel("RV (km/s)", fontsize=8)
        fig.tight_layout()
        fig.savefig(IMG / "gaia_bh_beyond_rv.png", dpi=130)
        plt.close(fig)
        pick_lc = list(st.source_id)[:6]
        fig, axs = plt.subplots(int(np.ceil(len(pick_lc) / 3)), 3,
                                figsize=(10, 2.6 * int(np.ceil(len(pick_lc) / 3))), squeeze=False)  # fmt: skip
        for ax, sid in zip(axs.flat, pick_lc, strict=False):
            o = out[out.source_id == sid].iloc[0]
            row = f[f.source_id == sid].merge(out[["source_id", "teff"]], on="source_id",
                                              suffixes=("_x", ""))  # fmt: skip
            pred = predicted_ellipsoidal(next(row.itertuples())) if len(row) else np.nan
            lc_panel(ax, f, sid, f"{sid}  P={o.period_d:.2f} d  [{o.light_curve_status}]", pred)
        for ax in list(axs.flat)[len(pick_lc):]:
            ax.axis("off")
        axs[0, 0].legend(fontsize=6)
        fig.supxlabel("orbital phase", fontsize=8)
        fig.supylabel("mag - median", fontsize=8)
        fig.tight_layout()
        fig.savefig(IMG / "gaia_bh_beyond_lc.png", dpi=130)
        plt.close(fig)
    if bey("joint.parquet").exists():
        j = pd.read_parquet(bey("joint.parquet"))
        j = j[j.status == "ok"].merge(out[["source_id", "set", "grade"]], on="source_id")
        fig, ax = plt.subplots(figsize=(6.5, 3.6))
        for name, sel, c, mk in (("start set (SB1)", j.set == "start", "#c0392b", "o"),
                                 ("control grade 1", (j.set == "control") & (j.grade == 1), "#27ae60", "s"),
                                 ("control grade 2-3", (j.set == "control") & (j.grade > 1), "#7f8c8d", "^")):  # fmt: skip
            x = j[sel]
            ax.errorbar(x.ast_orbit_dchi2.clip(lower=1), x.ratio_p50,
                        yerr=[x.ratio_p50 - x.ratio_p16, x.ratio_p84 - x.ratio_p50], fmt=mk,
                        color=c, label=name, ms=5)  # fmt: skip
        ax.axhspan(0.7, 1.4, color="#27ae60", alpha=0.12, label="dark companion (0.7-1.4)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("astrometric orbit: chi2 improvement over a single star", fontsize=8)
        ax.set_ylabel("R = RV orbit size / light-centre orbit size", fontsize=8)
        ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(IMG / "gaia_bh_beyond_joint.png", dpi=130)
        plt.close(fig)
