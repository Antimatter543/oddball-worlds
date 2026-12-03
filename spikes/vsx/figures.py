"""Figures for the VSX package: the phase plot (supporting file 1) and the contamination evidence
(supporting file 2). Plain matplotlib Figure objects (no pyplot state), PNG, white background,
magnitudes brighter at the top as VSX asks, phase shown from -0.25 to 1.25."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

ROOT = Path(__file__).resolve().parents[2]
IMG = ROOT / "docs" / "img"
BLUE, ORANGE, AQUA, GREEN, INK, MUTED, GRID = ("#257de0", "#f47230", "#00b894", "#008a17",
                                               "#1f1f1f", "#8a8a8a", "#e6e6e6")  # fmt: skip


def _ph(t, tc, P):
    return ((np.asarray(t) - tc) / P + 0.25) % 1.0 - 0.25


def _extend(ph, *ys):
    """Repeat points so the axis runs -0.25 .. 1.25 (VSX: secondary eclipse in the middle)."""
    m = ph < 0.25
    out = [np.concatenate([ph, ph[m] + 1.0])]
    for y in ys:
        out.append(np.concatenate([y, y[m]]))
    return out


def _style(ax, ylabel):
    ax.set_xlim(-0.25, 1.25)
    ax.invert_yaxis()
    ax.set_ylabel(ylabel, color=INK)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=INK, labelsize=8)


def binned(ph, y, nb=400):
    k = np.floor((ph + 0.25) * nb).astype(int)
    u = np.unique(k)
    c = np.array([np.median(ph[k == j]) for j in u])
    v = np.array([np.median(y[k == j]) for j in u])
    n = np.array([(k == j).sum() for j in u])
    return c[n >= 5], v[n >= 5]


def _dmag(rel):
    return -2.5 * np.log10(np.clip(1.0 + np.asarray(rel), 1e-3, None))


def phase_plot(tic, res, d, surveys, path=None):
    """Supporting file 1. Row 1: full orbit in the TESS band (TESS-SPOC = crowding-corrected, QLP =
    not corrected, so shallower). Row 2: zooms on both eclipses (TESS-SPOC 10-min/200-s points and
    ZTF r). Rows 3+: Gaia G and ZTF r/g on the same ephemeris (resolved photometry)."""
    P, tc = res["period"], res["epoch_bjd_tdb"] - 2457000.0
    ph2 = res["ph2"]
    extra = [k for k in ("gaia_G", "ztf_zr", "ztf_zg") if k in surveys]
    col_of = {"gaia_G": ORANGE, "ztf_zr": AQUA, "ztf_zg": GREEN}
    nrow = 2 + len(extra)
    fig = Figure(figsize=(8.0, 4.6 + 1.45 * len(extra)), dpi=100)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(nrow, 2, height_ratios=[2.0, 1.6] + [1.0] * len(extra),
                          hspace=0.42, wspace=0.18, left=0.1, right=0.98, top=0.9, bottom=0.06)  # fmt: skip
    ph = _ph(d.time, tc, P)
    dm = _dmag(d.r.to_numpy())
    spoc = (d["product"] == "TESS-SPOC").to_numpy() & (d.expo.to_numpy() < 700 / 86400)
    qlp = (d["product"] == "QLP").to_numpy()
    ax = fig.add_subplot(gs[0, :])
    for m, col, lab, z in ((qlp, "#9a9a9a", "QLP 200-s, S58-S86 (no crowding correction)", 2),
                           (spoc, BLUE, "TESS-SPOC 10-min/200-s, S53+S73 (crowding-corrected)", 3)):  # fmt: skip
        bc, bv = binned(ph[m], dm[m], nb=500)
        bc, bv = _extend(bc, bv)
        o = np.argsort(bc)
        ax.plot(bc[o], bv[o], "o", ms=2.4, color=col, label=lab, zorder=z)
    _style(ax, "Δ mag, TESS band")
    ax.set_ylim(0.72, -0.06)  # after _style: brighter at the top
    ax.legend(loc="lower center", bbox_to_anchor=(0.667, 0.04), fontsize=6.5, frameon=False)
    ax.text(0.667, 0.42, "TESS depths are diluted by\nunresolved neighbours (file 2)",
            transform=ax.transAxes, ha="center", fontsize=6.5, color=MUTED)  # fmt: skip
    ax.set_title(f"TIC {tic} = LP 13-133   type EA   P = {P:.7f} d   "
                 f"Epoch (min I) HJD {res['epoch_hjd_utc']:.5f}  (BJD$_{{TDB}}$ {res['epoch_bjd_tdb']:.5f})\n"
                 f"TESS: 12 sectors 2019-2025, {len(res['timings'])} eclipses timed; points are medians in phase bins of 0.002",
                 fontsize=8.5, color=INK, loc="left")  # fmt: skip
    # zooms
    for k, (off, name) in enumerate(
        ((0.0, "primary eclipse (phase 0)"), (ph2, f"secondary eclipse (phase {ph2:.4f})"))
    ):
        ax = fig.add_subplot(gs[1, k])
        dtm = (((d.time.to_numpy() - tc) / P - off + 0.5) % 1 - 0.5) * P * 1440
        m = spoc & (np.abs(dtm) < 150)
        ax.plot(
            dtm[m], dm[m], ".", ms=2, color="#9dc8f7", rasterized=True, label="TESS-SPOC points"
        )
        bc, bv = binned(dtm[m] / 300.0, dm[m], nb=120)
        ax.plot(bc * 300.0, bv, "-", lw=2, color=BLUE, label="TESS-SPOC median")
        if "ztf_zr" in surveys:
            z = surveys["ztf_zr"]
            zt = (((z["df"].time.to_numpy() - tc) / P - off + 0.5) % 1 - 0.5) * P * 1440
            mm = np.abs(zt) < 150
            ax.plot(zt[mm], _dmag(z["y"][mm]), "o", ms=4, color=AQUA, mec="white", mew=0.5,
                    label="ZTF r (resolved)")  # fmt: skip
        ax.set_xlim(-150, 150)
        ax.set_ylim(0.85, -0.08)
        ax.grid(True, color=GRID, lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(labelsize=7, colors=INK)
        ax.set_xlabel(f"minutes from mid-{name.split()[0]}", fontsize=8, color=INK)
        ax.set_title(name, fontsize=8, color=INK, loc="left")
        if k == 0:
            ax.set_ylabel("Δ mag", fontsize=8, color=INK)
            ax.legend(fontsize=6.5, loc="lower left", frameon=False)
    for i, key in enumerate(extra):
        ax = fig.add_subplot(gs[2 + i, :])
        s = surveys[key]
        df = s["df"]
        dmag = _dmag(s["y"])
        em = 1.0857 * s["sig"]
        p2, y2, e2 = _extend(_ph(df.time, tc, P), dmag, em)
        col = col_of[key]
        ax.errorbar(p2, y2, yerr=e2, fmt="o", ms=3, color=col, ecolor=col, elinewidth=0.6,
                    alpha=0.85, mec="white", mew=0.4)  # fmt: skip
        lab = {"gaia_G": "Gaia G", "ztf_zr": "ZTF r", "ztf_zg": "ZTF g"}[key]
        src = {"gaia_G": f"Gaia DR4 epoch photometry, {s['n']} transits 2014-2019 (resolution 0.7\")",
               "ztf_zr": f"ZTF, catflags 0, {s['n']} points 2018-2025 (resolution ~2\")",
               "ztf_zg": f"ZTF, catflags 0, {s['n']} points 2018-2025 (resolution ~2\")"}[key]  # fmt: skip
        _style(ax, f"Δ mag, {lab}")
        ax.set_ylim(0.9, -0.12)
        ax.text(0.01, 0.06, src, transform=ax.transAxes, fontsize=7, color=MUTED, va="bottom")
    ax.set_xlabel("Phase (primary minimum at 0)", fontsize=8, color=INK)
    path = Path(path) if path else IMG / f"vsx_tic{tic}_phase.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=100, facecolor="white")
    print("wrote", path, path.stat().st_size // 1024, "kB")
    return path


def contamination_plot(tic, res, per, star, nb, others, an, path=None):
    """Four panels: TESS out-of-eclipse image and difference image (one sector) with Gaia sources,
    centroid shift per sector against the two hypotheses, and the eclipse on the resolved target
    in ZTF."""
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import analyse as A

    fig = Figure(figsize=(10.0, 8.2), dpi=100)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(
        2, 2, hspace=0.38, wspace=0.28, left=0.07, right=0.98, top=0.9, bottom=0.07
    )
    show = max(per, key=lambda r: r["diff_peak_snr"])
    from oddball.gallery.pixels import wcs_of  # noqa: F401  (positions come from analyse_sector)

    pos = show["_pos"]
    ty, tx = pos["target"][:2]
    ny_, nx_ = pos["nb"][:2]
    lo = lambda v: int(round(v))  # noqa: RUF046
    r0, c0 = lo(ty), lo(tx)
    sl = (slice(r0 - 4, r0 + 5), slice(c0 - 4, c0 + 5))
    ext = (c0 - 4.5, c0 + 4.5, r0 - 4.5, r0 + 4.5)
    for k, (img, title, cmap) in enumerate(((show["_direct"], "TESS image out of eclipse", "Greys"),
                                            (show["_diff"] / show["_noise"],
                                             "Difference: out of eclipse - in eclipse (S/N)", "Blues"))):  # fmt: skip
        ax = fig.add_subplot(gs[0, k])
        im = img[sl]
        if k == 0:
            v = np.arcsinh(np.clip(im, 0, None) / max(np.nanpercentile(im, 50), 1e-3))
            ax.imshow(v, origin="lower", extent=ext, cmap=cmap)
        else:
            m = ax.imshow(im, origin="lower", extent=ext, cmap=cmap, vmin=0, vmax=np.nanmax(im))
            cb = fig.colorbar(m, ax=ax, fraction=0.046, pad=0.02)
            cb.ax.tick_params(labelsize=7)
            ax.plot(show["_cd"][1], show["_cd"][0], "x", color=ORANGE, ms=9, mew=2,
                    label="difference-image centroid")  # fmt: skip
        ax.plot(
            tx,
            ty,
            "o",
            mfc="none",
            mec="#d62728",
            ms=11,
            mew=1.8,
            label=f"target (G {star['g']:.2f})",
        )
        ax.plot(nx_, ny_, "s", mfc="none", mec="#7b2fd0", ms=10, mew=1.6,
                label=f"neighbour {nb['sep_t']:.0f}\" (G {nb['g']:.2f}, Gaia DR3 ...{str(int(nb['source_id']))[-6:]})")  # fmt: skip
        ax.set_title(f"{title}\nsector {show['sector']}, {show['n_events']} eclipses stacked",
                     fontsize=8.5, color=INK, loc="left")  # fmt: skip
        ax.set_xlabel('column (21" pixels)', fontsize=8, color=INK)
        ax.set_ylabel("row", fontsize=8, color=INK)
        ax.tick_params(labelsize=7)
        ax.legend(fontsize=6.5, loc="upper right", framealpha=0.85)
    # centroid shifts
    ax = fig.add_subplot(gs[1, 0])
    xs = np.arange(len(per))
    ax.errorbar(xs, [r["shift_diff_minus_direct_along_nb_arcsec"] for r in per],
                yerr=[r["e_shift"] for r in per], fmt="o", color=BLUE, ms=6, capsize=3,
                label="measured")  # fmt: skip
    ax.axhline(
        res["expected_shift_if_target"],
        color="#d62728",
        ls="--",
        lw=1.2,
        label=f'expected if the target eclipses ({res["expected_shift_if_target"]:+.1f}")',
    )
    ax.axhline(
        res["expected_shift_if_neighbour"],
        color="#7b2fd0",
        ls=":",
        lw=1.4,
        label=f'expected if the neighbour did ({res["expected_shift_if_neighbour"]:+.1f}")',
    )
    ax.set_xticks(xs, [f"S{r['sector']}" for r in per])
    ax.set_ylabel('centroid shift towards neighbour (")', fontsize=8, color=INK)
    ax.set_title("Difference-image centroid minus out-of-eclipse centroid,\nprojected on the target-to-neighbour line",
                 fontsize=8.5, color=INK, loc="left")  # fmt: skip
    ax.grid(True, color=GRID, lw=0.6)
    ax.tick_params(labelsize=7)
    ax.legend(fontsize=6.5, loc="center right", framealpha=0.9)
    ax.set_ylim(
        min(res["expected_shift_if_target"], -4) - 3, res["expected_shift_if_neighbour"] + 3
    )
    # resolved photometry: ZTF around the primary and secondary eclipses
    ax = fig.add_subplot(gs[1, 1])
    P, tc, ph2 = an["period"], an["epoch_bjd_tdb"] - 2457000.0, an["ph2"]
    zt = A.ztf_epochs(int(star["source_id"])) or {}
    for band, col, mk in (("zr", AQUA, "o"), ("zg", GREEN, "D")):
        if band not in zt:
            continue
        df = zt[band]
        t = df.time.to_numpy()
        ooe = ~A.in_eclipse(t, P, tc, ph2, hw=0.05)
        f = df.flux.to_numpy() / np.median(df.flux.to_numpy()[ooe])
        for off, sgn in ((0.0, "primary"), (ph2, "secondary")):
            dtm = (((t - tc) / P - off + 0.5) % 1 - 0.5) * P * 1440
            m = np.abs(dtm) < 120
            x = dtm[m] + (0 if off == 0 else 300)
            ax.plot(x, -2.5 * np.log10(np.clip(f[m], 1e-3, None)), mk, color=col, ms=4, mec="white",
                    mew=0.4, label=f"ZTF {band[1]}" if off == 0 else None)  # fmt: skip
    share = nb["rp_share"]
    lim = -2.5 * np.log10(1 - share / (1 + share))
    ax.axhline(
        lim,
        color="#7b2fd0",
        ls=":",
        lw=1.4,
        label=f"deepest dip the neighbour could cause\nin a blended aperture ({lim:.2f} mag)",
    )
    ax.set_xticks([-60, 0, 60, 240, 300, 360], ["-60", "primary", "+60", "-60", "secondary", "+60"])
    ax.invert_yaxis()
    ax.set_xlabel("minutes from mid-eclipse", fontsize=8, color=INK)
    ax.set_ylabel('Δ mag (ZTF, 2" photometry)', fontsize=8, color=INK)
    ax.set_title(
        'Eclipses on the target itself: ZTF 2018-2025\n(2" photometry, the 14" neighbour is excluded)',
        fontsize=8.5,
        color=INK,
        loc="left",
    )
    ax.grid(True, color=GRID, lw=0.6)
    ax.tick_params(labelsize=7)
    ax.legend(fontsize=6.5, loc="lower left", framealpha=0.9)
    fig.suptitle(f"TIC {tic} = LP 13-133: which star eclipses?   Gaia DR3 neighbours within 60\": "
                 f"{len(res['neighbours_60arcsec'])}, together {100 * res['rp_share_within_60arcsec']:.0f}% of the "
                 f"target's RP flux", fontsize=9.5, color=INK, x=0.07, ha="left")  # fmt: skip
    path = Path(path) if path else IMG / f"vsx_tic{tic}_contamination.png"
    fig.savefig(path, dpi=100, facecolor="white")
    print("wrote", path, path.stat().st_size // 1024, "kB")
    return path
