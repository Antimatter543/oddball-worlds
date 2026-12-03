"""Can an unresolved neighbour fake the 101-day wobble? A toy blending model fitted to the epochs.

Gaia reads a faint star (G > 16) through a window about 12 pixels long along the scan
(12 x 59 mas = 0.71") and 12 binned pixels across it (12 x 177 mas = 2.1"). If a second, fainter
source sits close enough to fall inside that window on some scans and outside it on others,
the measured position is pulled towards it by an amount that depends on the scan direction.
Because the scan direction at each visit follows Gaia's scanning law, that pull can look like
periodic motion. This is the main way spurious astrometric orbits arise (DR4 BH paper, Sect.
2.1: "partially resolved sources, which generate a spurious astrometric signal").

Toy model: neighbour at offset s(t) from the star; AL pull = q * s_AL when |s_AL| < 0.354" and
|s_AC| < 1.06", else 0; q = flux ratio / (1 + flux ratio). Two cases:
  * ``background``: an unrelated distant star, fixed on the sky; the M dwarf moves past it at
    53.5 mas/yr, so s(t) = s0 - mu * (t - J2017.5) (parallax shift, <= 5 mas, ignored);
  * ``companion``: a bound wide companion, s(t) = s0.
For every (separation, position angle) on a grid the five single-star parameters and q are
solved by least squares (q kept in [0, 0.5]); the best chi2 is compared with the orbit's.
This is crude (hard window edges, no PSF), so it can rule the simple blend picture in or out,
not every possible blend.

    ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data \
        uv run python -I spikes/gaia_bh/deepdive_099/blend_test.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2] / "src"))

import model as m
import numpy as np

H_AL, H_AC = 0.354, 1.06  # window half-sizes, arcsec (G > 16 windows)
PMRA, PMDEC = 36.820069, 38.816089  # mas/yr, DR4


def pull_design(t_jd, psi, s0_e, s0_n, moving: bool):
    """AL pull per unit q (mas) for a neighbour starting at (s0_e, s0_n) arcsec."""
    tau = (np.asarray(t_jd) - m.T_REF_JD) / m.YR
    se = s0_e - (PMRA * tau / 1000 if moving else 0.0)
    sn = s0_n - (PMDEC * tau / 1000 if moving else 0.0)
    s_al = se * np.sin(psi) + sn * np.cos(psi)
    s_ac = -se * np.cos(psi) + sn * np.sin(psi)
    inside = (np.abs(s_al) < H_AL) & (np.abs(s_ac) < H_AC)
    return np.where(inside, s_al * 1000.0, 0.0)


def best_blend(d, seps, pas, moving):
    t, psi = d.t_jd.to_numpy(), d.psi.to_numpy()
    sig, w = d.sig.to_numpy(), d.w.to_numpy()
    a5 = m.basis_5p(t, psi, d.fw.to_numpy()) / sig[:, None]
    b = w / sig
    q5, *_ = np.linalg.lstsq(a5, b, rcond=None)
    chi5 = float(np.sum((b - a5 @ q5) ** 2))
    # project out the 5-parameter space once: chi2(q) = chi5 - (g.r)^2 / (g.g) for free q
    proj = a5 @ np.linalg.pinv(a5)
    r = b - proj @ b
    best = (np.inf, None)
    for rho in seps:
        for pa in pas:
            g = pull_design(t, psi, rho * np.sin(np.radians(pa)), rho * np.cos(np.radians(pa)),
                            moving) / sig  # fmt: skip
            gp = g - proj @ g
            gg = gp @ gp
            if gg <= 0:
                continue
            q = np.clip((gp @ r) / gg, 0.0, 0.5)
            chi = float(np.sum((r - q * gp) ** 2))
            if chi < best[0]:
                best = (chi, {"sep_arcsec": float(rho), "pa_deg": float(pa), "q": float(q),
                              "n_transits_pulled": int(np.sum(g != 0))})  # fmt: skip
    return chi5, best


def main():
    import analyse as A

    _, _, _, b, _ = A.load()
    seps = np.arange(0.02, 2.5, 0.01)
    pas = np.arange(0, 360, 1.0)
    out = {}
    for name, moving in (("background", True), ("companion", False)):
        chi5, (chi, par) = best_blend(b, seps, pas, moving)
        out[name] = {"chi2_5p": chi5, "chi2_best_blend": chi, **par}
        print(name, out[name], flush=True)
    loc = m.refine(b, 101.18, 0.28, 36.3)
    out["chi2_orbit"] = loc["chi2"]
    A.OUT.mkdir(parents=True, exist_ok=True)
    (A.OUT / "blend_test.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
