"""Is the companion really dark?" helpers: a mean dwarf sequence and a crude UV photosphere.

* ``dwarfs()``: Mamajek's mean dwarf table (Pecaut & Mamajek 2013, version 2022.04.16; downloaded
  to ``<data>/gaia_dr4/evidence/mamajek/``): mass, Teff, M_G, BP-RP, G-Ks per spectral type.
* ``ms_light_fraction``: what share of the system's G-band light a normal (main-sequence) star of
  a given mass would supply. Above 1 the companion cannot be such a star (it would outshine the
  whole system); a pair of stars of half the mass is the usual next escape route and is checked too.
* ``bb_nuv_minus_g``: NUV(AB) - G for a blackbody. Real cool stars are *fainter* in the UV than a
  blackbody (line blanketing), so a star seen brighter than this has a genuine UV excess; real hot
  stars are a little brighter than a blackbody, so a predicted hot companion is, if anything,
  brighter than this says (the test is conservative both ways).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from common import CACHE

MAMAJEK = CACHE / "mamajek" / "EEM_dwarf_UBVIJHK_colors_Teff.txt"
HC_K = 14387.77  # um K
LAM_NUV, LAM_G = 0.2316, 0.60  # um (GALEX NUV, Gaia G effective for a mid-temperature star)
A_NUV_PER_A_G = 3.4  # Cardelli R_V=3.1 at 2316 A (~2.8 A_V) over A_G ~ 0.82 A_V
A_K_PER_A_G = 0.14
G_AB_MINUS_VEGA = 0.1
GALEX_AIS_NUV_LIMIT = 20.5  # typical GUVcat AIS depth (Bianchi et al. 2017)


def dwarfs() -> pd.DataFrame:
    rows, cols = [], None
    for line in MAMAJEK.read_text().splitlines():
        if line.startswith("#SpT"):
            if cols is not None:
                break  # second header marks the end of the table
            cols = line[1:].split()
            continue
        if cols is None or not line.strip() or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < len(cols):
            continue
        rows.append(parts[: len(cols)])
    d = pd.DataFrame(rows, columns=cols).loc[:, lambda x: ~x.columns.duplicated()]
    for c in d.columns:
        if c != "SpT":
            d[c] = pd.to_numeric(d[c].str.rstrip(":"), errors="coerce")
    d["MG"] = d["M_G"].fillna(d["Mv"] + d["G-V"].fillna(0.0))
    d["G-Ks"] = d["G-V"] + d["V-Ks"]  # G - Ks = (G - V) + (V - Ks)
    return d


_D = None


def _d():
    global _D
    if _D is None:
        _D = dwarfs()
    return _D


def ms_by_mass(m: float) -> dict:
    """Mean dwarf of mass m (Msun): M_G and Teff (interpolated in log mass)."""
    d = _d().dropna(subset=["Msun", "MG", "Teff"]).sort_values("Msun")
    lm = np.log10(d.Msun.to_numpy())
    if not np.isfinite(m) or m <= 0:
        return {"MG": np.nan, "Teff": np.nan}
    x = np.log10(m)
    return {"MG": float(np.interp(x, lm, d.MG.to_numpy())),
            "Teff": float(10 ** np.interp(x, lm, np.log10(d.Teff.to_numpy())))}  # fmt: skip


def ms_by_colour(bp_rp: float) -> dict:
    """Mean dwarf at this BP-RP: M_G, G-Ks, Teff, mass."""
    d = _d().dropna(subset=["Bp-Rp", "MG"]).sort_values("Bp-Rp")
    if not np.isfinite(bp_rp):
        return {"MG": np.nan, "G-Ks": np.nan, "Teff": np.nan, "Msun": np.nan}
    out = {}
    for c in ("MG", "G-Ks", "Teff", "Msun"):
        dd = d.dropna(subset=[c])
        out[c] = float(np.interp(bp_rp, dd["Bp-Rp"].to_numpy(), dd[c].to_numpy()))
    return out


def ms_light_fraction(m2: float, abs_g_system: float, n_stars: int = 1) -> float:
    """Share of the system's G light that n equal dwarfs of total mass m2 would give."""
    one = ms_by_mass(m2 / n_stars)["MG"]
    return float(n_stars * 10 ** (-0.4 * (one - abs_g_system)))


def bb_nuv_minus_g(teff: float) -> float:
    """NUV(AB) - G(Vega) of a blackbody of this temperature."""
    if not np.isfinite(teff) or teff <= 0:
        return np.nan

    def fnu(lam):
        return lam**-3 / np.expm1(HC_K / (lam * teff))

    return float(-2.5 * np.log10(fnu(LAM_NUV) / fnu(LAM_G)) + G_AB_MINUS_VEGA)
