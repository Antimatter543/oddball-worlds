"""Pure rules for the catalogue stages of the "beyond the BH table" funnel (tested in
``test_beyond.py``). Every function takes plain numbers or one row and returns numbers, or lists of
(code, text) reasons. A *fail* removes a source; a *doubt* is carried along and lowers its tier.

Plain-language glossary used in the comments:
* **mass function f** (Msun): the one mass combination an orbit measures directly,
  f = m2^3 sin^3 i / (m1 + m2)^2. It is a hard floor: m2 >= f whatever m1 is (m1 -> 0 limit).
  For an RV orbit f = 1.0361e-7 (1 - e^2)^1.5 K^3 P (K in km/s, P in days); for an astrometric
  orbit of the light centre, (a0 / parallax)^3 / P_yr^2 (and that is itself only a lower bound if
  the companion gives light, because the light centre then moves less than the star).
* **Roche lobe**: the largest a star can be in a binary before it spills matter onto its
  companion (Eggleton 1983). A star bigger than its lobe cannot be in the orbit as stated: the
  "orbit" is more likely a pulsation, or the masses are wrong.
* **light test**: would a normal hydrogen-burning (main-sequence) star of the companion's mass,
  or two of half that mass, outshine the whole system? Then the companion cannot be one.
"""

from __future__ import annotations

import bcommon  # noqa: F401  (puts ns_search, deepdive_099 and src on sys.path)
import numpy as np
from select_dark import near_scan_law  # noqa: F401 - re-exported for the funnel

BASELINE_D = 1850.0
DR3_SPAN_D = 1038.0  # Gaia DR3 data span (34 months)  # span of DR4 per-visit data (1739-1854 d in the NS refits)
SHORT_P = 130.0  # below this the NS search found every testable astrometric heavy orbit spurious
FSB1 = 1.0361e-7  # Msun / (km/s)^3 / day
AU_KM = 1.495978707e8
RSUN_AU = 0.00465047
ZAMS_MARGIN = 0.5  # mag: the hypothetical companion is taken this much fainter than Mamajek's
#                    mean dwarf (a zero-age or metal-poor main-sequence star is up to ~0.5 fainter)
# Gaia DR3 vari_classifier_result classes (tokens of ``best_class_name``, split on '|')
PULSATOR_CLASSES = {"CEP", "T2CEP", "RR", "LPV", "OSARG", "BCEP", "SPB", "DSCT", "GDOR", "SXPHE",
                    "ACYG", "RCB", "SDOR", "BE", "GCAS", "WR", "SDB", "CV", "SYST"}  # fmt: skip
ECLIPSE_CLASSES = {"ECL"}
DOUBT_CLASSES = {"ELL", "RS", "SOLAR_LIKE", "YSO", "ACV", "S", "EP"}

# nss_two_body_orbit ``flags`` bits (DR4 data model)
ASTRO_BAD_BITS = (0, 1, 2)  # LARGE_GOF, LARGE_ECCENTRICITY, LARGE_ANGLE
SB1_FAIL_BITS = {12: "refined solution did not converge", 13: "covariance not positive",
                 22: "orbit outside the e-log P envelope", 26: "some transits double-lined",
                 27: "RV signal follows the scan angle", 29: "RV scan-angle harmonic significant"}  # fmt: skip
SB1_DOUBT_BITS = {30: "orbital period also significant in photometry"}


def bits_set(flags, bits) -> list[int]:
    if flags is None or not np.isfinite(float(flags)):
        return []
    f = int(flags)
    return [b for b in bits if f >> b & 1]


# ---------------------------------------------------------------- stage 1: orbit credibility
def astro_credibility(sig, plx, plx_err, period, ecc, flags, near_alias) -> tuple[list, list]:
    """Fails and doubts for an astrometric orbit (Orbital, or the astrometric part of a joint one)."""
    fail, doubt = [], []
    if not np.isfinite(sig) or sig < 8:
        fail.append(("A_sig", f"astrometric significance {sig:.1f} < 8"))
    elif sig < 15:
        doubt.append(("A_sig15", f"astrometric significance {sig:.1f} < 15"))
    if not (np.isfinite(plx) and np.isfinite(plx_err)) or plx / plx_err < 5:
        fail.append(("A_plx", "parallax / error < 5: distance, so mass, not pinned"))
    if b := bits_set(flags, ASTRO_BAD_BITS):
        fail.append(("A_flags", f"orbit-fit flag bits {b} (large GoF / eccentricity / angles)"))
    if np.isfinite(ecc) and ecc >= 0.95:
        fail.append(("A_ecc", f"e = {ecc:.3f} >= 0.95"))
    elif np.isfinite(ecc) and ecc >= 0.9:
        doubt.append(("A_ecc", f"e = {ecc:.3f} >= 0.9"))
    if period < SHORT_P and near_alias:
        fail.append(("A_alias", f"P = {period:.1f} d within 3% of a Gaia scan-law period"))
    elif period < SHORT_P:
        doubt.append(("A_short", f"P = {period:.1f} d < {SHORT_P:.0f} d (spurious-orbit regime)"))
    if period > 1.1 * BASELINE_D:
        doubt.append(("A_long", f"P = {period:.0f} d longer than the ~{BASELINE_D:.0f}-d data span"))
    return fail, doubt


def sb1_credibility(k_sig, n_rv, period, ecc, flags, gap, conf_period) -> tuple[list, list]:
    """Fails and doubts for a single-lined spectroscopic (RV) orbit."""
    fail, doubt = [], []
    if not np.isfinite(k_sig) or k_sig < 10:
        fail.append(("S_sig", f"K / sigma_K = {k_sig:.1f} < 10"))
    elif k_sig < 20:
        doubt.append(("S_sig20", f"K / sigma_K = {k_sig:.1f} < 20"))
    if not np.isfinite(n_rv) or n_rv < 10:
        fail.append(("S_n", f"only {n_rv} good RV epochs"))
    for b in bits_set(flags, SB1_FAIL_BITS):
        fail.append(("S_flag", f"bit {b}: {SB1_FAIL_BITS[b]}"))
    for b in bits_set(flags, SB1_DOUBT_BITS):
        doubt.append(("S_phot", f"bit {b}: {SB1_DOUBT_BITS[b]}"))
    if np.isfinite(ecc) and ecc >= 0.9:
        fail.append(("S_ecc", f"e = {ecc:.3f} >= 0.9 (sparse RVs fake high e)"))
    elif np.isfinite(ecc) and ecc >= 0.7:
        doubt.append(("S_ecc", f"e = {ecc:.2f} >= 0.7"))
    if np.isfinite(gap) and gap > 0.5:
        fail.append(("S_gap", f"largest phase gap {gap:.2f} > 0.5: the swing is not sampled"))
    elif np.isfinite(gap) and gap > 0.3:
        doubt.append(("S_gap", f"largest phase gap {gap:.2f} > 0.3"))
    if np.isfinite(conf_period) and conf_period < 0.999:
        doubt.append(("S_conf", f"period confidence {conf_period:.3f} < 0.999"))
    if period > 1.1 * BASELINE_D:
        doubt.append(("S_long", f"P = {period:.0f} d longer than the data span"))
    return fail, doubt


def eggleton_rl(q):
    """Roche-lobe radius / separation for the star of mass ratio q = m_star / m_other."""
    q = np.asarray(q, float)
    q23 = q ** (2 / 3)
    return 0.49 * q23 / (0.6 * q23 + np.log1p(q ** (1 / 3)))


def separation_au(m1, m2, period_d):
    return ((np.asarray(m1, float) + np.asarray(m2, float)) * (np.asarray(period_d, float)
                                                               / 365.25) ** 2) ** (1 / 3)  # fmt: skip


def roche_fill(r1_rsun, m1, m2, period_d, ecc=0.0):
    """Star radius over its Roche lobe at periastron (> 1: the star would overflow)."""
    a = separation_au(m1, m2, period_d) * (1 - np.asarray(ecc, float))
    return np.asarray(r1_rsun, float) * RSUN_AU / (eggleton_rl(np.asarray(m1, float)
                                                               / np.asarray(m2, float)) * a)  # fmt: skip


def pulsation_checks(var_class, fill) -> tuple[list, list]:
    fail, doubt = [], []
    vc = str(var_class or "") if isinstance(var_class, str) else ""
    tok = set(vc.split("|")) - {""}
    if tok & PULSATOR_CLASSES:
        fail.append(("P_class", f"Gaia DR3 variability class {vc}: pulsating / eruptive star"))
    if tok & ECLIPSE_CLASSES:
        fail.append(("P_ecl", f"Gaia DR3 variability class {vc}: eclipsing"))
    if tok & DOUBT_CLASSES:
        doubt.append(("P_var", f"Gaia DR3 variability class {vc}"))
    if np.isfinite(fill) and fill > 1.2:
        fail.append(("P_roche", f"star {fill:.1f}x its Roche lobe: orbit cannot be as stated"))
    elif np.isfinite(fill) and fill > 0.8:
        doubt.append(("P_roche", (f"star at {fill:.2f} of its Roche lobe (should be X-ray bright "
                                 "if the companion is compact, strongly ellipsoidal)")))  # fmt: skip
    return fail, doubt


# ---------------------------------------------------------------- stage 2: the primary's mass
def primary_class(bp_rp0, dG_ms, hot_cut=-0.05) -> str:
    """Where the visible star sits: 'MS' (within 1 mag of the mean dwarf at its colour),
    'evolved' (> 1 mag above), 'below MS' (> 1 mag below: subdwarf, white dwarf, or bad
    parallax), 'hot' (dereddened BP-RP < hot_cut, B/early-A: isochrone mass ambiguous with
    stripped stars), or 'no colour'."""
    if not np.isfinite(bp_rp0) or not np.isfinite(dG_ms):
        return "no colour"
    if bp_rp0 < hot_cut:
        return "hot"
    if dG_ms < -1.0:
        return "evolved"
    if dG_ms > 1.0:
        return "below MS"
    return "MS"


def m1_reliable(m1_ref, flag, pclass, plx_over_err) -> bool:
    """DR4's isochrone m1 trusted only for a main-sequence star with a good parallax, no DR4 mass
    warning ('M') and no FLAME / inner-orbit origin."""
    return bool(str(m1_ref or "").startswith("IsocLum") and "M" not in str(flag or "")
                and pclass == "MS" and np.isfinite(plx_over_err) and plx_over_err >= 5)  # fmt: skip


def f_sb1(k, period, ecc):
    """Spectroscopic mass function (Msun)."""
    return FSB1 * (1 - np.asarray(ecc, float) ** 2) ** 1.5 * np.asarray(k, float) ** 3 * np.asarray(
        period, float)


def a1sini_au(k, period, ecc):
    """Visible star's projected orbit size a1 sin i (AU) from its RV swing."""
    return (np.asarray(k, float) * np.asarray(period, float) * 86400 * np.sqrt(
        1 - np.asarray(ecc, float) ** 2) / (2 * np.pi * AU_KM))  # fmt: skip


def lognorm_draws(x, err, n, rng):
    """Normal draws, kept positive (|x|)."""
    e = err if np.isfinite(err) and err > 0 else 0.0
    return np.abs(rng.normal(x, e, n))


# ---------------------------------------------------------------- stage 3: darkness
def companion_mg(m, mg_of_mass, n_stars=1):
    """Absolute G of n equal main-sequence stars of total mass m, ZAMS_MARGIN fainter."""
    one = np.asarray(mg_of_mass(np.asarray(m, float) / n_stars), float) + ZAMS_MARGIN
    return one - 2.5 * np.log10(n_stars)


def light_fraction(m2, abs_g_sys, mg_of_mass, n_stars=1):
    """Companion-hypothesis light over the whole system's light (> 1: it would outshine it)."""
    return 10 ** (-0.4 * (companion_mg(m2, mg_of_mass, n_stars) - np.asarray(abs_g_sys, float)))


def amrf_max_observed(m1, abs_g_sys, mg_of_mass, n_stars=1, qs=None):
    """Largest AMRF a companion of n main-sequence stars could produce around THIS system.

    Unlike ``amrf.thresholds`` (which takes the visible star's light from the mean dwarf of mass
    m1, so needs a main-sequence primary), the visible star's light here is the observed system
    light minus the hypothetical companion's. Companions that would be brighter than the whole
    system are impossible and skipped. Returns -inf if every q is impossible."""
    from amrf import amrf_of_q

    qs = np.geomspace(0.05, 60, 900) if qs is None else qs
    l_sys = 10 ** (-0.4 * abs_g_sys)
    l2 = 10 ** (-0.4 * companion_mg(qs * m1, mg_of_mass, n_stars))
    ok = l2 < l_sys
    if not ok.any():
        return -np.inf
    s = l2[ok] / (l_sys - l2[ok])
    return float(np.max(amrf_of_q(qs[ok], s)))


def astrometry_quiet(alpha_min_mas, period, ruwe_dr3) -> tuple[list, list]:
    """SB1-only source: the orbit predicts a light-centre wobble of at least alpha_min (dark
    companion, any inclination); a dark companion should then have disturbed Gaia's single-star
    astrometry (DR3 RUWE well above 1). A quiet RUWE means the light centre hardly moves: the
    companion gives light comparable to the star's, or the RV orbit is wrong."""
    fail, doubt = [], []
    if not (np.isfinite(alpha_min_mas) and np.isfinite(ruwe_dr3)) or not 30 <= period <= 6000:
        return fail, doubt
    # beyond ~1.5x DR3's 1038-d window only part of the orbit is seen and the proper motion
    # absorbs most of it; the left-over curvature is ~0.6 alpha (2 T / P)^2 (half an orbit seen:
    # 0.6 alpha). A rough factor, stated in the write-up.
    alpha_min_mas = alpha_min_mas * min(1.0, 0.6 * (2 * DR3_SPAN_D / period) ** 2)
    if alpha_min_mas > 1.0 and ruwe_dr3 < 1.4:
        fail.append(("D_quiet", (f"orbit predicts >= {alpha_min_mas:.1f} mas wobble but DR3 RUWE "
                                f"{ruwe_dr3:.2f}: light centre barely moves")))  # fmt: skip
    elif alpha_min_mas > 0.3 and ruwe_dr3 < 1.4:
        doubt.append(("D_quiet", (f"predicted wobble >= {alpha_min_mas:.2f} mas, DR3 RUWE "
                                 f"{ruwe_dr3:.2f}")))  # fmt: skip
    return fail, doubt
