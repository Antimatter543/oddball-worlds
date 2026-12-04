"""Build the LaTeX tables and number macros for ns_candidates.tex from the committed results.

Inputs (all committed, nothing downloaded):
  results/gaia_bh/gaia_ns_candidates.csv                     the ten tier A-C candidates
  results/gaia_bh/gaia_ns_muellerhorn26.csv                  Mueller-Horn et al. 2026 match
  results/gaia_bh/gaia_ns_rv_forecast_6687541573416724608.csv predicted RV curve
  results/gaia_bh/gaia_bh_beyond_funnel.csv                  black-hole search funnel
  results/gaia_bh/gaia_bh_beyond_candidates.csv              black-hole search survivors
  docs/spikes/gaia_ns_search.md                              neutron-star funnel table (the
                                                             counts exist only there)
Outputs: paper/generated/{candidates,funnel_ns,funnel_bh}.tex and numbers.tex (\newcommand
macros for every CSV-derived number quoted in the text).

    uv run python paper/make_tables.py
"""

from __future__ import annotations

import csv
import math
import re
from datetime import date, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "gaia_bh"
OUT = Path(__file__).with_name("generated")
STANDOUT = "6687541573416724608"
BH_SURVIVOR = "1810324248498375296"
TIER_ORDER = {"A": 0, "B": 1, "C": 2}


def rows(name: str) -> list[dict]:
    with open(RES / name, newline="") as f:
        return list(csv.DictReader(f))


def f(x: str, nd: int) -> str:
    return f"{float(x):.{nd}f}"


def interval(p16: str, p50: str, p84: str, nd: int = 2) -> str:
    """median with asymmetric errors to the 16th and 84th percentiles"""
    a, b, c = float(p16), float(p50), float(p84)
    return f"${b:.{nd}f}^{{+{c - b:.{nd}f}}}_{{-{b - a:.{nd}f}}}$"


def range3(p16: str, p50: str, p84: str, nd: int = 2) -> str:
    return f"{float(p16):.{nd}f}\\text{{--}}{float(p50):.{nd}f}\\text{{--}}{float(p84):.{nd}f}"


def logwidth(r: dict) -> float:
    """(ln p84 - ln p16)/2 of the catalogue dark mass: the up-scatter rule of make_candidates.py"""
    return (math.log(float(r["m2_cat_p84"])) - math.log(float(r["m2_cat_p16"]))) / 2


def doubt(r: dict) -> str:
    """The main doubt per candidate, worded after the shortlist table of gaia_ns_search.md.

    Every number is read from the CSV row; the wording is fixed per source.
    """
    s = r["source_id"]
    if s == STANDOUT:
        return (
            f"$m_2$ near 1.5; RV-only mass {range3(r['rv_k_m2_p16'], r['rv_k_m2_p50'], r['rv_k_m2_p84'])}"
            f" ({100 * float(r['rv_k_m2_frac_lt_1p4']):.0f}\\% below 1.4)"
        )
    if s == "3723361785181985280":
        return f"Gaia astrometry only; too faint for Gaia RVs (G {f(r['G'], 1)})"
    if s == "5256040690352632064":
        return f"{float(r['distance_pc']) / 1000:.1f} kpc: mass rests on the parallax"
    if s == "1826472402163269120":
        return (
            f"star {f(r['neighbour_sep_arcsec'], 2)}$''$ away, "
            f"{f(r['neighbour_dG'], 1)} mag fainter"
        )
    if s == "5805568321200905728":
        return f"scan-angle residual signal {f(r['scan_ampl35_over_err'], 1)}$\\sigma$"
    if s == "4483329000943305344":
        return f"mass imprecise (log-width {logwidth(r):.2f} $>$ 0.12)"
    if s == "1339962382546739072":
        return (
            f"mass imprecise (log-width {logwidth(r):.2f}); significance {f(r['significance'], 1)}"
        )
    if s == "1850894135919411840":
        return (
            f"DR4's own (RV-based) $m_2$ "
            f"{range3(r['dr4_m2_p16'], r['dr4_m2_p50'], r['dr4_m2_p84'])}"
        )
    if s == "1319279645410447744":
        return (
            f"period not pinned ({100 * float(r['refit_boot_frac_at_P']):.0f}\\% of bootstrap "
            f"fits at $P$); scan-angle {f(r['scan_ampl35_over_err'], 1)}$\\sigma$"
        )
    if s == "2820326936759269760":
        return f"fails the bootstrap criterion; G {f(r['G'], 1)}"
    raise KeyError(s)


def candidates_table(cands: list[dict]) -> str:
    lines = [
        r"\begin{tabular}{@{}cl r r r r r r l l l p{3.5cm}@{}}",
        r"\toprule",
        r"Tier & Gaia DR4 source\_id & RA & Dec & $G$ & $d$ & $P$ & $e$ & $m_1$ & $m_2$ (catalogue) & $m_2$ (DR4) & Main doubt \\",
        r" & & (deg) & (deg) & (mag) & (pc) & (d) & & ($M_\odot$) & ($M_\odot$) & ($M_\odot$) & \\",
        r"\midrule",
    ]
    prev = None
    for r in cands:
        if prev is not None and r["tier"] != prev:
            lines.append(r"\addlinespace")
        prev = r["tier"]
        m1 = f"{f(r['m1'], 2)} ({f(r['m1_lo'], 2)}--{f(r['m1_hi'], 2)})"
        lines.append(
            " & ".join(
                [
                    r["tier"],
                    r"\texttt{" + r["source_id"] + "}",
                    f(r["ra"], 2),
                    f(r["dec"], 2),
                    f(r["G"], 1),
                    f"{float(r['distance_pc']):.0f}",
                    f"{float(r['period_d']):.0f}",
                    f(r["ecc"], 2),
                    m1,
                    interval(r["m2_cat_p16"], r["m2_cat_p50"], r["m2_cat_p84"]),
                    interval(r["dr4_m2_p16"], r["dr4_m2_p50"], r["dr4_m2_p84"]),
                    doubt(r),
                ]
            )
            + r" \\"
        )
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines) + "\n"


def tex_md(s: str) -> str:
    """Markdown table cell -> LaTeX (code spans, comparison signs, Msun)."""
    s = re.sub(r"`([^`]*)`", lambda m: r"\texttt{" + m.group(1).replace("_", r"\_") + "}", s)
    s = (
        s.replace("≥", r"$\geq$")
        .replace("≤", r"$\leq$")
        .replace(">", r"$>$")
        .replace("<", r"$<$")
        .replace("−", "$-$")
        .replace("1 sigma", r"1$\sigma$")
        .replace("Msun", r"$M_\odot$")
    )
    return s


def funnel_ns() -> str:
    """The neutron-star funnel, parsed from the table under '## The funnel' in the write-up."""
    md = (ROOT / "docs" / "spikes" / "gaia_ns_search.md").read_text()
    sec = md.split("## The funnel", 1)[1].split("\n\n", 2)[1]
    out = [
        r"\begin{tabular}{@{}l p{9.6cm} r r@{}}",
        r"\toprule",
        r"Step & Keeps & Sources & not in BH table \\",
        r"\midrule",
    ]
    for ln in sec.splitlines():
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if len(cells) != 4 or not re.match(r"^\(?s\d", cells[0]):
            continue
        step, what, n_all, n_out = (tex_md(c) for c in cells)
        n_all, n_out = (
            re.sub(r"\*\*(.*?)\*\*", r"\\textbf{\1}", x).replace(",", "{,}") for x in (n_all, n_out)
        )
        out.append(f"{step} & {what} & {n_all} & {n_out} \\\\")
    out += [r"\bottomrule", r"\end{tabular}"]
    if len(out) < 10:
        raise RuntimeError("funnel table not found in gaia_ns_search.md")
    return "\n".join(out) + "\n"


def funnel_bh() -> str:
    fun = rows("gaia_bh_beyond_funnel.csv")
    sets = ["start", "control grade 1", "control grade 2", "control grade 3", "Gaia BH1-3"]
    by = {(r["stage"], r["set"]): float(r["n"]) for r in fun}
    stages = [
        (
            "0 in (m2_lower > 3 / BH table)",
            r"0 & start: \texttt{m2\_lower} $>3\,M_\odot$, not in BH table",
        ),
        ("0 usable single-lined orbit", r"0 & usable single-lined orbit"),
        ("1 orbit credible (incl. pulsation, Roche)", r"1 & orbit credible"),
        (
            "2 m2 > 3 Msun at 84% with a trusted m1 (else mass-function floor)",
            r"2 & $m_2>3\,M_\odot$ at its 16th percentile",
        ),
        ("3 dark (light test / orbit-size ratio / AMRF / astrometry quiet)", r"3 & companion dark"),
        ("4 no stage-4 fail", r"4 & no failed check in independent or Gaia epoch data"),
    ]
    out = [
        r"\begin{tabular}{@{}c l r r r r r@{}}",
        r"\toprule",
        r"Stage & Keeps & Start set & Grade 1 & Grade 2 & Grade 3 & BH1--3 \\",
        r"\midrule",
    ]
    for key, label in stages:
        vals = [f"{by[(key, s)]:,.0f}".replace(",", "{,}") for s in sets]
        out.append(f"{label} & " + " & ".join(vals) + r" \\")
    out += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(out) + "\n"


def numbers(cands: list[dict]) -> str:
    so = next(r for r in cands if r["source_id"] == STANDOUT)
    mh = next(r for r in rows("gaia_ns_muellerhorn26.csv") if r["source_id"] == STANDOUT)
    fc = rows(f"gaia_ns_rv_forecast_{STANDOUT}.csv")
    bh = next(r for r in rows("gaia_bh_beyond_candidates.csv") if r["source_id"] == BH_SURVIVOR)
    up = next(
        r for r in rows("gaia_bh_beyond_funnel.csv") if r["stage"].startswith("expected false")
    )

    mar = next(r for r in fc if r["date"] == "2027-03-16")
    peri = min(fc, key=lambda r: min(float(r["phase"]), 1 - float(r["phase"])))
    nxt = date.fromisoformat(peri["date"]) + timedelta(days=float(so["period_d"]))
    tiers = {t: sum(r["tier"] == t for r in rows("gaia_ns_candidates.csv")) for t in "ABCDEX"}

    m = {
        # the standout, from gaia_ns_candidates.csv
        "SOid": so["source_id"],
        "SOra": f(so["ra"], 2),
        "SOdec": f(so["dec"], 2),
        "SOG": f(so["G"], 1),
        "SOdist": f"{float(so['distance_pc']):.0f}",
        "SObprp": f(so["bp_rp0"], 2),
        "SOabsg": f(so["abs_g0"], 1),
        "SOP": f(so["period_d"], 1),
        "SOe": f(so["ecc"], 2),
        "SOaz": f(so["a0_mas"], 2),
        "SOsig": f"{float(so['significance']):.0f}",
        "SOmone": f(so["m1"], 2),
        "SOmonelo": f(so["m1_lo"], 2),
        "SOmonehi": f(so["m1_hi"], 2),
        "SOmcat": range3(so["m2_cat_p16"], so["m2_cat_p50"], so["m2_cat_p84"]),
        "SOmdr": range3(so["dr4_m2_p16"], so["dr4_m2_p50"], so["dr4_m2_p84"]),
        "SOmboot": range3(
            so["refit_boot_m2_p16"], so["refit_boot_m2_p50"], so["refit_boot_m2_p84"]
        ),
        "SOmrv": range3(so["rv_k_m2_p16"], so["rv_k_m2_p50"], so["rv_k_m2_p84"]),
        "SOmrvfrac": f"{100 * float(so['rv_k_m2_frac_lt_1p4']):.0f}",
        "SOnrv": so["rv_epochs_n"],
        "SOkpred": f(so["k1_pred_dark"], 1),
        "SOamp": f(so["rv_epochs_A_over_kpred"], 2),
        "SOampErr": f(so["rv_epochs_A_over_kpred_err"], 2),
        "SOliaK": f(so["rvs_li_k"], 1),
        "SOliaKerr": f(so["rvs_li_k_err"], 1),
        "SOliaP": f"{float(so['rvs_li_period']):.0f}",
        "SOliae": f(so["rvs_li_ecc"], 2),
        "SOdrthreeP": f"{float(so['dr3_period_d']):.0f}",
        "SOdrthreeaz": f(so["dr3_a0_mas"], 2),
        "SOdrthreeK": f(so["dr3_k1_kms"], 1),
        "SOrefitn": so["refit_n_transits"],
        "SOnullmax": f"{float(so['refit_null_max_dchi2']):.0f}",
        "SObootfrac": f"{100 * float(so['refit_boot_m2_frac_lt_1p4']):.0f}",
        "SOlcstd": f(so["lc_robust_std_mmag"], 1),
        "SOlcerr": f(so["lc_median_err_mmag"], 1),
        # Mueller-Horn et al. 2026 VizieR row
        "MHper": f"{float(mh['fitPer']):.0f}",
        "MHmass": f(mh["fitcpMass"], 2),
        "MHup": f(mh["E_fitcpMass"], 2),
        "MHlo": f(mh["e_fitcpMass"], 2),
        "MHsig": f(mh["MassSigni"], 1),
        "MHqual": mh["fQual"],
        # forecast
        "FCmarDate": mar["date"],
        "FCmar": f(mar["rv_p50"], 1),
        "FCmarErr": f"{(float(mar['rv_p84']) - float(mar['rv_p16'])) / 2:.1f}",
        "FCmarHours": f(mar["hours_dark_alt30_lasilla"], 1),
        "FCperiDate": peri["date"],
        "FCnextPeri": nxt.strftime("%B %Y"),
        # tier counts
        **{f"N{t}": str(n) for t, n in tiers.items()},
        "Nrows": str(sum(tiers.values())),
        # black-hole search survivor
        "BHid": BH_SURVIVOR,
        "BHG": f(bh["G"], 1),
        "BHteff": f"{float(bh['teff']):.0f}",
        "BHP": f(bh["period_d"], 2),
        "BHe": f(bh["ecc"], 2),
        "BHK": f"{float(bh['K_kms']):.0f}",
        "BHKsig": f(bh["K_sig"], 1),
        "BHmone": f(bh["m1"], 2),
        "BHfloor": f(bh["m2_cons_msun"], 1),
        "BHmsixteen": f(bh["m2_p16"], 1),
        "BHmfifty": f(bh["m2_p50"], 1),
        "BHruwe": f(bh["ruwe_dr3"], 2),
        "BHupscatter": f(up["n"], 1),
    }
    bad = [k for k in m if not re.fullmatch(r"[A-Za-z]+", k)]
    if bad:
        raise ValueError(f"macro names must be letters only: {bad}")
    return "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in m.items())


def main() -> None:
    cands = sorted(
        (r for r in rows("gaia_ns_candidates.csv") if r["tier"] in TIER_ORDER),
        key=lambda r: (TIER_ORDER[r["tier"]], -float(r["significance"])),
    )
    if len(cands) != 10:
        raise RuntimeError(f"expected 10 tier A-C rows, found {len(cands)}")
    OUT.mkdir(exist_ok=True)
    head = "% generated by paper/make_tables.py from results/gaia_bh/*.csv; do not edit\n"
    (OUT / "candidates.tex").write_text(head + candidates_table(cands))
    (OUT / "funnel_ns.tex").write_text(head + funnel_ns())
    (OUT / "funnel_bh.tex").write_text(head + funnel_bh())
    (OUT / "numbers.tex").write_text(head + numbers(cands))
    print(f"wrote {', '.join(p.name for p in sorted(OUT.glob('*.tex')))}")


if __name__ == "__main__":
    main()
