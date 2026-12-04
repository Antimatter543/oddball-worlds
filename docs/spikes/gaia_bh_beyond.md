# Gaia DR4: dark companions above 3 Msun that the black-hole table left out

Status: **one session, 2026-12-04. Result: no credible new candidate.** We took the 2,618 Gaia
DR4 sources whose companion's mass lower bound (`m2_lower`) is above 3 solar masses (Msun) and
that are *not* in DR4's 126-row black-hole table. We asked whether any of them could be a dormant
black hole that the table missed. We put the 126 table rows through the same funnel as a control.

**Nothing here is a discovery claim.**

- 33 sources passed the three catalogue steps.
- 32 of the 33 fail Gaia's own epoch radial velocities (RVs): the published orbit is no more
  significant than RVs shuffled among the observation dates.
- 9 of the 33 also fail an independent test: their light curves show no tidal stretching, though
  the orbit needs it.
- One source is left: **DR4 1810324248498375296**. It is tier C (no independent data in its
  favour), and its own RVs carry a 1.2% false-alarm rate. Read it as "not yet killed", not as a
  candidate.

Code: `spikes/gaia_bh/beyond/` (tests in `test_beyond.py`).

Tables:

- `results/gaia_bh/gaia_bh_beyond_candidates.csv`: every source that reached stage 4, plus the
  controls used to calibrate it. Each check has a status and the numbers behind it.
- `results/gaia_bh/gaia_bh_beyond_funnel.csv`: counts per stage, for the start set and the
  controls by grade.

Intermediate files are in `<data>/gaia_dr4/beyond/` and are not committed.

## The answer in one table

| | start set (2,618) | BH table grade 1 (26) | grade 2 (29) | grade 3 (71) | Gaia BH1, BH2, BH3 |
|---|---:|---:|---:|---:|---:|
| in | 2618 | 26 | 29 | 71 | 3 |
| 0: usable single-lined orbit (no SB2 / eclipsing / optical pair) | 2388 | 26 | 28 | 69 | 3 |
| 1: orbit credible (significance, flags, scan-law aliases, pulsators, Roche lobe) | 1641 | 25 | 17 | 15 | 3 |
| 2: m2 > 3 Msun at 84%, with a trusted m1 (else the m1-free mass-function floor) | 93 | 25 | 5 | 8 | 3 |
| 3: dark (light test, orbit-size ratio, light-centre size, "astrometry too quiet") | **33** | 24 | 0 | 4 | 3 |
| 4: no fail in Gaia epoch RVs, refit, joint astrometry+RV fit, survey RVs, light curves | **1** | 24 | 0 | 0 | 3 |
| 4: tier A / B / C | 0 / 0 / 1 | 0 / 0 / 24 | | | 0 / 0 / 3 |

Expected false survivors of stages 1–3 from mass up-scatter (lighter companions measured above
3 Msun): **1.4**. The other 32 false survivors are a different failure, described in the next
section.

## What fooled the catalogue steps

All 33 catalogue survivors are RV-only (SB1) orbits, and they look alike:

- G = 13.0–15.4, mostly A/F stars (median Teff 7300 K).
- Huge semi-amplitudes: K = 100–340 km/s, at P = 1.8–290 d (median 10 d).
- Only 12–27 RV epochs, with K / σK of 10–18.
- No other DR4 solution, and no SIMBAD entry for 31 of them.

Gaia's spectrograph sees few lines in a faint A/F star. The single-epoch RV errors of these stars
are **15–120 km/s**, so a 300 km/s "orbit" can be fitted through noise and a few outliers. Every
catalogue-level test passes such an orbit:

- The companion is "dark" because a real star of that mass would outshine the primary.
- The astrometry is "quiet" because the predicted wobble is tiny at these periods.
- The mass is "reliable" because it is only the mass-function floor.

The test that removes them uses the RVs themselves.

- **Gaia epoch RVs (`sb1_epochs.py`).** We downloaded the valid epoch RVs (1.1 GB) and searched
  0.5–3000 d for the best Keplerian orbit. We repeated the search on the same RVs shuffled among
  the dates, 200 times per star (1,500 for the one survivor). The false-alarm rate (FAR) is the
  share of shuffles that fit as well as the published orbit. It includes the look-elsewhere
  effect of searching thousands of periods, and outliers travel with the shuffle.
  - **32 of 33 have FAR ≥ 0.61.** For 26 of them the published orbit fits the RVs *worse* than a
    constant velocity.
  - Refitting K at the published period gives 12–95% of the catalogue K (median 36%).
  - Dropping the two most extreme epochs removes most of the rest.
  - All 7 RV-only orbits in the BH table (BH4 and grades 2–3) pass with FAR = 0 and K stable to
    3%. So the test separates real SB1 orbits from these. It does not grade the BH-table rows,
    because their problems lie elsewhere.
- **Light curves (independent of the RVs).** A ≥ 3 Msun companion at a few days must stretch the
  star, giving a brightness signal at half the period. We took the smallest signal the orbit
  allows (sin i = 1, m2 at its 16th percentile, radius from luminosity and Teff). In Gaia DR4
  epoch photometry, and ZTF where it answered, **9 stars show less than half that minimum at 95%
  confidence**. Example: 516311698128115712 needs at least 81 mmag and shows less than 0.7 mmag.
  Nine stars are therefore killed twice, by unrelated data.
- **Joint astrometry + RV fit (independent of the RVs).** This applies where a dark companion
  would move the light centre by more than 0.2 mas (11 stars).
  - Two fail: 5858253345046614784 and 6062984471699472384. Their size ratio is R = 9 and 5, while
    injections of a dark companion at the real epochs are recovered and agree in 93% and 63% of
    cases. So the astrometry would have shown a dark companion, and it does not.
  - In 7 others the per-visit astrometry scatters 6–1,200 times more than its errors (χ² per
    transit: a blend or systematics), often with the fit running to e = 0.97 at a scan-law
    period (34–37 d). In the last 2 the result is inconclusive. All 9 are doubts, not passes.
  - 5933172589890191488 (RUWE 6.9) sits 3″ from HD 145323. Its RVs are of a blend.

## The one that is left

**DR4 1810324248498375296** survives with doubts only:

| | |
|---|---|
| Star | G 14.1, Teff 6750 K, [M/H] −0.02, d ≈ 1.2 kpc, RUWE 1.06 |
| Orbit | P 7.47 d, e 0.28, K 199 ± 19 km/s (K/σK 10.4), 31 valid RV epochs (median error 28 km/s) |
| Mass | m1 1.35 Msun (FLAME, flagged "G", so not trusted); mass-function floor 3.7 Msun; m2 5.7 / 7.3 Msun (16 / 50%) |
| Gaia epoch RVs | doubt: the period search finds 7.46 d; K stays at 85% without the two extreme epochs; but FAR = 1.2% (18 of 1,500 shuffles) |
| Light curve | consistent but uninformative: minimum ellipsoidal 0.5 mmag, Gaia G limit 0.7 mmag |
| Joint astrometry | not checked: the predicted wobble is ≤ 0.1 mas |
| Survey RVs, GALEX, X-ray | none in APOGEE, LAMOST, GALAH or RAVE; no GALEX AIS detection; nothing in ROSAT, 4XMM, CSC, 2SXPS or VLASS (not in eRASS1's half of the sky) |
| Literature | nothing in SIMBAD within 3″; not in the DR4 compact-object lists, El-Badry 2024, Andrews 2022 or Shahaf 2024 |

It belongs to the same family as the 32 failures: a faint F star, K/σK = 10, single-epoch errors
of 28 km/s. Our threshold for "fail" is FAR > 5% and for "pass" is FAR ≤ 1%. These were set after
we had seen BH1's joint-fit FAR of 4.6%. At a 1% threshold this star would be rejected too. Treat
it as most likely the 33rd spurious orbit.

**Cheapest check:** two medium-resolution spectra (R ≈ 5,000, about 20 min each on a 4 m
telescope at G 14) taken 3.7 d apart, at the predicted RV extremes. The orbit predicts a swing of
about 400 km/s, which is unmissable. A constant velocity kills it.

![Gaia epoch RVs folded on the published orbits](../img/gaia_bh_beyond_rv.png)

*The surviving star and the 7 strongest catalogue survivors: Gaia epoch RVs (blue) against the
published SB1 orbit (red), with BH4 (an SB1 row of the BH table) for comparison. In the failures
the points do not follow the curve.*

![Folded light curves](../img/gaia_bh_beyond_lc.png)

*Gaia G (and ZTF) folded on the orbit, against the smallest ellipsoidal signal the orbit allows
(red).*

## Controls: the 126 BH-table rows through the same funnel

- **Gaia BH1, BH2 and BH3 survive every stage.** In the new joint astrometry + RV fit, the light
  centre has the size and orientation a dark companion needs:
  - BH1: R = 0.88 (0.70–1.07).
  - BH2: R = 1.00 (0.96–1.04).
  - BH3: R = 1.02 (1.00–1.03).
  - BH12 (R = 0.97) and BH26 (R = 0.98), both joint solutions, agree too.
  - Scrambled-RV false-alarm rates are 0.1–0.8%, except BH1 at 4.6% (24 RV epochs at G 13.8).
  - Injections of each fitted system at the real epochs agree in 87–100% of cases.
- **Grade 1: 24 of 26 survive.**
  - BH5 drops at stage 1: astrometric significance 7.2 < 8.
  - BH15 drops at stage 3, narrowly. It is a giant bright enough to hide a 3 Msun star; its
    orbit-size ratio allows a companion with at most 17.6% of the light, and two normal stars
    would give 17.6%.
- **Grade 2: 0 of 29 reach stage 4.**
- **Grade 3: 4 of 71 pass stages 1–3.**
  - BHOI-079 (refuted in the table as "inconsistent with RV") fails the joint fit. Its RVs show a
    star's orbit 7 times smaller than the light-centre orbit needs (R = 0.14).
  - BHOI-081 and BHOI-112 are RV-only orbits with no astrometric signal. Stage 3 now catches
    them: their predicted wobble is 4.5 and 9.1 mas over DR3's 34 months, and RUWE is 1.25 and
    1.02. The joint fit rejects them again (R ≈ 160, while injected dark companions agree in
    100% of cases), and also BHOI-095 and BHOI-065.
  - BHOI-050, 089 and 093 (refuted in the table as "bad bootstrap") pass stages 1–3. They have
    no epoch RVs (G 14.3–16.2). The per-visit refit with 100 bootstrap draws
    (`ns_search/refit.py`, run by `refit_all.py`) rejects all three: their bootstrap periods
    spread from 83–113 d up to 600–900 d. All 21 grade 1 astrometric orbits it can test pass,
    with 46–100% of draws within 3% of the published period. Gaia BH3 (4,143 d) and BH6
    (2,951 d) are at or beyond the end of the refit's 3,000 d search range, so they are "not
    checked" there, not failed. A naive bootstrap would have "rejected" BH3 (0% of draws within
    3%).
- **What separates the grades.** The funnel separates the grades fully.
  - Stages 1–3 keep 24 of 26 grade 1 rows, 0 of 29 grade 2 rows and 4 of 71 grade 3 rows.
  - Stage 4 removes all 4 grade 3 rows and none of the 24 grade 1 rows.
  - The price is two grade 1 losses (BH5 and BH15). Stage 4's grade 1 survivors are tier C,
    because most have no survey RVs and their light curves at P ≥ 100 d cannot show
    ellipsoidal variation. Tier is about how much independent data exists, not doubt.

![Joint fit size ratio](../img/gaia_bh_beyond_joint.png)

*R = size of the star's orbit from RVs / size of the light-centre orbit. It is 1 for a dark
companion. Grade 1 controls sit at R ≈ 1 with strong astrometric orbits. The catalogue survivors
of the start set have weak or untrustworthy astrometry and R far from 1.*

## How the funnel works

**Stage 0: start and control sets (`start.py`).**

- Start: `nss_masses` rows with `m2_lower > 3`, minus the BH table. We keep one dark-companion
  mass method per source, in the order AstroSpectroSB1 > Orbital+SB1 > Orbital-LIA > Orbital >
  SB1.
- Removed:
  - double-lined, eclipsing, optical-pair and VIMO solutions (230);
  - no orbit row (6).
- Controls: the 126 BH-table rows. The 10 without a dark-companion mass row take the table's own
  masses.

**Stage 1: is the orbit real? (`rules.py`).**

- Astrometric orbits fail on any of:
  - significance < 8;
  - parallax / error < 5;
  - DR4 flag bits 0–2;
  - e ≥ 0.95;
  - P < 130 d within 3% of a scan-law period.
- SB1 orbits fail on any of:
  - K / σK < 10;
  - fewer than 10 RV epochs;
  - flag bits 12, 13 (no convergence), 22 (outside the e–log P envelope), 26 (double-lined
    transits), 27 or 29 (scan-angle RV signal);
  - e ≥ 0.9;
  - a phase gap > 0.5.
- Pulsation checks:
  - a DR3 variability class of pulsator (Cepheid, RR Lyrae, δ Sct, LPV, …), eclipsing, Be, WR,
    CV or symbiotic fails;
  - ellipsoidal, RS CVn and solar-like classes are doubts;
  - a star that would overfill its Roche lobe (Eggleton) at the orbit's periastron fails. An
    orbit at P = 5 d around a 50 Rsun giant is a pulsation.

**Stage 2: is the companion above 3 Msun? Guarding against LB-1, HR 6819 and the "Unicorn".**

Those three "black holes" were stripped or bloated stars whose masses were taken from their
luminosity as if they were normal. Here m1 is trusted only if all of these hold:

- DR4's isochrone method (not FLAME);
- no "M" flag;
- the primary is on the main sequence by colour (not evolved, hot, or below the sequence);
- parallax / error ≥ 5.

Otherwise we use the m1-free floor m2 ≥ f(M), the mass function itself (SB1: f / sin³ i is not
available, so f; astrometric: (a0/ϖ)³ / P²). Monte Carlo over all errors, including the
parallax zero point (DR4 −0.058 mas, ± 7 µas systematic). The cut is m2 at the 16th percentile
> 3 Msun. This removes 1,548 sources, almost all because m1 is not trusted and the floor is
below 3.

**Stage 3: is the companion dark?** Each test is the most permissive version that still says
something.

- **Light test.**
  - The system's absolute magnitude uses the far end of the parallax and the upper extinction
    (GSP-Phot upper, or 2 × (BP−RP + 0.35)), so the system is as bright as it can be.
  - A main-sequence star of mass m2 must not fit inside it (Mamajek dwarfs, +0.5 mag margin).
    Nor must a pair of stars of m2/2 each.
  - Fail if either could hide.
- **Orbit-size ratio** (AstroSpectroSB1 and Orbital+SB1). R = a1 ϖ / a0 compares the star's own
  orbit (from K) with the light centre's.
  - Fail if R > 1.25 at 84%: the companion adds light.
  - Fail if R < 0.8 at 84%: the RVs and astrometry disagree.
  - A luminous primary may still pass on R if the companion's share of the light is above
    1 − 1/R (taking q/(1+q) → 1, the most permissive case). This rescues bright giants where the
    light test cannot work.
- **Light-centre size (AMRF)**: for astrometric orbits with a trusted m1, using the observed
  luminosity.
- **"Astrometry too quiet"** (SB1 orbits with no astrometric solution). The light-centre wobble a
  dark companion implies (α ≥ a1 sin i · ϖ) must show in DR3's RUWE.
  - Fail if α > 1 mas and RUWE < 1.4.
  - For P > 1.5 × DR3's 1,038 d span, only the curvature is left after proper motion absorbs the
    rest. So α is scaled by 0.6 (2T/P)², a rough factor. It is tested up to 6,000 d.

**Stage 4: independent data for survivors (`sb1_epochs.py`, `joint_run.py`, `jointfit.py`,
`evidence_fetch.py`, `assess.py`).** Each check is pass / consistent / doubt / fail / not checked.
Tier A, B or C counts *passes in independent data types*: the joint astrometry fit, survey RVs,
and light curves. Gaia epoch RVs and the refit reuse the orbit's own data, so they can kill but
not promote.

- **Gaia epoch RVs (SB1)**: described above.
  - Fail if FAR > 5% or K < 70% without the two most extreme epochs.
  - Doubt if FAR is 1–5%.
- **Refit with bootstrap (astrometric orbits)**: `ns_search/refit.py`. It now takes
  `--flags-tag/--outdir` so it can reuse this search's epoch flags.
- **New joint fit** of DR4 per-visit astrometry and Gaia epoch RVs (`jointfit.py`):
  - shared P, e and periastron time;
  - five astrometric parameters, four Thiele–Innes constants, and the RV systemic velocity
    with two RV orbit constants, all solved linearly at each (P, e, T);
  - the covariance from the Jacobian, scaled by the reduced χ²;
  - a mass posterior from the RV orbit size and the fitted inclination, which needs no parallax:
    m2 is solved from a1³/P² = m2³/(m1+m2)².
  - It reports R and the ω difference. "Agree" means:
    - the RVs improve χ² by ≥ 25 over a constant;
    - 0.7 ≤ R ≤ 1.4;
    - the two ω differ by ≤ 25°.
  - **Scrambled null**: RVs shuffled among the RV dates 1,000 times, with the astrometry kept.
  - **Injection–recovery**: 30 synthetic data sets at the real epochs and errors, refitted from a
    perturbed start. We inject either the fitted system, when it already looks dark, or the
    dark-companion version of its RV orbit at i = 60° (the median for random orientations). The
    question is: had the companion been dark, would the astrometry have shown it and agreed?
  - Unit tests:
    - a synthetic 6 Msun companion is recovered within 10%;
    - a luminous companion with R = 1.6 is measured and rejected;
    - scrambled RVs agree < 5% of the time.
  - For BH1, BH2, BH3, BH12 and BH26 the m2 16–84% intervals of the injections cover the truth in
    57–73% of cases (expected 68%; 30 draws each). Coverage is lower (23–37%) for some systems
    whose fitted orbit is far from dark-like; their verdicts do not rest on m2.
- **Survey RVs**: APOGEE DR17, LAMOST DR7 (LRS, MRS), GALAH DR3, RAVE DR6, by VizieR cone at
  each catalogue's epoch. The predicted RV curve's amplitude is fitted with one offset per
  survey.
- **Light curves**: Gaia DR4 G epoch photometry (0.8 GB for 33 stars), plus ZTF where IRSA
  answered, tested with the first look's light-curve code (`lightcurves/analyse.py`).
- **UV**: GALEX AIS NUV against a blackbody at Teff. An excess of more than 1 mag is a doubt.
- **Mid-IR**: AllWISE rows are cached (29 of 33 matched) but no excess test was run; see "not
  checked".
- **X-ray and radio**: eRASS1, ROSAT 2RXS, 4XMM-DR13, CSC 2.0, 2SXPS, and VLASS epoch 1.
  Detections are only recorded, because a detached black-hole binary is normally X-ray quiet.
- **Metallicity**: DR4 [M/H] ranks the survivors (low first). It is never a cut.
- **Literature**: SIMBAD (by Gaia DR3 id, then a 3″ cone), plus the lists the repo already holds:
  the DR4 compact-object tables, El-Badry et al. 2024, Andrews et al. 2022, and Shahaf et al.
  2024 (white-dwarf companions).

## Expected false survivors (mass up-scatter, `upscatter_bh.py`)

Companions of 1–3 Msun are far more common than heavier ones, so a noisy mass collects some of
them above 3 Msun. For each dark-able DR4 mass row we computed:

- the log-width of its mass function from the catalogue errors;
- the log-width of m2, which is s = s_f / (3 − 2 m2/(m1+m2));
- the chance that a source whose median m2 is below 3 Msun has its 16th percentile above 3.

Summed per method and precision bin, that is **123 expected up-scattered sources**. 2,442 are
observed with p16 > 3, so up-scatter explains about 5% of the start set. Multiplied by the share
of each bin that passes stages 1–3, it gives **1.4 expected false survivors**, all among SB1
orbits.

So mass up-scatter is a small effect here. The 32 false survivors come from a failure this
estimate does not model: orbits that are not real at all.

## What was checked, and what was not

| Check | start-set survivors (33) | status |
|---|---|---|
| Gaia epoch RVs, period search, shuffled null | 33 / 33 | checked |
| Joint astrometry + RV fit | 11 / 33 (the others: predicted wobble < 0.2 mas) | checked where meaningful |
| Refit with bootstrap | 0 (all SB1) | not applicable; run on all 27 astrometric controls at stage 4 |
| Survey RVs (APOGEE, LAMOST, GALAH, RAVE) | 1 star with a single LAMOST epoch | **not checked** (no data) |
| Gaia G epoch photometry | 33 / 33 | checked |
| ZTF | 13 covered, 6 timed out (IRSA, 2026-12-04), 14 outside ZTF's sky or no rows | partly checked |
| TESS | none fetched | **not checked** |
| GALEX NUV | 2 detected; most fields not covered by AIS | **not checked** for 31 |
| WISE excess | rows cached, no test | **not checked** |
| X-ray | eRASS1 has no match, but it covers only Galactic longitude > 180°; ROSAT 2RXS (shallow, all sky) has no match; 4XMM, CSC and 2SXPS are pointed (XMM observed near 2 of 33) | footprint-limited |
| Radio (VLASS, dec > −40°) | no match | footprint-limited |
| SIMBAD | 33 / 33 queried: 31 have no entry; 394982234970780288 = ZTF J001654.07+510017.0 (RS CVn type, 3 refs); 5933172589890191488 is 3″ from HD 145323 | checked |
| ADS full-text search | — | **not done** |
| Spectra of our own | — | none |

## Pitfalls met on the way

- **Catalogue-level "dark" tests reward fake orbits.** An SB1 orbit fitted through noise has a
  huge K, so a huge mass function, so a companion too heavy to hide, so it is "dark". Always
  check that the orbit is real before testing whether the companion is dark.
- **The light test cannot handle luminous giants.** A bright giant hides any main-sequence
  companion. BH15 needed the orbit-size ratio route, and it still fails narrowly.
- **"Astrometry too quiet" needs long periods too.** BHOI-081 and 112 (P ≈ 2,100–2,200 d) passed
  the first version, which stopped at 1,000 d.
- **Scan-law periods.** Three of four start-set SB1 orbits at 34–37 d show astrometric
  "signals" at the SB1 period. All three lie within 3% of a Gaia scan-law alias (34.5 and
  37.3 d). The fits put the orbit in the wrong orientation (ω off by 53–59°), eccentricities are
  0.81–0.97 (0.97 is the fit's bound), and the residuals are 4.5–143 times the errors. They are not orbits.
- **IRSA's ZTF service timed out** on 6 sources (about 10 minutes each). Those are recorded as
  failed, not as "no variability".

## Data volume and provenance

New downloads, 4.7 GB (budget 8 GB), from the open DR4 bucket by range reads:

- GaiaSource, 1.4 GB;
- VariClassifierResult, 0.6 GB;
- RvsEpochParametersSingle, 1.1 GB;
- NssEpochFlags, 0.4 GB, plus 0.26 GB for the refit controls;
- EpochPhotometry G, 0.8 GB;
- DR4 per-visit astrometry for 43 sources (38 new) via anonymous DataLink, about 3 MB.

DR3 rows for the 2,662 sources came from the AIP Gaia TAP mirror (the ESA TAP returns 429s).
VizieR and SIMBAD queries are cached in `<data>/gaia_dr4/beyond/evidence/`. Every request used
the repo's anonymous user agent.

## Next steps

1. Get two spectra of DR4 1810324248498375296 at its predicted RV extremes. Expect a constant
   velocity.
2. Ask the DR4 team, or check the DR4 known-issues page, whether SB1 orbits with K/σK < 20 on
   faint hot stars are a known failure. The start set holds 1,128 SB1 rows with m2_lower > 3, and
   these 33 are only the ones that also look "dark".
3. Extend the refit's period search beyond 3,000 d (the joint fit already handles BH3) so that
   long-period astrometric orbits get the bootstrap test too.
