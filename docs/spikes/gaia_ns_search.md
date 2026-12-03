# Gaia DR4: dark 1.4–5 solar-mass companions to low-mass stars (a first-pass neutron-star search)

Status: **first pass, one session, 2026-12-03.** A search of Gaia DR4's binary-star tables for
normal low-mass stars that orbit something heavier than ~1.4 solar masses (Msun) that gives no
light: a neutron star, or a "mass-gap" object up to ~5 Msun. The template is Gaia-BHOI-099
(DR4 5476577876477650944), a 0.17 Msun red dwarf with a ~2–3.6 Msun dark companion
([`gaia_bh_099.md`](gaia_bh_099.md)). DR4's black-hole table (126 rows) is excluded.
**Nothing here is a discovery claim.** Every candidate below is an orbit fitted by Gaia that
needs spectra (radial velocities over a year or more) before anyone should call it a neutron star.

**Checked again on 2026-12-04** (section "Verification, 4 Dec 2026" at the end). Changes: one
candidate moved from B to C (DR4's own mass for it is below 1.4 Msun), one moved from A to B (its
mass is too uncertain), two literature citations were described wrongly and are corrected, and
the mass columns are now labelled by method. The shortlist below is the corrected one.

Code: `spikes/gaia_bh/ns_search/`. Tables: `results/gaia_bh/gaia_ns_candidates.csv` (104 rows, one
per source that reached the last catalogue step, with tier and reason),
`results/gaia_bh/gaia_ns_recovery.csv` (where each known object drops out),
`results/gaia_bh/ns_literature_lists.csv` (the published lists checked against). Intermediate
outputs: `outputs/gaia_bh/ns_search/` (not committed). Downloads: `<data>/gaia_dr4/ns_search/`
(1.5 GB on disk: the DR4 orbit and mass tables, per-visit astrometry, light curves).

## The shortlist

| Tier | DR4 source_id | dist (pc) | G | P (d) | e | m1 (Msun) | dark m2 (Msun), the quoted value | DR4's own m2 | refit bootstrap m2 (stability check) | significance | biggest doubt |
|---|---|---:|---:|---:|---:|---|---|---|---|---:|---|
| A | 6687541573416724608 | 354 | 12.1 | 1267 | 0.79 | 0.95 (0.88–1.04) | 1.51–1.58–1.66 | 1.51–1.58–1.65 | 1.50–1.58–1.67 | 67 | ~1.5 Msun: a 1.3 Msun white dwarf needs a ~13% overestimate; the mass from the RV swing alone (no parallax) is 1.32–1.50–1.70 |
| A | 3723361785181985280 | 697 | 15.4 | 648 | 0.27 | 0.74 (0.72–0.75) | 1.59–1.68–1.77 | 1.59–1.68–1.78 | 1.61–1.69–1.76 | 52 | no RV check possible (G 15.4); mild photometric variability |
| A | 5256040690352632064 | 1714 | 15.7 | 776 | 0.43 | 1.01 (0.85–1.03) | 1.56–1.74–1.95 | 1.60–1.78–2.00 | 1.57–1.78–1.98 | 27 | 1.7 kpc: parallax 0.52 mas, mass rests on it; 3.4% of mass draws < 1.4 |
| B | 1826472402163269120 | 1400 | 16.1 | 975 | 0.54 | 0.95 (0.86–1.02) | 1.51–1.69–1.89 | 1.50–1.68–1.89 | 1.54–1.71–1.90 | 25 | G 20.0 background star 1.46" away |
| B | 5805568321200905728 | 1133 | 14.7 | 1224 | 0.71 | 1.05 (0.97–1.13) | 1.57–1.71–1.86 | 1.57–1.72–1.87 | 1.59–1.75–2.14 | 25 | scan-angle residual signal 5.2 sigma |
| B | 4483329000943305344 | 2256 | 16.2 | 734 | 0.56 | 1.15 (1.07–1.22) | 1.86–2.27–2.77 | 1.87–2.27–2.81 | 1.96–2.35–2.86 | 16 | was A. Mass too uncertain (±20%): at this precision, lighter companions measured high can explain as many sources as pass the cut |
| B | 1339962382546739072 | 1143 | 17.3 | 787 | 0.63 | 0.74 (0.72–0.76) | 1.77–2.10–2.55 | 1.78–2.11–2.55 | 1.91–2.24–2.94 | 14 | significance 14.4; mass too uncertain (±18%), as for 4483329000943305344 |
| C | 1850894135919411840 | 548 | 12.8 | 1720 | 0.60 | 1.11 (1.02–1.20) | 1.50–1.56–1.62 | **1.20–1.39–1.59** | 1.52–1.57–1.63 | 243 | was B. DR4's own mass, which uses its RV swing, is below 1.4 at the median; P 1720 d against a 1844-d span |
| C | 1319279645410447744 | 1427 | 16.9 | 1716 | 0.49 | 0.74 (0.72–0.77) | 1.84–2.14–2.51 | 1.87–2.13–2.47 | 1.93–2.15–2.41 | 25 | period not pinned: 62% of bootstrap at P, dropping one year moves it to 2206 or 3947 d; scan-angle 6.7 sigma |
| C | 2820326936759269760 | 457 | 18.8 | 1048 | 0.50 | 0.29 (0.27–0.29) | 1.57–1.95–2.46 | 1.53–1.94–2.51 | 1.68–2.24–3.36 | 17 | bootstrap a0 scatters beyond the published error (84th pct 6.19 vs 5.04 ± 0.30 mas); G 18.8, 53 transits |

All masses are 16th–50th–84th percentiles for a dark companion, in solar masses. "The quoted
value" is the catalogue Monte Carlo (CSV columns `m2_cat_*`): DR4's published `a0`, parallax and
period with their errors. "DR4's own m2" is DR4's `nss_masses` table (`dr4_m2_*`). The refit
bootstrap (`refit_boot_m2_*`) is a check that the orbit is stable; it runs a few per cent high for
the faint stars, for the reason given under "Verification" (check 1).

![Dark-companion mass against visible-star mass](../img/gaia_ns_m1m2.png)

Grey: every DR4 astrometric orbit around a star with a dark-companion mass estimate (16th percentile). Green: El-Badry et al.'s DR3 neutron-star candidates, at their DR4 values. Purple: the DR4 black-hole table. The shortlist sits at the top edge of the El-Badry population (heavier companions), not in a new region, except 2820326936759269760 (tier C, m1 0.29, far left), which sits near BHOI-099's corner of the plot.

How much to trust this:
- **Tier A** means the orbit survived every test I could run from Gaia data alone (below), the
  companion is heavier than 1.4 Msun at the 16th percentile in every mass estimate, the mass is
  precise enough that lighter companions measured high are an unlikely explanation, and I found
  it in none of the published lists I checked. That makes it worth a spectrum. It does not make
  it a neutron star.
- The strongest single piece of evidence in the whole search is for **6687541573416724608**:
  Gaia's own spectra (39 epochs, never used in its astrometric orbit) follow the velocity curve
  that the astrometric orbit predicts for a dark companion, with nothing fitted except the
  star's mean velocity: χ² 41.8 for 38 degrees of freedom
  ([figure](../img/gaia_ns_rv_6687541573416724608.png)). The fitted swing is 21.1 ± 1.5 km/s
  against 21.7 predicted. Gaia DR3 had already fitted a joint astrometric + spectroscopic orbit
  to it (P 1125 d, K 23.3 km/s). I found it in none of the neutron-star lists, but it is not
  "new" in the sense of unseen: it has been in the DR3 catalogue since 2022.
- The weak point common to all of them is the mass: the lower ends (1.4–1.6 Msun) overlap the
  heaviest white dwarfs (up to ~1.35 Msun) by one to two standard deviations. Companions of
  1.0–1.4 Msun are far more common than heavier ones, so some of them get measured above the
  cut. A rough count says this explains about one in six of the precise selections and all of
  the imprecise ones (Verification, check 6). A dark companion
  of ~1.5 Msun is the classic neutron-star mass, but also the place where a massive white dwarf
  with a slightly overestimated orbit, or a white dwarf plus a faint red dwarf, hide.
- Apart from 6687541573416724608, the A and B candidates rest on Gaia DR4 astrometry alone: the
  same transits give the orbit, the parallax and the refit. My tests show the orbit is a stable
  fit to those transits. They cannot rule out a systematic error shared by all of them. For
  scale: El-Badry et al. followed up DR3 candidates selected in a similar way and found about a
  quarter spurious. Expect losses of that order here too, more in tier B and C.
- Tier B: the refit passes but there is one named doubt. Tier C: a refit test fails, or DR4's
  own mass is below 1.4. Both are listed because they are the next-best targets, not because I
  believe them.

## Terms used

- **Astrometric orbit.** Gaia measures positions on the sky. A star with an unseen companion
  traces a small ellipse around the pair's centre of mass. The size of that ellipse in
  milliarcseconds (mas) is `a0`, the photocentre semi-major axis. Divided by the parallax it
  gives the ellipse in astronomical units (AU).
- **Mass function.** From `a0`, parallax and period P alone: f = (a0/parallax)³ / P² (AU, years,
  Msun). If the companion gives no light, f = m2³ / (m1 + m2)², so with the visible star's mass
  m1 one gets the companion mass m2. If the companion gives light, the photocentre moves less,
  so this m2 is a *lower* limit only in the dark case; a luminous companion lowers `a0`.
- **AMRF** (astrometric mass-ratio function, Shahaf et al. 2019): `a0` scaled by m1 and P. Its
  value says whether a main-sequence companion, or even a pair of main-sequence stars (a hidden
  inner binary, i.e. a triple), could produce the wobble given how much light they would add.
  "Class III" means neither can: the companion is too heavy for its light.
- **Significance.** `a0` divided by its error. DR4 calls an orbit "Orbital" above 5.
- **Scan law.** Gaia spins and precesses with fixed periods. Spurious orbits (from a partly
  resolved neighbour, for example) tend to come out at periods tied to that pattern
  (about 42, 47, 62, 75, 91 days, half and one year).
- **Tiers** (A–E, X) are defined under "Tiers" below.

## What was done, in order

1. **Prior art** (literature checked on 2026-12-03; details below).
2. **Catalogue selection** from DR4 `nss_masses` + `nss_two_body_orbit` (and their `_supp`
   tables), 4.06 million sources with astrometric masses → 129 sources (104 outside the BH
   table). Counts per step below.
3. **Recovery tests** on BHOI-099, El-Badry et al.'s 21 DR3 neutron-star candidates, Andrews et
   al.'s 24, Bashi et al.'s 41 DR4 dark systems and the 26 solid DR4 black holes.
4. **Catalogue vetting** of the 104 (colour-magnitude position, light test, image flags,
   scan-angle test, period pile-ups, Gaia epoch RVs, DR3 orbits, SIMBAD and published lists).
5. **Orbit refits** from DR4's per-visit astrometry for 10 sources (the cap), each with a global
   period search, white-noise and scan-angle injections, a drop-one-year jackknife, a 200-sample
   bootstrap and a toy blend model. Plus Gaia light curves and DR4 neighbours for the same 10.

## Prior art (checked 2026-12-03)

- **No dedicated DR4 neutron-star candidate list exists yet**, and the DR4 binary-star overview
  paper is not on arXiv. The DR4 documentation (data model, chapter 11.9 on masses) was read
  directly.
- **Bashi, Mazeh, Faigler et al. (arXiv:2612.02782, 1 Dec 2026)** is the closest DR4 list. It
  measures RV amplitudes by adding up Gaia's spectral cross-correlation functions along the RV
  curve that each astrometric orbit predicts (a "line-integral" analysis; corrected on
  2026-12-04, the first version said "line-profile RVs"). Its 41 "dark, high mass-function"
  systems (K within 20% of the astrometric prediction, f(M)/sin³i ≥ 1.46 Msun, the 99th
  percentile of its sample) include Gaia BH1–3. **None of my shortlist is in it, but none could
  be:** f(M)/sin³i ≥ 1.46 means a companion of about 2.7 Msun or more around a 1 Msun star.
  The shortlist's values are 0.54–1.18, except 2820326936759269760 (1.48), which at G 18.8 is
  far too faint for Gaia's spectrometer. Its full catalogue (`rvs_two_body_orbit`, bright stars
  only) does have rows for 6687541573416724608 and 1850894135919411840; they are used below.
- **El-Badry et al. 2024 (arXiv:2405.00089)**: 21 DR3 neutron-star candidates with RV-confirmed
  orbits, P 189–1046 d, m2 1.26–1.90, around G/K dwarfs. They found about a quarter of DR3
  candidates with good flags spurious. Their 60 followed-up targets (including rejections) were
  also checked.
- **Shahaf et al. 2023 (arXiv:2209.00828)**: 177 DR3 AMRF class-III systems (101 labelled white
  dwarf, 68 neutron star, 8 black hole) and **Shahaf et al. 2024 (arXiv:2309.15143)**: 9,786 DR3
  systems with a non-luminous (mostly white-dwarf) companion.
- **Andrews et al. 2022 (arXiv:2207.00680)**: 24 DR3 systems with P(m2 > 1.4) ≥ 95%.
- **Nelemans et al. (arXiv:2611.36976)**: DR3 white-dwarf primaries; two white dwarf + neutron
  star candidates. (Pallathadka, arXiv:2612.03980, was listed here as a checked list. It is a
  theory paper on dark companions of extremely-low-mass white dwarfs, does not use DR4 and has
  no source list, so nothing was or could be cross-matched against it. Corrected 2026-12-04.)
- **DR4 BH paper (arXiv:2612.04279)** and its 126-row table, including refuted rows: none of the
  shortlist is in it.
- The DR4 table `nss_orbital_alternative_validation_criteria_k1_a0` looked like a candidate list
  but is the exoplanet/brown-dwarf validation table (masses in Jupiter masses). Not used.

"Not in the lists I checked" below means: not in any of the above (by DR4 id, after mapping DR3
ids through DR4's `Dr3Neighbourhood`), not in the BH table, and SIMBAD (CDS, by `Gaia DR3` id
and a 3" cone; the cone was checked to work on known objects) shows no paper about it. I did
not search ADS full text.

## How DR4 gets the masses (and why I redo them)

`nss_masses` gives m1 from PARSEC isochrones fitted to the absolute G magnitude and colour
(dust from a 3-D map), and for astrometry-only orbits (`ORBITAL_M1`) tests companion flux ratios
0–1. `m2_lower` is the 16th percentile at the lowest acceptable flux ratio. `fluxratio_upper = 0`
means "no main-sequence companion fits". I did not use DR4's m2 values directly: I recomputed the
dark-companion mass by Monte Carlo (3,000 draws per source) from `a0`, parallax and P with their
errors, m1 drawn from DR4's asymmetric range, the parallax corrected by each source's
`tentative_parallax_bias` (about −0.05 mas; the BH-table median −0.058 where missing) plus a
7 µas systematic. The 16th percentile of that m2 is what the cuts use. DR4's
`fluxratio_upper = 0` is kept as a column, not a cut: for joint astrometric + RV solutions DR4
quotes two-sided flux ratios even for dark companions, and the cut removed all of El-Badry's
candidates with such solutions.

## The funnel

| Step | What it keeps | Sources | not in BH table |
|---|---|---:|---:|
| s0 | astrometric mass rows paired with their orbit (`ORBITAL_M1`, `ORBITAL_LIA_M1`, `ORBITAL_SB1_M1`, `ASTROSPECTROSB1_M1`) | 4,060,132 | 4,060,025 |
| s1 | point estimate of the dark mass > 1.0 Msun | 102,146 | 102,039 |
| s2 | Monte-Carlo dark mass, 16th percentile > 1.4 Msun | 11,932 | 11,825 |
| s3 | AMRF class III with `a0` lowered by 1 sigma (no main-sequence star or pair fits) | 2,979 | 2,898 |
| s4a | m1 from main-sequence isochrones, no DR4 mass warning (giants, poor parallax) | 814 | 758 |
| s4b | m1 ≤ 1.2 Msun and companion heavier than the star (16th pct > m1) | 238 | 189 |
| s5 | orbit quality (all of: significance ≥ 8, parallax/error ≥ 10, e < 0.9, 10 < P < 2000 d, no orbit-fit flags) | **129** | **104** |
| (s5 + significance ≥ 15) | used for tiers, not as a cut | 56 | 41 |

Each quality cut alone on the 238 of s4b: significance ≥ 8 keeps 152, parallax/error ≥ 10 keeps
219, e < 0.9 keeps 231, period window 232, no flags 228. For comparison, 10,535 sources sit just
below s2 (16th percentile 1.2–1.4 Msun): that is where most of El-Badry's DR3 candidates are.

Joining masses to orbits needed care: `solution_id` differs between the two tables (it is a
processing id), so rows were paired by source and solution type. 439,091 mass rows had no orbit
of the expected type: 427,879 fall back to an "OrbitalPoorlyConstrained" orbit, 4,443 to an
"Orbital" one (DR4 flags 11,153 mass rows "A", computed from an alternative orbit that is not
published), and 7,123 have none and are dropped (counted). The fallback added 40 rows at s1 and
none at s5.

**How the cuts were chosen, honestly.** My first cuts (significance ≥ 10, e < 0.8, P < 1500 d,
and removing periods within 3% of a scan-law period) removed BHOI-099 (significance 9.6),
Gaia BH1 (185.3 d, 1.5% from half a year), BH16 (e 0.905), BH23 (e 0.85) and the long-period
solid black holes. I loosened them using these known objects. So the cuts are calibrated on
known positives, not tuned on the candidates, but they are not independent of the recovery test
either. The significance thresholds come from the BH table's own grades: on its Orbital rows,
≥ 8 keeps 94% of solid rows but also 46% of rows refuted for a bad bootstrap; ≥ 15 keeps 89% of
solid rows and only 22% of those.

## The short-period pile-up: most short-period heavy companions are not real

![Period distribution of heavy dark companions](../img/gaia_ns_periods.png)

Among the 719 heavy-dark-companion candidates around stars of ≤ 1.2 Msun (16th percentile > 1.4,
before the AMRF and quality steps), periods pile up at 42.6, 46.9, 75.4, 91.2 (a quarter year)
and ~100 days, up to ~4 times the rate for all DR4 orbits; above ~130 days the distribution is
smooth and looks like the general population. The same pattern shows in the BH table: its
refuted rows have median periods of 34–91 days, its solid ones ~1,300 days.

Gaia's epoch RVs (see below) settle it for the bright ones: **all 6 short-period (< 130 d)
survivors with an informative RV test move far less than their orbit needs (3–88 sigma below
the prediction); all 6 long-period ones with an informative test agree with it.** So short
periods are put in tier E (kept in the CSV, not recommended) rather than cut.

## Recovery tests

| Tracked | pass s1 (dark mass > 1.0) | reach s5 | lost where (main reasons) |
|---|---:|---:|---|
| BHOI-099 (template) | 1 | 1 (and passes all of stage 2) | drops only with significance ≥ 15 (it has 9.6) |
| El-Badry+24 NS candidates (21) | 20 | 4 | 15 at s2: DR4 dark mass 16th pct 1.04–1.40, i.e. ~1.2–1.4 Msun; 1 giant flag; 1 has only a spectroscopic DR4 orbit |
| Andrews+22 (24) | 17 | 3 | 13 at s2 (masses ~1.2–1.4); 7 without a DR4 dark mass > 1.0 |
| Bashi+26 DR4 dark (41) | 36 | 4 | 16 fail the AMRF step at a0 − 1σ, 11 have giant or flagged primaries, 2 have m1 > 1.2 or m2 < m1, 1 fails a quality cut |
| DR4 solid BHs (26) | 23 | 10 | giant, white-dwarf or > 1.2 Msun primaries (BH2, 3, 8, 9, 13, 14, 17, 21); BH5 significance 7.2; BH16 e 0.90; BH23, BH24 P > 2000 d; BH15 AMRF at a0 − 1σ |

- **El-Badry's 21 with DR4 orbits:** 20 have astrometric DR4 masses; the 21st (J0553−1349) has
  only a spectroscopic DR4 orbit. **DR4 periods agree with the published ones to within 0.5% for 19 of
  the 20** (the exception: J0634+6256, 1030 vs 1046 d, 1.5%). So the same orbits, not "changed"
  or "gone". DR4 dark masses (my Monte Carlo, median) are 1.10–1.99 Msun against published
  1.26–1.90, slightly lower for most. Four pass everything
  (J0217−7541, J0639−3655, J1048+6547, J0824+5254) and three of those have Gaia epoch RVs that
  agree with the orbit (ratio 1.75 ± 0.39, 0.53 ± 0.70, 1.07 ± 0.24). So the selection
  recovers the heaviest third of that population and misses the rest by design: at ~1.3 Msun a
  massive white dwarf is as good an explanation, and the brief asked for > 1.4.
- **J0003−5604** was first silently lost: DR4 flags its mass "A" (computed from an alternative
  orbit not in the published tables). That is how the pairing bug above was found and fixed.
- **BHOI-099** passes every catalogue step and stage-2 test, with a 16th-percentile mass of
  1.97 Msun; it is in the BH table, so not in the shortlist.
- **Solid black holes**: the 10 that survive are exactly those with ≤ 1.2 Msun main-sequence
  primaries, P < 2000 d and e < 0.9. None is lost to a test that a real system around a low-mass
  star should fail, except BH5 (significance 7.2, below the 8 cut) and BH15 (AMRF class III only
  at its nominal `a0`).
- Per-source details: `results/gaia_bh/gaia_ns_recovery.csv`.

## Stage 2: vetting the 104

Hard exclusions (tier X in the CSV, 24 sources): mass 16th percentile ≤ 1.4 with each source's
own parallax bias (2); not on the main sequence (4: three 1.1–1.4 mag below the mean dwarf
sequence, one 1.2 mag above, so m1 is unreliable); scan-angle failure, i.e. a 3rd/5th harmonic
of the scan angle in the residuals > 5 sigma with P < 1 yr (DR4 BH paper, Sect. 2.1) (18);
image-shape flags (1). Then:

- **Light test.** A normal star of the companion's 16th-percentile mass would be 2.9 to ~900
  times the system's whole G-band light for the shortlist, so a single main-sequence companion
  is excluded for all. A *pair* of half that mass is not excluded by light alone for the G-type
  primaries (it would give 19–34% of the light), but the AMRF class-III step already requires
  that no such pair could produce the observed wobble.
- **Gaia epoch RVs** (`Spectroscopy/RvsEpochParametersSingle`, published only for G ≲ 14.5): with
  the astrometric P, e, omega and periastron time fixed, fit the RV amplitude and compare it
  with the K a dark companion needs. For "Orbital" solutions the RVs were not used in the orbit,
  so this is independent. 16 survivors have ≥ 3 epochs; results above and per source in
  `outputs/gaia_bh/ns_search/rv_epochs_test.parquet`.
- **DR3 orbits** (`gaiadr3.nss_two_body_orbit` via the AIP TAP mirror; ESA's archive answered
  HTTP 429 all session and VizieR was down): 13 of 129 had one. Of the shortlist only
  6687541573416724608 did.
- **Not used as tests** (recorded as columns): the RV scatter implied by `radial_velocity_error`
  (calibrated on the BH table it does not separate solid from refuted rows: Gaia BH1 and BH22
  score 0.3–0.5 of the predicted scatter); DR4's environment table (no rows for any of the 129).

## Tiers

(From `make_candidates.py`; rules written out there.)
- **A**: refit passes every test (published fit reproduced, global period search returns the
  published period, ≥ 80% of bootstrap resamples at that period and the DR4 BH paper's
  bootstrap criterion met, scan-angle-only injections never land there, white-noise searches
  never reach the observed improvement, toy blend models fit far worse, drop-one-year
  jackknife keeps the same peak), refit mass 16th pct ≥ 1.4, significance ≥ 15, no scan-angle
  warning, P < 1500 d, not previously published as a candidate.
- **B**: refit passes, with one or more stated doubts. Added 2026-12-04: DR4's own mass
  (`nss_masses`) at or below 1.4 at its 16th percentile, or a catalogue mass so uncertain
  (log-width (ln p84 − ln p16)/2 > 0.12) that lighter companions measured high could explain it.
- **C**: refit run, at least one test fails. Added 2026-12-04: or DR4's own mass at or below
  1.4 at its median.
- **D**: long period, passed catalogue vetting, not refit (cap of 10).
- **E**: short period / scan-law / pile-up regime: mostly spurious, see above.
- **X**: removed by a stage-2 hard exclusion.

Counts in `gaia_ns_candidates.csv` (104 non-BH rows): A 3, B 4, C 3, D 32, E 38, X 24 (before
the 2026-12-04 verification: A 4, B 4, C 2). Tier D holds 32 long-period sources that passed catalogue vetting but were not refit; 5 of them are already published neutron-star candidates (El-Badry, Andrews, Shahaf), which is a useful sanity check on the selection and why they were not given refit slots.

## Orbit refits (10 sources)

Method (`refit.py`, built on `deepdive_099/`): DR4's per-visit astrometry (DataLink
`EPOCH_ASTROMETRY`, anonymous, ~80 s per source, all 12 requests succeeded first try) binned per
transit exactly as DR4's orbit fit used it (`nss_epoch_flags`). For every source the published
orbit reproduces DR4's `obj_func_value` to 1e-7 when the formal errors are used (for the joint
solution of 1850894135919411840 the published value also holds the RV part). All searches then
use the errors with DR4's `astrometric_jitter` added (more conservative). Periods searched
10–3,000 days, every trial period with its own best orbit, then a full non-linear fit started from the three deepest grid minima. (A first version started from one grid point in a ±10% window. At P ~ 1,700–2,000 d that window is narrower than one grid step, so bootstrap fits piled up at its edge and two long-period sources looked unstable when they were not. Fixed, covered by `test_refit.py`, and all 10 refits were rerun.)

| DR4 source_id | tier | binned transits | published χ² reproduced (mine / DR4) | Δχ² vs single star | noise max | best period (d) | scan-angle fakes at P | boot at P | DR4 bootstrap criterion | drop-one-year shift (resolution elements) | blend Δχ² | bootstrap m2 < 1.4 |
|---|---|---:|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 6687541573416724608 | A | 62 | 47.10 / 47.10 | 317,120 | 32 | 1267.2 | 0% | 100% | pass | 0.00 | 246,570 | 1.0% |
| 3723361785181985280 | A | 63 | 56.95 / 56.95 | 4,251 | 33 | 647.7 | 0% | 100% | pass | 0.01 | 3,075 | 0.0% |
| 5256040690352632064 | A | 71 | 53.01 / 53.01 | 1,370 | 28 | 776.4 | 0% | 100% | pass | 0.02 | 987 | 4.5% |
| 4483329000943305344 | A | 73 | 63.59 / 63.59 | 504 | 28 | 733.5 | 0% | 98% | pass | 0.03 | 399 | 0.0% |
| 1850894135919411840 | B | 93 | 91.38 / 107.53 | 305,420 | 29 | 1720.1 | 0% | 100% | pass | 0.02 | 252,060 | 0.5% |
| 1826472402163269120 | B | 105 | 76.09 / 76.09 | 1,410 | 32 | 974.7 | 0% | 100% | pass | 0.03 | 1,177 | 1.5% |
| 5805568321200905728 | B | 102 | 115.44 / 115.44 | 7,304 | 34 | 1224.0 | 0% | 98% | pass | 0.02 | 5,267 | 0.0% |
| 1339962382546739072 | B | 82 | 61.85 / 61.85 | 652 | 30 | 786.9 | 0% | 97% | pass | 0.07 | 506 | 0.5% |
| 1319279645410447744 | C | 104 | 133.18 / 133.18 | 1,621 | 30 | 1715.7 | 0% | 62% | pass | 0.68 | 969 | 0.0% |
| 2820326936759269760 | C | 53 | 32.82 / 32.82 | 821 | 33 | 1047.6 | 0% | 92% | fail | 0.09 | 555 | 6.5% |

(1850894135919411840 is a joint astrometric + RV solution: DR4's value 107.53 includes the RV part, mine is the astrometric part only.)

Notes on the refit columns: "Δχ² vs single star" is how much better the best orbit fits than no
orbit; "noise max" is the largest Δχ² any of 100 pure-noise simulations reached;
"scan-angle fakes at P" is the share of 100 simulated scan-angle signals (same strength as the
orbit) whose best period landed within 3% of P; "boot at P" is the share of 200 bootstrap
resamples at P; "blend Δχ²" is how much worse the best toy blend (a neighbour drifting in and out
of Gaia's measurement window, 0.03–2.5" and all position angles) fits than the orbit.

## Per-candidate evidence

"Independent" below means the evidence does not reuse the astrometric orbit it is testing.
"Circular" means it does (for example a mass computed from the same `a0` the bootstrap resamples).
All refit masses are circular with the catalogue masses in that sense: both come from the same
transits, so their agreement shows the fit is stable, not that the mass is right.

**6687541573416724608 (tier A, the strongest).** G 12.1 F/G dwarf at 354 pc (dust-corrected
BP−RP 0.67, absolute G 4.2, m1 0.95 Msun). P 1267 d, e 0.79, a0 5.51 mas, significance 67.
- Orbit refit: every test passes. The orbit beats "no orbit" by Δχ² 317,000, and no bootstrap
  resample, jackknife or scan-angle fake moves it.
- *Independent*: 39 Gaia epoch RVs, fitted with the astrometric shape held fixed, give an
  amplitude of 21.1 ± 1.5 km/s against 21.7 predicted for a dark companion (ratio 0.97 ± 0.07;
  χ² 41.6 for 37 degrees of freedom, against 270 for a constant velocity). A fake orbit would
  give no swing, and a blend would give a smaller one. A luminous companion would give a
  *larger* one, because then the light centre moves less than the star.
- *Independent, shape as well as size* (added 2026-12-04, `rv_standout.py`): with *nothing*
  fitted except the mean velocity, the predicted curve gives χ² 41.8 for 38 degrees of freedom
  (p = 0.31), and the residuals are random in time order. The swing does not hang on a few
  points: leaving out any one epoch gives 20.5–21.8 km/s, dropping all epochs near periastron
  19.3 ± 2.3, and each half of the data alone 21.7 ± 2.4 and 18.7 ± 2.5. Fitting a full orbit to
  the RVs alone, with no astrometric input, finds P ≈ 1313 d (95% of 200 bootstrap fits land within
  10% of the astrometric 1267 d); its eccentricity and amplitude are poorly pinned (e up to 0.95)
  because few epochs fall near periastron, and the astrometric shape fits only Δχ² 2.9 worse with
  three fewer free parameters. DR4's own line-integral analysis of the same spectra
  (`rvs_two_body_orbit`) gives K 21.1 ± 1.2 km/s, P 1268 d, e 0.77. That is a different method on
  the same data, not a new measurement.
- *Mass without the parallax*: from the RV swing, P, e, the astrometric inclination and m1 alone,
  m2 = 1.32–1.50–1.70 (29% of draws below 1.4). It agrees with the astrometric 1.51–1.58–1.66
  but on its own does not exclude a massive white dwarf. (The first version gave a hand-worked
  "1.50 ± 0.08"; the error was about two times too small.)
- *Independent*: Gaia DR3 had already fitted a joint astrometric + spectroscopic orbit (P
  1125 ± 32 d, e 0.78, a0 5.37 mas, K 23.3 km/s). DR3 covered only ~1,000 days, less than one
  orbit, so the period difference (142 d, 4.4 DR3 errors) is not alarming. With DR3's own a0,
  parallax (2.81 mas) and period, the dark-companion mass would be 1.76 Msun, heavier than DR4's
  1.58, almost entirely because the mass scales as 1/P² and DR3's period was 11% short. SIMBAD
  lists it as SB* UCAC4 251-188563, citing only the DR3 binary catalogue (2023A&A...674A..34G).
  SIMBAD's parallax for it, 4.12 mas, is DR3's single-star value, which the orbit corrupts; the
  orbit solutions give 2.77–2.81 mas. I found no paper discussing it (see Verification, check 3).
- DR4 tried to combine this orbit with the RVs and rejected the combination (`flags` bits 49, 54,
  55: "combination rejected, bad F2"). That sounds bad but carries no information here: DR4 set
  the same bits on 1,171,871 of the 1,172,059 Orbital solutions it tried to combine, including
  all 15 of El-Badry et al.'s neutron-star candidates and all 6 solid black holes it tried.
- High eccentricity: a white dwarf that formed in this orbit would usually have exchanged mass
  with the star and circularised the orbit. e 0.79 fits a neutron star with a birth kick
  better (inferred, the same argument El-Badry et al. make).
- Doubts: the mass is ~1.5 Msun. One single white dwarf needs a ~13% mass overestimate (1% of
  bootstrap orbits fall below 1.4). An inner white dwarf + red dwarf pair is not excluded.
  Gaia light curve: flat (0.7 mmag scatter, 0.5 expected).

**3723361785181985280 (tier A).** G 15.4 K dwarf at 697 pc (BP−RP 1.01, absolute G 6.2, m1
0.74). P 648 d, e 0.27, a0 1.96 mas, significance 52. Refit passes all tests (Δχ² 4,251;
the next-best period is worse by 1,500). Mass 1.59–1.68–1.77 (refit bootstrap 1.61–1.69–1.76,
no samples below 1.4).
- No epoch RVs (too faint for Gaia's spectrometer), no DR3 orbit, nothing in SIMBAD within 3".
  So all the evidence comes from one dataset: Gaia's DR4 astrometry.
- Gaia light curve: slightly variable (3.3 mmag scatter against 1.9 expected), with a weak
  18-day peak. Starspots on a K dwarf are the plain explanation. No eclipses.
- Doubts: no independent check at all. With m1 0.74, a 1.69 Msun companion is ~2.3 times the
  star's mass. A 1.3 Msun white dwarf + ~0.4 Msun M dwarf inner pair would add ~5% of the light
  and is not cleanly excluded.

**5256040690352632064 (tier A).** G 15.7, 1.7 kpc, m1 1.01. P 776 d, e 0.43, a0 0.87 mas,
significance 27. Refit passes (Δχ² 1,370; 99.5% of bootstraps at P). Mass 1.56–1.74–1.95 (3.4%
of draws below 1.4; refit bootstrap 1.57–1.78–1.98, 4.5% below).
- Parallax 0.52 mas (0.58 after the bias correction, error 0.026). The mass scales as
  (a0 / parallax)³, so the bias correction alone is worth ~30% in mass. Circular: the parallax
  comes from the same fit as the orbit.
- No RVs, no DR3 orbit, nothing in SIMBAD. One faint photometric point (−0.13 mag, with 8 times
  the normal error, probably a bad measurement); otherwise flat.

**4483329000943305344 (tier B since 2026-12-04; was A; mass gap if real).** G 16.2, 2.3 kpc,
m1 1.15 (near the 1.2 cut). P 734 d, e 0.56, a0 0.71 mas, significance 16.4. Refit passes
(Δχ² 504; 98.5% of bootstraps at P). Mass 1.86–2.27–2.77 (the first version quoted the refit
bootstrap, 1.96–2.35–2.86, which runs high; see Verification, check 1): above the most massive
known neutron stars at the median.
- Demoted because the mass is uncertain by ±20%. At that precision the number of sources that
  pass the 1.4 cut is no larger than the number of 1.0–1.4 Msun companions expected to be
  measured high (Verification, check 6). So the cut alone says little about this one.
- P 733.5 d is within 0.4% of two years. Two years is not a known Gaia scan-law period and
  there is no pile-up of orbits there (excess 1.07), so this is noted, not counted against it.
- Parallax 0.39 ± 0.038 mas, the weakest in the shortlist. The wide mass range is mostly
  parallax. Not in any list, no RVs, no DR3 orbit, nothing in SIMBAD.
- "Mass-gap" here means the error bar reaches there, not that the object is measured there.

**1850894135919411840 (tier C since 2026-12-04; was B).** G 12.8, 548 pc, m1 1.11. A joint
astrometric + RV solution: P 1720 d, e 0.60, a0 4.16 mas, significance 243. Mass from the
astrometry alone 1.50–1.56–1.62. **DR4's own mass, 1.20–1.39–1.59, is below 1.4 at the median.**
For a joint solution DR4 derives the mass from the RV swing (K 14.8 ± 1.3 km/s, 0.93 of what a
dark companion needs; DR4's line-integral analysis gives 14.3 ± 1.9) and uses `a0` only to limit
the companion's light. The first version ignored DR4's mass column, so this was missed. The two
estimates differ by about one standard deviation and either could be right; a massive white
dwarf fits the RV-based one. Demoted for that reason.
- 48 Gaia epoch RVs give 0.92 ± 0.08 of the predicted amplitude. *Circular*: DR4 used these
  RVs in the orbit.
- No DR3 orbit, which is surprising for a G 12.8 star with a 4 mas wobble, but DR3's ~1,000-day
  span was well short of the 1720-day period. SIMBAD: "BDS 11066 Q", a component of a
  historical visual multiple. The other listed components are ≥ 55" away, and DR4 shows no
  source within 5".
- Doubt: barely one orbit in 1,844 days, so period, eccentricity and a0 trade off against each
  other. The multi-start refit and bootstrap agree (the first bootstrap run did not, because
  of a refit-window bug, now fixed).

**1826472402163269120 (tier B).** G 16.1, 1.4 kpc, m1 0.95. P 975 d, e 0.54, a0 1.22 mas,
significance 25, mass 1.54–1.71–1.90. The refit passes every test.
- DR4 lists a G 20.0 star 1.46" away (parallax 0.11 mas, so a background star, 2.7% of the
  flux). That is close enough to fall in and out of Gaia's measurement window depending on
  scan direction, and the light centre can shift by tens of mas when it does. Such shifts follow
  scan direction rather than a 975-day clock: the scan-angle residual is only 2.3 sigma and the
  toy blend model fits worse by Δχ² 1,177. Still the first thing to check.

**5805568321200905728 (tier B).** G 14.7, 1.1 kpc, m1 1.05. P 1224 d, e 0.71, significance 25,
mass 1.59–1.75–2.14.
- Residuals vary with scan angle at 5.2 sigma (3rd/5th harmonics). The DR4 BH paper treats
  this as fatal only below a one-year period, so it is a doubt here, not a cut. No valid epoch
  RVs despite G 14.7. No DR3 orbit, nothing in SIMBAD.

**1339962382546739072 (tier B).** G 17.3 K dwarf, 1.1 kpc, m1 0.74. P 787 d, e 0.63,
significance 14.4 (just under the 15 used for A), mass 1.77–2.10–2.55 (refit bootstrap
1.91–2.24–2.94). The refit passes. Faint, no RVs possible, nothing in SIMBAD. Mass uncertain by
±18%, so the same up-scatter doubt as 4483329000943305344 applies.

**1319279645410447744 (tier C).** G 16.9 K dwarf, m1 0.74, catalogue P 1716 d. The period is not
pinned: 62% of bootstraps land at P, and dropping single years moves the best period to 2206 or
3947 days. Scan-angle signal 6.7 sigma. The orbit is probably real (Δχ² 1,621), but neither the
period nor the mass (1.93–2.15–2.41) can be trusted.

**2820326936759269760 (tier C, the closest analogue of BHOI-099).** G 18.8 M dwarf at 457 pc
(BP−RP 2.26, absolute G 9.95, m1 0.29). P 1048 d, e 0.50, a0 5.04 mas, significance 16.6, mass
1.68–2.24–3.36.
- The orbit is clearly there (Δχ² 821, against a noise maximum of 33). 92% of bootstraps land
  at P and the jackknife keeps it.
- It fails the DR4 BH paper's bootstrap criterion. The bootstrap a0 scatters wider than
  the published error (84th percentile 6.19 mas against 5.04 ± 0.30), and the period's 84th
  percentile sits 2.4 published errors high. With only 53 transits on a faint star, the
  catalogue uncertainties look too small. The scatter is upward, towards *heavier*
  companions, so it does not argue for a white dwarf.
- Around a 0.29 Msun star, any normal star (or pair) heavy enough would outshine it many times,
  so if the orbit and parallax hold, the companion is a compact object. It is the system most
  worth a proper look, and the one least supported by the current numbers.

## White dwarfs, white-dwarf pairs and hidden inner binaries

The question for each survivor: could the "dark" companion be
- **one massive white dwarf** (≤ ~1.35 Msun)? Only if the mass is overestimated. The refit
  bootstrap gives the share of orbits below 1.4 Msun (column `refit_boot_m2_frac_lt_1p4`;
  the catalogue Monte Carlo's is `m2_cat_frac_lt_1p4`): 0–7% for the shortlist. This is the main residual risk for every candidate with a 16th percentile
  below ~1.6.
- **two white dwarfs in a close inner orbit** (total up to ~2.5 Msun, nearly dark)? Gaia cannot
  tell. Such a pair would need two ~0.7–1.0 Msun white dwarfs and a triple history that left the
  outer low-mass star intact; rare, but not excluded for any candidate. Only RVs of the
  visible star over many epochs (no short-period residual) or a UV detection of a hot white
  dwarf could speak to it, and neither was available here.
- **an inner pair of normal stars** (a triple)? Excluded by the AMRF class-III step for all: two
  main-sequence stars of the needed total mass would add enough light to shrink the photocentre
  orbit below what is seen. For the M dwarf 2820326936759269760 any such pair would outshine the
  star 65 times over.
- **an inner white dwarf + faint red dwarf**? For the G-type primaries a 1.2–1.3 Msun white dwarf
  plus a ≤ 0.3 Msun red dwarf adds only ~1% light and could imitate a 1.5–1.6 Msun companion.
  Not excluded for those with masses near 1.5; harder for the ~1.7–2.3 Msun ones.

## What was not checked, and what failed

- **No spectra, no new RVs, no ground-based RV archives** (APOGEE/LAMOST/GALAH/RAVE matching
  was done for the BH table, not here). Only Gaia's own epoch RVs, which exist for G ≲ 14.5:
  2 of 10 refit sources.
- **No UV, IR, X-ray or radio checks** (GALEX for hot white dwarfs, WISE excess, eROSITA) in
  the first pass. Done on 2026-12-04 for the ten; see Verification, check 3.
- **Light curves**: Gaia DR4 G-band epoch photometry only (~70–120 points over ~1,900 days) for
  the 10 refit sources. No TESS, ZTF or ASAS-SN. At periods of 650–1,700 d a dark companion
  predicts no photometric signal, so this only looks for signs of a hidden inner binary
  (eclipses, short periods). Nothing clear: one 0.13-mag faint point (with 8x the usual error,
  probably bad) on 5256040690352632064; low-amplitude variability (~2–3 mmag) on
  3723361785181985280 with a weak 18-day periodogram peak (could be spots on an active K dwarf).
- **Services**: ESA archive TAP returned HTTP 429 (anonymous job queue full) every time; CDS
  VizieR returned 404 / timed out; an AIP TAP cone query never completed (the DR4 bucket was
  used instead). DR4's environment table returned no rows for any of the 129 sources (a real
  empty answer from a successful read, not a failure, but it says nothing).
- **Refits** were capped at 10 of the 42 long-period (tier A–D) sources. The other 32 (tier D)
  are ranked by significance in the CSV.
- The m1 values are DR4's isochrone masses taken at face value (with their errors). A wrong m1,
  e.g. for a metal-poor or slightly evolved star, moves m2 roughly in proportion.

## Reproduce

```
export ODDBALL_DATA=/path/to/data
uv run python -I spikes/gaia_bh/ns_search/fetch_nss.py          # DR4 NSS tables (~1.6 GB)
uv run python -I spikes/gaia_bh/ns_search/lit.py                # literature lists -> results/
uv run python -I spikes/gaia_bh/ns_search/select_dark.py        # stage 1 (add --reuse-mc to reuse draws)
uv run python -I spikes/gaia_bh/ns_search/fetch_stage2.py       # gaia_source etc. for the 129
uv run python -I spikes/gaia_bh/ns_search/vet.py
uv run python -I spikes/gaia_bh/ns_search/lit_check.py          # SIMBAD
uv run python -I spikes/gaia_bh/ns_search/dr3_nss.py            # DR3 orbits (AIP TAP)
uv run python -I spikes/gaia_bh/ns_search/rv_epochs.py          # Gaia epoch RVs
uv run python -I spikes/gaia_bh/ns_search/epochs_fetch.py <ids> # per-visit astrometry
uv run python -I spikes/gaia_bh/ns_search/refit.py <id> [--solution-type AstroSpectroSB1]
uv run python -I spikes/gaia_bh/ns_search/lc_gaia.py <ids>
uv run python -I spikes/gaia_bh/ns_search/neighbours.py <ids>
uv run python -I spikes/gaia_bh/ns_search/recovery.py
uv run python -I spikes/gaia_bh/ns_search/mass_cov.py          # covariance masses (verification)
uv run python -I spikes/gaia_bh/ns_search/rv_standout.py        # RV shape test, 6687541573416724608
uv run python -I spikes/gaia_bh/ns_search/upscatter.py          # up-scatter count by mass precision
OPENBLAS_NUM_THREADS=1 uv run python -I spikes/gaia_bh/ns_search/refit.py <control id>  # x8
uv run python -I spikes/gaia_bh/ns_search/control.py            # control refits -> results/
uv run python -I spikes/gaia_bh/ns_search/make_candidates.py
uv run python -I spikes/gaia_bh/ns_search/figures.py
uv run pytest spikes/gaia_bh/ns_search
```
