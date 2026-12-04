# Gaia DR4: dark 1.4–5 solar-mass companions to low-mass stars (a first-pass neutron-star search)

> **Correction, 4 Dec 2026 (late).** Two statements made below are wrong for the strongest candidate,
> Gaia DR4 6687541573416724608, and are corrected here.
> - **It is a known candidate under spectroscopic follow-up.** El-Badry et al. 2026 ("Spectroscopic
>   follow-up of compact object binary candidates from Gaia DR3", Open Journal of Astrophysics 9,
>   arXiv:2608.06453) list it in their table of astrometrically selected candidates (DR3 orbit, P = 1125 d,
>   e = 0.78) with spectroscopy "MagE, FEROS" and the note "RV follow-up incomplete". Checked against the
>   paper's LaTeX source. The other nine IDs do not appear in that paper's tables.
> - **Ground-based spectra do exist in a public archive.** The ESO raw archive holds three FEROS science
>   exposures of it: 2022-08-24 and 2022-11-21 (programmes 0109.A-9001 and 0110.A-9014, 1200 s each) and
>   2023-06-15 (0111.A-9003, 1800 s), with the Gaia source ID in the target name. The "Archive sweep"
>   section below reported none; its ESO query missed them. A direct query of `dbo.raw` by position
>   returns them. Every "no ground-based spectrum exists" statement below is wrong for this star, and the
>   sweep's ESO result for the other nine is being re-checked.
> - What this write-up adds for that star is therefore limited to: the DR4 orbit, the test against Gaia's
>   epoch radial velocities, and the velocity forecast.
> - **Update, 4 Dec 2026 (night): there are four FEROS exposures, not three** (a 2023-05-08, 1800 s
>   exposure was also missed), and ESO publishes reduced spectra of three of them. The sweep's ESO
>   bug is fixed (FEROS frames are listed 1–2′ from their targets; the old search radius was 15″);
>   the other nine still have none. Velocities measured from those spectra agree with the DR4 orbit
>   and rule out the DR3 one; see
>   [Ground-based FEROS spectra of the standout](#ground-based-feros-spectra-of-the-standout-4-dec-2026)
>   at the end. That section also finds the forecast band below (+17.3 ± 0.3 km/s) about five
>   times too narrow.


Status: **first pass, one session, 2026-12-03.** A search of Gaia DR4's binary-star tables for
normal low-mass stars that orbit something heavier than ~1.4 solar masses (Msun) that gives no
light: a neutron star, or a "mass-gap" object up to ~5 Msun. The template is Gaia-BHOI-099
(DR4 5476577876477650944), a 0.17 Msun red dwarf with a ~2–3.6 Msun dark companion
([`gaia_bh_099.md`](gaia_bh_099.md)). DR4's black-hole table (126 rows) is excluded.
**Nothing here is a discovery claim.** Every candidate below is an orbit fitted by Gaia that
needs spectra (radial velocities over a year or more) before anyone should call it a neutron star.

**Checked again on 2026-12-04** (section "Verification, 4 Dec 2026" at the end). Changes: one
candidate moved from B to C (DR4's own mass for it is below 1.4 Msun), one moved from A to B (its
mass is too uncertain), two literature citations were described wrongly and are corrected, the
mass columns are now labelled by method, and one missed catalogue (Mueller-Horn et al. 2026)
turns out to list the top candidate, unflagged. UV and infrared photometry show no excess, which
rules out only a hot white dwarf. The shortlist below is the corrected one.

Code: `spikes/gaia_bh/ns_search/`. Tables: `results/gaia_bh/gaia_ns_candidates.csv` (104 rows, one
per source that reached the last catalogue step, with tier and reason),
`results/gaia_bh/gaia_ns_recovery.csv` (where each known object drops out),
`results/gaia_bh/ns_literature_lists.csv` (the published lists checked against). Intermediate
outputs: `outputs/gaia_bh/ns_search/` (not committed). Downloads: `<data>/gaia_dr4/ns_search/`
(1.5 GB on disk: the DR4 orbit and mass tables, per-visit astrometry, light curves).

## The shortlist

| Tier | DR4 source_id | dist (pc) | G | P (d) | e | m1 (Msun) | dark m2 (Msun), the quoted value | DR4's own m2 | refit bootstrap m2 (stability check) | significance | biggest doubt |
|---|---|---:|---:|---:|---:|---|---|---|---|---:|---|
| A | 6687541573416724608 | 354 | 12.1 | 1267 | 0.79 | 0.95 (0.88–1.04) | 1.51–1.58–1.66 | 1.51–1.58–1.65 | 1.50–1.58–1.67 | 67 | ~1.5 Msun: a 1.3 Msun white dwarf needs a ~13% overestimate; the mass from the RV swing alone (no parallax) is 1.32–1.50–1.70; already in Mueller-Horn et al. 2026's DR3 catalogue (unflagged) |
| A | 3723361785181985280 | 697 | 15.4 | 648 | 0.27 | 0.74 (0.72–0.75) | 1.59–1.68–1.77 | 1.59–1.68–1.78 | 1.61–1.69–1.76 | 52 | no RV check possible (G 15.4); mild photometric variability |
| A | 5256040690352632064 | 1714 | 15.7 | 776 | 0.43 | 1.01 (0.85–1.03) | 1.56–1.74–1.95 | 1.60–1.78–2.00 | 1.57–1.78–1.98 | 27 | 1.7 kpc: parallax 0.52 mas, mass rests on it; 3.4% of mass draws < 1.4 |
| B | 1826472402163269120 | 1400 | 16.1 | 975 | 0.54 | 0.95 (0.86–1.02) | 1.51–1.69–1.89 | 1.50–1.68–1.89 | 1.54–1.71–1.90 | 25 | G 20.0 star 1.46" away, with a similar parallax (perhaps a wide companion) |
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
- **Mueller-Horn et al. 2026 (A&A 709, A62; VizieR J/A+A/709/A62)**, added 2026-12-04: ~40,700
  DR3 stars (red-giant and main-sequence samples) modelled as dormant compact-object binary
  candidates from their single-star astrometric and RV noise, each with a fitted period and
  companion mass. Missed in the first pass. **6687541573416724608 is in it** (main-sequence
  table: P 714 d, m2 1.36 +1.37/−0.68, quality flag False); none of the other 103 rows of the
  candidate CSV is (`lit_muellerhorn.py`).
- **DR4 BH paper (arXiv:2612.04279)** and its 126-row table, including refuted rows: none of the
  shortlist is in it.
- The DR4 table `nss_orbital_alternative_validation_criteria_k1_a0` looked like a candidate list
  but is the exoplanet/brown-dwarf validation table (masses in Jupiter masses). Not used.

"Not in the lists I checked" below means: not in any of the above (by DR4 id, after mapping DR3
ids through DR4's `Dr3Neighbourhood`) except where Mueller-Horn 2026 is named, not in the BH
table, and SIMBAD (CDS, by `Gaia DR3` id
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
  orbit solutions give 2.77–2.81 mas. I found no paper discussing it (Verification, checks 2–3).
  It is, though, one of ~19,700 main-sequence stars in Mueller-Horn et al. 2026's catalogue of
  possible dormant compact-object hosts, fitted there from DR3's single-star data (with the
  corrupted 4.12 mas parallax) at P 714 d and m2 1.36 +1.37/−0.68, quality flag False. Likely
  reason the DR3 neutron-star searches passed it over: Shahaf et al. 2023, the parent sample of
  El-Badry et al. 2024, dropped every DR3 orbit with P > 1000 d, and DR3's was 1125 d.
- *SED* (added 2026-12-04): GALEX NUV 16.08, no FUV detection, 2MASS and WISE to W3. No UV or
  infrared excess; the NUV matches a star of its metallicity ([Fe/H] about −0.5 to −0.8). This
  excludes only a white dwarf hotter than ~25,000 K. Gaia's spectra suggest log g ≈ 4.0, and
  DR3's isochrone m1 was 1.08 rather than DR4's 0.95; if so, m2 rises to ~1.67.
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
  the catalogue Monte Carlo's is `m2_cat_frac_lt_1p4`): 0–7% for the shortlist. This is the
  main residual risk for every candidate with a 16th percentile below ~1.6.
- **two white dwarfs in a close inner orbit** (total up to ~2.5 Msun, nearly dark)? Gaia cannot
  tell. Such a pair would need two ~0.7–1.0 Msun white dwarfs and a triple history that left the
  outer low-mass star intact; rare, but not excluded for any candidate. Only RVs of the
  visible star over many epochs (no short-period residual) or a UV detection of a hot white
  dwarf could speak to it. GALEX measured three of the ten (6687…, 1850…, 5805…) and sees no
  excess, but that only excludes white dwarfs hotter than ~25,000 K (Verification, check 3).
- **an inner pair of normal stars** (a triple)? Excluded by the AMRF class-III step for all: two
  main-sequence stars of the needed total mass would add enough light to shrink the photocentre
  orbit below what is seen. For the M dwarf 2820326936759269760 any such pair would outshine the
  star 65 times over.
- **an inner white dwarf + faint red dwarf**? For the G-type primaries a 1.2–1.3 Msun white dwarf
  plus a ≤ 0.3 Msun red dwarf adds only ~1% light and could imitate a 1.5–1.6 Msun companion.
  Not excluded for those with masses near 1.5; harder for the ~1.7–2.3 Msun ones.

## What was not checked, and what failed

- **No spectra, no new RVs.** Ground-based RV archives (APOGEE, LAMOST, GALAH, RAVE, SB9) were
  searched on 2026-12-04: one LAMOST epoch for 1850894135919411840, nothing for the others.
  Extended later the same day to SDSS-V DR19, Gaia-ESO and the ESO, MAST and Keck archives
  (Archive sweep, below): still nothing else. Only Gaia's own epoch RVs, which exist for G ≲ 14.5:
  2 of 10 refit sources.
- **No UV, IR, X-ray or radio checks** (GALEX for hot white dwarfs, WISE excess, eROSITA) in
  the first pass. Done on 2026-12-04 for the ten; see Verification, check 3 (UV, IR) and
  Archive sweep (X-ray, radio, gamma rays, pulsars).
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

## Verification, 4 Dec 2026

A second pass, made to try to break the list before it goes online. Everything here was rerun
from the same downloads plus the new queries named below. Code added: `mass_cov.py`,
`rv_standout.py`, `upscatter.py`, `control.py`, `uv_check.py`, `lit_muellerhorn.py`, tests in
`test_verify.py`; `make_candidates.py`
gained the new columns and two tier rules.

**What changed, in short.**
- 1850894135919411840: B → **C**. DR4's own mass for it is 1.20–1.39–1.59 Msun.
- 4483329000943305344: A → **B**. Its mass is too uncertain (±20%) for the 1.4 cut to mean much.
- 1339962382546739072 stays B, with the same extra doubt.
- Mass columns renamed by method, and DR4's own masses added. The "discrepancy" between the two
  mass ranges is explained below; neither range puts any shortlist source below 1.4 at its 16th
  percentile, but DR4's own mass does for 1850894135919411840.
- Two citations were described wrongly (Bashi et al.'s method; arXiv:2612.03980 has no list).
- One piece of prior art was missed: 6687541573416724608 is listed (unflagged, mass 1.36
  +1.37/−0.68) in Mueller-Horn et al. 2026's catalogue of ~40,700 DR3 dark-companion host
  candidates. It is still not singled out anywhere, but "in no published list" was wrong.
- No UV or infrared excess for any star GALEX or WISE measured, but this rules out only a hot
  (> ~25,000 K) white dwarf, so the white-dwarf question stays open for all ten.
- New tier counts: A 3, B 4, C 3 (were A 4, B 4, C 2). No source was removed outright.

### Check 1: the two mass ranges

The first version quoted two ranges, e.g. for 4483329000943305344 1.86–2.27–2.77 ("catalogue")
and 1.96–2.35–2.86 ("refit bootstrap"). Both use the same m1 (DR4's, split-normal between its
lower and upper values), the same per-source parallax bias and the same 7 µas systematic. They
differ in how the orbit's uncertainty is drawn:

- **Catalogue**: `a0`, parallax and period drawn independently around DR4's published values.
- **Refit bootstrap**: transits resampled and the whole orbit refitted, 200 times.
- **New, covariance** (`mass_cov.py`): the full 12-parameter uncertainty of the per-visit fit,
  drawn around the published orbit. Its `a0` and parallax errors match DR4's published errors to
  four digits for all 10 sources, so it is the same error model DR4 used.

What the comparison shows:
- Ignoring the correlation between `a0` and parallax (the catalogue method) changes nothing that
  matters: the correlation is −0.33 to +0.08, and shuffling it away moves the masses by < 0.01.
- The gap comes from *where the draws are centred*. DR4 fits the orbit as four "Thiele-Innes"
  numbers, and `a0` is a length built from them. Random scatter in those four numbers always
  makes the length come out larger on average, so draws made in that space (the covariance
  method, and in effect the bootstrap) sit above the published `a0`: by 2.3% in `a0` (5% in mass)
  for 4483329000943305344, and by nothing for the precise 6687541573416724608. The published
  `a0` is the best-fit value, and the true `a0` is if anything a little *smaller* than it, for
  the same reason. The bootstrap also adds a few wild resamples (e up to 0.97).
- So the catalogue range is the defensible one and is the quoted value. It also agrees with
  DR4's own `nss_masses` to ~0.01 Msun for every Orbital solution. The bootstrap range is kept as
  a check that the orbit is stable, not as a mass.

| DR4 source_id | quoted (catalogue) | covariance | refit bootstrap | DR4's own | 2.3rd pct (catalogue) |
|---|---|---|---|---|---:|
| 6687541573416724608 | 1.51–1.58–1.66 | 1.51–1.59–1.66 | 1.50–1.58–1.67 | 1.51–1.58–1.65 | 1.45 |
| 3723361785181985280 | 1.59–1.68–1.77 | 1.61–1.71–1.82 | 1.61–1.69–1.76 | 1.59–1.68–1.78 | 1.50 |
| 5256040690352632064 | 1.56–1.74–1.95 | 1.59–1.78–2.01 | 1.57–1.78–1.98 | 1.60–1.78–2.00 | 1.38 |
| 4483329000943305344 | 1.86–2.27–2.77 | 1.96–2.38–2.96 | 1.96–2.35–2.86 | 1.87–2.27–2.81 | 1.56 |
| 1826472402163269120 | 1.51–1.69–1.89 | 1.51–1.70–1.92 | 1.54–1.71–1.90 | 1.50–1.68–1.89 | 1.35 |
| 5805568321200905728 | 1.57–1.71–1.86 | 1.56–1.71–1.87 | 1.59–1.75–2.14 | 1.57–1.72–1.87 | 1.44 |
| 1339962382546739072 | 1.77–2.10–2.55 | 1.80–2.15–2.60 | 1.91–2.24–2.94 | 1.78–2.11–2.55 | 1.49 |
| 1850894135919411840 | 1.50–1.56–1.62 | 1.50–1.56–1.62 | 1.52–1.57–1.63 | **1.20–1.39–1.59** | 1.44 |
| 1319279645410447744 | 1.84–2.14–2.51 | 1.90–2.18–2.52 | 1.93–2.15–2.41 | 1.87–2.13–2.47 | 1.61 |
| 2820326936759269760 | 1.57–1.95–2.46 | 1.60–2.03–2.61 | 1.68–2.24–3.36 | 1.53–1.94–2.51 | 1.26 |

Below 1.4 Msun: no source at the 16th percentile in any of the three astrometric methods. At the
2.3rd percentile (two standard deviations) 5256040690352632064, 1826472402163269120 and
2820326936759269760 go below 1.4. **DR4's own mass puts 1850894135919411840 below 1.4 at the
median** (it is a joint astrometric + RV solution, and DR4 takes the mass from the RV swing).
That source is now tier C (new rule: DR4's own median ≤ 1.4 → C; its 16th percentile ≤ 1.4 →
a B doubt, which no other refit source triggers). For 6687541573416724608 the mass from its RV
swing alone (no parallax) is 1.32–1.50–1.70: consistent, but on its own not above 1.4.

**The visible star's mass.** DR4's m1 for all ten lies 0.01–0.25 Msun *below* the mass of an
average solar-metallicity dwarf of the same colour (they sit 0.2–0.6 mag below the average dwarf
sequence for nine of the ten, as mildly metal-poor stars do). A heavier m1 would make m2 heavier, so DR4's choice is
the cautious one. If the stars were more metal-poor than DR4 assumed, m1 would drop: 15% less m1
lowers m2 by 3–7% (6687541573416724608 to 1.48, 3723361785181985280 to 1.58 at the median). A
spectrum (metallicity) is needed to close this.

### Check 2: citations

All eight cited arXiv ids exist and were fetched from arxiv.org (source files included). None of
the ten source ids appears anywhere in any of them (checked as text, with TeX line breaks, and by
the first 12 digits).
- **arXiv:2612.02782** (Bashi et al., 1 Dec 2026): real, and its table of 41 DR4 sources was the
  one cross-matched. Its method was misdescribed (line-integral analysis of the RVS
  cross-correlation functions, not line-profile RVs); fixed in "Prior art". Its cut
  (f(M)/sin³i ≥ 1.46) means none of the shortlist *could* be in it, so its absence says nothing.
  All 41 ids were checked to exist in DR4's orbit table, so the cross-match itself was sound.
- **arXiv:2612.03980** (Pallathadka, 2 Dec 2026): a single-author theory paper on why unseen
  companions of extremely-low-mass white dwarfs must be compact. It does not use DR4 and has no
  source list. The write-up called it a checked list. Corrected: nothing was cross-matched.
- **arXiv:2611.36976** (Nelemans et al., 27 Nov 2026): real despite the high number; 38 Gaia ids
  in its source; none of ours.
- **arXiv:2612.04279** (DR4 black holes), **2405.00089** (El-Badry 2024), **2209.00828** and
  **2309.15143** (Shahaf 2023, 2024), **2207.00680** (Andrews 2022): all real and as described.
  Shahaf 2023's full 177-row table is online-only at the journal; the copy used here came from
  the earlier session and was not re-fetched.
- **Other DR4 papers, 30 Nov – 3 Dec** (astro-ph.SR, GA, HE listings; arXiv search for
  "Gaia DR4"): 2612.04307 (cluster origin of the DR4 black holes, no ids), 2612.02630 (method
  for partial orbits, no ids), 2612.04044 (DR4 microlensing, 1,360 events), 2612.03650 (DR4
  mass-luminosity relation, 60 ids), 2612.04293, 2612.03619, 2612.02820, 2612.03528,
  2612.02792, 2612.03434 and 2611.35085. Their source files and tables were searched: none of
  the ten ids. No DR4 neutron-star paper and no DR4 binary-star overview paper had appeared by
  the 3 Dec announcement. The 4 Dec announcement was not yet out when checked, and the arXiv
  search for "neutron star" + "Gaia" was rate-limited (HTTP 429), so a paper with a generic
  title from 30 Nov – 2 Dec could have been missed.
- **Web search** for each id (and "Gaia DR3 <id>"): nothing about any of the ten.
- **ADS full text:** not possible without an API token (the public pages refuse automated
  requests). Not done.

### Check 3: per-candidate literature and catalogue search

Cone searches (5″ unless stated) around all ten, on the Harvard SIMBAD mirror and two VizieR
mirrors (CfA and IDIA; CDS Strasbourg itself returned "page unavailable" all day), plus the
ESA Gaia DR3 tables and MAST for GALEX coverage. Downloads are under
`<data>/gaia_dr4/ns_search/verify_cones/`. The targeted queries agree between the two mirrors.

**No match for any of the ten** in: SB9 (spectroscopic binary orbits); LAMOST DR2–DR7, GALAH
DR3, APOGEE DR17, RAVE DR6 (RV surveys); the Gaia white-dwarf catalogues (Gentile Fusillo 2021;
Jiménez-Esteban 2023); X-ray (ROSAT 2RXS and bright/faint, Swift 2SXPS, XMM 4XMM-DR12/13,
Chandra CSC 2.0, eRASS1); variability (VSX, ASAS-SN, ZTF periodic, Gaia DR3 variability);
Shahaf 2023's compact-companion table; a post-common-envelope binary list (Yamaguchi 2024).
eRASS1 covers only l > 180°, so its silence counts for 3723…, 5256… and 5805… only.

| Source | SIMBAD | Other findings |
|---|---|---|
| 6687541573416724608 | UCAC4 251-188563, "SB*", 1 ref (the DR3 multiplicity overview) | DR3 orbit (check 4); **listed in Mueller-Horn et al. 2026** (below); GALEX NUV, no excess (below) |
| 3723361785181985280 | none | not in GALEX's footprint; eRASS1 not detected |
| 5256040690352632064 | none | GALEX NUV not detected (127 s, near the limit at ~3.8 kpc, says little) |
| 4483329000943305344 | none | not in GALEX's footprint; a G 18.1 source 5.3″ away |
| 1850894135919411840 | BDS 11066 Q (component Q of a visual multiple, 19.9″ from B), 0 refs | one LAMOST DR11 spectrum (2022-10-23): F6, Teff 6283, [Fe/H] −0.15, RV −12.6 ± 2.7 km/s, close to Gaia's mean −14.2; in Green et al. 2023's TESS ellipsoidal list at 5.75 d but with score 0.0 (not credible); GALEX NUV, no excess |
| 1826472402163269120 | none | a G 20.0 source 1.47″ away with similar parallax (0.89 vs 0.94 mas); not in GALEX's footprint |
| 5805568321200905728 | none | GALEX NUV, no excess; eRASS1 not detected |
| 1339962382546739072 | none | LAMOST input catalogue only (no spectrum); GALEX NUV/FUV covered, not detected (expected for G 17 K star) |
| 1319279645410447744 | none | SDSS photometry (spectra not checked); GALEX covered, not detected (expected) |
| 2820326936759269760 | none | GALEX 80 s NUV, not detected (expected for an M dwarf) |

**Prior art missed in the first pass: Mueller-Horn et al. 2026** (A&A 709, A62; VizieR
J/A+A/709/A62). It lists ~40,700 Gaia DR3 stars (21,028 red giants, 19,664 main-sequence) as
dormant compact-object binary candidates, each with a fitted period and companion mass; judging
from its columns (RUWE, RV amplitude, fitted inclination) the fit models the excess noise of
DR3's single-star astrometry and RVs. 6687541573416724608 is in its main-sequence table: period 714 d (+1008/−418),
companion 1.36 Msun (+1.37/−0.68), P(M2 > 3) = 0.1, final quality flag **False**. That fit used
DR3's single-star parallax (4.12 mas, RUWE 13), which the orbit shows is wrong. None of the
other 103 rows of the candidate CSV is in either table (`lit_muellerhorn.py`,
`results/gaia_bh/gaia_ns_muellerhorn26.csv`). So the star is catalogued as one of tens of
thousands of possible dark-companion hosts, with a mass that could be anything from a white
dwarf to 2.7 Msun, but it has not been singled out. The paper itself was not read (only the
VizieR table), and its arXiv id was not found.

**UV check for hot white dwarfs** (`uv_check.py`, `results/gaia_bh/gaia_ns_uv_check.csv`). A
hot white dwarf adds near-UV light; a neutron star adds nothing. GALEX measured three of the
ten: 6687… (NUV 16.08), 1850… (17.34) and 5805… (19.42); none has an FUV detection. The other
seven are outside GALEX's footprint or too faint to have been detected. Compared with the 12
El-Badry 2024 neutron-star candidates that have NUV, at the same dereddened colour:
1850… is +0.13 mag (fainter, no excess), 5805… −0.04, and 6687… −0.53 mag (brighter, 1.2 times
the 0.45-mag scatter of the comparison stars). The comparison is crude (12 stars, a straight
line, metallicity ignored). For 6687… a better test exists: Lu et al. 2024 derive a metallicity
of [Fe/H] −0.78 from its UV colour, matching the −0.45 to −0.69 from Gaia's spectra and
photometry. Metal-poor stars are brighter in the UV, so its NUV is what a metal-poor star
alone should give.

What this rules out is narrow. A 1.3 Msun white dwarf is tiny (~0.0045 Rsun). At 354 pc
(6687…) a blackbody that size gives FUV ≈ 19.3 at 30,000 K and 21.0 at 20,000 K, and NUV
≈ 19.3 and 20.5. GALEX's FUV limit there is ~19.9 mag. In NUV even a 30,000 K white dwarf
would add only ~5% (0.06 mag) to the star's 16.08, far inside the ~0.5-mag uncertainty of what
the star alone should give. So only a white dwarf hotter than ~25,000 K is excluded (by FUV). A massive white dwarf cools below that in a few hundred million
years, so **the UV data do not rule out a white-dwarf companion for any candidate**. The same
was true for El-Badry et al.'s sample, who relied on mass and eccentricity, not UV.

### Check 4: 6687541573416724608 in detail

Re-derived independently of the first pass (`rv_standout.py`, figure
[`gaia_ns_rv_6687541573416724608.png`](../img/gaia_ns_rv_6687541573416724608.png)):
- **Orbit from the per-visit astrometry**: the refit reproduces DR4's χ² (47.10) and finds the
  same orbit from a search over 10–3,000 d. The linearised errors match DR4's published ones.
- **RVs in phase, not just amplitude**: the 39 valid epoch RVs (rv_validity_flag true; errors
  2.4–10.5 km/s plus a 0.5 km/s floor) against the predicted curve with nothing fitted but the
  mean velocity: χ² 41.8 for 38 degrees of freedom (reduced χ² 1.10, p = 0.31). A constant
  velocity gives 270. The other choice of node (ω as tabulated rather than ω + 180°, which
  astrometry alone cannot tell apart) gives 983, so the RVs also pick the node. Residual signs
  are random in time (20 runs, 20.2 expected). The swing survives leaving out any one epoch
  (20.5–21.8 km/s), dropping all epochs within 0.1 in phase of periastron (19.3 ± 2.3), and
  using either half of the time series (21.7 ± 2.4, 18.7 ± 2.5).
- **RVs alone**: a full orbit fitted only to the RVs finds P 1313 d (bootstrap 1203–1287–1318;
  95% within 10% of the astrometric 1267 d). Its eccentricity (0.83–0.97) and amplitude
  (19–60 km/s) are poorly pinned, because periastron is sparsely sampled. The astrometric shape
  is only Δχ² 2.9 worse with three fewer free parameters, so the two agree.
- **DR4's line-integral orbit** from the same spectra: K 21.1 ± 1.2 km/s, P 1268 d, e 0.77,
  ω 242° (the astrometric ω + 180° = 244°). Same data, different method; it agrees.
- **Single-lined?** DR4's `fraction_double_lined` is 0.0 (no transit flagged double-lined);
  `vbroad` is not given; `rv_renormalised_gof` is 12.8 (expected for a star whose velocity
  changes); 7 of 39 transits were deblended from a neighbour's spectrum in the line-integral
  analysis. Nothing points to a second set of lines, but Gaia's RVS spectra are low resolution
  and a companion ≥ 3 mag fainter would not show. A ground-based spectrum is the real test.
- **Mass without the parallax**: 1.32–1.50–1.70 Msun (29% below 1.4), from K, P, e, the
  astrometric inclination and m1. Consistent with the astrometric 1.51–1.58–1.66; it confirms
  the scale of the astrometric mass to ~7% but does not by itself rule out a white dwarf.
- **DR3**: an AstroSpectroSB1 orbit, P 1125 ± 32 d, e 0.78, a0 5.37 mas, parallax 2.81 mas,
  K 23.3 km/s. Its dark-companion mass would be 1.76 Msun (higher, mostly because the shorter
  period enters as 1/P²). DR3 had less than one orbit, so the DR4 period is the one to trust.
  It is in none of the DR3 lists checked (El-Badry 2024 and its 60 follow-up targets, Shahaf
  2023 and 2024, Andrews 2022) and no paper mentions its id (check 2). The likely reason it was
  missed: Shahaf et al. 2023, whose sample El-Badry et al. followed up, removed every DR3 orbit
  with P > 1000 d (their Sect. 2, "longer than the time span of the data"), and DR3's period
  for this star was 1125 d. El-Badry et al. added some P > 1000 d targets by hand; this was not
  one of them. Why Andrews et al. 2022 did not list it was not checked.
- **DR4's "combination rejected" flags** (bits 49, 54, 55): DR4 tried an astrometric + RV joint
  orbit and rejected it for a large goodness-of-fit. This is not specific: the same bits are set
  on 1,171,871 of the 1,172,059 Orbital solutions DR4 tried to combine, including all 15 of
  El-Badry's neutron-star candidates and the 6 solid black holes it tried. It carries no
  information about this source.
- **SED**: 2MASS J H Ks 11.13 / 10.83 / 10.79, AllWISE W1 W2 W3 10.74 / 10.77 / 10.72 ± 0.10 (W4
  only an upper limit). Ks − W3 = 0.07 ± 0.10: a plain photosphere, no infrared excess, so no
  dusty disc or cool luminous companion; J − Ks 0.34 fits a G dwarf. The optical and UV are
  covered above. A cool red dwarf in an inner pair (≤ 0.3 Msun) would add ~3% in Ks (0.03 mag),
  which these data cannot see. Gaia's spectra give Teff 6408 K, log g 4.0, [M/H] −0.45 (GSP-Spec)
  or 5919 K, 3.94, −0.69 (GSP-Phot): metal-poor and possibly slightly evolved. DR3's isochrone
  mass was 1.08 Msun against DR4's 0.95 (0.88–1.04). If 1.08 is right, the dark mass rises from
  1.58 to ~1.67 Msun; the m1 uncertainty for this star pushes the mass up, not down.

### Check 5: control test

The first version's control was weak: all 14 "refuted" rows of the DR4 black-hole table that
reach catalogue step 5 have P < 130 d, so the period rule puts them in tier E and the refit is
never tested. This time the per-visit refit was run on six refuted rows *with the period rule
switched off*, and on two solid rows in the same period range (`control.py`,
`results/gaia_bh/gaia_ns_control.csv`).

| Row | DR4 verdict | P (d) | significance | refit |
|---|---|---:|---:|---|
| Gaia-BHOI-122 | refuted, bad bootstrap | 124 | 16.8 | fail (search prefers 3545 d; bootstrap; scan-angle fakes; jackknife). DR4's χ² was not reproduced (99.5 vs 80.5), so this one is not a clean test |
| Gaia-BHOI-050 | refuted, bad bootstrap | 107 | 17.3 | fail (bootstrap: 73% at P, criterion fails) |
| Gaia-BHOI-089 | refuted, bad bootstrap | 83 | 14.7 | fail (bootstrap 52%; jackknife) |
| Gaia-BHOI-060 | refuted, bad bootstrap | 42 | 12.6 | fail (search prefers 404 d; bootstrap; scan-angle fakes; jackknife) |
| Gaia-BHOI-069 | refuted, RVs do not move | 42 | 15.3 | fail (bootstrap criterion; scan-angle fakes 5%) |
| Gaia-BHOI-087 | refuted, bad bootstrap | 1746 | 7.5 | fail (bootstrap: 17% at P) |
| Gaia-BH22 | solid | 104 | 16.6 | pass |
| Gaia-BH11 | solid | 164 | 22.2 | pass |

So the refit rejects all six known-bad orbits and keeps both known-good ones, without help from
the period rule. Limits, stated plainly: the numbers are small; five of the six were refuted by
DR4 for a bad bootstrap and my bootstrap test copies DR4's criterion, so for those this mostly
shows the re-implementation agrees with DR4; and only one control (BHOI-087) has a long period
like the shortlist, and it is below the significance cut anyway. There is no refuted row with a
long period *and* high significance to test against. So the refit is shown to catch orbits that
fall apart under resampling; it is not shown to catch a long-period orbit that is stable but
wrong (for example a systematic shared by all transits). For that, only spectra will do.

### Check 6: what a hostile referee would raise

- **Lighter companions measured high** (`upscatter.py`). Companions of 1.0–1.4 Msun far
  outnumber heavier ones, so a 1.4 cut on a noisy mass lets some through. Among long-period
  (≥ 130 d) orbits that pass the quality cuts around main-sequence stars of ≤ 1.2 Msun, a rough
  count by mass precision (log-width s of the catalogue mass) gives:

  | mass precision s | above the cut (16th pct > 1.4) | expected from lighter companions measured high |
  |---|---:|---:|
  | < 0.05 | 10 | 1.5 |
  | 0.05–0.08 | 10 | 1.6 |
  | 0.08–0.12 | 14 | 2.8 |
  | > 0.12 | 24 | 29.9 |

  The estimate is crude and errs high (it treats each source's measured mass as its true mass),
  but the pattern is clear: precise masses are mostly genuine (roughly one in six could be
  scatter), imprecise ones are not distinguishable from scatter. New rule: s > 0.12 is a B doubt.
  It moved 4483329000943305344 (s 0.20) to B and adds a doubt to 1339962382546739072 (0.18). The
  A tier now has s = 0.045 (6687541573416724608), 0.052 (3723361785181985280) and 0.11
  (5256040690352632064).
- **Scan-angle artefacts**: DR4's scan-angle residual test (3rd/5th harmonics) is 0.9–2.5 sigma
  for eight of the ten, 5.2 for 5805568321200905728 (B) and 6.7 for 1319279645410447744 (C).
  None has a period within 3% of a scan-law period or in a pile-up (excess 0.5–1.6).
- **Blends within 2″**: DR4 lists a neighbour within 5″ only for 1826472402163269120 (1.46″,
  3.9 mag fainter; B). `ipd_frac_multi_peak` and `ipd_frac_odd_win` are 0 for all ten (no
  double-peaked images). The DR3 cones agree: 1826…'s neighbour is G 20.0 at 1.47″, with a parallax
  (0.89 vs 0.94 mas) that makes it plausibly a wide physical companion (~1,500 au). It is
  4 mag fainter and passes DR4's blend-model test, but it is the one shortlist star where a
  faint neighbour could bias some transits. 4483… has a G 18.1 source at 5.3″, outside the
  image window.
- **RUWE**: DR4's `gaia_source` gives no RUWE for these (it is empty for sources with an
  orbital solution). The orbit fits themselves are good: DR4 goodness-of-fit −1.3 to +2.7 (all
  below the LARGE_GOF flag at 10), transit-level unit-weight error 0.89–1.08, and the per-visit
  refits reproduce DR4's χ² exactly.
- **Period against the baseline**: the per-visit data span 1739–1854 d. P/span is 0.35–0.69 for
  the A and B tiers (1.5 to 3 orbits covered). The two C sources at ~1716 d see barely one orbit.
  4483329000943305344 sits within 0.4% of two years; no Gaia artefact is known there and there
  is no pile-up, so it is noted only. No period is near one year or its fractions.
- **Primary mass for metal-poor stars**: see check 1. A 15% lighter m1 lowers m2 by 3–7%.
- **DR4's "combination rejected" flags** on 6687541573416724608: uninformative, see check 4.
- **Joint vs astrometric masses**: DR4's mass for a joint astrometric + RV solution comes from
  the RV swing. That is how 1850894135919411840 fell (check 1). In tier D (not refit), five
  sources have DR4 16th percentiles ≤ 1.4 (none with a median ≤ 1.4); they are untouched because
  the new rule applies only to refit sources.

### Not verified

- **ADS**: not searched (needs a token). Citations of the ten ids in papers not on arXiv, or
  in arXiv papers outside the listings checked, would be missed.
- **CDS SIMBAD/VizieR** were down; mirrors were used. A mirror could lag CDS by days.
- **arXiv after 3 Dec**: the 4 Dec listing was not out. The "neutron star" + "Gaia" search was
  rate-limited.
- **Mueller-Horn et al. 2026**: only the VizieR table was used; the paper was not read.
- **Shahaf 2023's full table** came from the earlier session and was not re-fetched.
- **No spectra**: nothing here can tell a neutron star from a cool massive white dwarf or a
  white-dwarf pair. That needs UV spectroscopy of a hot companion (none is seen), or a mass
  above ~1.4 that holds up under ground-based RVs. Ground-based RVs of 6687541573416724608
  (G 12.1, southern, dec −40°) would pin K and the mass without the parallax.
- **Control size**: 6 negatives and 2 positives; no refuted long-period orbit with high
  significance exists to test against.
- **Up-scatter estimate**: crude (measured masses used as true masses), probably errs high.
- **All-catalogue VizieR cones** were cut off mid-file for four of the ten (3723…, 1339…,
  1319…, 2820…); the targeted queries listed above did complete for all ten on both mirrors.
  Completed journal by journal in the Archive sweep below.
- **GALEX FUV limits**: no per-source limit computed; the survey's typical ~19.9 AB was used.
- **SDSS spectra**, 5XMM-DR15 (which supersedes 4XMM-DR14) and CSC 2.2: checked in the Archive
  sweep below (nothing). TESS / ZTF light curves: not checked.

## Archive sweep, 4 Dec 2026

The question: what observations of the ten already sit in public archives, and does any of them
tell a neutron star from a white dwarf or from a hidden pair of normal stars? Code:
`archive_sweep.py` (tests in `test_archive_sweep.py`). Output:
- `results/gaia_bh/gaia_ns_archives.csv`: one row per target × archive, with status, detail
  and the positive control.
- `results/gaia_bh/gaia_ns_archive_rvs.csv`: every independent RV against the orbit's
  prediction.
- `results/gaia_bh/gaia_ns_rv_forecast_6687541573416724608.csv`: the predicted RV curve of
  6687541573416724608 and its observability from La Silla.

**Short answer: no.** No archive searched holds a spectrum of nine of the ten, apart from Gaia's
own. The tenth (1850894135919411840) has one low-resolution LAMOST spectrum. No X-ray, radio or
gamma-ray source sits at any of them, but that does not argue against a neutron star (see
"What the non-detections mean"). Nothing here changes any candidate's tier.

**How the statuses are worded.** Each archive gets one of:
- *found / detected*: something is there.
- *not found / covered, not detected*: the survey or pointing covers the star and nothing is there.
- *not in footprint / not covered*: the survey never looked there. This is not the same as a
  non-detection.
- *unreachable*: the service refused or timed out. This is never read as "no data".

**Positive controls.** Every query had one, and every one passed except Gemini, which refused
anonymous access. Two kinds were used. In a self-row control, the first row of the table, searched
for at its own position, must come back. In a named-object control, a star known to be in the
archive must be found:
- ESO: HD 10180, 372 raw science frames, 184 Phase 3 products.
- MAST and Keck: HD 209458.
- SIMBAD: HD 10180.
- X-ray catalogues: AB Dor in eRASS1, 2SXPS, LSXPS, 5XMM-DR15, XMM slew and 2RXS; θ¹ Ori C in
  the CSC 2.2.
- ATNF (HEASARC copy and the live form) and Fermi: PSR J0437−4715, which falls inside its 4FGL
  ellipse.
- LAMOST: 1850894135919411840's own spectrum.
- GALAH, APOGEE and SDSS-V: a Gaia id taken from each table.
- All-VizieR cones: each target's own Gaia DR3 row, plus a known journal table (below).

The `control` column in the CSV records each one.

### Table

Codes:
- `–`: covered or searched, nothing there.
- `nf`: not in the survey's footprint.
- `nc`: no pointing covers the star.
- `UNR`: unreachable.

Spectra columns: GALAH DR4, APOGEE DR17, SDSS DR19 (APOGEE/BOSS visits and optical), LAMOST
DR11, RAVE DR6, Gaia-ESO DR5.1, ESO archive, MAST, Keck KOA. Gemini was unreachable for all ten.

| Tier | source_id | ground spectra / RVs | X-ray | radio (covered, none detected) | nearest 4FGL / pulsar (deg) | SIMBAD |
|---|---|---|---|---|---|---|
| A | 6687541573416724608 | none; LAMOST nf | 2RXS –; eRASS1 nf (l 0.84°); no Swift/XMM/Chandra pointing | NVSS SUMSS VLASS RACS-low/mid/high | 1.68 / 4.59 | SB*, 1 ref |
| A | 3723361785181985280 | none; RAVE nf | eRASS1 –; 2RXS –; no pointings | NVSS FIRST VLASS RACS ×3 | >2 / 3.64 | – |
| A | 5256040690352632064 | none; LAMOST nf; Keck nc (Dec −62) | eRASS1 –; 2RXS –; no pointings | RACS ×3 | 0.35 / 0.35 (same MSP, see below) | – |
| B | 4483329000943305344 | none; GALAH, RAVE nf | 2RXS –; eRASS1 nf; no pointings | NVSS VLASS RACS ×3 | 1.64 / 0.88 | – |
| B | 1826472402163269120 | none; GALAH, RAVE nf | 2RXS –; eRASS1 nf; no pointings | NVSS VLASS RACS ×3 | 0.88 / 0.88 (PSR B1957+20) | – |
| B | 5805568321200905728 | none; LAMOST nf; Keck nc (Dec −74) | eRASS1 –; 2RXS –; no pointings | SUMSS RACS ×3 | 1.15 / 2.82 | – |
| B | 1339962382546739072 | none; GALAH, RAVE nf | 2RXS –; eRASS1 nf; one ROSAT PSPC field, 40′ off-axis, 9 ks | NVSS FIRST LoTSS VLASS RACS-mid/high | 1.26 / 1.46 | – |
| C | 1850894135919411840 | **LAMOST LRS, 2022-10-23**; GALAH, RAVE nf | 2RXS –; eRASS1 nf; no pointings | NVSS VLASS RACS-mid/high | 1.98 / 3.28 | BDS 11066 Q, 0 refs |
| C | 1319279645410447744 | none; GALAH, RAVE nf | 2RXS –; eRASS1 nf; two Chandra ACIS-S fields 4.2′ and 5.4′ off-axis, 45 ks, no CSC source | NVSS FIRST LoTSS VLASS RACS-mid/high | >2 / 2.88 | – |
| C | 2820326936759269760 | none; GALAH, RAVE nf | 2RXS –; eRASS1 nf; no pointings | NVSS LoTSS VLASS RACS ×3 | 1.95 / 2.73 | – |

Footprints:
- eRASS1 public data cover only the eROSITA-DE half of the sky (179.94° < l < 359.94°), so 7 of the
  10 are outside it.
- RACS-low has separate tables for |b| > 5° and |b| < 5°. Neither covers 1850…, 1339… or 1319….
- No target lies inside any 4FGL 95% error ellipse.
- XMM slew: nothing within 30″ of any target. Slew exposure at each position was not checked.

### Findings

**6687541573416724608 (tier A, the standout).**
- **WRONG, see the correction at the top: three FEROS spectra are in the ESO archive.** As first written: no ground-based spectrum exists in any archive searched:
  - spectroscopic surveys: GALAH DR4, APOGEE DR17, SDSS-V DR19, RAVE DR6 and Gaia-ESO; LAMOST
    does not reach Dec −40;
  - observatory archives: ESO raw and Phase 3, MAST and Keck. Gemini could not be checked.
- Every RV in VizieR for it is a Gaia DR2 or DR3 mean velocity: −0.2 to +6.0 km/s (errors
  2.6–3.8) in four compilations, each marked as Gaia or carrying Gaia's error, plus a
  velocity from Gaia's low-resolution XP spectra (Verberne et al. 2024). A mean over a 21-km/s
  orbit says nothing about the orbit, and none of these is an independent epoch. The only
  other catalogue of note is Mueller-Horn et al. 2026 (J/A+A/709/A62), already covered in
  Verification, check 3. So the RV test in Verification, check 4 is still the only one, and it
  uses Gaia data alone.
- No measured abundances. No [Fe/H], Ba, Y, La, Ce or Li from any spectrum.
  - Catalogue metallicities from Gaia XP spectra and from photometric and NUV calibrations range
    from −0.5 to −1.1. For comparison, GSP-Spec gives −0.45 and GSP-Phot −0.69.
  - The star is mildly metal-poor, so its own mass (m1) may be off, as noted in check 4.
  - Nobody has measured the s-process elements (Ba, Y, La, Ce). An overabundance of them would
    point to a white dwarf: a white dwarf's progenitor dumps s-process material on its companion
    during the AGB phase, and a neutron star's progenitor does not.
- X-ray:
  - Covered by the ROSAT all-sky survey; no source.
  - Just outside the public eRASS1 half (l = 0.84°).
  - Never in a Swift, XMM or Chandra field.
- Radio: covered by NVSS, SUMSS, VLASS and all three RACS bands; nothing within the match radius.
- Gamma rays and pulsars:
  - Nearest 4FGL source is 1.7° away.
  - Nearest known pulsar is 4.6° away.
- SIMBAD lists it as UCAC4 251-188563, a spectroscopic binary (SB*). Its one reference is the
  Gaia DR3 multiplicity paper (2023A&A...674A..34G).
- **Timing matters.** Gaia's orbit puts the next periastron in mid-January 2027, during the
  star's solar conjunction:
  - Predicted RV, on Gaia's velocity scale (16–84% from a Monte Carlo over the orbit, refitted
    to Gaia's epochs):
    - −21 km/s on 1 Dec 2026;
    - about −24 in late December;
    - through periastron in January;
    - +17.3 ± 0.3 by mid-March 2027 (**band too narrow**: the corrected Gaia-only value is
      +17.4, 16.0–18.8; with the FEROS points +18.7, 17.3–20.2; see the FEROS section);
    - then a slow decline of 0.4–0.8 km/s a month (+14.4 in mid-July, +11 by December 2027).
  - Dark hours with the star above 30° altitude at La Silla:
    - early November: 2.7 h;
    - December to early March: none;
    - 16 March: 1.2 h;
    - 15 April: 3.3 h;
    - July: 9–10 h.
  - The fast part of the curve cannot be observed from the ground this cycle. The next
    periastron after that is in mid-2030.
  - What can be done: one epoch from mid-March 2027 tests the prediction. The predicted value
    is +17 km/s, 14 km/s above the fitted systemic velocity (+3.6), and is good to ~0.3 km/s plus
    the Gaia–ground zero-point. A star with no companion would stay near +3.6.

**1850894135919411840 (tier C)** has the only independent RV of the ten:
- What it is: LAMOST DR11 low-resolution, 2022-10-23, −12.6 ± 2.7 km/s, [Fe/H] −0.15.
- What the orbit predicts for that date: −2.5 km/s. This comes from Gaia's epoch RVs fitted with
  the orbit's shape fixed (γ −12.2, amplitude 14.6).
- The difference is −10.1 km/s. That is 1.7σ once a 5 km/s allowance is added for the LAMOST
  low-resolution zero-point and its velocity scatter.
- One low-resolution epoch, consistent at 1.7σ: it neither supports nor undermines the orbit, and
  the tier stays C.
- SIMBAD lists it only as a component of a Burnham double-star entry (BDS 11066 Q), with no
  papers. The other component of that entry was not looked up.

**The other eight:** no spectrum in any archive searched, no SIMBAD entry, and no X-ray, radio or
gamma-ray source.
- 1319279645410447744 lies 4–5′ off-axis in two Chandra ACIS-S observations (obsids 10482 and
  29935, 45 ks together), with no CSC source.
  - The observations were pointed at a galaxy cluster (ClG 1613.8+3105) and an SDSS source.
  - Whether the star landed on an active chip was not checked.
  - It is the only target with a deep pointed X-ray observation; the X-ray flux limit there was
    not computed.
- 1339962382546739072 was 40′ off-axis in one 9 ks ROSAT PSPC pointing, too far out to add much.
- Two nearby gamma-ray sources are known millisecond pulsars (4FGL association probability 1.0)
  that are unrelated to the stars:
  - 5256040690352632064: 4FGL J0955.4−6151 is PSR J0955−6150, 0.35° away. Its 95% ellipse is
    0.045°.
  - 1826472402163269120: 4FGL J1959.5+2048 is PSR J1959+2048 (B1957+20), 0.88° away; ellipse
    0.037°.

**All-VizieR cones (3″)**, every catalogue on the mirrors:
- Complete for all ten.
- Four answers were cut off by both mirrors partway through the B/ section, as in the
  verification pass: 3723…, 1339…, 1319… and 2820….
  - For these, the journal catalogues were queried one journal at a time (18 journals), and 12
    B/ catalogues by name: SB9, PASTEL, VSX, GCVS, WDS, MK types, CVs, and the ESO, HST, Chandra,
    XMM and Swift logs.
  - Other B/ catalogues beyond the cut were not searched for these four.
- Controls:
  - every cone returned the star's own Gaia DR3 row;
  - the journal-by-journal path finds Mueller-Horn et al. 2026 at 6687….
- None of the ten is in SB9, PASTEL, VSX, GCVS, WDS or the MK catalogue.
- Apart from all-sky photometric, astrometric, TESS/PLATO input and Gaia-derived parameter
  catalogues, the only entries are:
  - 6687…: as above.
  - 1850…: LAMOST, as above, plus a Baltic Astronomy identification list.
  - 3723…: a ZTF light-curve classifier (J/A+A/705/A247) calls it a non-variable star
    (probability 1.0, 182 epochs over 1,563 d, scatter 0.01 mag). This agrees with the ~2–3 mmag
    Gaia variability noted above.
  - 1319…: Survey of Surveys DR2 (J/A+A/700/A195) lists only parameters inferred by machine
    learning from SDSS photometry: no spectrum and no RV.

### What the non-detections mean

None of them argues against a neutron star:
- **Expected quiet.** A neutron star 1–3 AU from a G, K or M dwarf, on a 2–5-year orbit, accretes
  almost nothing from the star's wind. The expected X-ray luminosity is far below what ROSAT
  or eRASS1 reach at 350–2,300 pc.
- **Pulsars missed.** A pulsar beam can miss us, and an old neutron star may no longer be a radio
  pulsar.
- **Same for a white dwarf.** None of this tells a white dwarf from a neutron star either: a cool
  white dwarf is just as quiet.
- **What would have mattered.** The useful outcome would have been a detection, such as a hard
  X-ray source, a pulsar, or a 4FGL source with the star in its ellipse. There is none.

### The most useful new observation for each target

None of these exists yet:

| Tier | source_id | most useful new observation |
|---|---|---|
| A | 6687541573416724608 | High-resolution échelle spectra from the southern hemisphere at Dec −40, e.g. FEROS, HARPS, CHIRON or UVES, from mid-March 2027. One epoch tests the predicted +17 km/s. A few epochs through 2027 give a ground-based K, and so a mass that does not depend on the parallax. The same spectra give a search for a second set of lines (a hidden inner pair), Li, and s-process elements (a white dwarf's past mass transfer). |
| A | 3723361785181985280 | First RV epochs (G 15.4, Dec +9). The orbit predicts a 650-d swing with nothing from Gaia's RVs to compare. A medium-resolution spectrum also gives the abundances. |
| A | 5256040690352632064 | First RV epochs (G 15.7, Dec −62, southern only). At 1.7 kpc the mass rests on a 0.52 mas parallax, so an RV amplitude is the independent check. |
| B | 4483329000943305344 | First RV epochs (G 16.2). Its mass is ±20%, and only a spectroscopic K can tighten it. |
| B | 1826472402163269120 | First RV epochs (G 16.1), with the G 20.0 neighbour 1.46″ away kept out of the slit or fibre. An RV for the neighbour would tell whether it is a wide companion. |
| B | 5805568321200905728 | First RV epochs (G 14.7, Dec −74). Bright enough for 2–4-m class spectrographs. |
| B | 1339962382546739072 | First RV epochs (G 17.3); needs a 4–8-m telescope. |
| C | 1850894135919411840 | A second, higher-resolution RV. The single LAMOST epoch is 1.7σ off the prediction, and a few epochs would decide between DR4's own mass of 1.39 and the astrometric mass of 1.56. |
| C | 1319279645410447744 | Check whether the star fell on an active ACIS chip in obsids 10482 and 29935. If it did, compute the X-ray upper limit, which needs no new observation. After that, first RV epochs (G 16.9) to pin the period. |
| C | 2820326936759269760 | First RV epochs of the M dwarf (G 18.8): infrared or 8-m class. |

### What failed or was not done

- **Gemini archive**: HTTP 403, login required for anonymous queries. It was not checked for any
  target, so treat it as unknown, not empty.
- **ESO archive TAP**: ADQL `CONTAINS` on `dbo.raw` fails with HTTP 400, because some rows
  carry declinations outside ±90°. Box queries plus exact separations were used instead; they
  are slow, about 80 s per target. **They were not complete**: the radii (15″ raw, 5″ Phase 3)
  were far smaller than the 1–2′ by which ESO's FEROS coordinates miss their targets. Fixed on
  4 Dec; see the FEROS section at the end.
- **CDS Strasbourg** (SIMBAD and VizieR) was down. The SIMBAD mirror at Harvard and the VizieR
  mirrors at IDIA and CfA were used, and may lag CDS.
- **VizieR mirrors** cut off four all-catalogue answers with no error. They were completed as
  described under Findings; B/ catalogues past the cut, other than the 12 named, were not searched
  for those four.
- **Not searched:**
  - NOIRLab Astro Data Archive (CTIO and SOAR spectrographs, including CHIRON);
  - AAT/2dF, SAAO, CFHT and Subaru;
  - LAMOST medium-resolution survey time series beyond what V/162 lists;
  - TESS, ZTF and ASAS-SN light curves.
- **Coverage not checked:**
  - whether the star fell on a chip in the Chandra fields for 1319… (above);
  - XMM slew exposure at each position.
  - Swift and XMM coverage is taken from the pointing tables within 12′ (XRT) and 15′ (XMM).
- **Footprints:**
  - For targeted surveys (LAMOST, RAVE, GALAH), "not in footprint" uses rough declination limits:
    LAMOST Dec > −10°, RAVE Dec < +5°, GALAH Dec < +10°.
  - For radio surveys it uses a source count within 20′ against the survey's mean density. A
    survey hole smaller than that would be missed.

## Gaia's own spectra of the standout, 4 Dec 2026

The question (premise corrected at the top of this file: three FEROS spectra do exist in the ESO archive): as first written, no ground-based spectrum of 6687541573416724608 exists (Archive sweep, above),
so the only spectra are Gaia's. Can they tell a neutron star from a massive white dwarf or a
close pair of white dwarfs? Code: `rvs_spectrum.py` (stages `fetch`, `inventory`, `sprocess`,
`epochs`, `ir`, `figure`), `rvs_fetch.py` (bucket row-group reader) and `rvs_lines.py` (pure
helpers; tests in `test_rvs_lines.py`). Outputs: `outputs/gaia_bh/ns_search/rvs_*.json`
(not committed). Downloads: about 1.0 GB from the DR4 bucket (seven mean-spectrum row groups,
one epoch-spectrum row group, the GSP-Spec tables of seven regions), plus TAP and VizieR answers.

**Short answer: no.** Gaia's spectra cannot tell which of the three it is.
- The s-process test is insensitive. A star whose companion was once a giant would carry extra
  cerium, but at this star's temperature and metallicity the Ce line is too weak to see. Six
  known barium dwarfs, used as positive controls, do not come out enhanced either.
- The epoch spectra show no second star, but they could only have seen one that gives about 15–25%
  of the light. That is a K dwarf or brighter, which the orbit-size test (AMRF) already ruled out.
- The infrared leaves room for an M dwarf of up to 0.52 Msun hidden in the system. So the "white
  dwarf plus small red dwarf" inner pair from the section on white dwarfs above is still open.

Nothing here changes the tier.

### 1. What Gaia published for this star

| release | product | exists? | detail |
|---|---|---|---|
| DR3 | RVS mean spectrum | **no** | `has_rvs` false; DataLink returns an empty package. DR3 published RVS spectra for only a subset of bright stars |
| DR3 | XP (BP/RP) spectra | yes | continuous and sampled |
| DR3 | GSP-Spec | parameters only | Teff 6408 K, log g 4.01, [M/H] −0.45, [α/Fe] +0.04. All 13 abundance columns except [α/Fe] are empty, and the flag chain is "9" from position 14 on, including the Zr, Ce and Nd flags (positions 34–39). The radial-velocity flags (1, 1, 2) say the parameters were affected by RV uncertainty, as expected for a star whose velocity swings by 40 km/s |
| DR4 | RVS mean spectrum | **yes** | 39 transits (102 CCD spectra, 11 deblended); not contaminated, no spikes. S/N 42 per 0.025-nm pixel |
| DR4 | RVS epoch spectra | **yes** | 39, in the golden sample (G_RVS < 14). S/N 2.5–8.5 per pixel (median 6) |
| DR4 | double-lined epoch RVs | no | no rows in `RvsEpochParametersDouble` |
| DR4 | GSP-Spec parameters | yes | calibrated Teff 6284 K, log g 4.52, [M/H] −0.54; neural-network ("ANN") version 6135 K, 4.17, −0.70 |
| DR4 | GSP-Spec abundances | **no s-process** | only [Fe/M] +0.13, [Ca/Fe] −0.13 and [FeII/M] −0.09 (calibrated). [Ce/Fe], [Zr/Fe], [Nd/Fe] and their flags are empty, and the flag chain is "9" from position 17 on. No per-epoch GSP-Spec rows |
| DR4 | XP spectra | yes | 61 BP and 63 RP transits. Not used: their resolution is far too low for single lines |

The empty abundances are not a hint either way. Contursi et al. 2023 (Sect. 2.3) limit their
GSP-Spec cerium sample to Teff ≤ 5400 K because the line becomes too weak to detect in hotter
stars; most of their sample is giants.

### 2. s-process lines: a differential test, with controls

**Method.**
- **Lines.** The Ce II triplet at 851.368, 851.381 and 851.386 nm (vacuum; log gf −2.53, −2.12,
  −2.84; Contursi et al. 2023, Table 1). Also Zr II 852.748 nm and Nd II 859.389 nm
  (Recio-Blanco et al. 2023, Table 7).
- **Line strength.** Measured as an equivalent width (EW) by a matched filter. The filter has the
  line's shape at the RVS resolution (R ≈ 11,500), plus a free local continuum level.
- **Expected spectrum.** Built from other stars: a quadratic model of flux in (Teff, log g, [M/H])
  at each pixel. It is trained on 4,374 stars from the same seven DR4 row groups, using DR4's
  ANN labels. Training stars are predicted out-of-sample (5-fold), and GALAH s-process-rich
  stars are left out of training.
- **Twins.** The 30 training stars within 150 K, 0.25 dex in log g and 0.15 dex in [M/H] of the
  star, at 0.6–1.6× its S/N.
- **Positive controls.** GALAH DR4 barium dwarfs: Teff 5700–6800 K, log g 3.6–4.7, [Fe/H] −1.2
  to 0, with [Ba/Fe] > 0.8 and [Y/Fe] > 0.4, plus [Ce/Fe] or [La/Fe] > 0.4 (all flags 0). Six of
  them fall in the fetched row groups and pass the same label cuts. Each was tested against its
  own twins.
- **Calibration.** The 72 GALAH stars in the same row groups with a good [Ce/Fe].

**The star** (figure [`gaia_ns_rvs_ce_6687541573416724608.png`](../img/gaia_ns_rvs_ce_6687541573416724608.png)).
Extra EW over the twins, with the twins' spread:

| line | star minus twins (mA) | twins' spread (mA) | z | twins' noise (mA) |
|---|---:|---:|---:|---:|
| Ce II 851.4 | −2 | 19 | −0.10 | 22 |
| Zr II 852.7 | +21 | 18 | +1.16 | 20 |
| Nd II 859.4 | +18 | 19 | +0.98 | 20 |

- The twins' spread equals their photon noise: the test is limited by S/N, not by the model.
- The raw line strength, with no model, gives the same z: −0.12, +1.16 and +0.92.
- So does a filter without the continuum term: +0.21, +0.31 and +0.72.
- The width of the star's cross-correlation peak against the twins' median spectrum is
  28.6 km/s. The twins give 28.7 ± 2.1 (z −0.07), so the lines are not broadened.

**Positive controls: the test fails them.**

| control (GALAH DR4) | S/N | [Ba/Fe] | [Ce/Fe] | Ce excess (mA) | z vs own twins |
|---|---:|---:|---:|---:|---:|
| 5707071630039205248 | 194 | +1.37 | +0.85 | +4.8 ± 3.4 | +0.93 |
| 4668774826805442688 | 77 | +1.31 | +0.79 | +4.9 ± 8.2 | +0.46 |
| 3595794212745874304 | 61 | +0.82 | +0.63 | −11.3 ± 10.2 | −0.98 |
| 4668898762381795328 | 35 | +1.29 | +0.91 | +30.1 ± 18.4 | +1.42 |
| 6672931430407877632 | 24 | +1.23 | +0.78 | +25.4 ± 24.8 | +1.10 |
| 3595713810958235904 | 22 | +1.20 | – | −45.8 ± 27.5 | −1.67 |

- Stacked over all six: z = +0.52 for Ce, +0.69 for Zr and +0.79 for Nd. The weighted mean Ce
  excess is +3.3 ± 4.1 mA.
- Even the S/N-194 control, a barium dwarf with [Ce/Fe] +0.85, shows only +4.8 ± 3.4 mA.
- By the rule set in advance, the test is **declared insensitive**.

**How weak the line is.**
- Across the 72 GALAH stars (median 5780 K, [Fe/H] +0.03), the extra Ce EW rises by only
  1.2 ± 0.7 mA per unit of (10^[Ce/Fe] − 1).
- A barium dwarf with [Ce/Fe] = +1 would therefore add about 11 mA. That is less than the star's
  own noise of 16 mA.

**Detection limit.**
- **Injection.** An extra Ce line was added to each of the 30 twins. It reaches the twins'
  median + 3σ (57 mA) in 13% of them at 40 mA, 53% at 60 mA and 87% at 80 mA.
- **In abundance.** With the calibration above, 57 mA means [Ce/Fe] ≈ +1.7 (+1.5 to +2.0 for
  the ±1σ slope) at the calibration stars' parameters.
- **For this star.** It has 0.19× as many Ce atoms at the same [Ce/Fe], and it is hotter, which
  is not modelled. So its limit is at least +2.4 (+2.2 to +2.7).
- Known barium dwarfs sit at about +0.3 to +1.5. Even a strong barium star would not show.

**What this rules out:** nothing. A white dwarf's past mass transfer is neither seen nor
excluded.

### 3. A second set of lines in the 39 epoch spectra

**Velocities.**
- Each epoch was cross-correlated against Gaia's mean spectrum.
- The peaks follow the orbit: median offset from Gaia's epoch RVs +0.2 km/s, rms 2.6 km/s.
- The epoch spectra are in the barycentric frame.

**Line width against orbital phase.**
- The star's peak width (Gaussian σ) has a median of 20.2 km/s, with scatter 7.0.
- 124 epochs of 29 similar stars at matched S/N give 19.1, with scatter 4.2.
- A blended second star would widen the peak when the two are far apart in velocity. The width
  does not grow with the predicted primary–companion separation: slope +0.27 ± 0.48 km/s per
  km/s, Spearman +0.09.

**A companion on the outer orbit** (it moves opposite the star, at
v₂ = γ − (m1/m2)(v₁ − γ), with m1/m2 = 0.95/1.58).
- **Fit.** The share of the light from a second spectrum, α, is fitted across all 39 epochs. The
  primary is modelled by the mean of the epochs shifted to its rest frame.
- **Measured α:**
  - −0.037 ± 0.027 for a twin-like G companion;
  - −0.022 ± 0.017 for a K-dwarf template (median of 9 stars);
  - −0.037 ± 0.018 for an early-M template (median of 8).
- **Injection-recovery.** A companion injected into the epochs reaches 3σ at α ≈ 0.15 (G),
  0.24 (K) or 0.26 (M). About half of a K or M companion's signal is absorbed by the self-built
  primary template, because the two stars' velocities never differ by more than about 35 km/s.
- **Alternative primary model.** Using the label model from section 2 as the primary instead
  gives biased answers with nothing injected: α = +0.26 for the G template and −0.07 for the K
  template. That is model mismatch, so this version is not used.

**A second star at any velocity in a single epoch.**
- The largest |α/σ| over trial velocities is 4.19 in the star's worst epoch.
- 1,140 epochs of the comparison stars reach 5.79 at their 99th percentile, so no epoch of the
  star stands out.
- With a per-epoch σ(α) ≈ 0.075, a single-epoch second star would need about 40% of the light
  to be seen.

**What the limits mean.**
- In the 1° field, dwarfs with Gaia G_RVS and 2MASS Ks map an RVS flux ratio of 0.15 to a
  companion with M_Ks ≈ 4.3, about 0.70 Msun (Mann et al. 2019).
- A ratio of 0.25 is brighter still: a K dwarf of about 0.75 Msun or more.
- So the epoch spectra exclude only a luminous K-type or brighter companion. The AMRF step had
  already excluded that.
- They say nothing about a neutron star, a white dwarf or a white-dwarf pair, all of which are
  dark in the RVS band.

### 4. Infrared excess

**Method.**
- **Twins.** 67 stars within 1° that have nearly the same Gaia colour and luminosity
  (|ΔBP−RP| < 0.04, |ΔM_G| < 0.6), a parallax over error > 10, RUWE < 1.4 and clean AllWISE
  flags.
- **Photometry.** Gaia DR3 from VizieR I/355; 2MASS J, H, Ks and WISE W1–W3 from AllWISE.
- **Fit.** G minus each band, fitted against BP−RP among the twins.
- The star's DR3 parallax is pulled by the orbit (RUWE 13), so its M_G uses the DR4 distance of
  354 pc.

**Excess over the twins** (mag; positive = redder than the twins):

| | G−J | G−H | G−Ks | G−W1 | G−W2 | G−W3 |
|---|---:|---:|---:|---:|---:|---:|
| excess | −0.015 | +0.031 | +0.032 | +0.041 | +0.038 | −0.16 |
| twins' spread | 0.022 | 0.039 | 0.029 | 0.023 | 0.035 | 0.52 |
| z | −0.7 | +0.8 | +1.1 | +1.8 | +1.1 | −0.3 |

**Limit.**
- The 3σ room in Ks is 10.4% extra light.
- That allows one M dwarf with M_Ks ≥ 5.5 (≤ 0.52 Msun, Mann et al. 2019), or two equal ones of
  ≤ 0.40 Msun each.
- The central Ks value, 2.9% extra light, is about what a 0.3 Msun M dwarf would add. It is only
  1.1σ, though, and J goes the other way: a cool companion would make the star redder in G−J too.
  This is not evidence for one.

**What this rules out:** an inner pair containing an M dwarf heavier than about 0.5 Msun. It
does not rule out a 1.2–1.3 Msun white dwarf with a ≤ 0.3 Msun red dwarf, which would add about
3% in Ks. A neutron star or white dwarfs add nothing in the infrared.

### What is unverified

- **Line data.**
  - The Ce wavelengths and log gf come from Contursi et al. 2023, Table 1.
  - The Zr II and Nd II wavelengths come from a summary of Recio-Blanco et al. 2023, Table 7, and
    were not checked against the table itself.
  - R = 11,500 is assumed for the line shape.
- **Controls and calibration.**
  - GALAH's abundances are taken at face value. Warm-dwarf Ba can be affected by departures from
    LTE (local thermodynamic equilibrium), which is why Y and Ce or La were required as well.
  - The calibration slope is only 1.8σ from zero.
- **The conversion to dex.** It assumes the Ce line is weak, so its strength scales with abundance,
  and ignores the star's higher Teff. That makes the star's limit a lower bound.
- **ANN flags.** The meaning of the DR4 ANN flag positions was inferred, not read from the
  documentation. Only "2" in the first three positions, taken to mean strong line broadening,
  was excluded.
- **Companion templates.** The K and M templates are medians of 9 and 8 stars with uncertain
  cool-dwarf ANN labels. They stand in for a type, not a specific companion.
- **Mann et al. 2019 coefficients.** Their 5th-order M_Ks–mass polynomial (no [Fe/H] term) was
  entered from memory of the paper, not copied from it. It was checked only for sense: 0.23 Msun
  at M_Ks 7.5, about 0.6 at 5, and lower masses for fainter stars.
- **Resampling.** Linear interpolation in the epoch shifts smooths the lines slightly. The
  injection tests include this.
- **Services.**
  - The AIP TAP anonymous queue was blocked for part of the session by jobs stuck since 2 Dec.
    The DR3 cone for the infrared test used the VizieR mirror instead.
  - The DR4 DataLink RVS retrieval returned HTTP 500 or no answer for every retrieval-type name
    and data structure tried, so all DR4 spectra come from the open bucket.
- **Not tried.**
  - Synthetic spectra; no spectrum-synthesis code was available.
  - The XP spectra.
  - A two-dimensional cross-correlation (TODCOR).


## Ground-based FEROS spectra of the standout, 4 Dec 2026

The question: the ESO archive turned out to hold FEROS spectra of 6687541573416724608 (see the
correction at the top). Do they agree with the DR4 orbit, and what do they say about the
companion? FEROS is the high-resolution (R = 48,000) échelle spectrograph on the MPG/ESO 2.2 m
telescope at La Silla. El-Badry et al. took these spectra and presumably have their own
velocities. Nothing here is new information about the star's existence or candidacy, only an
independent test of the DR4 orbit with public data.

Code: `feros_rv.py` (stages `fetch`, `rv`, `orbit`, `figure`), `feros_lines.py` (pure helpers,
tests in `test_feros_lines.py`), `feros_companion.py` (`sb2`, `sprocess`), `archive_recheck.py`,
and the fixed ESO check in `archive_sweep.py`. Tables: `results/gaia_bh/gaia_ns_feros_rvs.csv`
(the star's epochs with predictions, then every control spectrum with its catalogue RV),
`results/gaia_bh/gaia_ns_archive_recheck.csv`. Downloads: `<data>/gaia_dr4/ns_search/feros/`
(about 120 MB: 34 ESO 1-D spectra, PHOENIX templates, a SkyCalc telluric model), and
El-Badry et al.'s data release tables under `<data>/gaia_dr4/ns_search/lit/elbadry2026/`.

**Short answer.**
- **The FEROS velocities agree with the DR4 orbit and rule out the DR3 orbit.** The three
  reduced spectra (Aug 2022, May 2023, Jun 2023) fall on DR4's predicted curve: residuals
  −0.57, −0.57 and −0.10 km/s, or −0.7σ, −0.4σ and −0.1σ with a ±0.5 km/s allowance for the
  Gaia–FEROS zero point. The epoch-to-epoch changes, which need no zero point, match to 0.0σ,
  0.3σ and 0.9σ. DR3's orbit (P = 1125 d) misses the 2023 points by 12–15σ.
- **The FEROS points tighten the mass without using the parallax.** Fitting Gaia's 39 epoch
  RVs plus the three FEROS RVs, with P, e and periastron time from the DR4 astrometry, gives
  K = 21.4 (20.6–22.1) km/s and a dark-companion mass of 1.44–1.54–1.64 Msun (7% of draws below
  1.4). Gaia's RVs alone give 1.33–1.52–1.75 (26% below 1.4). The astrometric mass is
  1.51–1.58–1.66.
- **No second set of lines.** Any second star giving more than ~5% of the light (V band) at a
  velocity offset ≥ 30 km/s would have been seen. That rules out the 1.5 Msun dark mass being
  a pair of normal stars (it would give ~20%).
- **No barium-star signature.** Barium and yttrium lines match normal dwarfs (Ba +0.05 ± 0.03
  dex, Y −0.02 ± 0.04 dex), while all five barium-dwarf controls come out enhanced by 3–14σ.
  This says nothing for or against a neutron star; it only removes one possible sign of a white
  dwarf.

### 1. The archive sweep's ESO bug, and what changed

- **The bug.** ESO lists FEROS frames at the telescope's coordinates, not the target's. For this
  star they sit 57–93″ away (the target's own position is in the header as `ESO TEL TARG
  ALPHA/DELTA`, which matches Gaia to 0.1″). The sweep searched 15″ for raw frames and 5″ for
  reduced (Phase 3) products, so it could never find a FEROS spectrum. Its positive control was
  HD 10180, a HARPS star, whose coordinates are accurate, so the control passed.
- **How general it is** (`archive_recheck.eso_offsets`, Phase 3 products of 2020–23 whose target
  name is a 2MASS designation, which encodes the true position, so the offset can be measured):

  | spectrograph | products | median | 99th percentile | max | share > 15″ |
  |---|---:|---:|---:|---:|---:|
  | FEROS | 41 | 82″ | 104″ | 107″ | 100% |
  | HARPS | 4 | 9″ | 31″ | 32″ | 25% |
  | UVES | 293 | 2.2″ | 13.8″ | 22″ | 0.7% |
  | ESPRESSO | 19 | 2.5″ | 10.9″ | 12″ | 0% |
  | X-shooter | 576 | 2.0″ | 5.8″ | 8.5″ | 0% |

  So the old radii missed every FEROS spectrum, probably some HARPS ones (only four could be
  checked), and about one UVES product in eight at the 5″ Phase 3 radius
  (`outputs/gaia_bh/ns_search/eso_coordinate_offsets.json`).
- **The fix** (`archive_sweep.check_eso`): a 3′ box on both `dbo.raw` and `ivoa.ObsCore` with exact
  separations, plus a search for the Gaia id inside the object name (`object` / `target_name`
  LIKE '%id%'). A spectrum is "found" if the name holds the id or it lies within 15″; one 15″–3′
  away under another name is reported as "possible". New positive controls: the star itself
  (4 FEROS frames by position, max 101″; 4 by name; 3 Phase 3 products by name) and three
  rejected tier-D rows of `gaia_ns_candidates.csv` that El-Badry et al. observed with FEROS:
  4637171465304969216 (10 frames, max 83″), 5580526947012630912 (9, max 106″) and
  4524807699152454144 (5, max 86″). All pass. Regression tests:
  `test_archive_sweep.py::test_eso_regression_*` use the star's four real frame positions.
- **What changed** in `results/gaia_bh/gaia_ns_archives.csv`: only the ESO rows. 6687541573416724608
  went from "not found" to "found": raw FEROS frames 2022-08-24 (1200 s), 2022-11-21 (1200 s),
  2023-05-08 (1800 s) and 2023-06-15 (1800 s); reduced products for three of them
  (`ADP.2022-09-06T07:20:56.795`, S/N 26; `ADP.2023-06-07T03:38:24.162`, S/N 20, which is the
  May 2023 exposure; `ADP.2023-07-07T04:22:00.542`, S/N 34.5). The 2022-11-21 frame has no
  reduced product. The other nine stay "not found": no spectrum within 3′ or with the Gaia id
  in its name (5256040690352632064 has only imaging nearby). Every other row is unchanged.
- **Other archives** (`archive_recheck.py`, `results/gaia_bh/gaia_ns_archive_recheck.csv`). The
  question was whether any other "nothing found" relied on a small radius around coordinates
  that might be pointings. Each was re-queried at 3′ (and by Gaia id where the archive has a
  target-name field). Nothing changed:
  - NOIRLab Astro Data Archive (CTIO/SOAR/Kitt Peak, including CHIRON; not searched before),
    3′ box: nothing for any of the ten. Control: τ Ceti returns 4629 files within 60″, 720 of
    them CHIRON.
  - Keck KOA, 3′ cone over 10 instrument tables, plus the Gaia id in the target name for the
    standout: nothing. Two targets (Dec −62°, −74°) are out of Keck's reach.
  - MAST, 3′ cone plus Gaia id in the target name: no pointed spectra for any of the ten.
  - The ESO observation log copy at VizieR (B/eso), 3′, an independent path to the ESO
    holdings: it finds the standout's four FEROS frames at 57–93″ (a positive control). For
    5256040690352632064 it lists VIRCAM imaging at 165–180″; for the rest, nothing.
  - The standout in the catalogue surveys at 60″ instead of the sweep's 3–5″ (GALAH DR4, APOGEE
    DR17, SDSS DR19, RAVE DR6, Gaia-ESO DR5.1): nothing.
- **A second error found on the way: the forecast band was too narrow.** `rv_forecast` drew the
  orbital elements but refitted Gaia's systemic velocity and amplitude without their errors. The
  amplitude alone is uncertain by ~7% (21.1 ± 1.4 km/s), so far from Gaia's epochs the band was
  several times too narrow. The "+17.3 ± 0.3 km/s by mid-March 2027" in the Archive sweep section
  should read +17.4 (16.0–18.8) from Gaia alone, or +18.7 (17.3–20.2) on Gaia's scale once the
  FEROS points are included (section 4). `rv_forecast` now samples both from their covariance by
  default, and `gaia_ns_rv_forecast_6687541573416724608.csv` was regenerated.

### 2. What El-Badry et al. 2026 say about this star

- The star appears once, in the appendix table of astrometrically selected candidates
  (`astrometric_candidate_table.tex`): DR3 P = 1125.071 d, e = 0.781, astrometric mass-ratio
  function 0.868, M1 = 1.128, minimum dark M2 = 1.886 Msun, significance 20.1, G = 12.07,
  E(B−V) = 0.029, spectroscopy "MagE, FEROS", note "RV follow-up incomplete". Its id is not
  underlined, i.e. it is not one of the systems with many-epoch follow-up analysed in the paper.
- How the 76 astrometric candidates were sorted (their Sect. 2.1): 70 were characterised; 16 were
  shown spurious by RVs before a full orbit, one was a secure eclipsing binary (a triple) and one
  a possible one, and 51 got many-epoch orbits. "RV follow-up incomplete" appears only for this
  star; with the five "No RV follow-up" entries it makes up the six not characterised. The paper
  gives no orbit, K or mass for it. (The 227 in the abstract is these 76 plus 151 SB1
  candidates.)
- **Their RVs were found, but contain nothing for this star.** The arXiv source has only an
  8-row preview, but the arXiv comments point to a CaltechDATA release (doi
  10.22002/0jxb3-ny611, 3.2 GB zip). Table 1 there (`table1_radial_velocities.csv`, read by HTTP
  range requests without downloading the spectra) has 1292 RVs (815 TRES, 477 FEROS) for 75
  sources. 6687541573416724608 is in none of its rows, has no spectra folder in the zip, and is
  listed in their table 7 with `in_rv_followup_sample = False`. They say MagE RVs were used only
  to reject spurious solutions and are not published (their Sect. 3.3).
- Their method, for comparison: FEROS spectra reduced with CERES, RVs by cross-correlation with
  BOSZ/Kurucz templates over 15 orders (450–670 nm), on FEROS's native zero point; median
  FEROS − TRES offset −0.12 km/s.
- Their FEROS RVs of other stars on the same nights are used below as a zero-point check.

### 3. Velocities from the FEROS spectra

**What the files are** (read from the headers, not assumed): 1-D merged spectra from the ESO
FEROS pipeline (`PROCSOFT = FERN_DRS_1.0`), 3527–9216 Å, `SPECSYS = BARYCENT` (barycentric
frame), wavelength UCD `em.wl;obs.atmos` (air wavelengths), no error spectrum. The pipeline's
barycentric correction is in `ESO DRS BARYCORR`; mid-exposure time in `TMID`.

**Method.** Each spectrum is cut into 50 Å windows from 4400 to 6800 Å (dropping windows over Hβ,
Na D, the 6280 Å O2 band and Hα), continuum-normalised, and cross-correlated with a PHOENIX
model spectrum (Teff 6400 K, log g 4.0, [M/H] −0.5, close to GSP-Spec's 6408 / 4.0 / −0.45;
vacuum wavelengths converted to air; broadened to R = 48,000). The velocity is the clipped mean
over 31–32 windows and its error the window-to-window scatter / √N. The pipeline's barycentric
correction is then swapped for astropy's (La Silla, mid-exposure, the header's target
coordinates): they differ by −0.07 ± 0.06 km/s on average and by up to 0.17 km/s, the known
imperfection of the FEROS pipeline's correction.

| date (UT mid) | MJD | S/N | RV (km/s) | error from windows | total error | O2 lines, topocentric (km/s) |
|---|---|---:|---:|---:|---:|---:|
| 2022-08-24 05:02 | 59815.210 | 26 | −1.36 | 0.06 | 0.16 | +0.46 ± 0.14 |
| 2023-05-08 07:06 | 60072.296 | 20 | −15.75 | 0.06 | 0.16 | −0.08 ± 0.19 |
| 2023-06-15 07:43 | 60110.322 | 34.5 | −21.87 | 0.05 | 0.16 | +0.11 ± 0.19 |

The total error adds 0.15 km/s per epoch for the night-to-night zero point (below).

**Zero-point controls** (all run through the identical pipeline):
- **IAU / Gaia RV standards** (Soubiran et al. 2018, J/A+A/616/A7): 14 FEROS spectra of 12 F6–G8
  dwarfs and subgiants from 2022–23, six of them metal-poor (catalogue [Fe/H] tags −0.5 to
  −1.6), matched within 150″ because of the coordinate offset above. Measured minus catalogue:
  mean +0.19 ± 0.08 km/s, scatter 0.30. One star, HD 196885 (a binary with a stellar companion),
  is off by −0.45 in both its spectra; without it the offset is +0.29 ± 0.04, scatter 0.14. So my
  velocities read 0.2–0.3 km/s high on the IAU scale, with ~0.15–0.3 km/s star-to-star (template
  mismatch). HD 22484, observed 4 nights apart at S/N 300, gives 28.27 and 28.08: a 0.19 km/s
  night-to-night shift, about 4× the window error. That is the basis of the 0.15 km/s per-epoch
  allowance.
- **Same-night check against El-Badry et al.'s published FEROS RVs**: 17 ESO reduced spectra of 12
  of their targets taken on the star's three nights. Mine minus theirs: −0.05 ± 0.05 km/s overall
  (scatter 0.21, fully explained by the two sets of quoted errors). Per night: −0.12 ± 0.08
  (24 Aug 2022), +0.02 ± 0.11 (8 May 2023), −0.05 ± 0.06 (15 Jun 2023). Their RVs come from a
  different reduction (CERES, which uses the simultaneous ThAr fibre) and different templates,
  so on the star's own nights the ESO-product velocities have no night offset above ~0.1 km/s.
- **Telluric lines.** The O2 B (6867–6921 Å) and A (7594–7675 Å) bands, cross-correlated with an
  ESO SkyCalc transmission model (La Silla, air wavelengths), should sit at zero velocity in the
  telescope's frame once the pipeline's correction is undone. Over all 34 spectra they sit at
  +0.24 km/s on average (scatter 0.30, typical error 0.14), with no trend against the barycentric
  correction (slope 0.001 over corrections from −30 to +28 km/s). So the correction was applied
  with the right sign and size. The common +0.24 is at the level of the model's line positions
  (the model does not include pressure shifts of the O2 lines, ~0.1–0.2 km/s) and the red-end
  wavelength calibration; it is not used to correct anything.
- **Zero point achieved**: ±0.15 km/s per epoch relative to other FEROS epochs (what the epoch
  differences use), and about ±0.3 km/s absolute on the IAU scale. The Gaia DR4 epoch scale
  relative to either is not known better than ~0.5 km/s, so absolute comparisons carry a ±0.5
  km/s term.

### 4. The orbit test

Predictions use the existing forecast code (`archive_sweep.rv_forecast`, 2000 draws): the DR4
astrometric P, periastron time, e and ω are drawn from their errors (independently; the
covariance is not used), and for each draw the systemic velocity and amplitude are fitted to
Gaia's 39 epoch RVs and sampled from that fit's errors. The predictions are on Gaia's velocity
scale. The DR4 orbit puts periastron on 2023-07-24 (JD 2460149.5 ± ~2.5), so the June 2023
spectrum is 39 days before it, on the steep part of the curve.

| epoch | measured | DR4 predicted (16–50–84%) | measured − predicted | σ (with ±0.5 zero point) | DR3 own orbit predicted | σ |
|---|---:|---:|---:|---:|---:|---:|
| 2022-08-24 | −1.36 ± 0.16 | −1.44 / −0.79 / −0.17 | −0.57 | −0.7 | −24.3 / −14.8 / −3.1 | +1.3 |
| 2023-05-08 | −15.75 ± 0.16 | −16.42 / −15.18 / −13.94 | −0.57 | −0.4 | 11.7 / 14.1 / 16.4 | −12.3 |
| 2023-06-15 | −21.87 ± 0.16 | −23.48 / −21.77 / −20.13 | −0.10 | −0.1 | 10.8 / 13.0 / 15.3 | −15.0 |

Epoch differences (zero-point free):

| pair | measured | DR4 predicted (16–50–84%) | σ | DR3 own orbit | σ |
|---|---:|---:|---:|---:|---:|
| May 2023 − Aug 2022 | −14.39 ± 0.23 | −15.41 / −14.34 / −13.35 | 0.0 | +29.8 | −3.8 |
| Jun 2023 − Aug 2022 | −20.51 ± 0.23 | −22.53 / −20.96 / −19.46 | +0.3 | +28.7 | −4.4 |
| Jun 2023 − May 2023 | −6.13 ± 0.23 | −7.13 / −6.60 / −6.09 | +0.9 | −1.1 | −14.7 |

- **DR4**: with a free FEROS − Gaia offset the three points give χ² = 0.07 for 2 degrees of freedom;
  the offset is −0.52 ± 0.55 km/s, consistent with zero. The FEROS points do not contradict the
  orbit; the uncertainty of the test is dominated by the prediction (Gaia's amplitude), not by
  FEROS.
- **DR3**, two ways. (a) DR3's own curve (its systemic velocity 3.2 ± 1.1 km/s, K = 23.3 km/s and
  ω = 242° from the Thiele–Innes C, H; periastron 2022-10-19): misses the 2023 points by 12σ and
  15σ, and the May-to-June change by 15σ (it predicts −1.1 km/s, a flat part of its curve; FEROS
  shows −6.1). (b) DR3's shape with the systemic velocity and amplitude refitted to Gaia's DR4
  epochs: the DR4 epochs themselves reject it (χ² 240 for 39 points, against 42 for the DR4 shape
  and 270 for a constant), and the FEROS points miss it by 6–8σ. The data prefer the DR4 orbit
  without ambiguity. DR3's period was fitted to less than one orbit; its orbit is simply out of
  phase after two more cycles.
- **Mass from the velocities** (`feros_rv.mass_fit`, reusing `rv_standout.rv_basis` and
  `spectroscopic_m2`): P, periastron time and e drawn from the DR4 astrometric orbit; systemic
  velocity, a FEROS − Gaia offset, K and ω fitted linearly and sampled from their errors;
  inclination from the astrometry and m1 from DR4 (0.95, 0.88–1.04). This uses neither the
  parallax nor the astrometric semi-major axis.

  | data | K (km/s) | ω (°) | m2, dark (Msun) | P(m2 < 1.4) |
  |---|---:|---:|---:|---:|
  | Gaia's 39 epochs | 19.6–21.2–22.9 | 236–245–254 | 1.33–1.52–1.75 | 26% |
  | Gaia + 3 FEROS | 20.6–21.4–22.1 | 245–248–251 | 1.44–1.54–1.64 | 7% |

  The FEROS points halve the K uncertainty, because they sample the steep pre-periastron part of
  the curve that Gaia's sparse epochs cover poorly. ω agrees with the astrometric ω + 180°
  (243.8°). The mass agrees with the astrometric 1.51–1.58–1.66. None of the 2000 draws falls
  below 1.2 Msun. The remaining spread comes from K and m1 together; m1 is DR4's isochrone value
  and is assumed, not measured here. The fitted FEROS − Gaia offset is −0.44 (−1.04 to +0.22)
  km/s.
- **Next epoch.** On Gaia's scale the Gaia + FEROS fit predicts +18.7 (17.3–20.2) km/s on
  2027-03-15, +15.0 (14.1–15.9) on 2027-07-15 and +12.1 (11.4–12.9) on 2027-11-01; on FEROS's
  scale subtract ~0.4.

![FEROS RVs against the DR4 orbit](../img/gaia_ns_feros_rv_6687541573416724608.png)

### 5. A second set of lines?

`feros_companion.py sb2`, figure [`gaia_ns_feros_sb2_6687541573416724608.png`](../img/gaia_ns_feros_sb2_6687541573416724608.png).

- **CCF shape.** The mean cross-correlation function (4400–6800 Å, 6400 K template) has one peak
  at each epoch, FWHM 14.8, 13.9 and 13.3 km/s (the 2022 file is sampled at 0.06 Å, the 2023
  files at 0.03 Å, and has the lowest S/N). Outside ±3 widths the largest bump is 0.016–0.024 of
  CCF height 0.41–0.50, i.e. 2–2.5× the CCF's own ripple; none repeats at a consistent velocity.
- **Two-template fit.** At each epoch the line depths are fitted as the primary (6400 K at its
  measured velocity) plus a second star (PHOENIX 4600 K or 3800 K, [M/H] −0.5) at offset dv,
  with the light ratio free, for dv from −150 to +150 km/s. The best second star (outside
  |dv| < 10 km/s, where it would blend with the primary) lands at +90 / −74, +10 / +10 and
  +10 / −30 km/s (4600 K / 3800 K) at the three epochs, with fitted light ratios 0.04–0.09. The
  velocities do not follow any orbit and most sit at the edge of the excluded zone, where
  template mismatch in the primary's own lines dominates. No second set of lines is detected.
- **Sensitivity by injection.** A 4600 K or 3800 K spectrum added to the real spectrum at light
  ratio r (5000–6800 Å, roughly V band) and dv = ±15, 30, 60, 120 km/s counts as found when the
  scan's highest peak lands within 3 km/s of dv and beats the real spectrum's highest peak.
  - June 2023 (S/N 34.5): every injection with r ≥ 0.05 is found, for both templates; at r = 0.03,
    half.
  - May 2023 (S/N 20): r ≥ 0.05 found at every |dv| ≥ 30 km/s, r = 0.08 at every dv tried.
  - Aug 2022 (S/N 26): 4600 K at r ≥ 0.05 for |dv| ≥ 30 (0.08 at every dv); 3800 K only 83% at
    0.08.
- **What this rules out.** The dark mass, 1.5 Msun, cannot be a hidden pair of normal stars: its
  heavier member would be ≥ 0.79 Msun, a K dwarf with V-band light about 0.2 of the primary's
  (M_V ≈ 6.2 against ≈ 4.4; approximate main-sequence values, assumed). In June 2023 the outer
  orbit alone puts such a pair's centre of mass about (v1 − γ)(1 + m1/m2) ≈ −25 × 1.6 ≈ 40 km/s
  from the primary, before any inner-orbit motion; at a 0.05 limit it would have been seen.
  The test does not reach a single M dwarf (0.55 Msun at 3800 K is ~0.015 of the light), and a
  white dwarf or neutron star has no lines to find.

### 6. Barium and other s-process lines

**Why look.** If the companion is a white dwarf, the star may once have received material from
it when it was an AGB giant, and such stars ("barium dwarfs") show strong lines of the elements
made by slow neutron capture: barium, strontium and yttrium. A neutron star's progenitor
would not leave s-process material behind. An enhancement would therefore favour a white dwarf; normal lines say
nothing either way, because many white-dwarf companions never transferred mass.

**Method** (`feros_companion.py sprocess`; table `results/gaia_bh/gaia_ns_feros_sprocess.csv`,
figure below). Measured differentially, in the same way and from the same kind of ESO FEROS
reduced spectra for every star:
- Equivalent widths (EW, the area a line removes from the continuum) of Ba II 5853, 6141, 6496,
  Y II 4883, 4900, 5087, 5200, Li I 6708, and 12 Fe II lines present in every spectrum. Each
  spectrum is first shifted to rest by its own cross-correlation velocity. The continuum around
  each line is a straight line fitted to the pixels that two PHOENIX models (5800 and 6400 K)
  agree are line-free. A first version used an upper-envelope continuum, which rose with the
  noise and made the low-S/N star's lines look stronger; it was replaced.
- Two indices: log of (sum of the Ba II EWs) / (sum of the Fe II EWs), and the same for Y II.
  Ba II and Fe II are both ionised, so the ratio changes little with surface gravity.
  Ba II 4554 (saturated, blended) and Sr II 4215 (outside the models' wavelength range, and
  in the noisy blue end of the spectra) were not used.
- Normal stars: 19 F6–G8 dwarfs and subgiants from the IAU/Gaia RV-standard list with FEROS
  spectra of S/N 110–310 (the 12 above plus 7 F6–F9 dwarfs added so that the comparison covers
  the star's 6400 K). 17 have PASTEL parameters (Teff 5670–6430 K) and are used in the fit. Teff and [Fe/H] from PASTEL (B/pastel). The index is
  fitted as a straight line in Teff and [Fe/H]; the scatter about it (0.022 dex for Ba, 0.026
  for Y after dropping one star with a bad pixel in Y II 4900) is the yardstick.
- The star: Teff 6408, log g 4.0, [Fe/H] −0.45 (Gaia DR3 GSP-Spec, assumed). Its index is the
  error-weighted mean of the three epochs.
- Positive controls: stars listed as barium, Sr or CH stars (HD 147513 and HD 150862 from
  memory of barium-dwarf lists; SIMBAD gives plain G5V and "F7V+A(pSr)") that have ESO archive
  spectra: HD 2454 (F5V Sr), HD 147513, HD 150862, HD 89948 ("G2III Ba1"), HD 123585
  ("G0III Ba3 CH"), HD 127392 ("G2III Ba4"), HD 22589 and HD 87080. PASTEL gives log g 3.9–4.5
  for the first six, so all are dwarfs or near-dwarfs despite some "III" labels. HD 127392's
  only public FEROS spectrum has S/N 8, so it is shown but not counted; HD 22589 and HD 87080
  have no PASTEL [Fe/H]. Three further candidates (HD 106191, HD 127392's better spectrum,
  HD 4395) are still proprietary (HTTP 401).

**Result.**

| star | Ba index excess (dex) | σ | Y index excess (dex) | σ |
|---|---:|---:|---:|---:|
| 6687541573416724608 | +0.05 ± 0.03 | 1.7 | −0.02 ± 0.04 | −0.4 |
| HD 147513 (G5V) | +0.09 | 3.9 | +0.09 | 3.2 |
| HD 2454 (F5V Sr) | +0.13 | 6.0 | +0.18 | 7.0 |
| HD 150862 (F7V) | +0.18 | 7.9 | +0.30 | 11.2 |
| HD 89948 | +0.25 | 11.0 | +0.28 | 10.5 |
| HD 123585 | +0.33 | 14.3 | +0.35 | 13.2 |

- **The controls work.** All five countable controls, all dwarfs by PASTEL log g, come out
  enhanced in both Ba and Y, by 3–14σ. The test is not insensitive.
- **The star is normal.** Ba sits 1.7σ above the normal-star trend and Y 0.4σ below it. The
  three epochs agree with each other (χ² 0.03 and 0.11 for 2 degrees of freedom, so the
  per-epoch errors are, if anything, too large). Moving the assumed Teff by ±150 K moves the
  Ba excess by ∓0.015 dex.
- **Sensitivity by injection.** Extra absorption added to the three Ba II lines in each epoch
  spectrum and measured back: a 23% increase in Ba II EW raises the index by 0.089 dex, 3.2σ.
  So an enhancement that strengthens the Ba II lines by more than about 20–25% would have been
  seen. Upper limits on the index excess (95%, one-sided): Ba < +0.09 dex, Y < +0.05 dex.
  HD 147513, the mildest control, sits at the Ba limit and above the Y limit (2.6σ); the other
  four are excluded. Converting index excess into an abundance ([Ba/Fe]) needs a curve of growth
  and was not done; these strong lines respond less than one-for-one, so the abundance limit is
  looser than the index limit.
- **Lithium.** Li I 6708: 12 ± 3 mÅ (the epochs give 10, 22, 9). The normal F dwarfs range from
  undetected to 74 mÅ, so lithium does not separate anything here.
- **What it means.** No sign of s-process pollution at the level of known barium dwarfs. This
  does not favour a neutron star: most white-dwarf companions in wide orbits show no
  enhancement, and the outcome depends on the white dwarf's progenitor mass and the past orbit.

![s-process indices](../img/gaia_ns_feros_sprocess_6687541573416724608.png)

### What is unverified (this section)

- **The zero point between Gaia and FEROS** is assumed to be within ±0.5 km/s, not measured. The
  fitted offset (−0.5 ± 0.6 km/s) is consistent with that, and the epoch differences, which
  carry the strongest test, do not depend on it.
- **The FEROS night-to-night term of 0.15 km/s** rests on one standard observed on two nights and
  on the same-night comparison with El-Badry et al.; it is not a long-term stability measurement.
- **Telluric O2 offset.** The O2 lines sit +0.24 km/s off zero on average. That is attributed to
  the SkyCalc line positions, not tested.
- **The orbital elements** are drawn independently from their quoted errors; DR4's covariance
  matrix was not used. The DR3 predictions use the Thiele–Innes C and H for K and ω and ignore
  their covariance with the other elements.
- **m1** (0.95 Msun) is DR4's value and is assumed in the mass fit.
- **SB2 limits** assume the second star's spectrum looks like a PHOENIX 4600 K or 3800 K model
  at [M/H] −0.5. Light ratios are for 5000–6800 Å. The conversion to mass uses approximate
  main-sequence magnitudes, not a fitted isochrone.
- **s-process**: the controls' classifications come from SIMBAD spectral types and were not
  checked against abundance papers. Index excesses were not turned into [Ba/Fe]. The star's
  Teff, log g and [Fe/H] are GSP-Spec values, not measured from these spectra. PASTEL values for
  the comparison stars are medians of several literature entries.
- **El-Badry et al.'s RVs.** Only their published table was searched. They may hold unpublished
  RVs of this star (they list "RV follow-up incomplete"); none are public.
- **Archives not re-checked**: Gemini (login needed), AAT, SAAO, CFHT, Subaru, LAMOST
  time-domain beyond V/162. KOA and MAST had no separate positive control in the re-check.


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
uv run python -I spikes/gaia_bh/ns_search/uv_check.py           # GALEX NUV vs El-Badry 2024 stars
uv run python -I spikes/gaia_bh/ns_search/lit_muellerhorn.py    # Mueller-Horn 2026 cross-match
uv run python -I spikes/gaia_bh/ns_search/make_candidates.py
uv run python -I spikes/gaia_bh/ns_search/archive_sweep.py      # archive sweep (add --only <checks>)
uv run python -I spikes/gaia_bh/ns_search/figures.py
uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py fetch       # RVS row groups (~1 GB)
uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py inventory   # what Gaia published
uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py sprocess    # Ce/Zr/Nd vs twins + controls
uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py epochs      # epoch spectra, companion limits
uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py ir          # infrared excess vs twins
uv run python -I spikes/gaia_bh/ns_search/rvs_spectrum.py figure
uv run python -I spikes/gaia_bh/ns_search/archive_recheck.py         # other archives, 3' + by name
# by hand: data_release/tables/*.csv from the El-Badry et al. 2026 CaltechDATA zip
#   (doi 10.22002/0jxb3-ny611) -> <data>/gaia_dr4/ns_search/lit/elbadry2026/caltechdata/data_release/tables/
uv run python -I spikes/gaia_bh/ns_search/feros_rv.py fetch          # FEROS ADPs, standards (~120 MB)
uv run python -I spikes/gaia_bh/ns_search/feros_rv.py rv             # RVs, telluric and standard checks
uv run python -I spikes/gaia_bh/ns_search/feros_rv.py orbit          # DR4 vs DR3, mass -> results/
uv run python -I spikes/gaia_bh/ns_search/feros_rv.py figure
uv run python -I spikes/gaia_bh/ns_search/feros_companion.py sb2      # second lines, injections
uv run python -I spikes/gaia_bh/ns_search/feros_companion.py sprocess # Ba/Y/Sr/Li vs dwarfs + controls
uv run pytest spikes/gaia_bh/ns_search
```
