# Gaia DR4 black-hole table: light curves as an independent test

Status: **one session, 2026-12-03 (the day after Gaia DR4).** Follows the first look
(`docs/spikes/gaia_bh.md`), which checked catalogues but no light curves. **Nothing here is a
discovery.** Every statement below can be re-run from public, anonymous data. None of it
replaces spectra.

Code: `spikes/gaia_bh/lightcurves/`. Table: `results/gaia_bh/gaia_bh_lightcurves.csv` (126 rows,
one per BH-table source; grade-2 rows carry a new `lc_verdict` and `lc_reason`). Per-series
detail (one row per survey and band, 494 rows): `outputs/gaia_bh/lc_series.csv` (not committed).
Plots: `docs/img/gaia_bh_lc_*.png`.

## In brief

**Which grade-2 candidates changed, and why**

- **BHOI-108 (CPD-63 2828): the 27-day "ASAS period" is ellipsoidal variation, phased exactly to
  the orbit.** Verified from data:
  - Two humps per orbit, period 13.52 d = P_orb / 2, in four surveys spanning 2001-2025: Gaia
    G/BP/RP (87 / 93 / 80 mmag semi-amplitude), TESS (69 mmag), ASAS-3 (87 mmag) and ASAS-SN
    (82 mmag).
  - The light minima fall within 0.003-0.008 of an orbit (2-5 hours) of the two conjunctions
    predicted from Gaia's spectroscopic (RV) orbit.
  - The shape is smooth (no narrow eclipses).
  - The deeper minimum comes when the star is behind its companion. That is what gravity
    darkening gives a tidally stretched star, and it rules out pulsation.
  - So the variation is not an eclipse and not pulsation; the orbit and period are confirmed by
    photometry. Plot below.

![folded light curve](img/gaia_bh_lc_bhoi108.png)


  Inferred (not measured):
  - The amplitude is ~3 times what a >= 6.1 Msun dark companion would raise on a star of the
    radius Gaia's luminosity implies (28 mmag predicted). To make 90 mmag the star must nearly
    fill its Roche lobe, the region beyond which its gas would flow to the companion.
  - Gaia's line broadening (vbroad 37 km/s) fits a star of >= ~21 Rsun spun up to the orbit.
  - A star that fills its Roche lobe around a black hole should feed it and shine in X-rays.
    eRASS1 covers the position and saw nothing, and SIMBAD and Gaia list emission lines. That
    fits a mass-transferring binary whose ordinary companion is hidden in a disc better.
  - **New verdict: "explained: ellipsoidal; leans ordinary (inferred)"**, up from "nothing decisive".
    The light curve itself does not weigh the companion.
- **BHOI-065: the light curve conflicts with the dark-companion description** (first look:
  "weakly supports").
  - Gaia G/BP/RP show a P/2 = 21.26 d signal of 8-14 mmag plus a 5 mmag signal at P. The minima
    sit on the RV orbit's conjunctions (offset <= 0.004).
  - ASAS-3 (2000-2009) shows both terms at 6.8 +- 1.8 mmag. That is 3.8 sigma, below this
    pipeline's 4-sigma cut, so formally one survey. But its P-term phase is within 0.04 of an
    orbit of Gaia's, 10-15 years later; the orbit's period error allows only 0.008 drift over
    that gap. So the signal is very probably real.
  - The deeper minimum comes when the star is in front of its companion. That is the opposite
    of gravity darkening, and it is the pattern a luminous companion heating the facing side of
    the star would give (inference).
  - A dark companion's tide on a 2.4 Msun, 4 Rsun B star predicts 0.2 mmag. Making 10 mmag
    needs a ~15 Rsun star.
  - Either the visible star is not what Gaia's temperature and luminosity say, or something else
    in the system is tidally distorted. Unconfirmed; worth a TESS or spectroscopic look.
  - Plot below.

![folded light curve](img/gaia_bh_lc_bhoi065.png)

- **BHOI-111: the "visible star" is itself a close binary.**
  - Gaia (37 mmag), TESS (29 mmag) and ASAS-3 (37 mmag) all find 0.918 d. Folded on 1.836 d it
    shows two unequal minima, the shape of an eclipsing or ellipsoidal close pair.
  - Gaia's own photometry is of the point source and shows the full amplitude, so this is not a
    neighbour leaking into TESS's large pixels.
  - So the system is at least a triple, and the single-star mass m1 (and m2 derived from it)
    does not apply.
  - Plot below.

![folded light curve](img/gaia_bh_lc_bhoi111.png)

- **BHOI-085 (FY Car, already "ordinary"): extra support for a real orbit.**
  - ASAS-3 (2000-2009) shows a 0.22 mag modulation at the 1031 d orbital period (its best
    period is 1036 d). Gaia (2014-2019, best period 997 d, 0.2-0.3 mag) covers under two orbits,
    so it is not counted, but its faintest phase matches ASAS-3's to 0.01 of an orbit a decade
    later. That is the "RVb" behaviour of RV Tauri binaries.
  - Verdict unchanged.
- **Two cool supergiants show less tidal stretching than predicted (Gaia only).** These are the
  only grade-2 rows where the data reach the dark-companion prediction and fall short of it.
  - BHOI-041: predicted ~35 mmag at P/2 = 372.5 d; Gaia sees 4-5 mmag. P/2 is within resolution
    of one year, so even that may be a scanning systematic.
  - BHOI-044: predicted 1.4 mmag; Gaia G is flat to 0.67 mmag (95%).
  - Both stars sit behind 4.5-5.9 mag of extinction, so their radii (from luminosity) are
    uncertain. The amplitude goes as radius cubed, so a star 20-50% smaller than estimated would
    explain both. Read this as "the tabulated radius or masses are off", not as evidence about
    the companion.
- **Everyone else: no change.**
  - 4 are intrinsic variables with nothing tied to the orbit (045, 072, 098, 107).
  - 9 have orbits longer than the data can test (P 874-2547 d).
  - 10 are flat or show only one-survey noise, but a dark companion would not show in them
    either: for 19 of the 29 rows the predicted tidal signal is below 1 mmag, and for 5 there are
    no masses to predict from. **A flat light curve here is not support for a black hole.**

**BHOI-108's catalogued 27.07 d.** This is ASAS's 27.067 d "EC" period. It is the orbital period
(27.035 d) within the ASAS precision. The photometric signal itself is at half of it, the
classic two-humps-per-orbit pattern.

**Positive controls**
- **All 5 "eclipsing" grade-3 rows were recovered** by the same procedure, without using the
  refute reason (040, 105, 106, 114, 116).
  - Each shows a signal at P and/or P/2 in at least two independent surveys, with minima at the
    conjunctions (offset <= 0.03).
  - Each is 3x to several hundred times larger than any dark companion could cause. That excess
    is the signature of a luminous companion.
- **Grade-1 Gaia BH4 (P = 1.88 d) is a working ellipsoidal control.**
  - Gaia (9.1 +- 0.9 mmag) and TESS (5.9 mmag, diluted by neighbours inside the 21" pixel) show
    P/2. The dark-companion prediction for the tabulated 1.12 + 8.3 Msun is 8.7 mmag.
  - TESS also shows a 4.0 +- 0.1 mmag signal at P (Gaia 3.8 +- 1.0, just below the cut). In
    both, maximum light falls within 0.03 of an orbit of the star's fastest approach. That is the
    timing of Doppler beaming (light boosted towards us), and 4 K/c for K = 318 km/s is ~4 mmag.
    The beaming reading is inferred.
  - Plot below.

![folded light curve](img/gaia_bh_lc_bh4.png)


**Do light curves separate the grades? No, not as a group test.**
- They find orbital signals in two or more surveys in 1 of 26 grade-1 rows (BH4), 2 of 29
  grade-2 rows and 9 of 71 grade-3 rows. Of the grade-2 pair, only 108 is coherent: in 107 the
  two surveys disagree in phase by 0.29 of an orbit.
- The grade-3 excess is mostly the 5 rows the DR4 team already refuted *because* of Gaia
  photometry, so it is partly circular.
- A dark companion predicts no measurable variation for most rows: the predicted tidal signal
  is below 1 mmag for 103 of 126 (8 more have no masses). The grade-1 and grade-2 orbits are
  also long (median P 1305 d and 550 d, against 90 d for grade 3), so the grades differ in how
  testable they are before any light curve is looked at. The light curves therefore cannot confirm anyone, and can only refute or complicate
  individual rows.
- The procedure's own false-positive rate was measured by running it at two fake periods per
  source. It is 0 of 126 sources in >= 2 surveys. In a single survey it is 1-6 per grade,
  against 2 / 10 / 15 for the real period. That is why only two-survey results are believed.
- The null control also changed the method. With "testable" set at 1.5 cycles, slow
  wandering passed at the fake periods in two surveys for 2 sources. At 3 cycles, none did, so
  3 cycles is the rule used throughout.

## Words used below

- **Light curve.** Brightness against time. **Folding** on a period P stacks all cycles on one
  phase axis (0 to 1).
- **Semi-amplitude.** Half the peak-to-peak brightness change, in milli-magnitudes (mmag;
  10 mmag ~ 1%).
- **Ellipsoidal variation.** The companion's gravity stretches the star into an egg shape. As it
  turns, we see more or less surface: **two humps per orbit (signal at P/2)**, faintest at the two
  **conjunctions** (when star and companion line up along our line of sight). The size scales as
  (m2/m1)(R1/a)^3, so it is only measurable for big stars in tight orbits.
- **Eclipse.** One body passes in front of the other: narrow dips at the conjunctions. It needs
  a companion that gives light (or blocks it).
- **Doppler beaming.** A star moving towards us looks very slightly brighter. It gives one hump
  per orbit, brightest at fastest approach, of size ~4 K/c.
- **Variability-induced mover (VIM).** If a variable star is blended with a neighbour, the
  light centre moves as its brightness changes, which can fake an astrometric orbit at the
  variability period.
- **Spectral window / alias.** Uneven sampling makes false periods at the sampling rhythms:
  1 day, 1 year, the Moon (29.5 d), Gaia's scan precession (63 d), TESS's 13.7 d orbit and 27 d
  sectors.
- **p_emp.** The fraction of ~300 comparison periods near P that give an amplitude at least as
  large. An empirical false-alarm rate that does not trust error bars.

## What was done

**Surveys and coverage (all anonymous, no accounts).** Counts are sources out of 26 / 29 / 71
(grades 1 / 2 / 3).

| survey | how | covered | no coverage | failed / skipped |
|---|---|---|---|---|
| Gaia DR4 epoch photometry | open bucket `Photometry/EpochPhotometry`, HTTP range reads of the one row group per source (`bucket.py`); G for all, BP/RP for grade 2 | 26 / 29 / 71 | 0 | 0 |
| TESS | MAST: TIC within 3", then SPOC > TESS-SPOC > QLP per sector, parsed in memory | 7 / 27 / 34 | 1 / 2 / 2 | skipped 18 / 0 / 35 (G >= 14, not eclipsing) |
| ZTF | IRSA light-curve API, 2.5" at J2020, catflags = 0 | 16 / 11 / 43 | 10 / 18 / 28 (south of -32 deg or saturated) | 0 |
| ASAS-3 | Warsaw catalogue query (15" box) + data file; grade A/B, best aperture per field | 12 / 19 / 40 | 14 / 10 / 31 (dec > +29 or no ASAS star) | 0 |
| ASAS-SN | public **variable-star database** light curves only | 0 / 10 / 12 | 0 | **failed 26 / 19 / 59**: the general Sky Patrol v2 server did not answer (probed three times) |
| ATLAS | forced photometry needs an account | 0 | 0 | skipped 126 |

Notes on coverage:
- "No coverage" means the service answered and had nothing; "failed" means no usable answer.
- For ASAS-SN, a star absent from the variable catalogue is recorded as *failed*, not "nothing
  seen", because without Sky Patrol there was no light curve to look at.
- The catalogue entries (ASAS-SN variables II/366, ASAS ACVS II/264, ATLAS variables
  J/AJ/156/241) are in the CSV as `cat_*`. The first query of II/366 used a wrong table name
  and came back empty without an error; it was caught because BHOI-108 is a known member, and
  re-run with `II/366/catv2021`.

**Per series (one survey, one band):**
1. Clean.
   - Drop non-finite points, average duplicate time stamps (Gaia lists some transits twice) and
     drop bright outliers beyond 6 robust sigma.
   - Faint points are kept, because eclipses are faint points.
   - Each instrument zero point (ZTF field/CCD, ASAS field, ASAS-SN camera, TESS sector) gets
     its own median removed. For TESS this means nothing longer than about one sector
     (~25 d) can be tested.
2. Lomb-Scargle period search, unweighted (DR4 G-flux errors are a documented known issue).
   Record the top peaks, a Baluev false-alarm probability, the spectral-window peaks and alias
   flags.
3. Two-harmonic fit at the Gaia orbital period: the semi-amplitude at P and at P/2.
   - Significance (`p_emp`) and a 95% upper limit come from the same fit at ~300 comparison
     periods within a factor 1.6 of P, fitted to the residuals.
   - For P close to the data span, the comparison uses the neighbouring independent
     frequencies instead.
   - "Testable" means the series spans at least 3 cycles of the term being tested: >= 3 P for
     the P term, >= 1.5 P for P/2. TESS counts its sector length, not its total span.
   - "Detected" means testable, p_emp <= 0.01 and amplitude >= 4 sigma.
4. Phase check. Using the DR4 orbit (t_periastron, e, omega), the two conjunction times are
   computed. The script then checks how far the light minima of the P/2 term fall from them
   (`conj_offset_P2`) and which conjunction holds the deeper minimum. For astrometry-only
   orbits omega is ambiguous by 180 deg, so only the offset means something there.
5. Null control: the identical test at 1.37 P and 0.73 P.

**Per source:**
- **Predicted ellipsoidal amplitude for a dark companion** (`physics.py`): alpha (m2/m1)(R1/a)^3
  sin^2 i with alpha = 1.3.
  - R1 comes from the dereddened absolute G and Teff (Andrae et al. 2018 bolometric
    correction), with Gaia logg as a cross-check.
  - a comes from Kepler's third law with the tabulated m1 and m2 (or m2_lower). sin i = 1 for
    SB1 orbits, so the prediction is a maximum there.
  - The periastron value is given too. It is small for nearly all rows (the 027 exception is
    discussed in its row).
- **Blending.** Gaia DR3 neighbours within 8, 16, 21, 42 and 60" are summed as flux relative to
  the target (`nb_flux_ratio_*`), and variable neighbours are listed (`nb_variables_42`).
- **Agreement.** A periodic signal is believed only if two independent surveys show it. The
  Gaia bands count as one survey, and so do the ZTF bands.

## BHOI-108 in detail

- **Orbit (DR4 SB1).**
  - P = 27.0349 +- 0.0035 d, e = 0.075, omega = 73 deg
  - K = 102 km/s, mass function 2.97 Msun
  - m1 = 2.9 Msun (isochrone), so m2 >= 6.1 Msun
- **The star.** Gaia Teff 5720 K, logg 2.35, M_G0 = -1.40, 1.94 kpc.
- **Photometry at the orbital period.** All semi-amplitudes are in mmag.

  | survey | years | n | P/2 term | P term | minima vs conjunctions (orbit phase) |
  |---|---|---|---|---|---|
  | ASAS-3 V | 2001-2009 | 1021 | 87 +- 2 | 9 +- 2 | 0.008 |
  | ASAS-SN V | 2016-2018 | 363 | 82 +- 5 | 10 +- 5 | 0.003 |
  | Gaia G | 2014-2019 | 118 | 87 +- 2 | 10 +- 2 | 0.005 |
  | Gaia BP / RP | 2014-2019 | 104 / 102 | 93 / 80 | 9 / 13 | 0.003 / 0.006 |
  | TESS (QLP / TESS-SPOC) | S11, 65, 99-102 (2019-2025) | 5860 bins | 69 +- 0.4 | 3 | 0.004 |

  - Gaia's best period is 13.5227 d (LS power 0.95); ASAS-3's is 13.52 d.
  - The orbit's period error, carried 108 cycles to 2025, is 0.014 in phase. TESS lands 0.004
    from the predicted conjunction, so the photometry and the RV orbit agree across 24 years.
  - BP > RP amplitude, a slightly larger signal in the blue, is normal for ellipsoidal variation.
  - TESS is lower because of its redder band and some dilution: one sector sits low in the plot.
- **Expected for a dark companion.**
  - R1 = 16.7 Rsun from luminosity (18.8 from logg); a = 79 Rsun.
  - Predicted 28 mmag (40 with the logg radius) at sin i = 1.
  - The star's Roche-lobe radius for m2 = 6.1 Msun is ~25 Rsun, so R1/R_L = 0.72 on the
    luminosity radius.
  - The measured 87-93 mmag needs R1 ~ 24 Rsun: a Roche-filling star.
  - The low-order formula under-predicts near filling, so the mass ratio cannot be read off it.
    It says the star is very nearly filling its lobe, not what the companion weighs.
- **What this does and does not change.**
  - Done: the ASAS "EC" period is resolved, the orbit is confirmed by photometry, and
    pulsation, eclipses and a variability artefact are ruled out.
  - Not done: the companion's nature.
  - The "leans ordinary" part is inference: Roche-filling + no eRASS1 X-ray source + emission
    lines suggest a mass-transferring binary with a disc-hidden companion. The X-ray limit was
    not computed per source; see the first look.

## Grade 2, one row each

The verdict column is new. "First look" is the verdict from `gaia_bh.md`. Amplitudes are
semi-amplitudes in mmag. "Limit" is the best 95% upper limit at P/2 among testable series.
"Predicted" is the dark-companion ellipsoidal amplitude.

| BHOI | P (d) | light curves | at P (mmag) | at P/2 (mmag) | P/2 limit (mmag) | predicted (mmag) | first look | light-curve verdict |
|---|---|---|---|---|---|---|---|---|
| 027 | 417.7 | gaia,ztf | - | - | 0.82 | 2e-04 | nothing decisive | not expected |
| 037 | 2547 | asas3,gaia,tess,ztf | - | - | - | 1.2 | nothing decisive | untestable |
| 039 | 2324 | gaia,tess,ztf | - | - | - | 9e-06 | nothing decisive | untestable |
| 041 | 745.1 | gaia,tess,ztf | - | gaia/G 5±1, gaia/RP 4±0 | - | 35 | nothing decisive | tension: too little ellipsoidal (Gaia only) |
| 042 | 2093 | asassn,gaia,tess | - | - | - | - | nothing decisive (orbit confirmed) | untestable |
| 043 | 1150 | asas3,gaia,tess,ztf | - | gaia/BP 6±1 | - | 4e-02 | nothing decisive | untestable |
| 044 | 550 | gaia,tess,ztf | - | - | 0.67 | 1.4 | nothing decisive | mild tension: flat below prediction (Gaia only) |
| 045 | 232.1 | asassn,gaia,tess,ztf | - | ztf/zg 31±7, ztf/zr 26±5 | - | 1.2 | nothing decisive | variable only |
| 046 | 2400 | gaia,tess,ztf | - | - | - | - | nothing available | untestable |
| 057 | 1353 | gaia,tess,ztf | - | ztf/zg 12±1, ztf/zr 8±1 | - | 0.14 | nothing decisive | not expected |
| 059 | 141.6 | gaia,tess | - | - | 1.7 | 8e-04 | weakly supports dark companion | not expected |
| 065 | 42.53 | asas3,gaia,tess | gaia/G 5±0, gaia/BP 5±1, gaia/RP 5±0 | gaia/G 10±0, gaia/BP 8±1, gaia/RP 14±0 | - | 0.2 | weakly supports dark companion | conflict (Gaia; ASAS-3 agrees below the cut) |
| 072 | 1466 | asassn,gaia,tess,ztf | - | - | - | 9e-02 | ordinary | variable only |
| 074 | 546.6 | asas3,gaia,tess | - | - | 4.3 | - | nothing decisive (orbit confirmed) | not expected |
| 075 | 873.5 | gaia,tess,ztf | - | - | 8.8 | 4e-02 | ordinary | untestable |
| 085 | 1031 | asas3,asassn,gaia,tess | asas3/V 220±13 | - | 45 | 0.28 | ordinary | explained: RVb modulation at the orbital period (ordinary, unchanged) |
| 094 | 186.2 | asas3,gaia,tess | - | gaia/RP 2±0 | - | 0.41 | nothing decisive | not expected |
| 096 | 1186 | asas3,asassn,gaia,tess | - | - | 36 | 9e-03 | nothing decisive (orbit confirmed) | untestable |
| 097 | 69.97 | asas3,asassn,gaia,tess | - | - | 8.5 | 0.13 | nothing decisive | not expected |
| 098 | 221.9 | asas3,asassn,gaia,tess | asas3/V 10±2 | - | 5.1 | - | ordinary | variable only |
| 099 | 101.2 | gaia | - | - | 10 | 2e-05 | weakly supports dark companion | not expected |
| 104 | 1889 | asas3,asassn,gaia,tess | - | - | 22 | - | ordinary | untestable |
| 107 | 243 | asas3,asassn,gaia,tess | gaia/G 16±3, asassn/V 20±5 | asassn/V 35±5 | - | 0.26 | ordinary | variable only |
| 108 | 27.04 | asas3,asassn,gaia,tess | gaia/G 10±2, gaia/RP 13±3, asas3/V 9±2 | gaia/G 87±2, gaia/BP 93±2, gaia/RP 80±3, tess/T 69±0, asas3/V 87±2, asassn/V 82±5 | - | 28 | nothing decisive | explained: ellipsoidal; leans ordinary (inferred) |
| 109 | 1695 | asas3,gaia,tess | - | - | 5.4 | 3e-03 | nothing decisive (orbit confirmed) | untestable |
| 110 | 517.6 | asas3,gaia,tess | - | - | 14 | 0.64 | nothing available | not expected |
| 111 | 1044 | asas3,gaia,tess | - | - | 11 | 3e-03 | nothing decisive | changes masses |
| 123 | 125.1 | asas3,gaia,tess | - | - | 0.72 | 7e-03 | ordinary | not expected |
| 126 | 183.7 | asas3,gaia,tess | - | - | 1.1 | 0.79 | nothing decisive | not expected |

"at P" and "at P/2" list every series that passes the test (testable, p_emp <= 0.01, >= 4
sigma); +-0 means an error below 0.5 mmag. Whether the surveys agree in phase is judged in the
verdict (`lc_reason` in the CSV has the full reason for each row).

## Sanity check: the same procedure on grades 1 and 3

| grade | 1 | 2 | 3 |
|---|---|---|---|
| rows | 26 | 29 | 71 |
| with a light curve | 26 | 29 | 71 |
| testable at P | 8 | 17 | 63 |
| testable at P/2 | 18 | 24 | 68 |
| orbit: P or P/2 in >=1 survey | 2 | 10 | 15 |
| orbit: in >=2 surveys | 1 | 2 | 9 |
| fake 1.37P: P or P/2 in >=1 survey | 2 | 3 | 6 |
| fake 1.37P: in >=2 surveys | 0 | 0 | 0 |
| fake 0.73P: P or P/2 in >=1 survey | 1 | 3 | 5 |
| fake 0.73P: in >=2 surveys | 0 | 0 | 0 |
| ellipsoidal within reach | 2 | 9 | 14 |

| grade-3 refute reason | rows | orbit-phased signal (>= 1 survey) |
|---|---|---|
| bad bootstrap | 41 | 2 |
| eclipsing | 5 | 5 |
| implausibly large eccentricity | 1 | 0 |
| inconsistent with RV | 16 | 4 |
| luminous companion | 1 | 1 |
| no astrometric signal | 3 | 1 |
| refuted in literature | 1 | 0 |
| too large scan angle signal | 3 | 2 |

"Orbit" counts sources with a passing signal at P or P/2 in at least one or two independent
surveys. "Fake" rows run the identical test at 1.37 P and 0.73 P. "Within reach" means the best
95% limit at P/2 is at or below the dark-companion prediction, or a signal was detected.

**Reading it:**
- **Eclipsing controls (5 of 5 recovered):**
  - 040: Gaia + ZTF; 11 mmag at P/2, and ZTF also at P.
  - 105: Gaia + ASAS-3 + ASAS-SN; 84-93 mmag at P, 59-66 at P/2.
  - 106: Gaia, ZTF, ASAS-3 and ASAS-SN; P/2 = 35.8 d at 118-155 mmag. ASAS-SN catalogues it as
    "EB 71.58 d", the orbital period.
  - 114: Gaia + ASAS-3; 49-60 mmag at P/2 = 86 d.
  - 116: Gaia + ASAS-3 + ASAS-SN; 172-245 mmag at P/2.
  - In every case the minima are on the conjunctions (offset <= 0.03) and the amplitude is 3x
    to ~700x the dark-companion prediction. A detection far above the prediction is the useful
    discriminator; the presence of a signal alone is not.
- **Other grade-3 rows with orbit-phased signals (>= 2 surveys):**
  - 058 ("luminous companion"): P/2 = 24.6 d in Gaia and ZTF (TESS shows 20 mmag too, over too
    few cycles to count). At 39-43 mmag it is consistent
    with the 52 mmag ellipsoidal prediction, so the light curve alone would not have refuted it.
  - 066 ("too large scan angle signal"): P/2 = 44.97 d in Gaia, ASAS-3 and ASAS-SN, 54-70 mmag,
    minima on the astrometric orbit's conjunctions, about the size the tidal formula gives for a
    Roche-filling 1 Msun giant. This suggests the astrometric orbit is real despite the
    scan-angle refutation, but a VIM cannot be excluded from photometry. ASAS-SN catalogues it
    as GCAS with period 44.92 d, which is P/2.
  - 068 ("bad bootstrap"): 115-126 mmag at P and P/2 in Gaia + ASAS-3; no mass, no prediction.
  - 080 ("inconsistent with RV"): **a semi-regular pulsation at the "orbital" period.** 157-159 d
    in ZTF, ASAS-3, ASAS-SN and Gaia, 0.2-0.4 mag. This is exactly the
    variability-induced-mover case: the astrometric "orbit" is probably the pulsation. Plot:
    `docs/img/gaia_bh_lc_bhoi080.png`.
- **Grade-3 rows with a signal in one survey only** (029, 033, 055, 063, 073, 095): not counted.
  Most have minima 0.12-0.17 of an orbit off the conjunctions, and the TESS ones span only a
  few cycles. This is about the rate the fake periods give.
- **Grade 1:**
  - Only BH4 is short enough (1.88 d) for a dark companion to show, and it does, at the
    predicted size.
  - The other 25 have P >= 104 d and predictions below 1e-3 mag; they are flat or untestable,
    which says nothing either way. BH13 has a one-survey 4 mmag ZTF signal off the
    conjunctions (0.075), not counted.

**Plain statement:** light curves do not separate the grades as groups. They do two useful things
row by row:
- They refute or complicate a row when the variation is far bigger than a dark companion can
  make (the eclipsing controls, 065, 111) or sits at the orbital period itself (080, a VIM).
- They confirm an orbit's period and phase when tides are big enough to see (108, BH4, 058, 066).

## Ways this could have gone wrong, and what was done about each

- **Sampling aliases.** Every series records its window-function peaks and alias flags.
  - TESS's 13.7 d orbit flags 108's TESS signal; Gaia and ASAS-3 carry it instead, and the TESS
    phase matches the RV orbit across 6 years, which systematics would not do.
  - Signals at 1 d (ASAS-3 for 126: 0.987 d) were not counted.
  - Several "=P" matches for orbits of 1000-2000 d (042, 057, 104) are trends over less than two
    cycles. The 3-cycle rule now excludes them.
  - 041's P/2 (372.5 d) cannot be told apart from one year in Gaia's 5.4-year span.
- **Blending.**
  - Neighbour flux is in the CSV.
  - 126 has 1.4x its own flux within one TESS pixel, so its TESS/ASAS curves are contaminated.
  - 099 sits in a crowded field (1.8x within 8"), so only Gaia's own photometry was used.
  - For 111 and 108 Gaia's point-source photometry shows the same amplitude as TESS/ASAS.
- **Flat = black hole?** No. A predicted amplitude is given for every row with masses. For 19 of
  29 grade-2 rows it is below 1 mmag, far below what the data reach, and 5 have no masses.
- **Saturation.**
  - ASAS-SN flags 108, 042 and others as possibly saturated, and ZTF has no rows for most G < 12.5
    stars (counted as no coverage).
  - 108's ASAS-SN amplitude agrees with ASAS-3 and Gaia, so saturation did not distort it.
- **Silent failures.**
  - Status per survey per source is kept: covered / no_coverage / failed / skipped.
  - The II/366 empty-answer bug above was caught by a known member.
  - Sky Patrol v2 never answered, so most ASAS-SN light curves are *missing*, not flat.
- **Pulsation at the orbital period.** Looked for deliberately (`best_vs_orbit`). Found in 080
  (grade 3) and 085 (grade 2, the RVb case). No grade-2 row has pulsation masquerading as the
  orbit.

## What was not checked

- **ASAS-SN Sky Patrol** (general light curves). The server at asassn-lb01.ifa.hawaii.edu:9006
  timed out every time, so only the ~22 catalogued variables have ASAS-SN data. The v1 web form
  asks for an email address and was not used.
- **ATLAS** forced photometry needs an account. Only its variable catalogue was used.
- **TESS for G >= 14 grade-1/3 rows** (53 sources). TESS's own pipelines were not re-reduced:
  - no custom apertures, and no TESScut for sectors missing from SPOC, TESS-SPOC and QLP;
  - long-period signals across sectors are destroyed by the per-sector normalisation.
- **Gaia DR4 `vari_epoch_flags`** (per-epoch rejection flags, 158 GB product) were not fetched.
  Outliers were handled by the cleaning rule instead.
- **Eccentric "heartbeat" brightenings at periastron** (relevant to 027 at e = 0.99) were not
  searched for. The sparse data would usually miss an hours-long event.
- **Light-curve modelling** (Roche geometry, PHOEBE-style). Amplitudes were compared with the
  low-order formula only. No mass ratios were fitted.
- **X-ray limit for 108** was not computed. The "should be X-ray bright" argument is
  qualitative.
- **Hipparcos, KELT, ASAS-SN g-band, OGLE, NSVS, MASCARA, WASP**: not queried.

## Run it

```
export ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data
D=spikes/gaia_bh/lightcurves
uv run python -I $D/fetch_gaia_epoch.py   # Gaia DR4 epoch photometry: ~3.6 GB range reads, 1.6 MB kept
uv run python -I $D/fetch_tess.py         # TESS (MAST): 536 sector files, 282 MB, parsed in memory
uv run python -I $D/fetch_ground.py       # ZTF, ASAS-3, ASAS-SN variables (+ ATLAS 'skipped')
uv run python -I $D/catalogs.py           # Gaia DR3 neighbours, ASAS-SN / ACVS / ATLAS variable catalogues
uv run python -I $D/analyse.py            # -> outputs/gaia_bh/lc_series.csv, results/.../gaia_bh_lightcurves.csv
uv run python -I $D/verdicts.py           # adds first_look / lc_verdict / lc_reason (grade 2)
uv run python -I $D/summary.py            # the per-grade tables above (--grade2: the grade-2 table)
uv run python -I $D/plots.py BHOI-108     # folded plots (docs/img/)
uv run pytest $D
```

Provenance:
- Every survey answer is stored under `<data>/gaia_dr4/lightcurves/<survey>/<source_id>.json`
  (status, query, counts, UTC) next to a compact Parquet.
- The Gaia run log (product, host, bytes, times) is in `gaia/_provenance.json`.
- Downloads totalled ~3.9 GB (Gaia 3.58 GB of range reads, TESS 0.28 GB). 86 MB is kept on disk.
- All queries used the project's anonymous user agent, except a few manual curl probes during
  set-up, which sent the same generic string.

Conventions:
- Times are BTJD = BJD - 2457000. HJD/BJD, UTC/TDB and TCB/TDB differences (< 70 s) are ignored.
- DR4 t_periastron is days from J2017.5 (JD 2457936.875).
