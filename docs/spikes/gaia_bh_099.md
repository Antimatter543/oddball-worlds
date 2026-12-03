# Gaia-BHOI-099 deep dive: why "uncertain", does the orbit hold up, is there a hidden neighbour?

Gaia DR4 5476577876477650944 (Gaia-BHOI-099) is a faint red dwarf (G 19.08) about 210 pc away,
at RA 94.483°, Dec −64.874°. Gaia's catalogue fits it with a 101-day orbit around something it
cannot see. The fit puts that unseen companion at 2.67 (1.97–3.57) solar masses. This note
follows up the first look in [`gaia_bh.md`](gaia_bh.md), using DR4's own per-visit
measurements, the DR4 black-hole paper and deep sky images. **Nothing here is a discovery
claim.** The orbit is still unconfirmed. Only radial-velocity measurements (spectra showing the
star moving towards and away from us) can confirm it.

Code: `spikes/gaia_bh/deepdive_099/`. Outputs go to `outputs/gaia_bh/deepdive_099/` and raw
downloads to `data/gaia_dr4/bhoi099/` (neither is committed). Work done 2026-12-03.

## The three verdicts

1. **Why the paper calls it "uncertain": the companion is too light, not the orbit too shaky.**
   - **What the paper says.** It names this star once, in the paragraph on orbits that passed
     its reliability checks: "Finally, we classified as 'uncertain' Gaia DR4
     5476577876477650944, which is a low-mass star with an astrometric mass function and
     $M_{2}$ below 3. This might indicate a neutron-star companion." (arXiv:2612.04279, Sect.
     2.1; quoted from the downloaded text, including its odd wording.)
   - **The hypothesis holds, with one correction.**
     - The "> 5 solar masses" rule appears in the abstract, and as an explicit cut only for
       the radial-velocity orbits (Sect. 2.2, criterion I).
     - For astrometric orbits like this one, the paper gives no general 5-solar-mass cut.
       Instead it makes this single named exception.
     - In the candidate table, every "solid" (grade 1) row has m2 ≥ 6.0 solar masses. Of the
       29 grade-2 ("uncertain") rows, 099 has both the lightest companion (2.67) and the
       lightest visible star (0.17).
   - **Neutron stars.** The paper mentions them only twice: once in the introduction (maximum
     neutron-star mass "approximately 2–3 M☉") and once in that sentence. There is no other
     discussion of the 2–5 solar-mass range.
   - **Other papers.** I searched the full text of 16 DR4-era arXiv papers for this source and
     found it in none.
   - **A correction to the first look.** The abstract's "one at a distance of only 200 pc" is
     Gaia BH21 (199 pc, solid), not this star (210 pc). So 099 is not the nearest candidate,
    as `gaia_bh.md` calls it.

2. **Orbit: reproduced exactly from the raw data, and it survives every test I ran. But the
   signal is only moderately strong, and the companion mass is wide open.**
   - **Exact reproduction.** Rebuilding Gaia's input (65 visits) and evaluating the published
     orbit gives a misfit (χ²) of 41.14082, against the published 41.140823.
   - **Search over all periods.** A search from 10 to 2000 days finds the same orbit (101.18 d,
     e 0.28, a0 2.69 mas). It beats "no orbit" by Δχ² = 229. Pure noise gives at most 33 (in
     300 trials).
   - **Leave-out tests.** Dropping any single visit (65 cases) or any single year (6 cases),
     the search still lands on 101.0–101.5 d.
   - **Scan-angle artefacts.** Fake signals that depend only on Gaia's scanning direction never
     land within 3% of 101.2 d (0 of 300). Models of that kind explain at most 30 of the 229 χ²
     units.
   - **The paper's bootstrap test passes, but only just.** The 84th-percentile period is 3.2σ
     from the published one, against a 3.5σ limit.
   - **Signs of weakness.**
     - 12.6% of the 500 bootstrap resamples prefer another period, mostly ~1340–1880 d.
     - Three of six half-size subsets of the data prefer another period, though 101 d is never
       worse than their best by more than Δχ² 4.6.
   - **The main rival.** It is a ~1536-day orbit, worse by Δχ² 13.5, that would make the
     companion a brown dwarf (0.07 solar masses).
   - **Companion mass, from the resampled orbits.**
     - m2 = 3.0 solar masses (16th–84th percentile 2.0–4.3; 2.3rd–97.7th percentile 1.5–9.2).
     - 30% of the samples fall below 2.5 solar masses. So neutron star versus light black hole
       is not decided by these data.

3. **Blended neighbour: no evidence for one, down to about 0.8″. Inside that, only the
   astrometry speaks, and it argues against a simple blend.**
   - **Gaia's own catalogue.**
     - The nearest other Gaia source is 4.08″ away, a background star with parallax 0.20 mas.
     - The star's own blend and double-image flags are all clean: RUWE 1.12,
       `ipd_frac_multi_peak` 0, `blended_transits` 0 and `sea_num_components` 1.
   - **Deep imaging.** Legacy Surveys DR10 images (DECam, 2016–2019, seeing 1.2–1.5″) show
     nothing beyond the 0.8–4″ residual patterns that the 4.08″ control star also shows. The
     limits reached are 4.2, 5.5 and 5.3 mag fainter than the target in r, i and z.
   - **Toy blend model.** A model of a faint neighbour drifting in and out of Gaia's
     measurement window can account for only 72 of the 229 χ² units the orbit explains.
   - **Other archives** add nothing within 4″: VHS (2016–17 infrared), SkyMapper and 2MASS.
     Details and gaps are below.

## Words used here

- **Astrometry**: measuring where a star is on the sky. Gaia measures each star many times. A
  star with an unseen companion traces a small ellipse (its "wobble") on top of its straight-line
  drift (proper motion) and yearly parallax loop.
- **mas**: milliarcsecond, 1/3,600,000 of a degree. The wobble here is 2.7 mas across, smaller
  than a coin seen from 1,000 km.
- **Transit / visit**: one pass of the star across Gaia's camera. The star crosses 8–9 detectors
  (CCDs), and Gaia measures position only *along* its scan direction, in one dimension per pass.
  The direction it is scanning at the time is the **scan angle**.
- **Orbital solution**: the fitted orbit. It has period P, eccentricity e (0 = circle), the size
  of the wobble a0, three orientation angles, and the time of closest approach.
- **χ² (chi-squared)**: a misfit score, the sum of (data − model)² / error². Lower is better. A
  drop of Δχ² ≈ 10 or more for a few extra parameters is a meaningful improvement. With honest
  error bars, a good fit has χ² close to the number of data points minus the number of
  parameters.
- **Mass function f_M**: the combination (a0 / parallax)³ / P², in solar masses, which the
  wobble fixes directly. It equals m2³/(m1+m2)². With m1 known, it gives m2.
- **Neutron star (NS) / mass gap**: neutron stars top out near 2–3 solar masses. The lightest
  known black holes are around 5. Objects of about 2.5–5 solar masses are rare and hard to
  classify.
- **Bootstrap**: refit many fake datasets, each made by drawing the 65 visits at random with
  repeats. If the answer jumps around, the original fit leaned on a few visits.
- **Jackknife**: refit after leaving out one visit, or one block of visits, at a time.

## 1. What the paper says (arXiv:2612.04279, Gaia Collaboration, Mazeh et al.)

All quotes and numbers below come from the downloaded paper text, not from memory.

- **Starting sample (Sect. 2.1).** The paper takes all Orbital (astrometry-only) solutions
  with astrometric mass function f_M,a > 2 solar masses, using the parallax corrected by
  `tentative_parallax_bias` with 7 µas of added noise. This gives 103 sources.
- **Reliability filters, in order.**
  - `astro_scanangle_ampl35_over_error` > 5 with P < 1 yr: 20 flagged. This star has
    **2.19**.
  - A bootstrap of 500 resamples (Appendix A): reliable if the 16th and 84th percentiles of
    both a0 and P are "within 3.5σ of the corresponding published values". 56 failed.
  - A phase-distance correlation test (Binnenfeld et al.): "none of the solid solutions showed
    a suspicious scan-angle dependence".
  - Gaia epoch radial velocities, where they exist (16 incompatible). This star is too faint
    for them.
  - Eclipses (4 refuted).
- **"Uncertain" rules.** A source is "uncertain" if the minimum companion mass satisfies
  M2,min ≤ 2 M1 (the visible star could be evolved or stripped). Separately, this star is
  named. Its M2,min (~2.0) is far above 2 × M1 (0.34), so the general rule does not apply. It
  is the companion-mass sentence alone that makes it "uncertain".
- **Totals.** "We found 60 unreliable solutions, 5 eclipsing or refuted, 17 uncertain
  candidates, and 19 solid BH cases, in addition to Gaia BH1 and BH2."
- **What the paper does not say.**
  - It gives no per-source bootstrap or phase-distance result for this star.
  - That it passed them is an inference from where the sentence sits: in the text that follows
    the reliability filters, describing candidates "with reliable orbits".
- **Where the "> 5 solar masses" wording appears.**
  - In the abstract: "masses higher than 5 M☉ and more than twice the mass of the luminous
    star".
  - In the introduction.
  - As the explicit RV-orbit cut "M2,min > 5 M☉" (Sect. 2.2).
- **Other papers.**
  - An arXiv title search for "Gaia Data Release 4" returned 39 papers, 35 of them posted on
    2026-12-01/02.
  - I downloaded the HTML of 16 likely ones and searched each for the source ID (and parts of
    it) and "BHOI-099": no hits. The 16 were the NSS exoplanet orbits, catalogue validation,
    astrometric solution, nearest stars, mass–luminosity relation, bottom of the main
    sequence, source environment, RVS line-integral binaries, massive-star multiplicity,
    transiting planets, cluster-dynamics BHs, partial-orbit dark companions, the WD–NS
    companion paper (2611.36976), orbit orientation, microlensing and GW background.
  - The DR4 NSS documentation chapter on masses mentions black-hole candidates only
    generically.
  - So, as far as I checked, **no other DR4 paper singles out this source.**
  - Not checked: the main NSS overview paper (Arenou et al. 2026a/b). Its arXiv number did not
    show up in my title search.

## 2. The orbit, refitted from Gaia's own per-visit measurements

### Getting the data

- **Epoch astrometry.** It came from the Gaia archive's DataLink service, **anonymously**: a
  POST to `https://gea.esac.esa.int/data-server/data` with `RETRIEVAL_TYPE=EPOCH_ASTROMETRY`,
  `RELEASE=Gaia DR4`, `DATA_STRUCTURE=DATAMODEL_GAIA`.
  - The first attempt returned HTTP 500 after 220 s. The retry worked (137 s, 48 KB).
  - The ESA NSS tools README says a login is needed, but none was.
  - The DR4 bulk "golden sample" of epoch astrometry only covers G < 16, so it does not help
    here.
  - Script: `datalink.py`, attempts logged as JSON lines.
- **Which visits Gaia used.** `nss_epoch_flags` (from the DR4 bulk bucket, `fetch_bucket.py`)
  says exactly which visits and detectors the orbit fit used:
  - 65 visits, 558 CCD measurements, equal to `astrometric_n_good_obs_al` = 558;
  - 79 visits in the file, of which 11 have no usable data and 3 were used by the single-star
    fit but not by the orbit fit;
  - span 1856 days (2014-12 to 2020-01), median per-visit error 0.73 mas.
- **Conventions.** These follow ESA's `nsstools-dr4` (commit 4983d33, read, not imported):
  - inverse-variance mean of each visit's CCDs, circular mean of the scan angle;
  - reference epoch J2017.5;
  - Thiele–Innes orbit terms;
  - no colour term for Orbital solutions.
  - Code: `epochs.py`, `model.py`, tested in `test_model.py`.

### Reproduction (verified from data)

| quantity | published | this refit |
|---|---|---|
| χ² at the published orbit | 41.140823 (`obj_func_value`) | 41.140823 |
| goodness of fit F2 | −1.1856 | −1.1856 |
| period (d) | 101.18 ± 0.42 | 101.18 |
| eccentricity | 0.28 ± 0.12 | 0.28 |
| a0 (mas) | 2.69 ± 0.28 | 2.69 |
| inclination (deg) | 145 ± 11 | 145.3 |

The match is exact. So the binning, time scale, scan-angle and orbit conventions are the same
as Gaia's. Every test below runs on the same 65 numbers Gaia fitted.

![period search](../img/gaia_bh_099_periodogram.png)

*Top: how much better an orbit at each trial period fits than "single star, no orbit"
(χ² 270.2 for 60 degrees of freedom). Bottom: the best period found in 500 bootstrap
resamples (blue) and in 300 fake datasets containing only a scan-angle signal (red).*

### Is it the best period, or one of several?

- **Strength.** A single star (5 parameters) gives χ² = 270.2 for 65 visits. The best orbit
  gives 41.1, so Δχ² = 229.
  - In 300 pure-noise simulations with this star's visit pattern, the same search found
    Δχ² of 16.5 (median), 25.3 (95%), 29.3 (99%) and 33.3 (maximum).
  - The signal is real in the sense that it is not noise.
- **Other peaks** (refined fits; Δχ² relative to the 101-d orbit):

| period | Δχ² | companion mass if true | note |
|---|---|---|---|
| **101.2 d** | 0 | **2.67** | published |
| ~1536 d | +13.5 | 0.07 (brown dwarf) | broad plateau; wobble of 2.1 mas over a ~4-year orbit |
| 32.1 d | +23.2 | 14 | next to Gaia's ~31.4-d revisit pattern (the main peak in this star's spectral window) |
| 45.4 d | +34.0 | 9.4 | |
| 24.1 d | +43.1 | 40 | |

- **The 1536-day rival matters most.** A Δχ² of 13.5 for the same number of parameters is a
  likelihood ratio of about 840 in favour of 101 d. That holds only if the error bars are
  right, and they look right (χ²/dof = 0.78).
  - An orbit that long is not well sampled in a 5-year window. It shows up again in the
    bootstrap (below).
  - Being wrong about it would turn a "possible neutron star or black hole" into a brown
    dwarf.
- **Gaia scanning-law periods** (the satellite's precession of 63.1 d, beats of it with the
  year, and fractions of a year) are not at 101.2 d. The nearest are 96.5 d and 121.8 d.

### Could the scanning pattern fake it? (verified from data)

- **What a fake looks like.** Signals caused by a partly resolved neighbour depend on the
  scan angle. They are usually modelled as harmonics of it (the paper's "ampl35").
- **DR4's own table.** `spurious_signal` gives scan-angle amplitude significance 2.19, below
  the paper's cut of 5. Its circular-orbit periodogram peaks at 101.84 d (false-alarm
  probability 10^−15.4), and adding the scan-angle model barely moves that peak.
- **My refit.** Scan-angle harmonics alone (k = 3, 5, or k = 2–5) take χ² from 270.2 to only
  248.6 or 240.8, against 41.1 for the orbit. Adding them on top of the orbit changes χ² by
  1 (k = 3, 5) or 4.4 (k = 2–5, 8 more parameters). So no scan-angle signal is left over.
- **Injections.**
  - I made 300 fake datasets: this star's visits and errors, no orbit, and a random scan-angle
    signal (harmonics 2–5) with the same RMS as the orbit (1.8 mas). Then I ran the same search
    on each.
  - The fakes landed at about 18 d (35%), 11 d, 42–47 d, and **88–96 d (29%), near a quarter
    year (91.3 d)**.
  - None landed within 3% of 101.2 d.
  - On the real data, an orbit at 91–93 d is far worse than at 101.2 d (χ² 213 against 41.7),
    so the real signal is not the nearby fake peak.
- **The three visits Gaia's orbit fit dropped.** Adding them back (68 visits) gives P 101.25 d,
  a0 2.62 mas, e 0.27. No change.

### Does it depend on a few visits? (verified from data)

- **Drop one visit** (65 refits, each a full search from 10 to 2000 d): the period stays at
  101.10–101.45 d every time. The other parameters move by about 1σ: a0 2.57–2.93 mas,
  e 0.23–0.36, inclination 138–147°.
- **Drop one year of data** (6 refits): period 101.05–101.32 d every time.
- **Halves.**

| subset | visits | best period | is 101 d close? (Δχ² to best) |
|---|---|---|---|
| first half in time | 32 | 32.5 d (e 0.97, implausible) | 3.0 |
| second half in time | 33 | 100.4 d | 0 |
| Gaia field of view 1 only | 27 | 1524 d | 2.2 |
| field of view 2 only | 38 | 101.0 d | 0 |
| odd-numbered visits | 32 | 45.4 d | 4.6 |
| even-numbered visits | 33 | 101.9 d | 0 |

  With half the data, 101 d is always among the best answers but not always the best. This is
  what a real signal at signal-to-noise ~10 looks like: one that is not much stronger than it
  needs to be.
- **Bootstrap** (500 resamples, each a full search, as in the paper's Appendix A):
  - period percentiles (16/50/84): 100.92 / 101.41 / 102.53 d. Against 101.18 ± 0.42 d, that
    is 0.6σ and **3.2σ** (the limit is 3.5σ);
  - a0 percentiles: 2.42 / 2.81 / 3.14 mas. Against 2.69 ± 0.28, that is 1.0σ and 1.6σ;
  - **the paper's criterion: pass**;
  - 437 of 500 (87.4%) stay within 3% of 101.2 d. 55 (11%) jump to 1340–1880 d, 6 to 45 d and
    2 to 32 d.
  - For comparison, the paper's worked example of an unreliable orbit (P 107 d, significance
    17.3) failed because many resamples went to ~900 d. Here the long-period group is smaller,
    and it is not enough to fail the test.
  - My search is a global one, which is harsher than a local refit. The paper does not say
    which it used.

### Companion mass (computed from the fits; m1 from the table)

- **Method.** Each bootstrap orbit in the 101-d group (437) was combined with:
  - the parallax corrected for `tentative_parallax_bias` (−0.0568 mas), plus 7 µas noise, as
    in the paper;
  - m1 = 0.169 ± 0.009 solar masses (the table's value).
- **Result.**
  - f_M = 2.73 (1.70–3.97) solar masses.
  - **m2 = 3.04 (2.01–4.29), with a 2.3rd–97.7th percentile range of 1.48–9.23 solar masses.**
  - 30% of samples fall below 2.5 and 16% below 2.0.
  - The best fit alone gives m2 = 2.67 and f_M = 2.36, matching the table.
- **Reading.** The bootstrap range is wider than the table's 1.97–3.57 and centred higher,
  because resampling inflates a0 a little (median 2.81 against 2.69). Either way, the data
  allow anything from a heavy neutron star to a ~4-solar-mass black hole, and they do not
  prefer one. If the 1536-d rival were right instead, the companion would be a brown dwarf.

## 3. Is a neighbour blended in?

### How a neighbour could fake a wobble

- **The window.** For faint stars, Gaia reads a small window around each star, about 0.7″
  along the scan by 2.1″ across it. These are the standard 12 × 12-sample windows; I did not
  re-check the sizes in the DR4 documentation.
- **The mechanism.** A second source that falls inside the window on some scans and outside
  it on others pulls the measured position towards itself, by an amount that depends on the
  scan angle. Gaia's scan pattern repeats, so that pull can look periodic.

### Gaia DR4 itself (verified from data)

- **Neighbours.** 11 sources lie within 30″.
  - The nearest is **4.08″** away (1.40″ west, 3.87″ north): G 18.48, BP−RP 1.27, parallax
    0.20 mas, so an unrelated background star. RUWE 1.03.
  - Next come 8.27″ (G 20.34) and 10.54″ (G 20.52).
  - **Nothing lies within 4″.** At 4.08″ the neighbour is never inside the target's window.
- **The target's own flags**, all of which would flag a double or blended image:
  - RUWE 1.12 (1.0 = a good single-star fit);
  - `ipd_frac_multi_peak` 0, `ipd_frac_odd_win` 0, `ipd_gof_harmonic_amplitude` 0.018;
  - `duplicated_source` false, `blended_transits` 0, `matched_multi_peak` 0;
  - source-environment analysis: `sea_env_flag` 0, `sea_num_components` 1;
  - 49 visibility periods.
- **Not ideal: the sky position.** The star lies 2.5° from the south ecliptic pole (ecliptic
  latitude −87.5°). Here Gaia's scans come from all directions, which is good for orbits but
  makes a dense pattern of revisits (the 31.4-d spectral-window peak).

### Toy blend model fitted to the visits (`blend_test.py`; verified from data, crude model)

- **Model.** A neighbour at separation 0.02–2.5″ and any position angle, either fixed on the
  sky (a background star that the red dwarf drifts past at 53.5 mas/yr) or moving with it (a
  wide companion). Whenever it is inside the window it pulls the measured position by its
  share of the light. Free parameters: the 5 single-star parameters, plus the flux share, plus
  a grid over separation and angle.
- **Best result.** χ² = 198.5, at 0.92″ (background) or 0.99″ (companion), with a flux share
  of about 0.7–0.9%. That is 72 units better than a single star, against 229 for the orbit.
- **Reading.** A simple partly-resolved neighbour does not reproduce the data. The model has
  hard window edges and no PSF shape, so it rules out the simple picture, not every possible
  blend.

### Deep images (`imaging.py`; verified from data)

![DECam image and residuals](../img/gaia_bh_099_cutout.png)

- **Data.** Legacy Surveys DR10 cutouts (DECam g, r, i, z; 2016.1–2019.9; 2–3 exposures per
  band).
  - Seeing (FWHM): 1.38 / 1.26 / 1.19 / 1.48″.
  - Catalogue depth (5σ point source): 25.0 / 24.7 / 24.1 / 22.7 mag.
  - The star moves less than 0.15″ during these years.
- **The DR10 catalogue is unusable here.** This patch is inside a DR10 `CLUSTER` mask (near
  the Large Magellanic Cloud), where the catalogue lists only Gaia stars: 6 of 6 in a 40″ box.
  Fainter objects are visible in the image. So I worked on the pixels instead.
- **Residual search.** I took the residual image (data minus the survey's fitted model of all
  the stars) and ran a matched-filter search for a point source 0.8–4″ from the target,
  skipping 1″ around other Gaia stars.

| band | target | 5σ limit in residuals | Δmag reached | strongest peak 0.8–4″ |
|---|---|---|---|---|
| g | 21.52 | 24.17 | 2.6 | +4.3σ at 3.9″ (edge of the neighbour's wing) |
| r | 19.88 | 24.05 | 4.2 | +3.4σ at 4.0″ |
| i | 18.02 | 23.55 | 5.5 | +6.3σ at 0.93″ |
| z | 17.20 | 22.48 | 5.3 | +4.6σ at 0.93″ |

- **Control test of the near-star residuals.** I measured the strongest positive and negative
  residual 0.5–1.6″ from the target, and the same around the 4.08″ star, which is about as
  bright in i and z (59.8 vs 62.1 nmgy in i).
  - Target, positive peaks: g +4.5σ at PA 239°, r +3.4σ at 135°, i +6.5σ at 121°, z +4.7σ at
    301°. The i band also has a −10.8σ hole at 0.67″.
  - Control star: g +4.6σ, r +6.9σ, i +7.5σ, z +2.9σ.
- **Reading.** A real companion would appear at the same position angle in every band. Here
  the peaks point in four different directions, and the control star shows peaks of the same
  size. **So these are PSF-model mismatch, not a source** (inference). The S/N also counts sky
  noise only, not the star's own photon noise, so the near-star peaks are overstated.
- **Coverage gap.** Inside about 0.8″ (less than one seeing width), these images cannot
  separate a companion. That zone is covered only by the astrometric blend model above.

### Other archives (`catalog_cones.py`, VizieR CfA mirror; verified from data unless marked)

| survey | epoch | within 10″ | notes |
|---|---|---|---|
| 2MASS | 1998-12-12 | 1 source, 0.11″ from the star's position then | J 15.58; H, Ks upper limits (flag AUU) |
| VHS DR5 (VISTA) | 2016-12 / 2017-01 (two detections) | star (0.06–0.08″), the 4.08″ neighbour, one source at 8.1–8.3″ | star J 15.65, Ks 14.81, pStar 0.99. G−Ks = 4.27, normal for a mid-M dwarf (my reading). No sign of an infrared excess from a hidden star |
| SkyMapper DR4 | ~2014–2021 | star (0.15″) and the 4.08″ neighbour | star ClassStar 0.975; `flags` 3 (SExtractor "has neighbours / deblended"; I read this as caused by the 4″ star) |
| DSS plates | SERC-J 1982-11-20; AAO-SES R 1996-02-19 | headers read only | the star was then 1.9″ and 1.2″ south-west of its 2017.5 position, about one plate pixel (1.7″ and 1.0″), too coarse to show what sits at today's position. Not analysed further |
| CatWISE2020, unWISE | – | **not checked** | the mirror returned zero rows even within 120″, which cannot be true of WISE; treated as a mirror failure. The CDS main site returned 404 that day |
| DES DR2 | – | **not checked** | zero rows within 120″; probably outside the DES footprint, but not verified |
| DELVE | – | **not checked** | an earlier Data Lab TAP query timed out |

## What was not checked

- **No new observations.** Radial velocities would settle it. The first look predicts
  K ≈ 36 km/s over 101 d at G 19.1, which needs an 8-m-class red spectrograph.
- **Gaia epoch photometry and light curves** were left to the parallel `gaia-bh-lightcurves`
  work.
- **The phase-distance correlation test** the paper used (Binnenfeld et al.) was not
  reproduced.
- **Published uncertainties.** I did not use the published correlation matrix. My mass range
  comes from the bootstrap instead.
- **Archives.** Gaia's BP/RP flux-excess factor, WISE (mirror failure), DES and DELVE were not
  checked. The DSS plates were not analysed.
- **Papers.** I did not search all 39 DR4-titled papers, only the 16 listed above. The main NSS
  overview paper was not found.
- **Below ~0.8″.** Imaging says nothing about a neighbour that close. The blend model is a
  toy.
- **Single-run results.** The bootstrap and injections are one run each, with a fixed seed.
  The fake signals were scan-angle harmonics only, not full simulated blends.

## How to rerun

```
ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data
uv run python -I spikes/gaia_bh/deepdive_099/fetch_bucket.py      # DR4 bucket rows + 30" cone
uv run python -I spikes/gaia_bh/deepdive_099/datalink.py          # epoch astrometry (anonymous)
uv run python -I spikes/gaia_bh/deepdive_099/analyse.py --nboot 500 --ninj 300   # ~23 min
uv run python -I spikes/gaia_bh/deepdive_099/blend_test.py
uv run python -I spikes/gaia_bh/deepdive_099/imaging.py
uv run python -I spikes/gaia_bh/deepdive_099/catalog_cones.py
uv run python -I spikes/gaia_bh/deepdive_099/figures.py
uv run python -I -m pytest -q spikes/gaia_bh/deepdive_099/
```

(Prefix each command with the `ODDBALL_DATA` setting.) Each download is saved next to a
provenance file (`*.json` / `provenance.jsonl`) recording the URL, time and size.
