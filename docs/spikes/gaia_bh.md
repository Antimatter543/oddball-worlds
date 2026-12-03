# Gaia DR4 black-hole table: a first look at the uncertain candidates

Status: **first look, one session, 2026-12-03 (the day after Gaia DR4).** This collects archival
evidence for the 126 rows of DR4's black-hole table (`bh_two_body_orbit`), focusing on the 29
rows graded "uncertain". It is a table plus notes, not a pipeline. **Nothing here is a
discovery.** Every verdict below is a judgement on archive data that anyone can re-run. None of
it replaces spectra.

Code: `spikes/gaia_bh/`. Table: `results/gaia_bh/gaia_bh_evidence.csv` (126 rows, one per BH-table
source, 109 columns, ~80 kB). Gaia epoch RVs used in the fits: `outputs/gaia_bh/rv_epochs.parquet`
(not committed). Raw downloads: `<data>/gaia_dr4/` (~150 MB on disk).

**Updates, same day (2026-12-03).** Two follow-ups change some verdicts below; this file is left as
first written apart from this note and one correction.
- [`gaia_bh_099.md`](gaia_bh_099.md): the orbit of BHOI-099 refitted from DR4's per-visit astrometry,
  what the paper says about it, and a blended-neighbour check.
- [`gaia_bh_lightcurves.md`](gaia_bh_lightcurves.md): light curves for the grade-2 rows. BHOI-108 is a
  tidally stretched star, 065 moves from "weakly supports" to "in conflict", and 111 is at least a triple.
- Correction: 099 is the nearest *grade-2* row, not the nearest candidate overall. Gaia BH21 (grade 1,
  ~200 pc) is nearer.

**In brief.**
- **Nearest uncertain (grade-2) candidate (5476577876477650944, Gaia-BHOI-099, 210 pc).** The visible star is an
  ordinary M4-ish red dwarf, not a white dwarf.
  - If the Gaia orbit is right, the companion has a mass of 2.0–3.6 Msun (16th–84th percentile)
    and gives no light. A normal star that heavy would be ~2,400–24,000 times brighter than the
    whole system.
  - That leaves a heavy neutron star or a light black hole, or, only in the lower half of the
    range, a pair of massive white dwarfs.
  - Nothing else exists on it in the archives: no spectrum, no RVs, no X-ray detection (eROSITA
    looked), no UV coverage. Gaia gives no RVs at G = 19.
- **Grade-2 verdicts (29 candidates):**
  - **Points to an ordinary explanation (7):**
    - 107 and 075: the light centre moves less than the star does, so the companion (or a
      blend) gives light. 107 is also flagged double-lined by Gaia.
    - 123, 085, 072: the RVs move far less than the astrometric orbit needs.
    - 098: a known hydrogen-deficient post-mass-transfer binary.
    - 104: a visual double, so the astrometric signal is at risk.
  - **Weakly supports a dark companion (3), each with a stated condition:** 099, 065, 059.
  - **The rest:** 17 have evidence that decides nothing (for 4 of them independent Gaia RVs
    confirm the orbit, but not what the companion is), and 2 have nothing beyond Gaia.
- **Sanity check:** the method **cannot tell the three grades apart independently.**
  - The only test that splits them is "do the Gaia epoch RVs move as much as the astrometric
    orbit predicts?". The DR4 team used the same RVs, so it reproduces their grading by
    construction.
  - It has no RVs for 17 of the 18 grade-1 Orbital solutions.
  - Photometric, UV, IR, X-ray and radio checks do not separate the grades at all.
- **Beyond the table:** 2,618 DR4 sources outside it have a companion lower mass bound (m2_lower)
  above 3 Msun. 483 of those also have m2_lower > 2 m1. These counts come with no vetting at all.

## The table and what its grades mean (from the DR4 data model and paper)

`bh_two_body_orbit` is a DR4 "performance verification" table. It has the same columns as the main
binary-orbit table `nss_two_body_orbit`, plus a few extra fields:
- a candidate id (Gaia-BHOI-nnn, "black hole object of interest")
- a name for the solid ones (Gaia BH1 ... BH26)
- `confidence_level`
- `refute_reason`

The data model
(https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_performance_verification/ssec_dm_bh_two_body_orbit.html)
defines `confidence_level` "at the release time of Gaia DR4" as:

- **1, solid:** "pre-DR4 black holes (Gaia BH1,2,3) and solid DR4 black-hole candidates". 26 rows.
- **2, uncertain:** "uncertain DR4 black-hole candidate". 29 rows.
- **3, refuted or unreliable:** the reason is in `refute_reason`, e.g. "too large scan angle signal"
  (probably a half-resolved neighbour or nebulosity), "inconsistent with RV", "bad bootstrap",
  "eclipsing", "luminous companion". 71 rows.

(The data model says "four values" and lists three; the table has only 1, 2 and 3.)

The paper is Gaia Collaboration, Mazeh, Panuzzo, Holl, El-Badry et al., *Gaia Data Release 4:
Dormant black holes discovered in binaries*, arXiv:2612.04279 (A&A, accepted 2026-11-14). It uses
the same wording ("solid", "uncertain", "refuted or unreliable", Appendix C).

**How the 26 solid ones were picked.** This is not confirmation in the usual sense: they are
"high-confidence candidates", and the paper asks for follow-up. Everything is Gaia-only:
- a highly significant orbit
- companion mass M2 > 5 Msun and M2 > 2 x M1, so that a normal (main-sequence) companion would
  outshine the visible star
- astrometric mass function > 2 Msun (> 3 for combined astrometric + RV solutions)
- a scan-angle test against half-resolved neighbours
- a bootstrap test of the orbit
- the Gaia epoch RVs agreeing with the astrometric orbit
- no eclipses in Gaia photometry

Ground-based spectra (FEROS, HERMES, SOPHIE; 82 spectra of 15 sources) were a spot check, not a
requirement.

**Why the 29 are "uncertain"** (paper, Sect. on the uncertain list):
- **No mass estimate for the visible star** (4 rows: 042, 074, 098, 104).
- **Companion mass not clearly more than twice the visible star's**
  (M2,min <= 2 M1). A stripped or evolved visible star plus a hidden ordinary companion then
  cannot be excluded.
- **Single-lined spectroscopic (SB1) orbits whose minimum mass only just passes the cut**
  (065 at ratio 2.23, 108 at 2.07).
- **Combined solutions (AstroSpectroSB1) that fail the 2 M1 cut or have a mass function below 3.**
- **099 on its own:** "a low-mass star with ... M2 below 3. This might indicate a neutron-star
  companion".

Two loose ends from the release:
- The ESA story page (https://www.cosmos.esa.int/web/gaia/dr4-black-holes) says "23 new black
  holes and ... another 111 black hole candidates". The table has 100 non-solid rows.
- The DR4 known-issues page says NSS solutions for some bright sources are in `*_supp` tables.
  This did not matter here, because the BH table carries its own orbits.

## Words used below

- **Visible star / companion.** Gaia sees one point of light. The "visible star" (mass m1) is what
  the light comes from. The "companion" (m2) is the thing that pulls it around.
- **Astrometric orbit.** The small ellipse the point of light traces on the sky as it orbits.
  Its size a0 is in milli-arcseconds; divided by the parallax, it gives AU.
- **RV, K.** Radial velocity, the speed towards or away from us, measured from spectral lines.
  K is the half-range of the RV swing over an orbit.
- **The RV ratio R.** From the astrometric orbit (size, period, eccentricity, inclination) one
  can predict how big the RV swing should be (K_ast). R = measured swing / K_ast.
  - **R ≈ 1:** the predicted and measured swings agree, as they must for one bright star plus a
    dark companion.
  - **R > 1:** the light centre moves less than the star does. Something else is adding light,
    either the companion itself or a blended neighbour.
  - **R < 1:** this can't happen for a bright star plus a dark companion. It means the
    astrometric orbit, the parallax or the RVs are wrong, or the RVs come from a different body
    than the wobble.
- **Phase.** Where in the orbit an observation falls. A handful of RVs can look flat only
  because they all sit at the same phase. So every fit here reports `*_spread`: the range of the
  orbit's shape over the observed phases (2 = the full swing was sampled; below ~0.8, the fit is
  weak).
- **Light test.** Would a normal main-sequence star of the companion's minimum mass be brighter
  than the whole system? Two numbers are given:
  - `ms1_light_frac`: one star of mass m2_lower.
  - `ms2_light_frac`: two stars of m2_lower/2 each. This covers the "hidden close pair"
    escape route.

  Above 1, the companion can't be ordinary. For a supergiant visible star these numbers are tiny
  and the test says nothing.

## What was done (and how)

All positions were moved from DR4's epoch (J2017.5) to each catalogue's epoch using the DR4 proper
motion before matching. The search and match radii are listed in `xmatch.py`, and every matched
row keeps its separation.

| check | source | how many of 126 have it | notes |
|---|---|---|---|
| Gaia epoch RVs | DR4 `RvsEpochParametersSingle`, valid epochs only | 69 sources with >= 3 valid epochs | fitted with the orbit's shape fixed. Fit outputs: amplitude, centre-of-mass velocity, chi2 vs a flat line, phase spread. Errors floored at 0.5 km/s and scaled up by sqrt(chi2/dof) |
| K predicted from astrometry | BH table a0, P, e, i; parallax with DR4's tentative bias correction (about -0.058 mas) and 7 µas systematic | 126 | 4000-draw Monte Carlo. `gaia_rv_ratio_rawplx` gives the ratio without the bias correction |
| external RVs | APOGEE DR17, LAMOST DR7 LRS + MRS, RAVE DR6, GALAH DR3 | 15 sources | compared with the RV curve fitted to Gaia. The period error over the 2009–2019 gap is < 0.01 orbits for the three grade-2 cases |
| identifiers, literature | SIMBAD (CDS was down; the CfA mirror answered), VSX, DR3 NSS tables | 49 in SIMBAD | by Gaia DR3 id, then a 3" cone |
| CMD position, IR | DR4 dereddened colours; 2MASS; AllWISE; Mamajek dwarf table (2022.04.16) | 126 / 125 / 121 | `above_ms_mag`, `G_Ks0_excess`, WISE colour flags |
| UV | GALEX AIS (GUVcat) | 42 sources lie in GALEX coverage, 31 detected | coverage = any GUVcat source within 5' (GALEX avoids the bright Galactic plane, which hides most candidates) |
| X-ray | eRASS1 (Merloni+ 2024), 2RXS, 4XMM-DR13, CSC 2, 2SXPS | eRASS1 covers 57 (Galactic l >= 180); XMM pointed at 2 | Chandra and Swift coverage was **not** worked out, so a non-detection there means nothing |
| radio | VLASS epoch-1 components | covers 88 (dec > -40) | RACS (southern sky) not checked |
| Gaia variability, eclipses | DR4 `VariClassifierResult`, `VariSummary`, `VariEclipsingBinary`, `VariCompactCompanion` | 80 classifier rows / 52 sources | |

Each cross-matched catalogue was also queried at a known row of its own, to show that an empty
answer is a real empty answer. This was done for eROSITA, 2RXS, VLASS and Chandra.

## Grade 2, one row each

Verdicts are my judgement, made by hand from the CSV columns. "Supports dark companion" means the
evidence makes an ordinary companion harder to keep. "Ordinary" means a non-black-hole explanation
fits better. "Nothing decisive" means there is evidence, but it does not move things. "Nothing
available" means no data beyond Gaia's own orbit. Masses are 16th–84th percentiles from the table.
R values are measured / predicted RV amplitude, ±1 sigma, with the parallax bias correction
applied. **AstroSpectroSB1** rows fit the RVs together with the astrometry, so their R is a
consistency check inside one fit, not an independent test.

| id (BHOI) | Gaia DR4 source_id | what it is | P (d) | m1 / m2 (Msun) | evidence | verdict |
|---|---|---|---|---|---|---|
| 027 | 1375023957225438976 | F-type dwarf, G 14.2, 1.1 kpc | 418, e = 0.99 | 0.95 / 1.8–6.9 | AstroSpectroSB1; the e = 0.99 orbit makes Gaia RVs uninformative (spread 0.26). LAMOST: 18 epochs on two nights in 2018 sit 7–18 km/s below the Gaia RV curve. GALEX NUV 18.7 is no brighter than the star alone. A single normal 1.8 Msun companion is excluded by light (5x); a hidden close pair is not (0.5x) | nothing decisive |
| 037 | 1825519537883374080 | yellow supergiant (logg 0.8), 4.4 kpc | 2547 | 12.5 / 9.6–16.4 | R 1.09±0.12 (in-fit). A normal companion would give only 2% of the light. No literature | nothing decisive |
| 039 | 2008025716301531392 | hot B star (21,000 K), 2.6 kpc | 2324 | 6.0 / 7.4–8.0 | Gaia RVs scatter by **163 km/s** (errors ~7) and do not follow this orbit (chi2 6853 for 18 epochs). Either the visible star is in a second, short-period binary or its RVs are bad. Light test: one normal 7.4 Msun star would be 1.3x the system, so it is ruled out, but a pair (0.6x) is not | nothing decisive; needs spectra |
| 041 | 2008602689332951808 | cool supergiant (4100 K, logg 0.7), 3.2 kpc | 745 | 7.7 / 9.3–11.0 | R 1.16±0.05 (in-fit). The DR3 SB1 orbit agrees (P 747 d, K 29.6 km/s; same instrument, not independent). A normal companion would give 6% of the light | nothing decisive |
| 042 | 2013448099637948672 | HD 216927, B9 Ia supergiant, α Cyg variable, 3.2 kpc | 2093 | none / none | **R 1.03±0.21 (independent)**: the orbit is real. With no masses, and a supergiant that outshines any likely companion, R ≈ 1 does not tell dark from ordinary | nothing decisive (orbit confirmed) |
| 043 | 2018257256114218752 | metal-poor giant (5400 K, logg 1.3), 4.2 kpc | 1150 | 6.4 / 6.3–12.5 | Close to face-on: predicted K is only 6 km/s and very uncertain (R 1.38±0.90). Gaia RVs (8.4 km/s) agree with DR3's SB1 K of 8.6 | nothing decisive |
| 044 | 2027584142692981504 | F-type bright giant (logg 1.5), 3.4 kpc | 550 | 7.9 / 9.6–13.6 | R 1.15±0.08 (in-fit; 0.95 without the parallax correction). DR3 SB1 orbit agrees. A normal companion would give 8% of the light | nothing decisive |
| 045 | 2068093312135791744 | emission-line star, semi-regular variable (ASAS-SN), A_G 5.5, 2.1 kpc | 232 | 6.4 / 7.0–7.9 | No Gaia RVs. WISE excess W1–W4 = 2.0 (warm dust). A normal companion would give 6% of the light. A variable, dusty, emission-line source is the kind where the light centre can move without an orbit | nothing decisive |
| 046 | 2069473267946643200 | very red (BP–RP0 5.1), 2.4 kpc, no Gaia Teff | 2400 | none / none | R 1.01±0.15 (in-fit). No m1, so no mass test | nothing available |
| 057 | 2164495910384216064 | A-type giant, 5.7 kpc, LPV-like Gaia class | 1353 | 7.6 / 10.6–13.6 | R 1.11±0.07 (in-fit) but 0.74 without the parallax correction: at this distance the parallax zero-point decides R. A normal companion would give 7% of the light | nothing decisive |
| 059 | 2232326539342829056 | hot (15,800 K) fast rotator (vbroad 330 km/s), 1.9 kpc | 142 | 3.9 / 7.6–8.6 | No Gaia RVs. Light test: one normal 7.6 Msun star would be 3.0x the system and a pair 1.4x, so neither can hide. **But m2 depends on m1:** if the visible star is a stripped, low-mass star (the paper's worry), m2 drops to ~4.5 Msun and the test weakens. A hot fast rotator is the kind of star found in Be + stripped-star impostors | weakly supports dark companion, if m1 is right |
| 065 | 2922533968571295488 | late B star (13,700 K), 1.5 kpc | 42.5, circular | 2.4 / >= 5.4 (sin i = 1) | SB1, so the Gaia RVs are the orbit itself. One RAVE RV from 2012 lies 13.5±7.3 km/s off the Gaia curve: consistent, so the orbit holds over 7 years. Light: a single normal 5.4 Msun star would be 2.5x the system; a close pair just fits (0.96x). eRASS1 covers it, no source | weakly supports dark companion (a hidden close pair is not excluded) |
| 072 | 4060423843624457728 | IRAS 17339-2821: pulsating dusty giant (Gaia: Cepheid 0.95; ASAS-SN: SR), 3.9 kpc | 1466 | 5.8 / 5.9–18 | **R 0.41±0.17 (independent; 0.33 without the parallax correction)**: the RVs move too little for the astrometric orbit. Strong infrared excess (W1–W4 = 4.7). **Chandra source at 0.6"** (0.5–7 keV photon flux 2.2e-5 /cm²/s, very roughly 1e32 erg/s at 3.9 kpc; my conversion) | ordinary (RVs too small; a dusty pulsator). The X-ray source is the one thing worth a second look |
| 074 | 4104288482014341760 | BD-14 5027, OB star (27,000 K), 2.0 kpc | 547 | none / none | **R 1.14±0.19 (independent)**: the orbit is real. No m1, so the companion's nature is open | nothing decisive (orbit confirmed) |
| 075 | 4156798541685865984 | late B star (11,700 K), A_G 7.0, 2.6 kpc | 874 | 9.9 / 16–20 | **R 1.55±0.11** (in-fit; 1.35 without the parallax correction). The light centre's orbit is ~35% smaller than the star's, so about a third of the light comes from somewhere else: the companion or a blend (likely in a field this reddened). XMM pointed there, no source | ordinary (diluted light centre) |
| 085 | 5241913370370766848 | FY Car, RV Tauri variable (post-AGB), 5.7 kpc | 1031 | 4.4 / 7.0–10.0 | **R 0.64±0.10 (independent; 0.42 without the parallax correction)**: too small. Strong dust excess (W1–W4 = 5.1). A post-AGB star weighs ~0.6 Msun, not the isochrone's 4.4, so the masses in the table don't apply (my inference) | ordinary |
| 094 | 5308892530675338752 | A0-type giant, 3.8 kpc | 186, circular | 5.6 / 9.2–10.6 | R 1.09±0.06 (in-fit; 0.85 without the parallax correction). A normal companion would give 34% of the light. Dust excess W1–W4 = 2.0. eRASS1 covers it, no source | nothing decisive |
| 096 | 5334418414698679936 | HD 100198, A3 Ia supergiant, α Cyg variable, 3.0 kpc | 1186 | 33 / 29–58 | **R 1.15±0.06 (independent)**, so the orbit is real (0.95 without the parallax correction). Gaia RVs show pulsation (chi2 2729 for 53 epochs). A normal 29 Msun star would give only 4% of an Ia supergiant's light, so optical light cannot decide. A hot O-type companion would dominate the UV, but GALEX did not cover it | nothing decisive (orbit confirmed) |
| 097 | 5336782399021286784 | V536 Car, B2.5 Ib/II, slowly pulsating B star, 1.5 kpc | 70 | 4.1 / 5.5–6.7 | No Gaia RVs. 38 SIMBAD references. A Ib/II spectral class does not sit well with m1 = 4 Msun (my inference: such stars are usually heavier), so the masses are shaky. eRASS1 covers it, no source | nothing decisive |
| 098 | 5350445548988371456 | CPD-58 2721 = V426 Car, PV Tel variable (hydrogen-deficient supergiant), SIMBAD SB*, 3.5 kpc | 222, e = 0.61 | none / none | No Gaia RVs. SIMBAD links it to the hydrogen-deficient-binary literature, e.g. "TESS uncloaks the secondaries in hydrogen-deficient binaries" (2023MNRAS.518L..75J) and a 2026 catalogue of post-mass-transfer binaries (read by title only). In such systems the unseen companion is usually an ordinary B star hidden by the bright stripped one | ordinary (known post-mass-transfer binary; titles only) |
| 099 | 5476577876477650944 | **M4-ish red dwarf, 210 pc (686 ly)**, G 19.1 | 101, e = 0.28 | 0.17 / 2.0–3.6 | See the next section | weakly supports dark companion (orbit not yet confirmed) |
| 104 | 5523827331394385536 | HD 75860 = OS Vel, B-type supergiant, 2.4 kpc | 1889, e = 0.75 | none / none | No Gaia RVs. **Visual double in the WDS (B 1632): a companion at 1.9" that is 3.3 mag fainter** (measured 1929–2015). That separation is far too wide to be this orbit, but a neighbour that close and bright can bias Gaia's one-dimensional measurements (the paper's "scan angle" failure mode) | ordinary (risk of a spurious astrometric signal; not shown) |
| 107 | 5858879379518839168 | THA 17-40, emission-line star (G2 I:e in SIMBAD; Gaia 11,000 K), 3.9 kpc | 243 | 10.9 / 9.7–21 | **R 1.56±0.15 (independent; 1.20 without the parallax correction).** Gaia also marks 23% of its spectra as **double-lined**, i.e. two stars are seen | ordinary (the companion gives light) |
| 108 | 5864966688135985920 | CPD-63 2828, emission-line F giant (Gaia: Be/γ Cas class), 1.9 kpc | 27.04 | 2.9 / >= 6.1 (sin i = 1) | SB1. **ASAS lists it as a variable with period 27.07 d, the orbital period** (classified "EC"). Light: one normal 6.1 Msun star would be 1.1x the system (only just excluded); a pair would be 0.44x. Brightness changes on the orbital period mean either eclipses (an ordinary companion) or tidal stretching of the visible star (possible with a black hole). A light curve would tell which | nothing decisive; cheapest next check is a phase-folded light curve |
| 109 | 5865791558052015872 | HIP 66790 = CD-60 4826, A5 II bright giant, 2.6 kpc | 1695 | 13.1 / 12.6–21 | **R 1.02±0.07 (independent)**: the orbit is real. A normal 12.6 Msun star would give 4% of the light, so optical light cannot decide | nothing decisive (orbit confirmed) |
| 110 | 5865969992511202048 | WRAY 15-1163, emission-line star (Gaia: Wolf-Rayet class 0.98), 3.9 kpc | 518 | 8.8 / 8.1–16 | No Gaia RVs. Infrared excess. If it is a Wolf-Rayet or similar star, isochrone masses don't apply (my inference) | nothing available |
| 111 | 5876932703214903296 | heavily reddened (A_G 5.7) B/A star, 2.7 kpc | 1044, e = 0.81 | 12.3 / 8.9–26 | R 2.4±2.2, a weak fit (spread 0.63). **Chandra source at 0.2"**, but flagged extended/confused and inside the pulsar-wind nebula of PSR B1509-58. An XMM source sits 13.5" away, outside the match radius | nothing decisive (the X-ray is probably the nebula) |
| 123 | 6907829587034411520 | TYC 5188-327-1, F-type dwarf, **510 pc** | 125, e = 0.71 | 1.45 / 3.9–5.1 | **R 0.29±0.05** (in-fit, but the light-centre and RV parts of the combined fit disagree by 3.4x; no change without the parallax correction). The RV orbit alone (K 25.5 km/s) gives a mass function of 0.075 Msun, i.e. a companion of ~0.6–0.7 Msun at the astrometric inclination (my calculation). A 2009 RAVE RV is 18 km/s off the curve near periastron, as is one Gaia epoch. GALEX NUV 15.5 matches the star alone (no hot companion) | ordinary (the RV orbit says a light companion; the astrometric amplitude is the odd one out) |
| 126 | 4050270953275933440 | K giant, 2.6 kpc | 184 | 3.1 / 4.8–8.8 | R 1.08±0.20 (in-fit). Light: one normal 4.8 Msun star would be 1.2x the system (marginal); a pair would be 0.5x. No literature | nothing decisive |

**Counts:** ordinary 7 (072, 075, 085, 098, 104, 107, 123). Weakly supports dark companion 3
(059, 065, 099). Nothing decisive 17 (four of which have the orbit confirmed by independent Gaia
RVs: 042, 074, 096, 109). Nothing available 2 (046, 110).

**Parallax zero-point.** For the many grade-2 stars at 3–6 kpc (parallax 0.15–0.35 mas), DR4's
tentative parallax bias correction moves R by 15–35%. The in-fit AstroSpectroSB1 ratios sit at
1.08–1.16 with the correction and 0.85–0.95 without it. So the ~10% "excess" in those ratios
cannot be read as companion light.

## The nearest uncertain candidate: Gaia DR4 5476577876477650944 (Gaia-BHOI-099)

- **Orbit (DR4, Orbital solution, astrometry only).**
  - P = 101.18 d, e = 0.28, inclination 145±11 deg
  - light-centre semi-major axis a0 = 2.69±0.28 mas (signal-to-noise 9.6)
  - parallax 4.70 mas (4.76 corrected), i.e. 210 pc = 686 ly
  - The ~694 ly quoted elsewhere uses the uncorrected parallax.
- **Masses (table, 16th–84th percentile).**
  - m1 = 0.169 (0.161–0.179) Msun
  - m2 = 2.67 (1.97–3.57) Msun
- **The visible star is an M dwarf, not a white dwarf.**
  - Dereddened BP–RP = 3.47 and M_G = 12.46.
  - A mean main-sequence dwarf of that colour has M_G = 12.74 and ~0.15 Msun (Mamajek table),
    so the star sits 0.28 mag above the mean sequence. That is within the normal spread from age,
    metallicity and an unresolved twin.
  - Gaia's Teff is 2940 K, and WISE W1–W2 = 0.21 is normal for a mid-M dwarf.
  - White dwarfs this red and this faint do not exist outside the rare ultracool ones, which are
    far bluer in BP–RP at that brightness. (My reading of the CMD, not a fit.)
  - Gaia G photometry varies by 0.02 mag rms: quiet.
- **Hiding a normal companion is impossible.**
  - A main-sequence star of 1.97 Msun would be **~24,500 times** brighter than the whole system.
  - Two stars of ~1 Msun each would still be ~2,400 times brighter.
  - So if the orbit is right, the companion is dark: a neutron star (if m2 is near the low end),
    a black hole in the "mass gap" (~2.5–5 Msun), or, only below ~2.8 Msun, a close pair of
    massive white dwarfs.
  - Which of these it is cannot be told from archive data. This is inference from the table's
    masses, not a measurement.
- **What exists in the archives: nothing beyond Gaia.**
  - Not in SIMBAD, VSX, LAMOST, APOGEE, RAVE or GALAH, and no DR3 NSS solution.
  - Too faint for Gaia RVs.
  - 2MASS has J only; H and Ks are upper limits (flag AUU), so the G–Ks colour test is void.
  - GALEX: the nearest GALEX source is 22' away, so it is not covered.
  - eRASS1 covers the position (l = 274.5 deg) and lists no source. It lies ~2 deg from the south
    ecliptic pole, where eROSITA's exposure is deep. An assumed flux limit of ~5e-14 erg/cm²/s
    gives L_X < ~3e29 erg/s. A quiet black hole or neutron star fed only by an M dwarf's wind is
    expected to be far fainter than that, so the non-detection does not test anything
    (inference).
  - Not in VLASS's sky (dec -65); RACS not checked.
  - Near TESS's southern continuous-viewing zone, but at G = 19 it is far too faint for TESS.
- **What would settle it.** RVs of the M dwarf: predicted K = 36 km/s (25–47) over 101 days, at
  G = 19.1 (an 8-m class red spectrograph; my estimate). The RV curve would confirm the orbit and
  give the mass function directly. A flat RV curve would kill it.
- **Verdict:** weakly supports a dark companion. The photometric argument is strong, but it rests
  entirely on an unconfirmed astrometric orbit with signal-to-noise ~10.

## Sanity check: does the same method separate grade 1, 2 and 3?

Run on all 26 grade-1 rows (including BH1, BH2, BH3) and all 71 grade-3 rows, not just a few.

**RV ratio test (R).** Here "matches" means the 2-sigma range contains 1. "Too small" means the
2-sigma upper end is below 0.7. "Weak" means fewer than 3 RVs or phase spread < 0.8.

| grade | solution type | matches | near 1 | too large | too small | weak / no RVs |
|---|---|---|---|---|---|---|
| 1 | AstroSpectroSB1 (8) | 8 | 0 | 0 | 0 | 0 |
| 1 | Orbital (18) | 1 | 0 | 0 | 0 | 17 |
| 2 | AstroSpectroSB1 (10) | 5 | 1 | 1 | 1 | 2 |
| 2 | Orbital (17) | 6 | 3 | 0 | 0 | 8 |
| 3 | Orbital (65) | 3 | 5 | 0 | 21 | 36 |

The 2 grade-2 and 5 grade-3 SB1 rows, and one grade-3 AstroSpectroSB1 row, are left out of the
table: for SB1 orbits there is no astrometric K to compare with. The one grade-1 Orbital "match"
is BH16, whose 3 RVs give R = 0.3±1.8, so it says nothing.

- **BH1, BH2, BH3** give R = 0.98±0.16, 1.01±0.04, 1.00±0.01. These are AstroSpectroSB1
  solutions, so this only checks that our arithmetic reproduces the fit, not the black-hole
  nature. All eight grade-1 AstroSpectroSB1 rows land at 0.91–1.04.
- **The 17 grade-1 Orbital solutions** (BH4-style "astrometry only" black holes) are mostly
  faint (G 14–18). Only BH16 has Gaia RVs, and only 3, which are useless. **So the method gives no
  independent check of any grade-1 Orbital black hole.**
- **Grade 3 "inconsistent with RV":** all 16 come out "too small" (R 0.00–0.14). This is circular,
  since the DR4 team rejected them with these same RVs.
- **Grade 3 "bad bootstrap":** 2 match (067, 068) and 5 are near 1. **Grade 3 "eclipsing":** 105
  matches (R 1.02±0.06). For these refutation reasons the RV test cannot tell a refuted row from a
  solid one.
- **Photometric tests do not separate the grades.**
  - G–Ks colour excess over a single dwarf of the same BP–RP: median +0.01 / +0.03 / +0.04 mag for
    grades 1 / 2 / 3, with spreads of ~0.3 mag.
  - UV: GALEX covers 6 / 2 / 34 of them, mostly the high-latitude, often refuted ones.
  - Two grade-1 rows show a UV excess over a blackbody photosphere: BH20 (+1.6 mag, also seen in
    the far-UV) and BH21 (+2.0 mag, a white dwarf in SIMBAD, so the excess is expected).
- **X-ray and radio do not separate the grades.**
  - eRASS1: 0 detections among the 57 covered (11 / 14 / 32).
  - VLASS: 0 detections among the 88 covered.
  - The only pointed-mission sources:
    - BH10 (grade 1): Swift 2SXPS at 0.35", 3.4e-14 erg/cm²/s, ~2e31 erg/s at 2.3 kpc. The
      visible star is a hot subdwarf, so the X-rays need not come from accretion.
    - 072 and 111 (grade 2): Chandra.

**Plain statement: this method cannot tell the three groups apart on its own.**
- Its one sharp test (Gaia RVs vs the astrometric orbit) is the DR4 team's own test on the same
  data. It reproduces their grading and adds nothing independent.
- It has no data for the grade-1 Orbital black holes.
- The archival photometry, UV, IR, X-ray and radio checks do not separate the groups at all.

What the method *can* do is flag rows inside a group that look off. It points to an ordinary
explanation in 7 of the 29 grade-2 rows. It finds the R < 1 problem in 123 (in-fit), which the
grading had not flagged. It confirms the orbit, though not the companion, for four grade-2 rows
with independent RVs.

## Beyond the table: how many other DR4 binaries have a massive companion?

`count_massive.py` read every file of `Non-single_stars/NssMasses` and `NssMassesSupp`
(1788 + 1722 files, 176 MB transferred). They hold 4,357,662 rows for 4,318,527 sources. The
counts below are sources **not** among the 126 BH-table rows, by the table's `m2_lower`
(16th percentile of the companion mass):

| cut | sources not in the BH table | ... and m2_lower > m1 | ... and m2_lower > 2 m1 |
|---|---|---|---|
| m2_lower > 1.4 Msun | 31,074 | 7,639 | 896 |
| m2_lower > 3 Msun | 2,618 | 1,159 | 483 |
| m2_lower > 5 Msun | 666 | 442 | 230 |

Most of the m2_lower > 3 rows come from spectroscopic-only orbits:
- SB1_M1: 1,176. Here m2_lower assumes sin i = 1, so it is a true minimum, but it depends on m1.
- AstroSpectroSB1_M1: 585
- ORBITAL_M1: 465

**Not vetted in any way.** These rows did not pass the BH paper's significance, bootstrap,
scan-angle or RV-consistency cuts, and DR4's `nss_masses` does not assume a dark companion. The
counts are a selection, not a candidate list.

## What was not checked

- **No spectra were looked at.** No RV measurements of our own, and no line profiles (only Gaia's
  "double-lined" fraction).
- **Light curves:** TESS, ZTF, ASAS-SN and Gaia DR4 epoch photometry were not fetched. For 108 a
  phase-folded light curve is the cheapest decisive check.
- **Radio:** only VLASS (north of dec -40). RACS, which covers the southern sky where most
  candidates are, was not queried.
- **X-ray coverage:**
  - Chandra and Swift coverage was not worked out, so their non-detections carry no weight.
  - XMM coverage was judged only from pointing centres within 15'.
  - eRASS1 upper limits were not computed per source; the 5e-14 erg/cm²/s used above is a
    typical number, not a measured limit.
- **Literature:** SIMBAD identifiers, object types and reference titles only. No paper was read.
  WDS was queried only for 104 and SB9 only for 098 (no match within 10").
- **Spectroscopic surveys:** LAMOST was DR7 only (later releases are not in VizieR in this form).
  APOGEE DR17, GALAH DR3, RAVE DR6. Gaia-ESO and SDSS/BOSS were not queried.
- **Masses:** m1 was taken from the table (isochrones). For post-AGB, Wolf-Rayet, hydrogen-deficient
  and supergiant visible stars it is probably wrong, and m2 moves with it. No masses were
  re-derived.
- **RUWE** is empty in DR4 `gaia_source` for most of these sources (they have orbital
  solutions), so it was not used.
- **UV coverage** is a proxy (any GALEX source within 5'), not the GALEX exposure map.
- **Not used:** the DR4 `*_supp` NSS tables (other than for the count), the full orbit correlation
  matrices (the Monte Carlo for K varies only a0, parallax, e and i independently), and
  `VariCompactCompanion` (no rows for these sources).

## Run it

```
export ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data
# BH table: Performance_verification/BhTwoBodyOrbit from https://gaia-dr4.eu-1.cdn77-storage.com
#   -> $ODDBALL_DATA/gaia_dr4/bh_two_body_orbit/BhTwoBodyOrbit.parquet
uv run python -I spikes/gaia_bh/fetch_dr4.py      # DR4 rows for the 126 (range reads; ~7.5 GB transferred, ~0.3 MB kept)
uv run python -I spikes/gaia_bh/xmatch.py         # VizieR cross-matches (cached)
uv run python -I spikes/gaia_bh/simbad.py         # SIMBAD TAP (CDS, then CfA mirror)
uv run python -I spikes/gaia_bh/evidence.py       # -> results/gaia_bh/gaia_bh_evidence.csv
uv run python -I spikes/gaia_bh/count_massive.py  # nss_masses counts (176 MB download)
uv run pytest spikes/gaia_bh                       # orbit helper tests
```

Provenance:
- Each DR4 subset has a JSON next to it in `<data>/gaia_dr4/subsets/`, with the product, files,
  bytes transferred and UTC time.
- VizieR answers are cached in `<data>/gaia_dr4/evidence/`, with the oddball research-helper
  provenance.
- SIMBAD answers are in `evidence/simbad_provenance.json`.
- The Mamajek table version is in its file header.
- All external queries use the project's anonymous user agent.

DR4 conventions this code relies on:
- `t_periastron` is days from J2017.5 (JD 2457936.875).
- RV epoch times are BJD(TCB) − 2455197.5.
- `semi_major_axis` in the BH table is the light-centre orbit a0 in mas.
- Orbital-only solutions cannot tell which way the orbit runs (ω and Ω are ambiguous by 180 deg),
  so the RV fits let the amplitude take either sign.
