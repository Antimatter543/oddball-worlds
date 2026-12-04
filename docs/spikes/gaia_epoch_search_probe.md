# Gaia DR4: can one PC search the per-visit positions for hidden orbits? (feasibility probe)

Status: **feasibility probe, one session, 2026-12-04. Nothing here is a discovery claim.** The
question: can this desktop (plus free cloud notebooks) fit orbits to the individual Gaia DR4
position measurements of stars that DR4 gave *no* orbit, to look for dark companions (black
holes, neutron stars) that DR4 missed? The candidates are stars whose motion DR4 described with
an "acceleration" (the star's path curves, but no orbit was fitted) and stars whose single-star
fit is poor (high RUWE, the "renormalised unit weight error": RUWE ≈ 1 means a single star fits,
RUWE > 1.4 means it does not).

Code: `spikes/gaia_bh/epoch_search/` (tests: `test_epoch_search.py`, 12 tests). Intermediate
outputs, not committed: `<data>/gaia_dr4/epoch_probe/`. Downloads in this session: ~3.1 GB, all
deleted except small derived tables (see "Data kept").

## Short answer

**Overall: no-go for a full search now.**

- **Compute: go.**
- **Data: go for the bright stars (G < 16), slow for fainter ones.**
- **Science: no-go.** DR4 already ran its own orbit search on essentially every star whose
  per-visit data are freely downloadable. The stars it skipped look like blended double stars,
  not hidden orbits.

The only follow-up worth its cost is a small pilot (section 6).

- The orbit search itself is cheap: **~300 stars/s on the GTX 1650** (measured, with the
  machine shared with other jobs). All ~80–90 million bright stars would take ~3.5 days.
- The bottleneck is download: the bright-star per-visit data are **1.8 TB** (only the needed
  columns) from an open server at **~7–9 MB/s** (measured), i.e. ~2.5–3 days.
- DR4's orbit pipeline took as input every star with **G < 16.5 and parallax > 0.1 mas**
  (DR4 documentation), *whatever its RUWE*. That is the same set as the downloadable per-visit
  data (G < 16). So for bright stars we would re-run DR4's search with a cruder model.
- On a random 21,504 bright stars our search flags 0.6% of the stars without any DR4 solution;
  of those with a "heavy companion" naive mass (> 3 Msun), all but one are explained by known
  failure modes (Gaia's scanning-pattern periods, orbits longer than the data, giants), and the
  remaining one has an impossible mass (10,000 Msun). In this sample, nothing new survived.
- The **acceleration stars** cannot hold a heavy companion on any orbit shorter than ~10 years:
  their accelerations are too small (see the table). A heavy companion needs P > 15 yr, which
  ~4.6 years of data cannot pin down. They are a target for DR5, not now.
- Fainter stars (G > 16.5) outside DR4's input lists were never searched by DR4. ~170,000 of
  them (sky estimate) have a poor fit large enough for a heavy dark companion. **But every one
  sampled was left out for an image-shape flag that marks a close double star**, which fakes
  exactly this signal. And their per-visit
  data are only available through the archive's request service, which anonymously delivered
  **one star per 33–50 s when a request succeeded, ~100 s counting failures** (measured): 3 of 5
  requests failed, and the 50-star request (the anonymous maximum) failed both times.

## 1. Data and size

### Where the per-visit positions are

- **Bright stars (G < 16): open bulk files.** DR4 publishes a "golden sample" of per-visit
  ("epoch") astrometry at
  `https://gaia-dr4.eu-1.cdn77-storage.com/Gaia/gdr4/Golden_sample/EpochAstrometryGoldenSample/`:
  12,435 Parquet files, 3.53 TB, ~284 MB each (`_data_file_sizes.txt`). No login. Each file
  covers one patch of sky. One row per *transit* (one pass of the star across the focal plane),
  with list columns holding the 10 CCD measurements of that transit. A file has 393k–625k
  transit rows and 4,600–11,700 stars (3 random files read).
- **All stars: per-source requests ("DataLink").** `POST https://gea.esac.esa.int/data-server/data`
  with `RETRIEVAL_TYPE=EPOCH_ASTROMETRY`. The ESA documentation caps anonymous requests at 50
  source ids (5,000 when logged in; we did not log in). The full per-visit table for all stars
  (62–75 TB) is otherwise only available via ESA Datalabs or bulk transfer on request, both
  needing an account.

### Measured (commands under each)

| Quantity | Value | How |
|---|---|---|
| Columns needed for a fit | 12 of the file's columns, **51% of the bytes** | `data_reality.py` |
| Fetch speed, one stream, range reads | **8.5–9.2 MB/s** (11–18 s per file) | `data_reality.py` (3 files) |
| Fetch speed, 6 threads, other jobs running | 6.6 MB/s total (GaiaSource, 40 files, 998 MB in 152 s) | `preselect.py fetch-gs` |
| Fetch speed, whole files | 6.2 MB/s (acceleration table, 1.21 GB in 197 s) | `preselect.py fetch-acc` |
| Bytes per star (needed columns only) | 13–36 kB | `data_reality.py` |
| Transits per star (median per file) | 47, 70, 125 (mean ~76) | `data_reality.py` |
| Data time span | 1,660–1,690 days (~4.6 yr; DR4 orbits use from 2014.92) | `golden.py` |
| Per-transit position error after combining CCDs | 0.03 mas (G 10–13), 0.06 (G 14–15), 0.095 (G 15–16) | `golden.py` |
| Binning + packing time | 1–3 s per file (one core) | `data_reality.py` |
| Streamable? | Yes: HTTP Range works; each file can be read column-projected, binned, kept as ~2.2 kB/star arrays, and discarded | `golden.read_file` |
| Published checksums | Yes: `_MD5SUM.txt` (12,435 MD5 lines, whole files). The HTTP ETag is a multipart hash, not MD5 | `curl` |
| Old 2 TB drive (option a2) | 149 MB/s sequential write (2 GB, fsync), 177 MB/s read (direct I/O); test file deleted | `dd` |
| Anonymous DataLink (5 requests, one at a time, ≥ 60 s apart) | 1 id: OK in **50 s**. 10 ids: HTTP 500 after 155 s; retry 5 min later OK in **328 s** (33 s/star, ~50 kB/star). 50 ids: HTTP 500 after 233 s; retry 5 min later: connection reset after 302 s. In all: 11 stars in 1,068 s of requests (~100 s/star) | `datalink_probe.py` |

**Golden-sample totals (estimated from 3 files and the file-size list):** ~7×10⁹ transits,
~80–92 million stars (±30%; the GaiaSource sample gives 81 million with G < 16), **~1.8 TB to
fetch** with column projection (3.5 TB whole files).

**Not measured:** whether the open server throttles a multi-day download; download speed from
Kaggle or Colab to this server (needs an account); DataLink speed at other times of day; whether
Parquet page-level skipping (the files have a page index) would cut the bytes for a targeted
list.

## 2. Pre-selected sets and sizes

Counted from catalogue columns only: the full acceleration table (3.37 million rows, read in full)
and **40 random GaiaSource files** (29.4 million stars, scaled to the sky by bytes; ranges are
16th–84th percentiles from resampling the files). Stars with a DR4 orbit (5.70 million sources in
`nss_two_body_orbit` + supplement) are excluded throughout. Code: `preselect.py count`.

Physical cuts (from the brightness and parallax only):

- **measurable**: a 3 Msun dark companion at P = 1 yr would move the star by ≥ 10× its parallax
  error.
- **heavy-dark possible**: the smallest dark-companion mass that explains the catalogue signal
  (excess noise for RUWE stars, acceleration for acceleration stars) lies between 1.4 and 50 Msun.
  The star's own mass m1 comes from its absolute magnitude on a main-sequence table (no dust
  correction); likely giants are counted separately.
- **m2_min ≥ 3**: the smallest such mass is above 3 Msun (black-hole territory).

### Acceleration solutions (DR4 fitted a curved path, no orbit)

The table has 3,372,835 rows: 3,372,702 "JerkColour" (9-parameter) and 133 "VIMA" rows; **no
7-parameter type**. 3,327,448 have no DR4 orbit. The table's own magnitude column is empty for
the JerkColour rows, so magnitudes come from joining the GaiaSource sample.

| Acceleration stars without a DR4 orbit (sky estimate) | G < 16 | 16 ≤ G < 19 |
|---|---:|---:|
| all | 2.53 M (2.16–2.92 M) | 0.74 M (0.62–0.87 M) |
| likely giants | 0.14 M | 0 |
| measurable | 2.39 M | 0.74 M |
| measurable, heavy-dark possible at P ≤ 10 yr | **~400** (260–570; 6 in the sample) | **0** |
| ... and ≥ 3 Msun at P ≤ 10 yr | **0** | **0** |

(Acceleration solutions only exist for G < 18. Significance of the acceleration: median 10.5,
16–84% range 6.0–26.)

A circular orbit with acceleration g has size a0 = g·P²/4π², so the implied mass grows with P.
At P = 4.6 yr (the data span) not one of the 46,094 sampled non-giant acceleration stars needs
more than 1.4 Msun; at P = 10 yr, 6 do (none above 3 Msun); only at P = 15 yr do 217 (10 above
3 Msun). **A heavy companion to an acceleration star would have P > 10–15 yr, which 4.6 years of
data cannot measure.** These stars are not worth an orbit search now; DR5 (10.5 years) will be.

### Poor single-star fits (RUWE > 1.4, no DR4 orbit or acceleration)

| Set (sky estimate, 16–84% range) | G < 16 | 16 ≤ G < 19 | G ≥ 19 |
|---|---:|---:|---:|
| all | 4.29 M (3.83–4.82 M) | 11.0 M (9.0–12.9 M) | 22.8 M |
| likely giants | 0.68 M | 0.65 M | 0.14 M |
| measurable | 2.62 M | 1.70 M | 1.07 M |
| measurable, heavy-dark possible | **364 k** (308–424 k) | **311 k** (263–363 k) | 12.8 k |
| ... and m2_min > m1 | 336 k | 311 k | 12.8 k |
| ... and m2_min ≥ 3 Msun | **50 k** (36–64 k) | **34 k** (23–46 k) | 1.2 k |

**Of these, the ones DR4 never searched** (not in any DR4 input list, emulated from the published
criteria: G < 16.5 with parallax > 0.1 mas; parallax + 2σ > 2 mas; and the "special" list
1.15 < RUWE, 16.5 < G < 19 with image-quality cuts):

| Set (not in DR4 input lists) | G < 16 | 16 ≤ G < 19 | G ≥ 19 |
|---|---:|---:|---:|
| all | 192 k (mostly giants and parallax ≤ 0.1) | 8.6 M | 19.7 M |
| measurable, heavy-dark possible | **0** | **170 k** (140–201 k) | 3.5 k |
| ... and m2_min ≥ 3 Msun | 0 | **18 k** (12–25 k) | ~70 |

Why DR4 left these faint stars out: **every one of the 2,505 sampled stars failed an image-shape
cut** of the "special" list. 2,177 (87%) have `ipd_gof_harmonic_amplitude` ≥ 0.2 (the image
looks elongated, and the elongation turns with the scan direction). The other 328 have
`ipd_frac_multi_peak` > 1 (more than 1% of the images show two peaks). Both are the
signatures of a **close visual double star** (two stars ~0.1–1 arcsec apart that Gaia does not
fully separate). A blend like that makes the measured position jump with the scan angle. That
inflates the excess noise, and with it our "minimum mass", without any orbit. DR4 excluded
these stars on purpose.

So **every bright star where a heavy dark companion is possible was in DR4's input**. The
never-searched niche is G 16.5–19 (and not in DR4's "special" list): ~170 k stars, ~18 k with a
naive minimum mass above 3 Msun. These are not in the open bulk files; they need DataLink.

The emulation is approximate: we did not have the AGIS-acceleration significances or
`astrometric_params_solved`, and DR4 also added 40,692 black-hole candidates from the literature.
So the "not searched" counts are upper limits.

## 3. Method and its check against known orbits

**Model.** Along the scan direction (the only direction Gaia measures precisely) a star's
position is offset + proper motion × time + parallax × (parallax factor) + orbit. For a fixed
period P, eccentricity e and periastron time T, the orbit enters through four linear numbers
(the Thiele–Innes constants A, B, F, G). So for each (P, e, T) the whole model is a linear
least-squares fit with 5 + 4 unknowns. A grid over (P, e, T) is then a "periodogram": for every
grid point, how much better the 9-parameter fit is than the 5-parameter single-star fit
(Δχ², "delta chi-square").

**Batched.** All stars of a batch and all grid points are done at once with matrix products:
whiten by the errors, remove the single-star part by a QR decomposition, and for each grid point
solve a 4×4 system. Kepler's equation is solved by table lookup (4,096 points per eccentricity).
NumPy (CPU) and PyTorch (GPU, float32) share one code path (`search.py`). The grid: P 50–4,000
days (135 frequencies at 4× oversampling over a 1,700-day span), e ∈ {0, 0.3, 0.6, 0.85},
1–16 periastron phases depending on e: 4,995 points per star. Around the best grid point of every
star with Δχ² > 30, a 3-level local "zoom" (exact Kepler) removes the grid mismatch.

**Noise floor.** Real errors are larger than the quoted ones. Per brightness bin (0.5 mag) the
median extra error that makes single-star fits reasonable is added to every star.

**Detection statistic.** F = (Δχ²/4) / (reduced χ² of the orbit fit, at least 1): the gain per
orbit parameter, relative to the star's own leftover scatter. D = min(F, F after dropping the 3
most outlying transits). Without the drop, two or three bad transits were fitted as the spike of
a very eccentric "orbit" (seen in the shuffled-residual null run below).

**Check against DR4's own orbits** (`validate.py`, the 20 sources with downloaded per-visit data
from earlier spikes):

| Check | Using DR4's own transit selection | Using the bulk files, our own binning and outlier clipping |
|---|---|---|
| Same period as DR4 (within 5%) | **18/20** | **17/20** |
| Mass inside DR4's 16–84% mass interval (parallax-bias-corrected) | 17/19 | 16/19 |
| Mass vs the same formula on DR4's orbit (period matches) | median 3×10⁻⁷, max 3×10⁻⁴ | median −0.7%, max 12% |
| Seconds per star (one CPU core) | 0.19 | 0.23 |

The two misses on DR4's selection (41.95 d and 124.2 d orbits) are the same two where the older
`ns_search/refit.py` (1.5 s per star) also prefers another period; our search agrees with
`refit.py` on all 20. The bulk path misses one more (83 d, found at 629 d): DR4 removes transits
we do not know it removes. Our search reproduces `refit.py` exactly on DR4's selection, so the
remaining differences are in data selection, not in the fit.

## 4. Speed, efficiency and false alarms

### Speed (3,000 real stars, 4,995 grid points, median 56 transits)

| Backend | Quiet machine, search only | Loaded machine (load 12–18 on 12 cores), full pipeline with zoom and drop-3 |
|---|---:|---:|
| GTX 1650, float32, 256 stars × 256 grid points per batch (0.55 GB GPU memory) | **450 stars/s** | **300 stars/s** (318 at 512 × 256, 1.3 GB) |
| PyTorch CPU, 6 threads | 82 stars/s | 22 stars/s |
| NumPy, 1 process | 38 stars/s | 16.5 stars/s |
| NumPy, 6 processes | (flawed timing) | 25 stars/s |

Command: `bench.py speed`. The CPU numbers on the loaded machine are depressed by other jobs; on
a quiet machine expect ~80–150 stars/s from 6 processes. The GPU is 3–15× faster than all 6 cores.

### False alarms (null runs, `bench.py stats`)

For each of 21,504 real bright stars (3 random golden-sample files) we made two fake versions with
no orbit: (1) pure noise at the star's own errors; (2) the star's single-star residuals shuffled
in time (keeps outliers and non-Gaussian noise, destroys any orbit).

| | max D in 21,504 trials | 99.9th percentile |
|---|---:|---:|
| Pure noise | 10.5 | 8.2 |
| Shuffled residuals | 63.1 | 15.5 |

Adopted threshold: **D > 94.7** (1.5 × the largest null value). 0 of 43,008 null trials pass, so
the false-alarm rate per star is below ~7×10⁻⁵ (95% upper limit) *for these two noise models*.
Real systematic errors that are coherent in time (e.g. a close visual double whose blend changes
with scan angle) are not in either null; they show up in the real stars instead (next section).

### Injection and recovery (`bench.py stats`)

Physical dark companions (isotropic orientations, e uniform 0–0.8) injected into 7,262 real quiet
host stars (D below the median, parallax > 0.1 mas, not giants), with each host's own residual
noise. "Detected" = D > 94.7 and period within the error.

| Companion | P 1–2 yr | 2–3 yr | 3–4.6 yr | 4.6–7 yr | 7–10 yr |
|---|---:|---:|---:|---:|---:|
| 3–30 Msun | 92% | 96% | 98% | 96% | 91% |
| 1–3 Msun | 72% | 85% | 89% | 84% | 76% |

| Companion | 0–1 kpc | 1–2 kpc | 2–4 kpc | > 4 kpc |
|---|---:|---:|---:|---:|
| 3–30 Msun | 98% | 95% | 83% | 43% (61 hosts) |
| 1–3 Msun | 96% | 81% | 37% | 2% |

Periods beyond the data span (4.6–10 yr) are still detected, but their periods and masses are
loosely constrained (a long orbit looks partly like proper motion).

### What it finds on real stars (`real_detections.py`)

| 21,504 real bright stars | n | detected (D > 94.7) |
|---|---:|---:|
| with a DR4 orbit | 1,033 | 531 (51%) |
| with only a DR4 acceleration | 752 | 164 (22%) |
| with no DR4 solution | 19,741 | **115 (0.58%)** |

Of the 115 detections without a DR4 solution, 33 have a naive dark-companion mass above 3 Msun.
18 sit at Gaia's scanning-pattern periods (~75, 91, 100, 183 days), 12 have periods above twice
the data span (mass unconstrained), 9 are giants or have an unusable m1 (some overlap); one
remains, at P = 54 d, e = 0.81 with a0 = 24.6 mas, i.e. an impossible 10,000 Msun companion (a
systematic, not a star). Scaled to the sky: ~500,000 detections among stars without a DR4
solution, almost all of them of these kinds. **Vetting, not computing, would be the work.**

## 5. Cost table

The search is a stream: download one file (only the 12 needed columns, by HTTP range), bin the
CCDs into transits, keep ~2.2 kB per star in memory, search on the GPU, write ~80 bytes per star
of results, discard the file. Several files can download while the GPU searches the previous
batch. A small manifest on the SSD (file key, bytes, stars, result path, status) makes the run
resumable after any failure.

| Option | What it can do | Download | Compute | Wall clock | Verdict |
|---|---|---|---|---|---|
| **(a) This PC** (12 cores, ~12 GB RAM free, ~50 GB SSD free, GTX 1650) | All ~80–92 M bright stars, streamed. Peak disk < 5 GB in flight + ~7 GB results | 1.8 TB at 7–9 MB/s (measured): **55–75 h** | GPU 300 stars/s (measured): **75–85 h**; 6 CPU processes: 20–40 days | **~3.5–4 days** (download and GPU overlap) | Feasible. Any targeted list from the golden sample still needs most of the 1.8 TB, because targets sit in every file |
| **(a2) This PC + old 2 TB HDD as scratch** | Same, plus keeping the packed per-visit arrays of all bright stars (~180–200 GB) so later re-runs (other period ranges, other noise models) cost hours instead of 3 days | Same | Same; a re-run from the HDD is limited by the GPU (~3.5 days) or by HDD read (150 MB/s: ~20 min) | Same; later runs ~3.5 days → hours with a coarser or targeted grid | Feasible. The HDD is 17× faster than the download, so as a download *buffer* it adds nothing; its only use is as a cache of packed arrays |
| **(b) Kaggle free tier** (12 h sessions; ~30 h/week GPU, T4×2 or P100; 4 CPU cores; ~29 GB RAM; 20 GB kept output) | Same streaming job split into 12-h sessions, state carried in the 20 GB output | **Not measured** (needs an account; internet access in notebooks has required phone verification, not checked today) | T4 estimated ~1.7× the GTX 1650 (~500 stars/s): ~50 h = ~2 weeks of GPU quota | Unknown; ≥ 2 weeks if quota-bound | Possible but no gain unless its download is much faster than 9 MB/s. Needs an account (owner's decision) |
| **(c) Colab free tier** | Same, in shorter pieces | Not measured | T4 when available (not guaranteed) | Unknown; ~12 h maximum sessions, idle disconnects after 30–90 min | Not suited to a multi-day job. Limits are not published |
| **DataLink, faint never-searched niche** (any machine) | The ~18 k (m2_min ≥ 3) or ~170 k (heavy possible) G 16.5–19 stars | ~50 kB per star (1 GB for 18 k); **33 s per star when a request succeeds, ~100 s counting failures**; 10-id requests worked, 50-id requests did not | Negligible (minutes) | **~7–21 days for 18 k** (one request at a time, around the clock); 2–6 months for 170 k | Slow but possible for the 18 k list if the archive tolerates it; ask ESA first |

Rules for (a2), since the drive is old and unreliable:

- It holds only disposable copies. Code, the manifest and all results stay on the SSD. The
  existing data cache stays where it is.
- The archive's MD5s cover whole files. Column-projected range reads (half the bytes) cannot be
  checked against them. Choose one of two options:
  - Download whole files (3.5 TB, ~2× the time) and check each MD5.
  - Rely on Parquet decoding errors, and write a SHA-256 of every packed array file into the SSD
    manifest. Re-verify on read, and re-fetch from the archive on any mismatch or I/O error.
- Resume after errors by marking a file "done" in the manifest only after its results are on
  the SSD.

## 6. Recommendation

1. **Do not run the whole-sky bright-star search for "what DR4 missed".** DR4's own pipeline
   already fitted every G < 16.5 star (any RUWE), with a better model (DR4's own outlier
   rejection and the radial velocities where they exist). In our sample of 21,504 stars, nothing
   new survived the obvious cuts. The probe's tools are worth keeping: they reproduce DR4's
   orbits from the raw per-visit data in 0.2 s per star.
2. **Skip the acceleration stars until DR5.** Their accelerations are too small for a heavy
   companion on any orbit 4.6 years of data can measure.
3. **If one run is wanted, make it a pilot of the faint never-searched niche, expecting mostly
   blends:** the ~18,000 stars with 16.5 < G < 19, RUWE > 1.4, no DR4 solution, not in DR4's
   input lists, and a naive minimum mass ≥ 3 Msun. All of them carry DR4's "probably a close
   double" image flags. So the first question is whether *any* of them show a clean Keplerian
   orbit rather than scan-angle-dependent jumps. Our search does not yet test for that; a check
   that splits the residuals by scan angle would be needed. Machine: this PC (no GPU needed). Data: DataLink, one 10-id request at a
   time with pauses and back-off, **~1–3 weeks** around the clock if the archive behaves as
   measured today. First, write to the Gaia helpdesk to ask whether a sustained anonymous load of that size
   is acceptable. Start with a 500-star pilot (half a day to a day) and look at the hits by
   hand. Go on to the full list only if some hits look like real orbits.
4. **A second niche worth one test, not yet tested:** periods below 10 days. DR4 fitted no
   astrometric orbits below 10 d. For a nearby star (parallax > 5 mas) a 10 Msun companion at
   P = 5 d moves the star by ~0.6 mas, versus 0.03–0.1 mas errors per transit. Our grid starts at
   50 d. Going down to 1 d means ~50× more frequencies (≈ 6 stars/s on the GPU), fine for a
   targeted list of tens of thousands. But such binaries also show in Gaia's radial-velocity and
   light-curve tables, which professionals mine first. Injection tests at P < 10 d must come
   before any claim.

## 7. Main risks

- **Professional teams are doing this, with more data.**
  - Gaia's own binary-star group fitted these stars for DR4.
  - Several outside groups (black-hole and neutron-star searches from DR3 onwards) re-fit
    per-visit data through ESA Datalabs or bulk access. Datalabs gives logged-in users all 62–75
    TB and 5,000-id requests.
  - The bright golden sample is the first place anyone looks. **The niche least likely to be
    covered is the faint, never-searched set (G 16.5–19, outside DR4's special list).** These
    stars were excluded for reasons that also make them hard: blends and image-quality flags,
    larger errors. Professionals tend to drop them for exactly that reason, and the image flags
    (section 2) say most are close doubles. It is the least covered niche because it is the
    least promising one.
- **Systematics, not noise, set the false-alarm rate on real stars.** Our null runs pass 0 of
  43,008 trials. Yet 0.6% of real stars without a DR4 solution pass, mostly at scanning-pattern
  periods or with periods longer than the data. A faint, blended sample will be worse. Expect
  most hits to be vetted away.
- **Masses rest on m1 from a main-sequence table with no dust correction.** Giants and reddened
  stars get the wrong m1.
- **Our transit selection is not DR4's.** It is close (17/20 periods) but not identical. DR4
  removes some transits that we keep.
- **Rate and availability of the archive.** 3 of 5 DataLink requests today failed (HTTP 500
  twice, a connection reset once).
  The ESA query service returned HTTP 429 earlier today. A week-long run depends on their goodwill.
- **Estimated, not measured:**
  - The golden-sample star count (±30%).
  - CPU speed on a quiet machine.
  - Kaggle and Colab download speeds and GPU speed.
  - Behaviour of the server over a multi-day download.
  - The "not in DR4 input" counts (approximate emulation; upper limits).

## Data kept (not committed)

Under `<data>/gaia_dr4/epoch_probe/`:

- `packed/` (47 MB: 21,504 stars' binned transits)
- `gs_sample/` (1.3 GB, 12 columns of 40 GaiaSource files)
- `acc.parquet` (249 MB, full acceleration table, projected columns)
- result tables: `*_stats*`, `injections.parquet`, `preselect_counts.json`, `validate.csv`,
  `real_detections.*`
- `datalink/` (the returned VOTables)

The raw Parquet cache (~480 MB) was deleted. `gs_sample/` and `acc.parquet` can be deleted
whenever disk is needed; `preselect.py fetch-gs` / `fetch-acc` re-create them in ~3 min each.

## Reproduce

```
export ODDBALL_DATA=/home/antiraedus/Projects/oddball-worlds/data
P="uv run python -I spikes/gaia_bh/epoch_search"
$P/data_reality.py --n 3          # golden-sample files: sizes, speed, packing
$P/validate.py                    # 20 DR4 orbits, both transit selections
$P/bench.py speed                 # stars/s
$P/bench.py stats                 # nulls, threshold, injections
$P/preselect.py fetch-acc && $P/preselect.py fetch-gs --n 40 && $P/preselect.py count
$P/preselect.py reasons            # why faint stars were not in DR4 input
$P/real_detections.py             # overlap with DR4 solutions, naive masses
$P/datalink_probe.py ids.txt --sizes 1 10 50
```

Sources for limits: Kaggle notebook documentation (https://www.kaggle.com/docs/notebooks) and
2026 guides (fastero.com/blog/kaggle-notebooks, gpuperhour.com/blog/free-cloud-gpus-and-credits);
Colab FAQ (research.google.com/colaboratory/faq.html; no fixed limits published); ESA DataLink
limits (cosmos.esa.int/web/gaia-users/archive/datalink-products); DR4 documentation, chapter on
astrometric binaries, "input list" section (sec_cu4nss_astrobin/ssec_cu4nss_astrobin_input).
