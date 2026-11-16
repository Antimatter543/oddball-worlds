# explainer_v1: beats

One idea per beat. For each: why it is there, the single thing a viewer should leave with, where its real data
comes from, and every number it says or shows with its source.

Source shorthand:
- **numbers.json**: recomputed from the TESS light curves at build time by `video/explainer/data/extract.py`
  (repo `.venv`, `python -I`, cached MAST products read through `spikes/mdwarf_stack/common/searchjob.load_npz` and
  the survey's frozen `search2.preprocess2`). Output `OUT/data/numbers.json` plus `flare_star.json`,
  `lhs1140.json`, `toi700.json`.
- **facts.json**: numbers taken from the write-ups, each entry carrying its own source line
  (`video/explainer/data/facts.json`).
- **RESULTS**: `docs/RESULTS.md`. **COOL**: `docs/cool_objects_v1.md` (on main since 58c5dbb).

## B1. Hook (0:00-0:10)

- **Purpose:** say what the video is and promise the three parts.
- **Single idea:** ordinary people can do this with public data, and we tried.
- **Real data:** none (illustration).
- **Numbers:** none.

## B2. What TESS records (0:10-0:40)

- **Purpose:** teach the light curve before anything else depends on it.
- **Single idea:** a light curve is a star's brightness against time; wiggles, gaps and spikes all have causes.
- **Real data:** TIC 154924886, a red dwarf, TESS sector 53 (13 Jun-8 Jul 2022), PDCSAP flux, from `flare_star.json`.
- **Numbers:**
  - "about a month", "every few minutes": TESS sectors are ~27 days (facts.json `tess_visit_days`, RESULTS); the
    plotted points are the survey cache's SPOC 2-minute data averaged into 10-minute bins (`extract.py` header).
  - y range ±5%, spot amplitude 2.31%: numbers.json `flare_spot_amp_pct`.
  - flares: points more than 0.8% above the 6-hour running median (`act1.py`, B2); 6 flares marked
    (numbers.json `flare_n_marked`).

## B3. What a transit is (0:40-1:06)

- **Purpose:** the shape we search for.
- **Single idea:** a planet crossing its star makes a dip; depth tells size, spacing tells the year.
- **Real data:** LHS 1140, TESS sector 3 (Sep-Oct 2018), from `lhs1140.json`.
- **Numbers:**
  - "about six tenths of a percent", "≈ 0.6% dimmer": centre depth 0.639% (numbers.json `lhs_depth_center_pct`).
  - "about two hours": 2.17 h (numbers.json `lhs_dur_h`).
  - "24.7 days": P = 24.7372 d (numbers.json `lhs_P_d`, from the survey's own fold).
  - "dip ≈ planet's area ÷ star's area": textbook (illustration).

## B4. Reading the graphs: stacking (1:06-1:40)

- **Purpose:** the core skill; every later graph is a stack.
- **Single idea:** averaging many transits makes noise cancel and a too-small dip appear.
- **Real data:** TOI-700, all 37 sectors 2018-2025 (`toi700.json`): one transit, one year cut into orbits, and the
  22-transit fold with 20-minute averages and their standard errors.
- **Numbers:**
  - "about the size of Earth": TOI-700 d is ~1.1 Earth radii (published; the dip depth here is consistent with it).
  - "about five hundredths of a percent", "0.05%": core depth 0.0528 ± 0.0046% (numbers.json
    `toi700d_depth_core_pct`), box 0.0494%. (An early brief said 0.06%; the recomputed value is used.)
  - "jitter ≈ 0.07%": per-point scatter 0.0749% (numbers.json `toi700d_point_scatter_pct`, shown truncated).
  - "37.4 days": P = 37.4236 d (numbers.json `toi700d_P_d`).
  - "every 10-minute measurement", "20-minute slot": the fold uses the cache's 10-min points (2-min SPOC data
    averaged) and inverse-variance 20-min bins (`extract.py`).
  - "twenty-two transits", "2018-2025": transits with ≥ 50% of the transit window covered
    (numbers.json `toi700d_n_stacked`, `toi700d_first` 2018-07-30, `toi700d_last` 2025-11-08). The older phone plot
    said 24 with a looser coverage rule.
  - "about 3 hours long": numbers.json `toi700d_dur_h`.

## B5. Why red dwarfs, and the catch (1:40-2:18)

- **Purpose:** why the project targets red dwarfs, and the one thing our search does differently.
- **Single idea:** temperate planets of red dwarfs transit only about once per TESS visit, so you must join visits
  years apart; ours does, the best published search did not.
- **Real data:** LHS 1140's TESS visit dates and transit epochs (`lhs1140.json`), and its 3-transit fold.
- **Numbers:**
  - "~25× deeper (star 1/5 the Sun's width)": (1/0.2)² = 25, illustrative.
  - "15 to 50 days": facts.json `temperate_year_days` (RESULTS 'The idea').
  - "27 days": facts.json `tess_visit_days`.
  - "at most four back-to-back visits": facts.json `published_max_visits` (RESULTS; Gillis, Cloutier & Pass,
    arXiv:2602.23364).
  - "three transits: 2018, 2020 and 2026": numbers.json `lhs_transit_dates` (2018-10-08, 2020-09-24, 2026-08-16).
  - "The published search missed it": RESULTS 'The idea' (it missed the known temperate planet LHS 1140 b).

## B6. How we avoid fooling ourselves (2:18-2:52)

- **Purpose:** why the null result can be trusted.
- **Single idea:** we measured our own sensitivity with fakes, our false-alarm rate with scrambled data, and fixed
  the rules before looking.
- **Real data:** a 6-day stretch of LHS 1140 data (plus an added fake dip, violet; then the same data scrambled).
  The fake dip is drawn at an illustrative 0.45% depth on real points.
- **Numbers:**
  - "about half", "54%" (range 47-61%) for 1-1.5 Earth-width planets, 15-30-day years, stars watched 6+ times:
    facts.json `inj_recovery_6plus_pct` (RESULTS 'How it was tested').
  - "one in five", "~1 in 5 (18-19%)": facts.json `inj_recovery_survey_pct`.
  - "fixed 11 Nov 2026, before any search": facts.json `preregistered_date` (docs/spikes/mdwarf_stack.md).

## B7. What we found (2:52-3:34)

- **Purpose:** the result, stated plainly.
- **Single idea:** every known planet was found again, no new planet was found, and what is left looks like noise.
- **Real data:** survey counts and results from RESULTS. The star-position rings are an illustration.
- **Numbers:**
  - "about 19,800": 4,350 + 15,452 = 19,802 (facts.json `survey50_searched`, `survey100_searched`).
  - "50 parsecs, about 160 light years": 50 × 3.26 = 163 (facts.json `pc50_in_lightyears_approx`); "then out to
    100" parsecs.
  - "Every known planet in range was found again, blind" / tile "(6 + 6)": facts.json `known_refound_50`,
    `known_refound_100` (the 50 pc six include the brown dwarf TOI-6508 b; the 100 pc six are known candidates, so
    the tile says "planets and candidates").
  - "13 against about 26", 95% range 2-83: facts.json `survivors_50`, `expected_noise_50`.
  - "23 against about 22", 95% range 12-35: facts.json `survivors_100`, `expected_noise_100`.
  - best-looking signal TIC 2102868: 0.14%, 3 dips, 39.4 d apart, LAMOST velocity change 22.8 km/s in 4 nights:
    facts.json `best50` (RESULTS 'Follow-up (13 Nov 2026)').
  - open signal TIC 230081659: 0.12% every 34.6 d, 22 transits, "TESS looks again in 2027" (2027-28): facts.json
    `open1`.
  - open signal TIC 447890696: 2%, 1 hour, every 16.8 d, 3 dips in 2021, "TESS is watching it now": facts.json
    `open2`.

## B8. Why it still counts, and what else turned up (3:34-3:59)

- **Purpose:** what a null result is worth, and the by-product.
- **Single idea:** the search knows its own blind spots, and its rejects held real non-planet objects, some
  apparently unreported.
- **Real data:** TIC 238891168's two TESS eclipses: plot panels cropped from the cool-objects image
  `outputs/planets_spike/visuals/cool_01_wobble_and_eclipses.png` (drawn from its light curve by
  `spikes/mdwarf_stack/cool/phone_eb.py`), labels ours.
- **Numbers:**
  - 3% / 20% / 58% chance of catching a small planet by visits (1-3 / 6-12 / 13+): facts.json
    `recovery_by_visits_pct` (RESULTS 'What limits it').
  - "about 140 of the rejects are real things that just aren't planets": COOL 'Bottom line' ("About 140 real
    objects"), facts.json `cool_real_objects`.
  - "among the 1,256 stars our search flagged": COOL, facts.json `cool_flagged_stars`.
  - "18 look unreported in the catalogues we checked": COOL ("18 appear new or only partly known in the catalogues
    checked"): 14 in none of them (9 eclipsing pairs, 3 young stars with dips that come and go, 1 star dimmed three
    times, 1 single deep dip) + 4 eclipsing pairs a catalogue lists as binary or variable without these eclipses
    (on screen: "13 eclipsing pairs of stars (4 already listed, but not as eclipsing)"). facts.json
    `cool_unreported`, `cool_unreported_split`.
  - TIC 238891168: "Gaia saw it wobble around a hidden partner every 152 days" (Gaia DR3 orbit 152.4 ± 0.5 d);
    "two eclipses right where that orbit says" (Jul 2019 and Aug 2023; COOL story 1); depths −27% / −41% (COOL
    table "27% / 41%"); 274 light years. Its status in COOL is "partly known" (the Gaia orbit is catalogued, the
    eclipses are not), which is why the VO says only that 18 "look unreported" and does not call this star new.
