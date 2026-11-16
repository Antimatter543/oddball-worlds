# explainer_v1: storyboard

**Logline.** Can a bedroom PC find a planet around another star with free NASA data? We tried: here is how a
transit search works, how to read its graphs, and what our red-dwarf search found (no new planet, a measured
"nothing", and a pile of rejects that turned out to hold real stars doing odd things).

**Audience.** Anti and anyone they show it to; assumes no astronomy. **Private for now.**
**Runtime.** 3:59 (239.3 s; 8 beats). **Voice.** Claude as narrator ("we" = Anti and Claude), Kokoro-82M `af_heart`
(local, open weights, built-in voice). **Format.** 1920x1080, 30 fps, captions burned in (a caption-free master is
kept too).

Status key: **done** = rendered in `explainer_v1` and checked on a contact sheet.

Visual rules (all beats): plots of real data carry a green `REAL TESS DATA · <star> · <when>` chip and are drawn
from the light curves at render time (`video/explainer/data/extract.py`); drawings that could be mistaken for data
carry a grey `ILLUSTRATION` chip. Numbers on screen come from `video/explainer/data/facts.json` (each with its
source) or `OUT/data/numbers.json` (recomputed); nothing is typed into a scene by hand. Palette: grey = every
measurement, orange = averages / the dips we care about, teal = our search, sky blue = the published search,
violet = fakes and scrambled data, pale yellow = highlights. "Discovery" and "new planet" are never said or shown
about any of our signals.

## Acts

1. **Set-up (0:00-1:06)**: B1 hook, B2 what TESS records and how to read a light curve, B3 what a transit is.
2. **The method (1:06-2:52)**: B4 stacking (the "reading the graphs" core), B5 why red dwarfs and the catch our
   search gets round, B6 how we avoid fooling ourselves.
3. **The result (2:52-3:59)**: B7 what we found (no new planet), B8 why it still counts and what else turned up.

## Scene table

| # | Beat | Time | Visual (source) | On-screen text | VO (as recorded: `docs/video/script.md`) | Data / numbers | Status |
|---|---|---|---|---|---|---|---|
| 1 | Hook | 0:00-0:10 | PC, TESS, dashed "free NASA data" link with flowing dots (ILLUSTRATION) | "Can a bedroom PC find a planet?" · "We tried." · 3 chapter cards | b1a-b1c | none | done |
| 2 | What TESS records | 0:10-0:40 | TESS drawing + sky patch (ILLUSTRATION, day counter); empty axes taught one at a time; then a real red dwarf's light curve: spots (6-h running median, yellow), data gap (shaded), flares (points >0.8% above the median, ringed) | axis labels; "0 = normal brightness / below 0 = dimmer"; callouts | b2a-b2i | TIC 154924886, sector 53 (Jun-Jul 2022), spot amplitude 2.31% (numbers.json) | done |
| 3 | What a transit is | 0:40-1:06 | Star + planet + drawn light curve (ILLUSTRATION); depth bar; real LHS 1140 sector, zoom on the dip | "a transit"; "dip ≈ planet's area ÷ star's area"; "≈ 2 hours", "≈ 0.6% dimmer"; "one dip every 24.7 days: that's its year" | b3a-b3g | LHS 1140 b P 24.7372 d, 2.17 h, 0.639% (numbers.json) | done |
| 4 | Reading the graphs: stacking | 1:06-1:40 | TOI-700 one transit: points, jitter bar, the 0.05% box; a year of data cut every 37.4 d (orange marks); pieces slide together; fold axes; grey points, then orange 20-min averages with error bars; counter runs 1 → 22 transits and the dip appears | "jitter of each point ≈ 0.07%", "the dip we're after: 0.05%", "invisible in one pass", legend cards, "≈ 0.05% dip, about 3 hours long", "22 transits, 2018-2025, stacked" | b4a-b4k | TOI-700 d: 22 transits, 37 sectors, core depth 0.053 ± 0.005%, scatter 0.075% (numbers.json) | done |
| 5 | Why red dwarfs, and the catch | 1:40-2:18 | Sun vs red dwarf with the same planet (ILLUSTRATION · NOT TO SCALE), depth bars; habitable rings; LHS 1140's real visit dates on a 2018-2026 timeline, one dip per visit; published search's ≤4-visit bracket vs our arcs joining all visits; the 3-transit fold | "~25× deeper (star 1/5 the Sun's width)"; "15-50-day year"; "published search: at most 4 back-to-back visits"; "ours: every visit"; "3 dips stacked: LHS 1140 b, found on its own"; "the published search missed it" | b5a-b5i | 27 d, 15-50 d, ≤4 visits (facts.json); visit dates + epochs 2018/2020/2026 (numbers / lhs1140.json) | done |
| 6 | How we avoid fooling ourselves | 2:18-2:52 | Real LHS 1140 data with a fake dip added (violet, "REAL DATA + A FAKE DIP WE ADDED"); recovery tiles; the same data scrambled ("REAL DATA, SCRAMBLED BY US"); lock card; pixel-grid and binary drawings (ILLUSTRATION) | "54% of small fakes caught (1-1.5× Earth's width, 15-30-day years, stars TESS watched 6+ times)"; "~1 in 5 across the whole survey"; "rules written down first (fixed 11 Nov 2026)"; the two vetting questions | b6a-b6i | 54% [47-61], 18-19%, 11 Nov 2026 (facts.json) | done |
| 7 | What we found | 2:52-3:34 | Star-position rings (ILLUSTRATION · STAR POSITIONS) + survey tiles; "all re-found" and "0 new planets" tiles; bar chart left-after-checks vs expected-from-noise with 95% bars; best signal as a binary; two open-signal cards | "4,350 / 15,452 / ≈ 19,800 stars searched"; "known planets and candidates in range found again, blind (6 + 6)"; "0 new planets"; "as many as noise alone would leave"; "TWO STARS ORBITING EACH OTHER"; "STILL OPEN · NEITHER IS A PLANET CANDIDATE" | b7a-b7i | 13 vs ~26 [2-83], 23 vs ~22 [12-35], TIC 2102868, 230081659, 447890696 (facts.json) | done |
| 8 | Why it still counts, and what else turned up | 3:34-3:59 | Recovery-by-visits bars; two stat tiles + breakdown of the 18; TIC 238891168's two eclipses (plot panels cropped from `outputs/planets_spike/visuals/cool_01_wobble_and_eclipses.png`, with our own labels) ; end card | "A measured 'nothing'"; 3% / 20% / 58%; "~140 real things that aren't planets", "18 look unreported in the catalogues we checked"; "Gaia: it wobbles around a hidden partner every 152 days" / "TESS: two eclipses, just when that orbit says the stars line up"; "oddball-worlds" | b8b, b8f, b8g, b8e | recovery 3/20/58% (RESULTS.md); 1,256 / ~140 / 18 (14 + 4) / TIC 238891168, 274 ly, 152 d, Jul 2019 −27%, Aug 2023 −41% (docs/cool_objects_v1.md) | done |

## Manim scenes

`video/explainer/scenes/act1.py` (B1-B4) and `act2.py` (B5-B8), one `Beat` subclass per beat. Each scene reads its
beat's line times from `OUT/audio/timeline.json` and schedules its animations on them (`self.at("b4h")`,
`self.until(...)`), then pads or fades so the render is exactly the beat's length; the eight renders concatenate
to the narration with no editing. Style package: `video/explainer/owviz/` (palette, type scale, chips, cards,
plots with PIL-rendered point clouds).

## Changes after the first cut

- **16 Nov 2026**: the cool-objects dig finished (`docs/cool_objects_v1.md`, merged on main as 58c5dbb), so B8's
  "next, we're digging through the rejects" (b8c, b8d) became what the dig found (b8f, b8g). To stay under 4:00 the
  scripted pauses were tightened (×0.85 → ×0.6) and b8b lost "and where". The replaced takes are kept in
  `audio/raw/`.

## Open questions for Anti

1. **The voice.** Claude cannot listen. Auditions of four Kokoro voices, Piper and two Pocket-TTS voices are in
   `outputs/video/explainer_v1/auditions/`; the cut uses Kokoro `af_heart`. Swap with `synth.py --voice` and rebuild.
2. **Pace.** Pauses were cut to ×0.6 to fit the cool-objects segment under 4:00; the beat changes are now 0.45 s
   apart. If it feels rushed, either trim B5 (the visit timeline is the longest beat) or accept ~4:05.
3. **B8 image.** The eclipse panels are a crop of the cool-objects note's matplotlib image (DejaVu ticks, slightly
   different background) under our own labels. Redrawing it from the light curve would match the style; not done
   for time.
4. **Second cool object.** Only the wobble-and-eclipses star is shown; the young star whose dips come and go
   (`cool_03_dips_come_and_go.png`) would need ~6 s more.
5. **Captions.** Burned in at 60 px Space Grotesk, bottom. A caption-free master and the `.srt` are delivered too.
