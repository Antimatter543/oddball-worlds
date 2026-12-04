# What do public archives already say about Gaia's "uncertain" black holes?

*A first look, written 3 December 2026, the day after Gaia Data Release 4. Nothing here is a discovery.*

Gaia DR4 came with a paper reporting **26 high-confidence dormant black holes** near the Sun
([Gaia Collaboration, Mazeh et al., arXiv:2612.04279](https://arxiv.org/abs/2612.04279)). Each one was
found from a visible star that wobbles around a heavy companion that gives off no light.

The table published alongside the paper has **126 rows, not 26**. Gaia grades them:

| Grade | Rows | Gaia's wording |
|---|---|---|
| 1 | 26 | pre-DR4 black holes and "solid" candidates (the 26 in the news) |
| 2 | 29 | "uncertain" candidate |
| 3 | 71 | "refuted or unreliable", with a reason |

This page is about the 29 uncertain ones. For each, we collected what public data already holds:
catalogue identifications, speed measurements along the line of sight, brightness from ultraviolet to
infrared, X-ray and radio detections, and brightness over time. For one of them we also refitted the
orbit from Gaia's individual measurements. No new observations were taken.

## Where the 29 stand

| Verdict | Count | Which |
|---|---|---|
| Ordinary explanation, or evidence against a dark companion | 10 | 7 from catalogues, 3 more from light curves |
| Still weakly supports a dark companion | 2 | BHOI-099 and BHOI-059, each with conditions |
| Cannot be decided from public data | 17 | |

### What the light curves added

- **BHOI-108 is a tidally stretched star.** It brightens and dims twice per 27-day orbit in four
  independent surveys from 2001 to 2025, in step with the orbit Gaia measured. The effect is about three
  times larger than a dark companion of the listed mass would cause, which points to a star so swollen that
  it is nearly spilling gas onto its companion. That, with no X-rays seen, leans towards an ordinary
  mass-transferring pair. The light curve does not weigh the companion.

  ![BHOI-108 folded on its orbital period in four surveys](img/gaia_bh_lc_bhoi108.png)

- **BHOI-065 moved from "weakly supports" to "in conflict".** Gaia shows a brightness cycle at half the
  orbital period that is about 50 times larger than a dark companion predicts. An older survey shows the same
  signal just under our detection threshold, so this rests mainly on Gaia.
- **BHOI-111's visible "star" is itself a close pair** with a 0.9-day cycle seen in three surveys, so the
  system is at least a triple and the listed masses do not apply.

### The most interesting one: a possible neutron star 686 light-years away

Gaia DR4 5476577876477650944 (BHOI-099) is a small, faint red dwarf of about 0.17 solar masses. If Gaia's
orbit is right, it circles something of about 3 solar masses every 101 days, and that something gives no
light. An ordinary star that heavy would outshine the system thousands of times over.

**The Gaia team flagged this one themselves.** Their paper says they classified it as "uncertain" because
it "is a low-mass star with an astrometric mass function and M2 below 3. This might indicate a neutron-star
companion." So it is graded uncertain for being light, and this is their candidate, not ours.

What we added is a second opinion on the orbit:

- **Reproduced.** Refitting Gaia's 65 individual position measurements gives back the published orbit.
- **Found blind.** A search over every period from 10 to 2,000 days lands on the same 101-day orbit. The
  fit improves by 229 units over "no orbit"; pure noise reached at most 33 in 300 trials.
- **Stable.** Dropping any single visit, or any whole year, still gives 101 days.
- **No neighbour found.** A blended second star can fake a wobble. Gaia sees nothing within 4 arcseconds,
  and deep images show nothing down to about 0.8 arcseconds. Closer in than that is untested.
- **The weak spot.** In resampling tests about 13% of runs prefer a much longer orbit near 1,500 days, in
  which case the companion would be an unremarkable brown dwarf. The signal is moderate, not overwhelming.
- **Mass.** About 3.0 solar masses, most likely between 2.0 and 4.3. That does not decide between a heavy
  neutron star and a light black hole.

![Period search for BHOI-099](img/gaia_bh_099_periodogram.png)

The test that would settle it is a series of spectra from a large telescope: the orbit predicts the red
dwarf's speed should swing by about 36 km/s.

## A separate search: ten possible neutron stars, none confirmed

*Added 4 December 2026. Nothing here is a discovery.*

Gaia's black-hole table stops at heavy companions. We ran our own search of the DR4 orbit tables for
ordinary small stars circling something dark of 1.4 to 5 solar masses, the range of neutron stars. From
about 4 million stars with a companion-mass estimate the search kept 104, and 10 after refitting orbits from Gaia's individual
measurements. A second pass the next day tried to break the list; it demoted two and removed none.

| Tier | Count | Meaning |
|---|---|---|
| A | 3 | passed every test we could run from Gaia data |
| B | 4 | one named doubt each |
| C | 3 | a test fails, or Gaia's own mass is below 1.4 |

**The strongest: Gaia DR4 6687541573416724608**, 354 parsecs (about 1,150 light-years) away. A Sun-like
star circles something dark of about 1.5 to 1.7 solar masses every 3.5 years on a very stretched orbit.
Gaia measured the star's speed 39 times, and those measurements were not used to fit the orbit. They follow
the curve the orbit predicts, with nothing adjusted except the star's average speed.

![Speed measurements of 6687541573416724608 against the predicted curve](img/gaia_ns_rv_6687541573416724608.png)

**A second, independent check (4 December 2026).** The European Southern Observatory archive holds
spectra of this star taken in 2022 and 2023 by El-Badry and colleagues with the FEROS spectrograph. We
measured the star's speed from three of them. All three land on the curve that Gaia's newer orbit
predicts, to within the uncertainties, and they miss the curve from Gaia's previous release by a wide
margin. Adding them narrows the companion's mass, from speeds alone, to 1.44 to 1.64 solar masses.

![Speeds from the archive spectra (orange squares) on the curve predicted by Gaia's newer orbit](img/gaia_ns_feros_rv_6687541573416724608.png)

The same spectra show one star's lines only, so the dark mass is not a hidden pair of normal stars. They
also show normal barium, where a star polluted long ago by a companion that is now a white dwarf would
often show extra. That does not settle it: not every white dwarf leaves that mark.

What limits this:

- **It is already a known candidate.** A 2026 paper by El-Badry and colleagues, following up candidates from
  Gaia's previous release with ground-based telescopes, lists this star with the note "RV follow-up
  incomplete", and three spectra of it from 2022-23 are in the European Southern Observatory archive. A 2026
  catalogue of about 40,700 possible dark-companion hosts (Mueller-Horn et al.) also includes it. An earlier
  version of this page said we had found it in no list that singles it out; that was wrong. What is added
  here is the check of Gaia's newer orbit against Gaia's speed measurements.
- **A white dwarf is not ruled out for any of the ten.** The masses sit just above the heaviest white
  dwarfs. Ultraviolet data show no excess, but that only excludes a hot white dwarf, and a heavy one cools
  quickly.
- **Nine of the ten rest on Gaia's position measurements alone.** About a quarter of similar candidates
  from the previous release turned out to be spurious on follow-up.
- **Lighter companions are far more common**, so some get measured too heavy by chance. We estimate this
  explains about one in six of the precisely measured candidates, and more of the rest.
- **The literature check has gaps.** One paper database needs an account and was not searched.

The test that would settle the strongest one is a series of spectra over a few years from the southern
hemisphere. The star is bright enough (magnitude 12.1) for a small professional telescope.

[Full write-up, all ten candidates and the verification pass](gaia_ns_search.md) ·
[table (CSV)](gaia_ns_candidates.csv)

## How far to trust the black-hole checks

**With care, and we measured why.** We ran every check on Gaia's 26 solid rows and 71 refuted rows too.

- The catalogue checks could not tell the three grades apart independently. The one test that separates
  them reuses the Gaia speed measurements the Gaia team graded with.
- Light curves did recover all five rows Gaia rejected as eclipsing, and matched the predicted signal for
  one solid black hole (Gaia BH4). As a group test they still do not separate the grades, because for most
  rows a dark companion predicts no visible signal. **A flat light curve is not support for a black hole.**

So verdicts of "ordinary explanation" are the firmer ones, because they rest on something directly seen.
"Weakly supports" means only that nothing was found against it.

Not done: no spectra were examined, one light-curve service was unreachable for most sources, and the
literature was searched by title only.

## The details

- [First look: catalogue evidence for every candidate](gaia_bh.md)
- [BHOI-099: orbit refit, the paper, and the neighbour check](gaia_bh_099.md)
- [Light curves for the uncertain candidates](gaia_bh_lightcurves.md)
- [The neutron-star search and its verification](gaia_ns_search.md)
- Tables: [catalogue evidence (CSV)](gaia_bh_evidence.csv), [light-curve verdicts (CSV)](gaia_bh_lightcurves.csv)
- Project: [oddball-worlds on GitHub](https://github.com/Antimatter543/oddball-worlds)

Data: ESA Gaia DR4 and the public surveys named in the write-ups. This work used AI agents for the data
gathering and drafting.
