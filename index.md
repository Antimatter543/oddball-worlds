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

## How far to trust this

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
- Tables: [catalogue evidence (CSV)](gaia_bh_evidence.csv), [light-curve verdicts (CSV)](gaia_bh_lightcurves.csv)
- Project: [oddball-worlds on GitHub](https://github.com/Antimatter543/oddball-worlds)

Data: ESA Gaia DR4 and the public surveys named in the write-ups. This work used AI agents for the data
gathering and drafting.
