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

This page is about the 29 uncertain ones. For each, we collected what other public surveys already
hold: catalogue identifications, speed measurements along the line of sight, brightness from ultraviolet to
infrared, and X-ray and radio detections. No new observations were taken.

## What we found

**7 of the 29 point to an ordinary explanation.** In two, the companion (or a blended neighbour) is
giving off light. In three, the star's measured speed changes far less than the orbit needs. One is a
known binary of a kind that mimics this signal, and one has a close visual neighbour that could fake it.

**3 weakly support a dark companion**, each with a condition attached.

**19 cannot be decided** from archive data.

### The most interesting one

Gaia DR4 5476577876477650944 is an uncertain candidate about **686 light-years away**, nearly as close
as the nearest solid one.

- The visible star is a small, faint red dwarf of about 0.17 solar masses.
- If Gaia's orbit is right, it circles something of **2.0 to 3.6 solar masses every 101 days**.
- An ordinary star that heavy would outshine the whole system by a factor of thousands, and no such light is there.
- That leaves a heavy neutron star, a light black hole, or (at the low end of the range) a pair of massive white dwarfs.
- No other survey has anything on it: no spectrum, no speed measurements, no X-ray source.

The whole case rests on one Gaia orbit with a modest signal-to-noise of about 10, graded "uncertain" by
the team that made it. The test that would settle it is a series of spectra from a large telescope: the
orbit predicts the red dwarf's speed should swing by about 36 km/s (25 to 47).

## How far to trust this

**Not far, and we measured why.** We ran the same checks on Gaia's 26 solid rows and 71 refuted rows.
The checks could not tell the three grades apart independently. The only test that separates them reuses
the same Gaia speed measurements the Gaia team already used for grading. Brightness, ultraviolet, infrared,
X-ray and radio checks did not separate the grades at all.

So the "ordinary explanation" verdicts are the firmer ones, because a visible second star or a known
look-alike is direct evidence. The "weakly supports" verdicts mean only that nothing was found against them.

Also not done: no spectra were examined, no light curves were checked, and the literature was searched by
title only.

## The details

- [Full write-up](gaia_bh.md): every candidate, the method, the sanity check and the list of what was not checked
- [Evidence table (CSV)](gaia_bh_evidence.csv): 126 rows, one per source
- Project: [oddball-worlds on GitHub](https://github.com/Antimatter543/oddball-worlds)

Data: ESA Gaia DR4 and the public catalogues named in the write-up. This work used AI agents for the
data gathering and drafting.
