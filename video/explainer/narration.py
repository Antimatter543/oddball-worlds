"""The narration of explainer_v1: the single source for the TTS, the captions and docs/video/script.md.

Each beat is a list of lines (one TTS clip each). A line is
    (id, display text, spoken text or None, pause after in s)
- display text: what the captions show and what the transcript check compares against;
- spoken text: the respelling actually sent to the TTS when the display text mispronounces (None = same);
- pause after: silence after the clip before the next line (the beat's last pause is the gap to the next beat).

Numbers said here must match docs/RESULTS.md; the number-to-source list is docs/video/beats.md.
"""
from __future__ import annotations

# (id, display, spoken, pause_after_s)
BEATS: list[tuple[str, str, list[tuple[str, str, str | None, float]]]] = [
    ("b1", "Hook", [
        ("b1a", "Can you find a planet around another star from a bedroom PC, using free NASA data?", None, 0.45),
        ("b1b", "We tried.", None, 0.5),
        ("b1c", "Here's how it works, how to read the graphs, and what we found.", None, 0.7),
    ]),
    ("b2", "What TESS records", [
        ("b2a", "This is TESS, a NASA space telescope.",
         "This is Tess, a NASA space telescope.", 0.3),
        ("b2b", "It stares at one patch of sky for about a month and measures how bright each star is, every few minutes.",
         None, 0.35),
        ("b2c", "Plot that, and you get a light curve.", None, 0.4),
        ("b2d", "Time runs along the bottom, in days.", None, 0.25),
        ("b2e", "Up the side is brightness: zero is normal, below zero is dimmer.", None, 0.45),
        ("b2f", "This is a real red dwarf star.", None, 0.25),
        ("b2g", "The slow wiggles are dark spots turning into view.", None, 0.3),
        ("b2h", "The gap is the telescope sending its data home.", None, 0.3),
        ("b2i", "And the spikes are flares: sudden outbursts that make the star briefly brighter.", None, 0.7),
    ]),
    ("b3", "What a transit is", [
        ("b3a", "If a planet's orbit lines up just right, once per orbit it crosses in front of its star.",
         None, 0.3),
        ("b3b", "It blocks a little light, and the light curve dips.", None, 0.3),
        ("b3c", "That's a transit.", None, 0.4),
        ("b3d", "The depth tells you the size: the dip is roughly the planet's area divided by the star's.", None, 0.4),
        ("b3e", "Here's a real one: the planet LHS 1140 b.",
         "Here's a real one: the planet, L H S eleven forty b.", 0.3),
        ("b3f", "Its star dims by about six tenths of a percent, for about two hours.", None, 0.3),
        ("b3g", "And the time between dips is the planet's year: 24.7 days.",
         "And the time between dips is the planet's year: twenty four point seven days.", 0.7),
    ]),
    ("b4", "Reading the graphs: stacking", [
        ("b4a", "But most small planets are much harder to see.", None, 0.3),
        ("b4b", "This is TOI-700 d, about the size of Earth.", "This is toy seven hundred d, about the size of Earth.",
         0.3),
        ("b4c", "Its dip is only about five hundredths of a percent, smaller than the jitter in the data.",
         None, 0.3),
        ("b4d", "In one pass, it's invisible.", None, 0.45),
        ("b4e", "So we cut the light curve into pieces, one orbit long, 37.4 days each.",
         "So we cut the light curve into pieces, one orbit long, thirty seven point four days each.", 0.3),
        ("b4f", "We line them up on the moment the planet should cross, and average.", None, 0.4),
        ("b4g", "The grey dots are every measurement.", None, 0.2),
        ("b4h", "The orange dots average each little time slot,", None, 0.1),
        ("b4i", "and the bars show how unsure each average is.", None, 0.4),
        ("b4j", "Noise cancels out. The dip doesn't.", None, 0.3),
        ("b4k", "Stack twenty-two transits, and there it is.", None, 0.75),
    ]),
    ("b5", "Why red dwarfs, and the catch", [
        ("b5a", "Why red dwarfs?", None, 0.25),
        ("b5b", "They're small, so the same planet blocks more of the star: a deeper dip.", None, 0.3),
        ("b5c", "They're dim, so a planet at a comfortable temperature orbits close in, with a year of only 15 to 50 days.",
         "They're dim, so a planet at a comfortable temperature orbits close in, with a year of only fifteen to fifty days.",
         0.4),
        ("b5d", "The catch: TESS watches each patch of sky for 27 days, then comes back months or years later.",
         "The catch: Tess watches each patch of sky for twenty seven days, then comes back months or years later.",
         0.3),
        ("b5e", "So a planet like that shows up about once per visit.", None, 0.4),
        ("b5f", "The best published search joined at most four back-to-back visits.", None, 0.3),
        ("b5g", "Ours joins every visit a star has ever had.", None, 0.35),
        ("b5h", "That's how it found LHS 1140 b on its own, from three transits: 2018, 2020 and 2026.",
         "That's how it found L H S eleven forty b on its own, from three transits: "
         "twenty eighteen, twenty twenty, and twenty twenty six.", 0.3),
        ("b5i", "The published search missed it.", None, 0.75),
    ]),
    ("b6", "How we avoid fooling ourselves", [
        ("b6a", "The easiest person to fool is yourself, so we built in checks.", None, 0.4),
        ("b6b", "First, we slipped fake planets into real data and counted how many we caught.", None, 0.3),
        ("b6c", "On stars that TESS watched six or more times, we caught about half of the small ones.",
         "On stars that Tess watched six or more times, we caught about half of the small ones.", 0.25),
        ("b6d", "Across the whole survey, more like one in five.", None, 0.4),
        ("b6e", "Second, we ran the search on scrambled copies of real data, where no planet can line up.", None, 0.25),
        ("b6f", "That tells us how many false alarms plain noise makes.", None, 0.4),
        ("b6g", "Every rule was written down before we looked at the answers.", None, 0.4),
        ("b6h", "Then each signal got grilled: is the dip on our star, or a neighbour?", None, 0.25),
        ("b6i", "Is the star secretly a pair?", None, 0.75),
    ]),
    ("b7", "What we found", [
        ("b7a", "So, what did we find?", None, 0.35),
        ("b7b", "We searched about 19,800 red dwarfs: first out to 50 parsecs, about 160 light years, then out to 100.",
         "We searched about nineteen thousand eight hundred red dwarfs: first out to fifty parsecs, "
         "about a hundred and sixty light years, then out to a hundred.", 0.3),
        ("b7c", "Every known planet in range was found again, blind.", None, 0.35),
        ("b7d", "And no new planet.", None, 0.5),
        ("b7e", "The signals left over are about as many as noise alone should leave: 13 against about 26 expected, "
                "then 23 against about 22.",
         "The signals left over are about as many as noise alone should leave: thirteen against about twenty six "
         "expected, then twenty three against about twenty two.", 0.4),
        ("b7f", "The best-looking one turned out to be two stars orbiting each other.", None, 0.4),
        ("b7g", "Two signals are still open.", None, 0.25),
        ("b7h", "One is a tiny dip every 34.6 days. TESS looks again in 2027.",
         "One is a tiny dip every thirty four point six days. Tess looks again in twenty twenty seven.", 0.3),
        ("b7i", "The other is deep but too short, probably an eclipsing star. TESS is watching it now.",
         "The other is deep but too short, probably an eclipsing star. Tess is watching it now.", 0.75),
    ]),
    ("b8", "Why it still counts, and what else turned up", [
        ("b8b", "No planet, then. But not nothing: we know how small a planet we could have missed.", None, 0.35),
        # b8c/b8d (pipeline works / "next, digging through the rejects") were replaced on 16 Nov once that dig
        # was done (docs/cool_objects_v1.md); their raw takes stay in audio/raw/.
        ("b8f", "And about 140 of the rejects are real things that just aren't planets. 18 of those look unreported "
                "in the catalogues we checked.",
         "And about a hundred and forty of the rejects are real things that just aren't planets. Eighteen of "
         "those look unreported in the catalogues we checked.", 0.35),
        ("b8g", "Like this star: Gaia saw it wobble around a hidden partner every 152 days, and TESS caught two "
                "eclipses right where that orbit says.",
         "Like this star: Gaia saw it wobble around a hidden partner every hundred and fifty two days, and Tess "
         "caught two eclipses right where that orbit says.", 0.45),
        ("b8e", "Thanks for squinting at dips with me.", None, 1.4),
    ]),
]


def lines():
    """Flat list of (beat_id, line_id, display, spoken, pause)."""
    return [(b, i, d, s or d, p) for b, _, ls in BEATS for i, d, s, p in ls]
