"""Captions from the known script and its exact timeline (no speech recognition needed for the words).

    python3 video/explainer/captions.py OUT_DIR
Reads audio/timeline.json (line start/end) and, if present, audio/clip_transcripts.json (ASR word times inside each
raw clip) to place chunk boundaries on the actual word onsets; otherwise chunk times are proportional to characters.
Writes captions/explainer_v1.ass (styled, burned in) and captions/explainer_v1.srt.
"""
from __future__ import annotations

import difflib
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "tts"))
from transcribe import norm  # noqa: E402

MAX_CHARS = 44      # per caption chunk (one line at 50 px on 1920 wide, roughly)
MIN_DUR = 0.7
WEAK = {"a", "an", "the", "of", "to", "in", "on", "at", "for", "and", "or", "with", "its", "is", "about", "by",
        "than", "how", "we", "our", "every", "each", "only"}

ASS_HEAD = """[Script Info]
ScriptType: v4.00+
PlayResX: 1920
PlayResY: 1080
WrapStyle: 0
ScaledBorderAndShadow: yes

[V4+ Styles]
Format: Name, Fontname, Fontsize, PrimaryColour, SecondaryColour, OutlineColour, BackColour, Bold, Italic, Underline, StrikeOut, ScaleX, ScaleY, Spacing, Angle, BorderStyle, Outline, Shadow, Alignment, MarginL, MarginR, MarginV, Encoding
Style: Cap,Space Grotesk,60,&H00F7F2EE,&H00F7F2EE,&H3820100B,&H00000000,-1,0,0,0,100,100,0,0,3,14,0,2,100,100,44,1

[Events]
Format: Layer, Start, End, Style, Name, MarginL, MarginR, MarginV, Effect, Text
"""


def chunks(text: str) -> list[str]:
    """Split a line into caption chunks at clause punctuation first, then by length."""
    parts = [p.strip() for p in re.split(r"(?<=[,:;.?!])\s+", text) if p.strip()]
    out = []
    for p in parts:
        if out and len(out[-1]) + 1 + len(p) <= MAX_CHARS and not out[-1].endswith((".", "?", "!")):
            out[-1] += " " + p
            continue
        words, cur = p.split(), ""
        for w in words:
            if cur and len(cur) + 1 + len(w) > MAX_CHARS:
                head, _, last = cur.rpartition(" ")
                if head and last.lower() in WEAK:      # don't end a caption on "a", "the", "of"...
                    out.append(head)
                    cur = f"{last} {w}"
                else:
                    out.append(cur)
                    cur = w
            else:
                cur = f"{cur} {w}".strip()
        if cur:
            out.append(cur)
    # avoid a dangling one- or two-word chunk
    merged = []
    for c in out:
        if merged and len(c.split()) <= 2 and len(merged[-1]) + len(c) + 1 <= MAX_CHARS + 10:
            merged[-1] += " " + c
        else:
            merged.append(c)
    # and no lone leading word ("Next,") either: join it to what follows
    final = []
    for c in merged:
        if final and len(final[-1].split()) == 1 and len(final[-1]) + len(c) + 1 <= MAX_CHARS + 10:
            final[-1] += " " + c
        else:
            final.append(c)
    return final


def ts_ass(t: float) -> str:
    cs = int(round(t * 100))
    return f"{cs // 360000}:{cs // 6000 % 60:02d}:{cs // 100 % 60:02d}.{cs % 100:02d}"


def ts_srt(t: float) -> str:
    ms = int(round(t * 1000))
    return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d},{ms % 1000:03d}"


def main():
    out = Path(sys.argv[1])
    tl = json.loads((out / "audio" / "timeline.json").read_text())
    asr = {}
    for tp in sorted((out / "audio").glob("clip_transcripts*.json"), key=lambda p: p.stat().st_mtime):
        asr.update(json.loads(tp.read_text()))   # later re-checks of single clips override the full run
    events = []
    for b in tl["beats"].values():
        for lid, ln in b["lines"].items():
            cs = chunks(ln["text"])
            n_chars = sum(len(c) for c in cs)
            # proportional starts
            starts, acc = [], 0
            for c in cs:
                starts.append(ln["start"] + (ln["end"] - ln["start"]) * acc / n_chars)
                acc += len(c)
            # refine with ASR word onsets when the transcript matches this exact text
            a = asr.get(lid)
            if a and a.get("text") == ln["text"] and a["words"]:
                ref = norm(ln["text"])
                hyp_words = a["words"]
                hyp = [norm(w)[0] if norm(w) else "" for w, _, _ in hyp_words]
                sm = difflib.SequenceMatcher(a=ref, b=hyp, autojunk=False)
                rmap = {}
                for blk in sm.get_matching_blocks():
                    for k in range(blk.size):
                        rmap[blk.a + k] = blk.b + k
                wi = 0
                for ci, c in enumerate(cs):
                    if ci and wi in rmap:
                        t_on = ln["start"] + hyp_words[rmap[wi]][1] - ln["trim_offset"]
                        if starts[ci - 1] + 0.3 < t_on < ln["end"]:
                            starts[ci] = t_on
                    wi += len(norm(c))
            for ci, c in enumerate(cs):
                end = starts[ci + 1] if ci + 1 < len(cs) else ln["end"] + 0.15
                events.append([starts[ci], end, c])
    # minimum duration, no overlaps, bridge tiny gaps so captions don't flicker
    for i, e in enumerate(events):
        nxt = events[i + 1][0] if i + 1 < len(events) else e[1] + 5
        e[1] = max(e[1], min(e[0] + MIN_DUR, nxt))
        if 0 < nxt - e[1] < 0.35:
            e[1] = nxt
        e[1] = min(e[1], nxt)
    cap = out / "captions"
    cap.mkdir(parents=True, exist_ok=True)
    with open(cap / "explainer_v1.ass", "w") as f:
        f.write(ASS_HEAD)
        for s, e, c in events:
            f.write(f"Dialogue: 0,{ts_ass(s)},{ts_ass(e)},Cap,,0,0,0,,{c}\n")
    with open(cap / "explainer_v1.srt", "w") as f:
        for i, (s, e, c) in enumerate(events, 1):
            f.write(f"{i}\n{ts_srt(s)} --> {ts_srt(e)}\n{c}\n\n")
    (cap / "events.json").write_text(json.dumps(events, indent=0))
    print(f"{len(events)} caption events; longest chunk {max(len(c) for _, _, c in events)} chars")


if __name__ == "__main__":
    main()
