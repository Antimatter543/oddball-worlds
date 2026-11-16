"""Lay the raw narration clips on one timeline: audio/vo.wav (24 kHz mono, unprocessed apart from trimming each clip's
leading/trailing silence) and audio/timeline.json (absolute start/end of every line and beat; the scenes and the
captions both read it). The raw clips in audio/raw/ are never modified.

    ~/.cache/oddball-tts/.venv/bin/python video/explainer/assemble_audio.py OUT_DIR
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import soundfile as sf

sys.path.insert(0, str(Path(__file__).resolve().parent))
from narration import BEATS  # noqa: E402

LEAD = 0.45        # silence before the first word (s)
PAUSE_SCALE = 0.6  # all scripted pauses scaled by this (keeps the cut under 4 min)
PRE = 0.35         # a beat's picture starts this long before its first word
THRESH_DB = -45.0  # trim threshold
MARGIN = 0.04      # kept around the speech when trimming (s)
FPS = 30


def trimmed(path: Path):
    a, sr = sf.read(path, dtype="float32")
    on = np.flatnonzero(np.abs(a) > 10 ** (THRESH_DB / 20))
    i0 = max(0, on[0] - int(MARGIN * sr))
    i1 = min(len(a), on[-1] + int(MARGIN * sr))
    return a[i0:i1], sr, i0 / sr


def main():
    out = Path(sys.argv[1])
    raw = out / "audio" / "raw"
    t = LEAD
    pieces, beats = [], {}
    sr0 = None
    for bid, name, ls in BEATS:
        bl = {}
        for lid, disp, _, pause in ls:
            a, sr, off = trimmed(raw / f"{lid}.wav")
            sr0 = sr0 or sr
            assert sr == sr0
            pieces.append((t, a))
            bl[lid] = dict(start=round(t, 3), end=round(t + len(a) / sr, 3), trim_offset=round(off, 4), text=disp)
            t += len(a) / sr + pause * PAUSE_SCALE
        beats[bid] = dict(name=name, lines=bl, first=bl[ls[0][0]]["start"])
    total = t
    ids = list(beats)
    for i, b in enumerate(ids):
        start = 0.0 if i == 0 else beats[b]["first"] - PRE
        end = total if i == len(ids) - 1 else beats[ids[i + 1]]["first"] - PRE
        # snap to whole frames so the concatenated scenes stay in sync
        start, end = round(start * FPS) / FPS, round(end * FPS) / FPS
        beats[b].update(start=start, end=end, dur=round(end - start, 4))
    n = int(round(beats[ids[-1]]["end"] * sr0))
    vo = np.zeros(n, np.float32)
    for t0, a in pieces:
        i = int(round(t0 * sr0))
        vo[i:i + len(a)] += a[: max(0, n - i)]
    sf.write(out / "audio" / "vo.wav", vo, sr0, subtype="FLOAT")
    (out / "audio" / "timeline.json").write_text(json.dumps(dict(fps=FPS, sr=sr0, total=beats[ids[-1]]["end"],
                                                                 beats=beats), indent=1))
    gaps = []
    flat = [(lid, v) for b in beats.values() for lid, v in b["lines"].items()]
    for (l0, a), (l1, b) in zip(flat, flat[1:]):
        gaps.append((round(b["start"] - a["end"], 2), l0, l1))
    print(f"total {beats[ids[-1]]['end']:.2f} s; beats:",
          {b: round(v["dur"], 2) for b, v in beats.items()}, "; longest silences:", sorted(gaps)[-3:])


if __name__ == "__main__":
    main()
