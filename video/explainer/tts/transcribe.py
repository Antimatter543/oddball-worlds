"""Listen-check: transcribe wav files on the CPU (faster-whisper, int8) and diff them against the intended text.

    ~/.cache/hytale-rl-whisperx/bin/python video/explainer/tts/transcribe.py --pairs PAIRS.json --out OUT.json
PAIRS.json: [{"id": ..., "wav": ..., "text": ...}, ...]. OUT.json gets, per id, the transcript, word timings
(seconds within the clip) and a word-level diff (normalised: lower case, no punctuation, numbers as written).
"""
from __future__ import annotations

import argparse
import difflib
import json
import re
from pathlib import Path


SAME = {"grey": "gray", "neighbour": "neighbor", "neighbours": "neighbors", "they're": "they are",
         "toy": "toi", "tess": "tess"}
NUMS = {"one": "1", "two": "2", "three": "3", "four": "4", "five": "5", "six": "6", "seven": "7", "eight": "8",
        "nine": "9", "ten": "10", "thirteen": "13", "fifteen": "15", "twenty": "20", "twenty two": "22",
        "twenty three": "23", "twenty four": "24", "twenty six": "26", "fifty": "50", "hundred": "100"}


def norm(s: str) -> list[str]:
    """Lower case, no punctuation; spelling variants and the ASR's number formatting folded together
    ('1140b' = '1140 b', '24 7' = '24.7', 'grey' = 'gray')."""
    s = s.lower().replace("-", " ").replace("’", "'")
    s = re.sub(r"(\d),(\d)", r"\1\2", s)
    s = re.sub(r"(\d+) (\d)\b", r"\1.\2", s)          # '24 7' -> '24.7' (ASR drops the point)
    s = re.sub(r"(\d)([a-z])\b", r"\1 \2", s)         # '1140b' -> '1140 b'
    for k in sorted(NUMS, key=len, reverse=True):
        s = re.sub(rf"\b{k}\b", NUMS[k], s)
    for k, v in SAME.items():
        s = re.sub(rf"\b{re.escape(k)}\b", v, s)
    s = re.sub(r"[^a-z0-9.' ]+", " ", s)
    return [w.strip(".'") for w in s.split() if w.strip(".'")]


def load16k(path: str):
    """Mono 16 kHz float32 via ffmpeg (this env's PyAV is too new for faster-whisper's decode_audio)."""
    import subprocess

    import numpy as np
    raw = subprocess.run(["ffmpeg", "-v", "error", "-i", path, "-ac", "1", "-ar", "16000", "-f", "f32le", "-"],
                         check=True, capture_output=True).stdout
    return np.frombuffer(raw, np.float32).copy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--model", default="medium.en")
    a = ap.parse_args()
    from faster_whisper import WhisperModel
    m = WhisperModel(a.model, device="cpu", compute_type="int8", cpu_threads=3)
    res = {}
    for p in json.loads(Path(a.pairs).read_text()):
        segs, _ = m.transcribe(load16k(p["wav"]), language="en", beam_size=5, word_timestamps=True,
                               condition_on_previous_text=False, vad_filter=False)
        words = [(w.word.strip(), round(w.start, 3), round(w.end, 3)) for s in segs for w in s.words]
        hyp = " ".join(w for w, _, _ in words)
        ref_n, hyp_n = norm(p["text"]), norm(hyp)
        sm = difflib.SequenceMatcher(a=ref_n, b=hyp_n, autojunk=False)
        diffs = [(op, " ".join(ref_n[i1:i2]), " ".join(hyp_n[j1:j2])) for op, i1, i2, j1, j2 in sm.get_opcodes()
                 if op != "equal"]
        res[p["id"]] = dict(text=p["text"], heard=hyp, words=words, diffs=diffs,
                            match=round(sm.ratio(), 3))
        print(f"{p['id']}: match {sm.ratio():.3f}  {diffs if diffs else ''}", flush=True)
    Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
