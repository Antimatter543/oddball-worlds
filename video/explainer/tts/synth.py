"""Synthesise the narration, one clip per line, with Kokoro-82M (ONNX, CPU) and keep every raw clip.

    ~/.cache/oddball-tts/.venv/bin/python video/explainer/tts/synth.py OUT_AUDIO_DIR [--only b2a,b4c] [--voice af_heart]

Writes OUT_AUDIO_DIR/raw/<line id>.wav exactly as the model produced it (float32, 24 kHz; never edited) and
OUT_AUDIO_DIR/raw/manifest.json (engine, voice, speed, the text sent, sha256 of each clip). Lines whose spoken text
and settings are unchanged are not re-synthesised (the manifest is the cache key).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import soundfile as sf

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from narration import lines  # noqa: E402

ROOT = Path.home() / ".cache" / "oddball-tts"
VOICE, SPEED, LANG = "af_heart", 1.0, "en-us"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--only", default="")
    ap.add_argument("--voice", default=VOICE)
    ap.add_argument("--speed", type=float, default=SPEED)
    a = ap.parse_args()
    raw = Path(a.out) / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    mf = raw / "manifest.json"
    man = json.loads(mf.read_text()) if mf.exists() else {}
    from kokoro_onnx import Kokoro
    k = Kokoro(str(ROOT / "models" / "kokoro-v1.0.onnx"), str(ROOT / "models" / "voices-v1.0.bin"))
    only = set(filter(None, a.only.split(",")))
    for _, lid, _, spoken, _ in lines():
        key = dict(engine="kokoro-onnx 0.6.1 / kokoro-v1.0.onnx", voice=a.voice, speed=a.speed, lang=LANG,
                   text=spoken)
        wav = raw / f"{lid}.wav"
        if (only and lid not in only) or (not only and wav.exists() and
                                           {k_: man.get(lid, {}).get(k_) for k_ in key} == key):
            continue
        t = time.time()
        if wav.exists():   # never discard a generated clip: move the old take aside
            old = man.get(lid, {})
            keep = raw / "superseded" / f"{lid}__{old.get('sha256', 'unknown')[:8]}.wav"
            keep.parent.mkdir(exist_ok=True)
            wav.rename(keep)
            sup = keep.with_suffix(".json")
            sup.write_text(json.dumps(old, indent=1))
        audio, sr = k.create(spoken, voice=a.voice, speed=a.speed, lang=LANG)
        sf.write(wav, audio, sr, subtype="FLOAT")
        man[lid] = dict(key, sr=sr, seconds=round(len(audio) / sr, 3),
                        sha256=hashlib.sha256(wav.read_bytes()).hexdigest(),
                        made=time.strftime("%Y-%m-%dT%H:%M:%S"))
        print(f"{lid}: {len(audio) / sr:.2f} s ({time.time() - t:.1f} s)", flush=True)
        mf.write_text(json.dumps(man, indent=1))
    mf.write_text(json.dumps(man, indent=1))


if __name__ == "__main__":
    main()
