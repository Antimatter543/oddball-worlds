"""Audition several free local TTS voices on the same paragraph (CPU only).

    ~/.cache/oddball-tts/.venv/bin/python video/explainer/tts/audition.py OUTDIR kokoro piper
    ~/.cache/oddball-tts/pocket/bin/python video/explainer/tts/audition.py OUTDIR pocket

Writes OUTDIR/<engine>_<voice>.wav (the raw model output, never processed) and prints the real-time factor.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import soundfile as sf

ROOT = Path.home() / ".cache" / "oddball-tts"
PARA = ("This is Tess, a NASA space telescope. Here's a real one: the planet, L H S eleven forty b. "
        "Its dip is only about six hundredths of a percent, smaller than the jitter between neighbouring points. "
        "So we cut the light curve into pieces, one orbit long, line them up, and average. "
        "Noise cancels out. The dip doesn't.")


def kokoro(out: Path):
    from kokoro_onnx import Kokoro
    k = Kokoro(str(ROOT / "models" / "kokoro-v1.0.onnx"), str(ROOT / "models" / "voices-v1.0.bin"))
    for v in ("af_heart", "bf_emma", "am_michael", "bm_george"):
        t = time.time()
        a, sr = k.create(PARA, voice=v, speed=1.0, lang="en-us" if v[0] == "a" else "en-gb")
        sf.write(out / f"kokoro_{v}.wav", a, sr)
        print(f"kokoro {v}: {len(a) / sr:.1f} s audio in {time.time() - t:.1f} s")


def piper(out: Path):
    import wave

    from piper import PiperVoice
    v = PiperVoice.load(str(ROOT / "models" / "en_US-ryan-high.onnx"))
    t = time.time()
    with wave.open(str(out / "piper_ryan-high.wav"), "wb") as w:
        v.synthesize_wav(PARA, w)
    print(f"piper ryan-high in {time.time() - t:.1f} s")


def pocket(out: Path):
    import torch
    torch.set_num_threads(3)
    from pocket_tts import TTSModel
    m = TTSModel.load_model()
    for v in ("alba", "jean"):
        t = time.time()
        st = m.get_state_for_audio_prompt(v)
        a = m.generate_audio(st, PARA).squeeze(0).numpy()
        sf.write(out / f"pocket_{v}.wav", a.astype(np.float32), m.sample_rate)
        print(f"pocket {v}: {len(a) / m.sample_rate:.1f} s audio in {time.time() - t:.1f} s")


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    (out / "paragraph.txt").write_text(PARA + "\n")
    for e in sys.argv[2:]:
        globals()[e](out)
