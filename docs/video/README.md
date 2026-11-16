# Explainer video (explainer_v1)

A 4-minute explainer of the red-dwarf transit search for Anti and anyone they show it to: what TESS records, how
to read a light curve and a stacked fold, why red dwarfs, how the search guards against fooling itself, and what
it found (no new planet; a measured "nothing"; real non-planet objects in the rejects). **Private for now.**

| File | What |
|---|---|
| [storyboard.md](storyboard.md) | logline, acts, scene table (visual, on-screen text, data, status), open questions |
| [script.md](script.md) | narration exactly as recorded, with times and the TTS respellings (generated) |
| [beats.md](beats.md) | per beat: purpose, single idea, real-data sources, every number and its source |

## Where things are

Source (committed): `video/explainer/`

| Path | What |
|---|---|
| `narration.py` | the script: one source for the voice, the captions and `script.md` |
| `data/facts.json` | numbers taken from the write-ups, each with its source |
| `data/extract.py` | recomputes the plotted data and derived numbers from the cached TESS light curves |
| `tts/synth.py` | Kokoro-82M (ONNX, CPU) narration, one raw take per line, never overwrites a take |
| `tts/transcribe.py`, `tts/make_pairs.py` | listen-check: faster-whisper transcript of each take vs the script |
| `assemble_audio.py` | trims and places the takes, writes `vo.wav` and the frame-snapped `timeline.json` |
| `captions.py` | `.ass` / `.srt` captions from the script and timeline (ASR word times refine the splits) |
| `owviz/` | style package (palette, type scale, chips, cards, plots) |
| `scenes/act1.py`, `scenes/act2.py` | Manim CE scenes B1-B8, timed from `timeline.json` |
| `render_scenes.sh` | renders scenes (`lq` previews or `hq` 1080p30), two at a time, `nice`d |
| `finish.py` | joins scenes, levels the narration (−14 LUFS), burns captions, encodes |
| `contact_sheet.py`, `verify.py` | self-review: frames per narration line; final transcript, caption sync, silences |
| `write_script_md.py` | regenerates `docs/video/script.md` |
| `build.sh` | runs everything in order |

Outputs (git-ignored): `outputs/video/explainer_v1/` in the main checkout (or `$OW_OUT`)

| Path | What |
|---|---|
| `final/explainer_v1.mp4` | the cut to watch or share: 1080p30 H.264 + AAC 96k, captions burned in, ≤ 15 MB |
| `final/explainer_v1_master.mp4` | high-quality master (crf 18, AAC 192k), captions burned in |
| `final/explainer_v1_nocaptions.mp4` | master without captions |
| `final/report.json`, `final/verify.json`, `final/final_transcript.json` | sizes, loudness, transcript diff, checks |
| `audio/raw/` | **every original TTS take, unprocessed** (24 kHz float WAV) + `manifest.json` (text, voice, sha256); replaced takes in `raw/superseded/` and earlier line ids (b8c, b8d) kept as they were |
| `audio/vo.wav`, `audio/timeline.json` | assembled narration (24 kHz) and line/beat times |
| `audio/mix.wav` | the levelled mix the mp4s carry (48 kHz, −14 LUFS) |
| `audio/clip_transcripts*.json` | listen-check transcripts per take |
| `scenes/B1.mp4` … `B8.mp4` | silent 1080p30 renders per beat (re-edit material) |
| `captions/explainer_v1.ass`, `.srt`, `events.json` | captions |
| `contact_sheets/` | `B*_640.png` per scene, `B*_final_480.png` from the final file at phone width |
| `auditions/` | TTS voice auditions (Kokoro x4, Piper, Pocket-TTS x2) with their transcripts |
| `data/` | the extracted real-data JSON the scenes plot |

## Rebuild

```
video/explainer/build.sh                       # data tts assemble check captions scenes finish sheets verify
video/explainer/build.sh scenes finish sheets  # after a visual change
video/explainer/build.sh tts assemble check captions scenes finish sheets verify   # after a script change
```

`assemble` also regenerates `docs/video/script.md`, so the page always matches the recorded takes.

Tools (local, no accounts, nothing paid): Kokoro-82M v1.0 ONNX + voices file in `~/.cache/oddball-tts/models/`
(`tts/fetch_models.sh` downloads them anonymously; `kokoro-onnx` venv at `~/.cache/oddball-tts/.venv`); Manim CE 0.22
and faster-whisper reused read-only from `~/.cache/hytale-rl-manim` and `~/.cache/hytale-rl-whisperx` (CPU only);
ffmpeg; Space Grotesk and JetBrains Mono fonts. Heavy steps run under `nice -n 19 ionice -c3`, at most three
processes.

Rules kept: plots that claim to be real data are drawn from the real light curves at render time and carry a
`REAL TESS DATA` chip; drawings carry an `ILLUSTRATION` chip; numbers come from files with sources; the narration
never calls any signal a discovery or a new planet; every raw TTS take is kept.
