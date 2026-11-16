#!/usr/bin/env bash
# Rebuild the explainer video end to end (docs/video/README.md). Every step is idempotent; name steps to run a subset:
#   video/explainer/build.sh                      # all steps
#   video/explainer/build.sh scenes finish sheets # just re-render and re-encode
# Steps: data tts assemble check captions scenes finish sheets verify
# Output: $OW_OUT (default ~/Projects/oddball-worlds/outputs/video/explainer_v1, git-ignored).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
export OW_OUT=${OW_OUT:-$HOME/Projects/oddball-worlds/outputs/video/explainer_v1}
out=$OW_OUT
main_py=$HOME/Projects/oddball-worlds/.venv/bin/python          # repo env (wotan, numpy) for the data step
tts_py=$HOME/.cache/oddball-tts/.venv/bin/python                # kokoro-onnx + soundfile
asr_py=$HOME/.cache/hytale-rl-whisperx/bin/python               # faster-whisper (CPU int8), read-only use
mani_py=$HOME/.cache/hytale-rl-manim/bin/python                 # manim CE 0.22 + Pillow, read-only use
steps=("$@"); [ ${#steps[@]} -gt 0 ] || steps=(data tts assemble check captions scenes finish sheets verify)
mkdir -p "$out"/{data,audio,captions,scenes,final,contact_sheets,auditions,work}
cd "$repo"
for s in "${steps[@]}"; do
  echo "== $s"
  case $s in
    data)     nice -n 19 "$main_py" -I video/explainer/data/extract.py "$out/data" > "$out/work/extract.log" ;;
    tts)      bash video/explainer/tts/fetch_models.sh > /dev/null
              OMP_NUM_THREADS=3 nice -n 19 ionice -c3 "$tts_py" video/explainer/tts/synth.py "$out/audio" ;;
    assemble) "$tts_py" video/explainer/assemble_audio.py "$out"
              python3 video/explainer/write_script_md.py "$out" ;;
    check)    python3 video/explainer/tts/make_pairs.py "$out/audio/raw" "$out/audio/pairs.json"
              CUDA_VISIBLE_DEVICES="" nice -n 19 "$asr_py" video/explainer/tts/transcribe.py \
                --pairs "$out/audio/pairs.json" --out "$out/audio/clip_transcripts.json" 2>/dev/null \
                | tee "$out/audio/clip_transcripts.log" | grep -v "match 1.000" || true ;;
    captions) python3 video/explainer/captions.py "$out" ;;
    scenes)   bash video/explainer/render_scenes.sh hq ;;
    finish)   python3 video/explainer/finish.py "$out" ;;
    sheets)   "$mani_py" video/explainer/contact_sheet.py "$out" "$out/scenes" "$out/contact_sheets" --width 640
              "$mani_py" video/explainer/contact_sheet.py "$out" "$out/scenes" "$out/contact_sheets" --width 480 \
                --video "$out/final/explainer_v1.mp4" ;;
    verify)   python3 video/explainer/verify.py "$out" > /dev/null
              CUDA_VISIBLE_DEVICES="" nice -n 19 "$asr_py" video/explainer/tts/transcribe.py \
                --pairs "$out/work/final_pair.json" --out "$out/final/final_transcript.json" 2>/dev/null
              python3 video/explainer/verify.py "$out" --report ;;
    *) echo "unknown step $s"; exit 2 ;;
  esac
done
