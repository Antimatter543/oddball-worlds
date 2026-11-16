#!/usr/bin/env bash
# Anonymous downloads of the open-weights TTS models used (or auditioned) for the explainer video.
# Everything lands in ~/.cache/oddball-tts (outside the repo). Idempotent.
#   video/explainer/tts/fetch_models.sh
set -euo pipefail
root=${ODDBALL_TTS:-$HOME/.cache/oddball-tts}
mkdir -p "$root/models"
cd "$root"
if [ ! -x .venv/bin/python ]; then
  uv venv -q -p 3.12 .venv
  nice -n 19 uv pip install -q --python .venv/bin/python kokoro-onnx soundfile piper-tts
fi
kok=https://github.com/thewh1teagle/kokoro-onnx/releases/download/model-files-v1.0
for f in kokoro-v1.0.onnx voices-v1.0.bin; do
  [ -s "models/$f" ] || nice -n 19 curl -sSL --fail -o "models/$f" "$kok/$f"
done
pv=https://huggingface.co/rhasspy/piper-voices/resolve/main/en/en_US/ryan/high
for f in en_US-ryan-high.onnx en_US-ryan-high.onnx.json; do
  [ -s "models/$f" ] || nice -n 19 curl -sSL --fail -o "models/$f" "$pv/$f"
done
ls -la models
