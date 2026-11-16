#!/usr/bin/env bash
# Optional audition engine: Kyutai Pocket TTS (CPU, ~100M params) in its own venv with CPU-only torch.
# Only its built-in preset voices are used (no cloning). ~1 GB on disk.
set -euo pipefail
root=${ODDBALL_TTS:-$HOME/.cache/oddball-tts}
cd "$root"
[ -x pocket/bin/python ] || uv venv -q -p 3.12 pocket
nice -n 19 uv pip install -q --python pocket/bin/python --index-url https://download.pytorch.org/whl/cpu torch
nice -n 19 uv pip install -q --python pocket/bin/python pocket-tts soundfile
pocket/bin/python -c "import pocket_tts, torch; print('pocket-tts ok, torch', torch.__version__)"
du -sh pocket
