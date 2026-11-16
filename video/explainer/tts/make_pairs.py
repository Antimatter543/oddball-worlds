"""Write the transcribe.py input for the narration clips: [{"id", "wav", "text" (display text)}].

    python3 video/explainer/tts/make_pairs.py AUDIO_DIR/raw OUT.json
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from narration import lines  # noqa: E402

raw = Path(sys.argv[1])
only = set(sys.argv[3].split(",")) if len(sys.argv) > 3 else None   # optional: a comma list of line ids
Path(sys.argv[2]).write_text(json.dumps(
    [dict(id=lid, wav=str(raw / f"{lid}.wav"), text=d) for _, lid, d, _, _ in lines() if not only or lid in only],
    indent=1))
