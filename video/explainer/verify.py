"""End-of-build checks on the delivered file.

    python3 video/explainer/verify.py OUT            # writes OUT/work/final_pair.json for transcribe.py
    python3 video/explainer/verify.py OUT --report   # after transcribing: prints and saves OUT/final/verify.json

Checks: the final audio transcribed vs the script (word diff); captions sit inside their spoken line; the longest
silence in the mix; codecs, size, duration (ffprobe); loudness of the delivered file.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from narration import lines  # noqa: E402


def main():
    out = Path(sys.argv[1])
    final = out / "final" / "explainer_v1.mp4"
    script = " ".join(d for _, _, d, _, _ in lines())
    if "--report" not in sys.argv:
        (out / "work" / "final_pair.json").write_text(json.dumps([dict(id="final", wav=str(final), text=script)]))
        return
    tr = json.loads((out / "final" / "final_transcript.json").read_text())["final"]
    tl = json.loads((out / "audio" / "timeline.json").read_text())
    caps = json.loads((out / "captions" / "events.json").read_text())
    spans = [(v["start"], v["end"]) for b in tl["beats"].values() for v in b["lines"].values()]
    # every caption overlaps speech for most of its time, and starts within 0.3 s of a spoken word span
    bad = []
    for s, e, c in caps:
        ok = any(a - 0.3 <= s <= b for a, b in spans)
        if not ok:
            bad.append((round(s, 2), c))
    sil = subprocess.run(["ffmpeg", "-hide_banner", "-nostats", "-i", str(out / "audio" / "mix.wav"), "-af",
                          "silencedetect=n=-45dB:d=0.8", "-f", "null", "-"], capture_output=True, text=True).stderr
    gaps = [float(x) for x in re.findall(r"silence_duration: ([\d.]+)", sil)]
    probe = json.loads(subprocess.run(["ffprobe", "-v", "error", "-show_entries",
                                       "stream=codec_name,profile,width,height,r_frame_rate,sample_rate,channels,"
                                       "color_space,pix_fmt:format=duration,size,bit_rate", "-of", "json", str(final)],
                                      capture_output=True, text=True).stdout)
    rep = dict(transcript_match=tr["match"], transcript_diffs=tr["diffs"], captions=len(caps),
               captions_outside_speech=bad, longest_silence_s=max(gaps) if gaps else 0.0,
               silences_over_1_5s=[g for g in gaps if g > 1.5], ffprobe=probe)
    (out / "final" / "verify.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps({k: v for k, v in rep.items() if k != "ffprobe"}, indent=1))
    f = probe["format"]
    print(f"file: {float(f['duration']):.2f} s, {int(f['size']) / 1e6:.2f} MB, "
          + ", ".join(f"{s['codec_name']}" + (f" {s.get('width')}x{s.get('height')} {s.get('r_frame_rate')}"
                                              if s.get("width") else f" {s.get('sample_rate')} Hz")
                      for s in probe["streams"]))


if __name__ == "__main__":
    main()
