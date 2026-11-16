"""Contact sheets for self-review: one frame per narration line, taken just before the line ends (when its picture
should be complete), labelled with the line id and time, tiled 3 across.

    ~/.cache/hytale-rl-manim/bin/python video/explainer/contact_sheet.py OUT_DIR SCENES_DIR SHEETS_DIR [--width 640]
    [--video FINAL.mp4]   # sheet of the final cut instead (absolute line times), e.g. at --width 480 for the phone check
"""
from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


def grab(video: Path, t: float, w: int, out: Path):
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-ss", f"{max(0, t):.3f}", "-i", str(video), "-frames:v", "1",
                    "-vf", f"scale={w}:-2", str(out)], check=True)


def tile(frames, labels, out: Path, cols=3):
    ims = [Image.open(f) for f in frames]
    w, h = ims[0].size
    pad, lab_h = 6, 24
    rows = (len(ims) + cols - 1) // cols
    sheet = Image.new("RGB", (cols * (w + pad) + pad, rows * (h + lab_h + pad) + pad), (60, 60, 60))
    d = ImageDraw.Draw(sheet)
    try:
        font = ImageFont.truetype("DejaVuSans.ttf", 16)
    except OSError:
        font = ImageFont.load_default()
    for i, (im, lab) in enumerate(zip(ims, labels)):
        x, y = pad + (i % cols) * (w + pad), pad + (i // cols) * (h + lab_h + pad)
        d.text((x + 4, y + 3), lab, fill=(255, 255, 255), font=font)
        sheet.paste(im, (x, y + lab_h))
    sheet.save(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("scenes")
    ap.add_argument("sheets")
    ap.add_argument("--width", type=int, default=640)
    ap.add_argument("--video", default=None)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    tl = json.loads((Path(a.out) / "audio" / "timeline.json").read_text())
    Path(a.sheets).mkdir(parents=True, exist_ok=True)
    only = set(filter(None, a.only.split(",")))
    with tempfile.TemporaryDirectory() as tmp:
        for bid, b in tl["beats"].items():
            sc = f"B{bid[1:]}"
            if only and sc not in only:
                continue
            frames, labels = [], []
            for lid, ln in b["lines"].items():
                t = ln["end"] - 0.1
                t_local = t if a.video else t - b["start"]
                f = Path(tmp) / f"{lid}.png"
                grab(Path(a.video) if a.video else Path(a.scenes) / f"{sc}.mp4", t_local, a.width, f)
                frames.append(f)
                labels.append(f"{lid} @ {t:.1f}s: {ln['text'][:58]}")
            name = f"{sc}{'_final' if a.video else ''}_{a.width}.png"
            tile(frames, labels, Path(a.sheets) / name)
            print(Path(a.sheets) / name)


if __name__ == "__main__":
    main()
