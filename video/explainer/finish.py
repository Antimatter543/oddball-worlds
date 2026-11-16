"""Finishing: join the silent scene renders, mix and level the narration, burn in the captions, encode.

    python3 video/explainer/finish.py OUT_DIR [--target-mb 14.5]

In:  OUT/scenes/B1..B8.mp4 (silent, 1920x1080 30 fps), OUT/audio/vo.wav, OUT/captions/explainer_v1.ass
Out: OUT/audio/mix.wav            narration at -14 LUFS integrated, <= -2.5 dBTP before AAC (AAC adds up to ~0.5 dB), 48 kHz
     OUT/final/explainer_v1_master.mp4   H.264 high crf 18, AAC 192k, BT.709 tags, captions burned in
     OUT/final/explainer_v1.mp4          two-pass H.264 sized for --target-mb (embeds on a private page)
     OUT/final/explainer_v1_nocaptions.mp4  master without captions (for re-editing / other caption styles)
     OUT/final/report.json        durations, sizes, loudness of the encoded files
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
from pathlib import Path

NICE = ["nice", "-n", "19", "ionice", "-c3"]
FONTS = Path("/usr/share/fonts/truetype/space-grotesk")   # libass also falls back to fontconfig
TAGS = ["-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "bt709", "-color_range", "tv"]


def run(cmd, **kw):
    return subprocess.run(NICE + cmd, check=True, capture_output=True, text=True, **kw)


def dur(p: Path) -> float:
    r = subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", str(p)],
                       capture_output=True, text=True, check=True)
    return float(r.stdout.strip())


def loudness(p: Path) -> dict:
    """EBU R128 integrated loudness and true peak of a file's audio (ffmpeg ebur128, peak=true)."""
    r = subprocess.run(["ffmpeg", "-hide_banner", "-nostats", "-i", str(p), "-map", "0:a:0", "-af",
                        "ebur128=peak=true", "-f", "null", "-"], capture_output=True, text=True)
    tail = r.stderr[r.stderr.rfind("Summary:"):]
    i = float(re.search(r"I:\s+(-?[\d.]+) LUFS", tail).group(1))
    tp = float(re.search(r"Peak:\s+(-?[\d.]+) dBFS", tail).group(1))
    lra = float(re.search(r"LRA:\s+(-?[\d.]+) LU", tail).group(1))
    return dict(I=i, TP=tp, LRA=lra)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--target-mb", type=float, default=14.5)
    a = ap.parse_args()
    out = Path(a.out)
    work, fin = out / "work", out / "final"
    work.mkdir(exist_ok=True)
    fin.mkdir(exist_ok=True)
    tl = json.loads((out / "audio" / "timeline.json").read_text())
    total = tl["total"]

    # 1. picture: concatenate the beat scenes (each is exactly its beat long)
    lst = work / "scenes.txt"
    lst.write_text("".join(f"file '{out / 'scenes' / f'B{k}.mp4'}'\n" for k in range(1, 9)))
    silent = work / "picture.mp4"
    run(["ffmpeg", "-v", "error", "-y", "-f", "concat", "-safe", "0", "-i", str(lst), "-c", "copy", str(silent)])
    vdur = dur(silent)
    print(f"picture {vdur:.3f} s vs timeline {total:.3f} s (diff {vdur - total:+.3f})")

    # 2. sound: narration -> 48 kHz, padded to the picture, levelled to -14 LUFS / -1.5 dBTP
    pre = work / "vo48.wav"
    run(["ffmpeg", "-v", "error", "-y", "-i", str(out / "audio" / "vo.wav"), "-af",
         f"aresample=48000:resampler=soxr,apad=whole_dur={vdur:.3f}", "-ac", "2", "-c:a", "pcm_f32le", str(pre)])
    m = loudness(pre)
    gain = -14.0 - m["I"]
    mix = out / "audio" / "mix.wav"
    # static gain, then a peak limiter if the gain would push peaks over -2.5 dBTP (headroom for AAC overshoot)
    af = f"volume={gain:.2f}dB"
    if m["TP"] + gain > -2.5:
        af += ",alimiter=limit=0.70:attack=2:release=50:level=false,aresample=48000"
    run(["ffmpeg", "-v", "error", "-y", "-i", str(pre), "-af", af, "-c:a", "pcm_s24le", "-ar", "48000", str(mix)])
    mm = loudness(mix)
    print(f"narration {m['I']:.1f} LUFS / {m['TP']:.1f} dBTP -> mix {mm['I']:.1f} LUFS / {mm['TP']:.1f} dBTP")

    # 3. master (captions burned in), and a caption-free master
    ass = out / "captions" / "explainer_v1.ass"
    vf = f"subtitles={ass}:fontsdir={FONTS},format=yuv420p"
    master = fin / "explainer_v1_master.mp4"
    common_a = ["-c:a", "aac", "-ar", "48000", "-movflags", "+faststart"]
    run(["ffmpeg", "-v", "error", "-y", "-i", str(silent), "-i", str(mix), "-map", "0:v", "-map", "1:a",
         "-vf", vf, "-c:v", "libx264", "-preset", "slow", "-crf", "18", "-profile:v", "high", "-g", "60", "-bf", "2",
         *TAGS, *common_a, "-b:a", "192k", "-shortest", str(master)])
    nocap = fin / "explainer_v1_nocaptions.mp4"
    run(["ffmpeg", "-v", "error", "-y", "-i", str(silent), "-i", str(mix), "-map", "0:v", "-map", "1:a",
         "-vf", "format=yuv420p", "-c:v", "libx264", "-preset", "slow", "-crf", "18", "-profile:v", "high",
         "-g", "60", "-bf", "2", *TAGS, *common_a, "-b:a", "192k", "-shortest", str(nocap)])

    # 4. small file: two-pass to the size budget; audio straight from mix.wav (AAC-from-AAC overshoots the true peak)
    small = fin / "explainer_v1.mp4"
    a_kbps = 96
    v_kbps = int(a.target_mb * 8 * 1000 * 1000 / vdur / 1000 - a_kbps - 8)   # 8 kbps container slack
    passlog = work / "x264pass"
    base = ["ffmpeg", "-v", "error", "-y", "-i", str(master), "-map", "0:v", "-c:v", "libx264", "-preset", "slower",
            "-tune", "animation", "-b:v", f"{v_kbps}k", "-maxrate", f"{2 * v_kbps}k", "-bufsize", f"{4 * v_kbps}k",
            "-profile:v", "high", "-g", "150", "-bf", "3", *TAGS, "-passlogfile", str(passlog)]
    run(base + ["-pass", "1", "-an", "-f", "mp4", "/dev/null"])
    run(["ffmpeg", "-v", "error", "-y", "-i", str(master), "-i", str(mix), "-map", "0:v", "-map", "1:a", "-c:v", "libx264",
         "-preset", "slower", "-tune", "animation", "-b:v", f"{v_kbps}k", "-maxrate", f"{2 * v_kbps}k",
         "-bufsize", f"{4 * v_kbps}k", "-profile:v", "high", "-g", "150", "-bf", "3", *TAGS,
         "-passlogfile", str(passlog), "-pass", "2", "-c:a", "aac", "-b:a", f"{a_kbps}k", "-ar", "48000",
         "-movflags", "+faststart", str(small)])

    rep = dict(timeline_s=total, picture_s=vdur, video_kbps_target=v_kbps)
    for p in (master, nocap, small):
        rep[p.name] = dict(seconds=round(dur(p), 3), mb=round(p.stat().st_size / 1e6, 2), **loudness(p))
    rep["mix.wav"] = mm
    (fin / "report.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1))


if __name__ == "__main__":
    main()
