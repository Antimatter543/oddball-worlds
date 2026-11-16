#!/usr/bin/env bash
# Render the beat scenes (silent) into OUT/scenes/B<n>.mp4, two manim processes at a time, niced.
#   video/explainer/render_scenes.sh [lq|hq] [B1 B2 ...]     (default: hq, all eight)
# lq = 854x480 at 15 fps for layout checks (OUT/work/scenes_lq/); hq = 1920x1080 at 30 fps (OUT/scenes/).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=${OW_OUT:-$HOME/Projects/oddball-worlds/outputs/video/explainer_v1}
manim=${MANIM:-$HOME/.cache/hytale-rl-manim/bin/manim}
q=${1:-hq}; shift || true
scenes=("$@"); [ ${#scenes[@]} -gt 0 ] || scenes=(B1 B2 B3 B4 B5 B6 B7 B8)
if [ "$q" = lq ]; then flags=(-ql); dest=$out/work/scenes_lq; else flags=(-r 1920,1080 --frame_rate 30); dest=$out/scenes; fi
mkdir -p "$dest" "$out/work/logs"
render() {   # one scene
  local s=$1 file
  case $s in B[1-4]) file=scenes/act1.py ;; *) file=scenes/act2.py ;; esac
  (cd "$here" && OW_OUT=$out PYTHONPATH=. nice -n 19 ionice -c3 "$manim" "${flags[@]}" --disable_caching \
      --media_dir "$out/work/manim_$q" -o "$s" "$file" "$s" > "$out/work/logs/${q}_$s.log" 2>&1) \
    && cp "$(find "$out/work/manim_$q/videos" -name "$s.mp4" -printf '%T@ %p\n' | sort -n | tail -1 | cut -d' ' -f2-)" \
          "$dest/$s.mp4" \
    && echo "$s ok" || { echo "$s FAILED (see $out/work/logs/${q}_$s.log)"; tail -3 "$out/work/logs/${q}_$s.log"; }
}
running=0
for s in "${scenes[@]}"; do
  render "$s" &
  running=$((running + 1))
  if [ $running -ge 2 ]; then wait -n; running=$((running - 1)); fi
done
wait
