#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
# Render examples/sample_rocket.stl as a turning rocket in a made-up airflow (rocket_flow.py) and write the loop
# for the top page:
#   web/public/landing/rocket.mp4          H.264, the page plays it (muted, looping)
#   web/public/landing/rocket.webm         VP9, the same loop for browsers that prefer it
#   web/public/landing/rocket-poster.webp  first frame, shown until the video plays
# ROCKET_GIF=FILE also writes a GIF (800 px, 12 fps, 128 colours; about 5 MB) for use outside the site.
# Needs blender and ffmpeg (libx264, libvpx-vp9, libwebp). Run it by hand from anywhere in the repository after
# the STL, the scene (rocket_scene.py, rocket_flow.py) or the look changes; the outputs are committed, so the
# website build does not need it. Rendering takes about ten minutes.
#   ROCKET_WORK=DIR    keep the rendered frames in DIR (default: a temporary directory, deleted at the end)
#   ROCKET_REUSE=1     with ROCKET_WORK: skip the rendering and encode the frames already in DIR
set -euo pipefail
cd "$(dirname "$0")/../.."

FPS=15
FRAMES=90
if [ -n "${ROCKET_WORK:-}" ]; then
  work=$ROCKET_WORK
  mkdir -p "$work"
else
  work=$(mktemp -d)
  trap 'rm -rf "$work"' EXIT
fi
out=web/public/landing

if [ -z "${ROCKET_REUSE:-}" ]; then
  blender -b -P web/scripts/rocket_scene.py -- --stl examples/sample_rocket.stl --out "$work/frames" \
    --frames "$FRAMES" --width 1120 --height 448 --samples 96
fi

in=(-framerate "$FPS" -i "$work/frames/frame_%03d.png")
ffmpeg -v error -y "${in[@]}" -c:v libx264 -preset slow -crf 26 -pix_fmt yuv420p -movflags +faststart -an "$out/rocket.mp4"
ffmpeg -v error -y "${in[@]}" -c:v libvpx-vp9 -crf 36 -b:v 0 -row-mt 1 -pix_fmt yuv420p -an "$out/rocket.webm"
ffmpeg -v error -y -i "$work/frames/frame_000.png" -c:v libwebp -quality 80 "$out/rocket-poster.webp"

if [ -n "${ROCKET_GIF:-}" ]; then
  vf="scale=800:-1:flags=lanczos,fps=12"
  ffmpeg -v error -y "${in[@]}" -vf "$vf,palettegen=max_colors=128:stats_mode=full" "$work/palette.png"
  ffmpeg -v error -y "${in[@]}" -i "$work/palette.png" -lavfi "$vf [x]; [x][1:v] paletteuse=dither=bayer:bayer_scale=4" -loop 0 "$ROCKET_GIF"
  ls -la "$ROCKET_GIF"
fi

ls -la "$out"/rocket.mp4 "$out"/rocket.webm "$out"/rocket-poster.webp
