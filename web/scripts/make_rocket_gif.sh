#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
# Render examples/sample_rocket.stl as a turning rocket and write the loop for the top page:
#   web/public/landing/rocket.gif    GIF, 256 colours
#   web/public/landing/rocket.webp   animated WebP (the page shows this one; the GIF is its fallback)
# Needs blender and ffmpeg (with libwebp). Run it by hand from anywhere in the repository after the
# STL, the scene (rocket_scene.py) or the look changes; the outputs are committed, so the website
# build does not need it. Rendering takes a few minutes.
set -euo pipefail
cd "$(dirname "$0")/../.."

FPS=15
FRAMES=90
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

blender -b -P web/scripts/rocket_scene.py -- --stl examples/sample_rocket.stl --out "$work/frames" \
  --frames "$FRAMES" --width 1120 --height 448 --samples 96

ffmpeg -v error -y -framerate "$FPS" -i "$work/frames/frame_%03d.png" \
  -vf "palettegen=max_colors=256:stats_mode=full" "$work/palette.png"
ffmpeg -v error -y -framerate "$FPS" -i "$work/frames/frame_%03d.png" -i "$work/palette.png" \
  -lavfi "paletteuse=dither=sierra2_4a" -loop 0 web/public/landing/rocket.gif
ffmpeg -v error -y -framerate "$FPS" -i "$work/frames/frame_%03d.png" \
  -c:v libwebp_anim -lossless 0 -quality 80 -loop 0 web/public/landing/rocket.webp

ls -la web/public/landing/rocket.gif web/public/landing/rocket.webp
