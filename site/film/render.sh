#!/bin/bash
# 120 seconds, 60 fps, UHD HEVC Main 10. A stream avoids a 239 GB scratch file.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p qa dist
out="${1:-dist/TOI-2215-4K.mp4}"
sh film/compile.sh
node film/frames.mjs 60 0 7200 >qa/film.jsonl
test "$(wc -l <qa/film.jsonl)" -eq 7200
qa/frame 3840 2160 captions <qa/film.jsonl | ffmpeg -hide_banner -loglevel error -y \
  -f rawvideo -framerate 60 -pix_fmt rgba -s 3840x2160 -i - -i assets/first-light.m4a \
  -vf "vflip,scale=out_color_matrix=bt709:out_range=tv,format=yuv420p10le,fade=in:0:68,fade=out:7060:140,format=p010le" \
  -c:v hevc_videotoolbox -tag:v hvc1 -profile:v main10 -q:v 69 -g 120 \
  -colorspace bt709 -color_primaries bt709 -color_trc bt709 -c:a copy -movflags +faststart \
  -metadata title="231 Light-years · Earth to TOI-2215" \
  -metadata description="Artist’s impression of a possible planet orbiting TOI-2215. Travel, sizes and timing are illustrative. TESS brightness samples are shown in the transit view." \
  -metadata comment="Earth, Saturn, rings and star map adapted from Solar System Scope (https://www.solarsystemscope.com/textures/) under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Lunar relief adapted from NASA SVS / Ernie Wright, CGI Moon Kit. Original score, First Light." \
  -metadata artist="Astra · TOI-2215" "$out"
ffprobe -v error -show_entries stream=width,height,codec_name,profile,r_frame_rate,nb_frames,duration,bit_rate "$out"
