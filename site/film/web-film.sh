#!/bin/bash
# Keep the optional no-WebGL edition small enough for static asset hosts.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p qa
for p in 1 2; do
  opts=(-pass "$p" -passlogfile qa/h264 -c:v libx264 -threads 5 -preset slow -profile:v high -g 60 -pix_fmt yuv420p -b:v 1380k)
  if [ "$p" -eq 1 ];then
    opts+=(-an -f null /dev/null)
  else
    opts+=(-c:a copy -colorspace bt709 -color_primaries bt709 -color_trc bt709 -movflags +faststart dist/web-film.mp4)
  fi
  ffmpeg -nostdin -v error -xerror -y -i dist/flight.mp4 -vf scale=1280:720:flags=lanczos "${opts[@]}"
done
ffprobe -v error -show_entries format=size,duration -show_entries stream=width,height,duration,codec_name,nb_frames dist/web-film.mp4
