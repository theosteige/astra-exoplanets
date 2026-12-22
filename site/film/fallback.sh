#!/bin/bash
# Decoding with -xerror also checks every frame of the UHD export.
set -euo pipefail
cd "$(dirname "$0")/.."
ffmpeg -nostdin -hide_banner -loglevel error -xerror -y -i dist/TOI-2215-4K.mp4 \
  -vf "fps=30,scale=1920:1080:flags=lanczos,format=yuv420p" \
  -threads 6 -c:v libx264 -preset medium -crf 19 -profile:v high -level 4.1 -g 60 \
  -colorspace bt709 -color_primaries bt709 -color_trc bt709 -c:a copy -movflags +faststart dist/flight.mp4
ffprobe -v error -show_entries stream=width,height,nb_frames,codec_name,profile,r_frame_rate,duration,bit_rate dist/flight.mp4
