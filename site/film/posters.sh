#!/bin/bash
# Make the two loading stills by rendering frame zero through the real camera.
set -euo pipefail
cd "$(dirname "$0")/.."
test -x qa/frame || sh film/compile.sh
mkdir -p web/posters
for dim in "1600 900 wide" "768 1536 tall";do
  read -r w h n <<< "$dim"
  node film/frames.mjs 60 0 1 "$(awk -v w="$w" -v h="$h" 'BEGIN{print w/h}')" >qa/poster.jsonl
  qa/frame "$w" "$h" <qa/poster.jsonl | ffmpeg -hide_banner -loglevel error -y -f rawvideo -s "${w}x${h}" -pix_fmt rgba -i - -vf vflip -frames:v 1 -q:v 5 "web/posters/$n.jpg"
done
