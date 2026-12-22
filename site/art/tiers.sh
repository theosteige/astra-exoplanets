#!/bin/sh
set -eu
# Build mip-friendly, lower memory texture sets from the high definition assets.
cd "$(dirname "$0")/.."
for tier in compact mobile; do
 mkdir -p "$tier"
 for f in assets/*.jpg;do
   base=$(basename "$f")
   if [ "$base" = density.jpg ];then cp "$f" "$tier/$base"; continue; fi
   if [ "$tier" = compact ];then
     case "$base" in
       cloud*|azure*|earth*|galaxy*) w=2048;;
       sky*|lights*|plasma*) w=1536;;
       *) w=1024;;
     esac
   else
     case "$base" in
       plasma*) w=2560;;
       specular*|normal*|moon*|saturn*) w=2048;;
       *) w=4096;;
     esac
   fi
   if [ -f "$tier/$base" ] && [ "$tier/$base" -nt "$f" ]; then continue; fi
   sips -Z "$w" -s format jpeg -s formatOptions 90 "$f" --out "$tier/$base" >/dev/null
 done
 cp assets/ring.png "$tier"
done
# Self-contained inline version. Prioritize the lights on the first globe.
mkdir -p preview
cp mobile/* preview/
cp compact/plasma.jpg compact/saturn.jpg preview/
sips -Z 3584 -s format jpeg -s formatOptions 88 assets/cloud.jpg --out preview/cloud.jpg >/dev/null
sips -Z 7680 -s format jpeg -s formatOptions 89 assets/lights.jpg --out preview/lights.jpg >/dev/null
sips -Z 1536 -s format jpeg -s formatOptions 90 assets/moon.jpg --out preview/moon.jpg >/dev/null
du -sh assets compact mobile preview
