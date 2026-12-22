#!/bin/bash
# Optional macOS material and score rebuild. Finished assets are already included.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p media assets qa
dest="${1:-assets}"
mkdir -p "$dest"
function fetch_public_material {
 local root="$1" key="$2"
 if [ ! -s "media/$key" ];then
  curl -L --fail --silent --show-error --retry 3 "$root/$key" -o "qa/$key"
  mv "qa/$key" "media/$key"
 fi
}
for name in 8k_earth_{daymap,nightmap,clouds}.jpg 8k_earth_{normal,specular}_map.tif 8k_stars_milky_way.jpg 2k_saturn.jpg 2k_saturn_ring_alpha.png; do
 fetch_public_material 'https://www.solarsystemscope.com/textures/download' "$name"
done
for name in lroc_color_16bit_srgb_4k.tif ldem_16_uint.tif;do
 fetch_public_material 'https://svs.gsfc.nasa.gov/vis/a000000/a004700/a004720' "$name"
done
cp media/8k_earth_daymap.jpg "$dest/earth.jpg"
cp media/8k_earth_nightmap.jpg "$dest/lights.jpg"
cp media/8k_earth_clouds.jpg "$dest/cloud.jpg"
cp media/8k_stars_milky_way.jpg "$dest/galaxy.jpg"
cp media/2k_saturn.jpg "$dest/saturn.jpg"
cp media/2k_saturn_ring_alpha.png "$dest/ring.png"
for name in specular normal;do
 sips -Z 4096 -s format jpeg -s formatOptions 93 "media/8k_earth_${name}_map.tif" --out "$dest/$name.jpg" >/dev/null
done
libtiff="$(brew --prefix libtiff)"
c++ -std=c++17 -O3 art/moon.cpp -I"$libtiff/include" -L"$libtiff/lib" -ltiff -o qa/moon
qa/moon | cjpeg -sample 1x1 -quality 94 -optimize -outfile "$dest/moon.jpg"
c++ -std=c++17 -O3 -ffast-math art/forge.cpp -o qa/forge
qa/forge clouds 8192 | cjpeg -quality 92 -optimize -outfile "$dest/azure.jpg"
qa/forge plasma 4096 | cjpeg -quality 92 -optimize -outfile "$dest/plasma.jpg"
qa/forge sky 7168 | cjpeg -quality 93 -optimize -outfile "$dest/sky.jpg"
qa/forge volume 2048 | cjpeg -sample 1x1 -quality 96 -optimize -outfile "$dest/density.jpg"
c++ -std=c++17 -O3 -ffast-math art/score.cpp -o qa/score
qa/score | ffmpeg -nostdin -hide_banner -loglevel error -y -f f32le -ar 48000 -ac 2 -i - -c:a aac -b:a 176k -metadata title='First Light' -movflags +faststart "$dest/first-light.m4a"
if [ "$dest" = assets ];then
 sh art/tiers.sh
 bash film/posters.sh
fi

