#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
libjpg="$(brew --prefix jpeg-turbo)"
libpng="$(brew --prefix libpng)"
mkdir -p qa
clang++ -std=c++17 -O3 -fobjc-arc -framework Foundation -framework CoreGraphics -framework CoreText -framework OpenGL -I"$libjpg/include" -I"$libpng/include" -L"$libjpg/lib" -L"$libpng/lib" -ljpeg -lpng film/export.mm -o qa/frame
