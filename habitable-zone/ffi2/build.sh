#!/bin/sh
set -eu
"${CXX:-c++}" -std=c++17 -O3 -fPIC -shared matched.cpp profile_kernel.cpp phase_grid.cpp -o matched.so
