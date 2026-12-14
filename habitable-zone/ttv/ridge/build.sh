#!/bin/sh
set -eu
cd "$(dirname "$0")"
"${CXX:-c++}" -std=c++17 -O3 -ffp-contract=off -fPIC -shared matched.cpp profile_kernel.cpp phase_grid.cpp dense.cpp -o dense.so
