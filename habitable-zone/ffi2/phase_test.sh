#!/bin/sh
set -eu
# Identical to the quick discovery grid except the noise fallback and exact MAD
# factor agree with the scalar implementation for short or gapped segments.
sed -e 's/double sc=std::max(sig,.8\*1.4826022\*median(outside));/double sc=outside.size()<4 ? sig : std::max(sig,.8*1.482602218505602*median(outside));/' phase_grid.cpp | "${CXX:-c++}" -x c++ -std=c++17 -fPIC -shared -O3 - -o test_grid.so
