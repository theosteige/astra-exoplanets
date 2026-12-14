#!/bin/sh
set -e
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
p="${PY:-python3}"
"$p" -B stress.py 10844754,1,primary 4570168,1,primary 5357887,1,primary
"$p" -B diagnostics.py 10844754 4570168 5357887
