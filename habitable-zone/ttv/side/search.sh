#!/bin/sh
set -e
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
p="${PY:-python3}"
"$p" -B detect.py --start 2 --end 12 --out primary
"$p" -B detect.py --start 1 --end 1 --out primary
"$p" -B evidence.py --source primary --out primary.csv.gz
"$p" -B assess.py primary >primary.dual.log
"$p" -B collisions.py primary
"$p" -B injections.py --folder injected
"$p" -B common.py
"$p" -B -c "import common,evidence;common.activate(common.BASE/'cross');evidence.run_all(common.BASE/'cross/profiles',common.BASE/'cross.csv.gz',1,12)"
"$p" -B assess.py cross >cross.dual.log
"$p" -B collisions.py cross/profiles
