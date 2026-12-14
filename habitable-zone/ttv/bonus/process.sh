#!/bin/sh
set -e
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
p="${PY:-python3}"
for scan in primary second;do
 "$p" -B evidence.py --source "$scan" --out "$scan.csv.gz"
 "$p" -B assess.py "$scan" >"$scan.dual.log"
 "$p" -B collisions.py "$scan"
done
"$p" -B common.py
"$p" -B -c "import common,evidence;common.activate(common.BASE/'cross');evidence.run_all(common.BASE/'cross/profiles',common.BASE/'cross.csv.gz',1,34)"
"$p" -B assess.py cross >cross.dual.log
"$p" -B collisions.py cross/profiles
