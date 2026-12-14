#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
: "${PY:=python3}"
"$PY" - <<'PY'
from pathlib import Path
import hashlib
for row in Path('SHA256SUMS').read_text().splitlines():
    h,p=row.split('  ',1)
    if hashlib.sha256(Path(p).read_bytes()).hexdigest()!=h:raise ValueError('changed file '+p)
print('Verified packaged digests')
PY
if test -e tables/COMPLETE; then
  "$PY" release_audit.py
  "$PY" public_audit.py
  "$PY" advanced_proof.py
fi
sh build.sh
sh phase_test.sh
"$PY" replay_discovery.py "$@"
"$PY" replay.py --online "$@"
