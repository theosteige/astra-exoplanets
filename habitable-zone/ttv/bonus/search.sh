#!/bin/sh
set -e
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python_exe="${PY:-python3}"
"$python_exe" -B detect.py --start 7 --end 34 --out primary
"$python_exe" -B detect.py --start 1 --end 6 --out primary
"$python_exe" -B injections.py --folder injected
"$python_exe" -B resilient.py --start 7 --end 34 --out second
"$python_exe" -B resilient.py --start 1 --end 6 --out second
"$python_exe" -B -c "import resilient,injections;resilient.start();injections.run(injections.BASE/'injected_second')"
