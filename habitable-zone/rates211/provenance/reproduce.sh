#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RATES_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
ROOT_DIR="$(cd "${RATES_DIR}/.." && pwd)"

if [[ -f "${ROOT_DIR}/env.sh" ]]; then
  # shellcheck disable=SC1091
  source "${ROOT_DIR}/env.sh"
fi

export PYTHONDONTWRITEBYTECODE=1
cd "${RATES_DIR}"

mkdir -p outputs provenance
python3 compute_rates.py | tee provenance/run_log.txt

python3 - <<'PY'
import hashlib, json
from pathlib import Path

root = Path(".").resolve()
entries = []
for p in sorted(root.rglob("*")):
    if p.is_file() and p.name not in ("manifest.json", "provenance_archive.tar.gz"):
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        entries.append({
            "path": p.relative_to(root).as_posix(),
            "bytes": p.stat().st_size,
            "sha256": h,
        })

manifest = {
    "workspace": "rates211",
    "file_count": len(entries),
    "total_bytes": sum(e["bytes"] for e in entries),
    "files": entries,
}
(root / "provenance" / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
print(f"\nManifest written: {manifest['file_count']} files, {manifest['total_bytes']} bytes")
PY

tar -czf provenance/provenance_archive.tar.gz \
  REPORT.md \
  compute_rates.py \
  outputs \
  provenance/references.json \
  provenance/run_metadata.json \
  provenance/run_log.txt \
  provenance/manifest.json \
  provenance/reproduce.sh

du -sh . provenance/provenance_archive.tar.gz
