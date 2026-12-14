#!/usr/bin/env python3
"""
99_generate_manifest.py
Generate a compact SHA-256 checksum manifest and <200MB budget audit summary
for all scripts, catalog query outputs, and reports inside ./bib211.
No private absolute paths or secrets are recorded.
"""

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_JSON = ROOT / "reports" / "manifest_sha256.json"
MANIFEST_TXT = ROOT / "reports" / "SHA256SUMS.txt"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    (ROOT / "reports").mkdir(parents=True, exist_ok=True)
    entries = []
    total_bytes = 0
    for sub in ["scripts", "data", "reports"]:
        d = ROOT / sub
        if not d.exists():
            continue
        for p in sorted(d.rglob("*")):
            if not p.is_file():
                continue
            if p.name in ("manifest_sha256.json", "SHA256SUMS.txt"):
                continue
            sz = p.stat().st_size
            total_bytes += sz
            rel = str(p.relative_to(ROOT))
            digest = sha256_file(p)
            entries.append({
                "path": rel,
                "size_bytes": sz,
                "sha256": digest,
            })

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "total_files": len(entries),
        "total_bytes": total_bytes,
        "total_megabytes": round(total_bytes / (1024 * 1024), 3),
        "under_200_mb_limit": total_bytes < 200 * 1024 * 1024,
        "files": entries,
    }
    MANIFEST_JSON.write_text(json.dumps(manifest, indent=2) + "\n")
    MANIFEST_TXT.write_text(
        "\n".join(f"{e['sha256']}  {e['path']}" for e in entries) + "\n"
    )
    print(f"Manifest written: {len(entries)} files, {manifest['total_megabytes']} MB (under 200MB: {manifest['under_200_mb_limit']})")


if __name__ == "__main__":
    main()
