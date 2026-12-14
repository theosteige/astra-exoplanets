#!/usr/bin/env python3
"""
Step 99: Verify zero bytecode, <=40 MB disk budget under ./bib187,
and generate SHA256SUMS.txt and manifest_sha256.json under ./bib187/reports.
"""
import hashlib
import json
import os
from datetime import datetime, timezone

ROOT = "bib187"
REPORTS = os.path.join(ROOT, "reports")
os.makedirs(REPORTS, exist_ok=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    files = []
    total_bytes = 0
    bytecode_found = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames.sort()
        for fn in sorted(filenames):
            fp = os.path.join(dirpath, fn)
            rel = os.path.relpath(fp, ROOT)
            if fn.endswith((".pyc", ".pyo")) or "__pycache__" in fp:
                bytecode_found.append(rel)
            if rel in ("reports/SHA256SUMS.txt", "reports/manifest_sha256.json"):
                continue
            sz = os.path.getsize(fp)
            total_bytes += sz
            files.append({
                "path": rel,
                "bytes": sz,
                "sha256": sha256_file(fp),
            })

    mb = total_bytes / (1024 * 1024)
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "root": ROOT,
        "file_count": len(files),
        "total_bytes": total_bytes,
        "total_mb": round(mb, 4),
        "within_40mb_limit": mb <= 40.0,
        "bytecode_files_found": bytecode_found,
        "files": files,
    }

    with open(os.path.join(REPORTS, "manifest_sha256.json"), "w") as f:
        json.dump(manifest, f, indent=2)

    with open(os.path.join(REPORTS, "SHA256SUMS.txt"), "w") as f:
        for entry in files:
            f.write(f"{entry['sha256']}  {entry['path']}\n")

    print(f"Manifest generated: {len(files)} files, {mb:.3f} MB (<=40 MB: {mb <= 40.0}), bytecode: {len(bytecode_found)}")


if __name__ == "__main__":
    main()
