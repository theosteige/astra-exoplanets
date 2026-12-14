#!/usr/bin/env python3
"""
Generate portable SHA-256 receipts, disk usage check (<60 MB), and personal-path
hygiene check for ./bib75. Writes ./bib75/reports/SHA256SUMS.txt and
./bib75/reports/manifest_sha256.json.
"""

import hashlib
import json
import os
import re
from datetime import datetime, timezone

BASE_DIR = "bib75"
REPORTS_DIR = os.path.join(BASE_DIR, "reports")
FORBIDDEN_PATH_RE = re.compile(r"(?<!org)(?:/Users/|/home/|C:\\Users\\)[A-Za-z0-9._-]+")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    os.makedirs(REPORTS_DIR, exist_ok=True)
    entries = []
    total_bytes = 0
    path_leaks = []

    skip_names = {"SHA256SUMS.txt", "manifest_sha256.json"}
    for root, dirs, files in os.walk(BASE_DIR):
        dirs.sort()
        for fn in sorted(files):
            if fn in skip_names or fn.startswith("."):
                continue
            full = os.path.join(root, fn)
            rel = full.replace(os.sep, "/")
            sz = os.path.getsize(full)
            total_bytes += sz
            digest = sha256_file(full)
            entries.append({"path": rel, "bytes": sz, "sha256": digest})
            # Check text files for accidental personal absolute path leakage
            if fn.endswith((".md", ".json", ".py", ".txt", ".csv", ".tsv")):
                with open(full, "r", encoding="utf-8", errors="replace") as f:
                    txt = f.read()
                if FORBIDDEN_PATH_RE.search(txt):
                    path_leaks.append(rel)

    sha_lines = [f"{e['sha256']}  {e['path']}" for e in entries]
    with open(os.path.join(REPORTS_DIR, "SHA256SUMS.txt"), "w") as f:
        f.write("\n".join(sha_lines) + "\n")

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "total_files": len(entries),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 4),
        "under_60mb_limit": total_bytes < 60 * 1024 * 1024,
        "personal_path_leaks": path_leaks,
        "files": entries,
    }
    with open(os.path.join(REPORTS_DIR, "manifest_sha256.json"), "w") as f:
        json.dump(manifest, f, indent=2)

    print(
        f"Manifest generated: {len(entries)} files, {manifest['total_mb']} MB "
        f"(<60MB={manifest['under_60mb_limit']}), personal_path_leaks={path_leaks}"
    )


if __name__ == "__main__":
    main()
