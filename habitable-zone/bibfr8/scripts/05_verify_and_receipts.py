#!/usr/bin/env python3
"""
Step 5: Verify bibfr8 compliance (no absolute machine paths, no leaked timing/RV fields,
size < 20 MB, free disk >= 12 GiB) and write SHA-256 hash receipts.
"""

import hashlib
import json
import os
import re
import shutil

FORBIDDEN_PATH_RE = re.compile(r"(/Users/|/home/|/private/var/|C:\\\\)")
FORBIDDEN_KEY_RE = re.compile(r'"(?:TimeG|DurG|TimeBP|DurBP|TimeRP|DurRP|PhaseGauss\d|PhaseE\d|Uvel50|Vvel50|Wvel50|BJD0|HJD0|TimeRef|Epoch)"\s*:')


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    files = []
    for root, dirs, fnames in os.walk("."):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for fn in sorted(fnames):
            if fn in ("sha256sums.txt", "receipts.json") and root in (".", "./reports"):
                continue
            rel = os.path.normpath(os.path.join(root, fn))
            files.append(rel)
    files.sort()

    total_bytes = 0
    path_leaks = []
    field_leaks = []
    entries = []

    for rel in files:
        sz = os.path.getsize(rel)
        total_bytes += sz
        digest = sha256_file(rel)
        entries.append({"path": rel, "bytes": sz, "sha256": digest})
        with open(rel, "r", encoding="utf-8", errors="ignore") as f:
            txt = f.read()
        if rel != os.path.normpath("scripts/05_verify_and_receipts.py"):
            if FORBIDDEN_PATH_RE.search(txt):
                path_leaks.append(rel)
            if FORBIDDEN_KEY_RE.search(txt):
                field_leaks.append(rel)

    usage = shutil.disk_usage(".")
    free_gib = usage.free / (1024 ** 3)
    total_mb = total_bytes / (1024 ** 2)

    receipts = {
        "file_count": len(entries),
        "total_bytes": total_bytes,
        "total_mb": round(total_mb, 4),
        "size_under_20mb": total_mb < 20.0,
        "free_disk_gib": round(free_gib, 3),
        "free_disk_ge_12gib": free_gib >= 12.0,
        "absolute_path_leaks": path_leaks,
        "forbidden_field_leaks": field_leaks,
        "files": entries,
    }

    with open("reports/receipts.json", "w", encoding="utf-8") as f:
        json.dump(receipts, f, indent=2)

    # Also include reports/receipts.json in sha256sums.txt
    all_entries = list(entries) + [{
        "path": "reports/receipts.json",
        "bytes": os.path.getsize("reports/receipts.json"),
        "sha256": sha256_file("reports/receipts.json"),
    }]
    all_entries.sort(key=lambda x: x["path"])

    with open("sha256sums.txt", "w", encoding="utf-8") as f:
        for e in all_entries:
            f.write(f"{e['sha256']}  {e['path']}\n")

    print(f"Verified {len(all_entries)} files, total={total_mb:.3f} MB (<20 MB: {total_mb < 20.0}), "
          f"free={free_gib:.2f} GiB (>=12 GiB: {free_gib >= 12.0})")
    print(f"Absolute path leaks: {path_leaks}")
    print(f"Forbidden field leaks: {field_leaks}")
    if path_leaks or field_leaks or total_mb >= 20.0 or free_gib < 12.0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
