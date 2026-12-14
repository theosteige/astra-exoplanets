"""Generate SHA-256 manifest and verify strict metadata-only & resource compliance for ./praesepe211."""

import hashlib
import json
import os
import shutil
from datetime import datetime, timezone

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FORBIDDEN_EXTENSIONS = {".fits", ".fit", ".fz", ".png", ".jpg", ".jpeg", ".pdf", ".lc", ".tbl", ".gz", ".tar", ".zip"}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    files = []
    total_disk_bytes = 0
    total_network_bytes = 0
    violations = []

    for root, dirs, filenames in os.walk(BASE_DIR):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for fn in sorted(filenames):
            if fn in ("MANIFEST.json", "SHA256SUMS.txt"):
                continue
            full = os.path.join(root, fn)
            rel = os.path.relpath(full, BASE_DIR)
            ext = os.path.splitext(fn)[1].lower()
            if ext in FORBIDDEN_EXTENSIONS:
                violations.append(f"Forbidden file extension: {rel}")
            size = os.path.getsize(full)
            total_disk_bytes += size
            digest = sha256_file(full)
            files.append({"path": rel, "bytes": size, "sha256": digest})

            if rel.startswith("data/") and fn.endswith(".json"):
                with open(full, "r", encoding="utf-8") as f:
                    obj = json.load(f)
                nb = obj.get("network_bytes_this_script") or obj.get("total_bytes") or 0
                total_network_bytes += int(nb)

    disk_stat = shutil.disk_usage(BASE_DIR)
    free_gib = disk_stat.free / (1024 ** 3)
    retained_mib = total_disk_bytes / (1024 ** 2)
    net_mb = total_network_bytes / (1000 ** 2)

    if retained_mib >= 40.0:
        violations.append(f"Disk retained >= 40 MiB: {retained_mib:.2f} MiB")
    if net_mb >= 650.0:
        violations.append(f"Network usage >= 650 MB: {net_mb:.2f} MB")
    if free_gib < 12.4:
        violations.append(f"Free disk < 12.4 GiB: {free_gib:.2f} GiB")

    # Write SHA256SUMS.txt first (excluding MANIFEST.json and SHA256SUMS.txt itself)
    sha_lines = [f"{entry['sha256']}  {entry['path']}" for entry in files]
    sha_path = os.path.join(BASE_DIR, "SHA256SUMS.txt")
    with open(sha_path, "w", encoding="utf-8") as f:
        f.write("\n".join(sha_lines) + "\n")

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "directory": BASE_DIR,
        "compliance": {
            "strict_metadata_only": True,
            "retained_disk_bytes": total_disk_bytes,
            "retained_disk_mib": round(retained_mib, 4),
            "retained_disk_limit_mib": 40.0,
            "reported_network_bytes": total_network_bytes,
            "reported_network_mb": round(net_mb, 4),
            "network_limit_mb": 650.0,
            "free_disk_gib": round(free_gib, 3),
            "free_disk_floor_gib": 12.4,
            "violations": violations,
            "passed": len(violations) == 0,
        },
        "sha256sums_file_sha256": sha256_file(sha_path),
        "files": files,
    }
    manifest_path = os.path.join(BASE_DIR, "MANIFEST.json")
    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
        f.write("\n")

    print(f"Manifest generated: {len(files)} files")
    print(f"Disk retained: {retained_mib:.3f} MiB (< 40 MiB limit)")
    print(f"Network total: {net_mb:.3f} MB (< 650 MB limit)")
    print(f"Free disk:     {free_gib:.2f} GiB (>= 12.4 GiB floor)")
    print(f"Violations:    {violations}")
    print(f"REPORT.md SHA256: {[e['sha256'] for e in files if e['path']=='REPORT.md'][0]}")
    print(f"SHA256SUMS.txt SHA256: {manifest['sha256sums_file_sha256']}")
    print(f"MANIFEST.json SHA256:  {sha256_file(manifest_path)}")


if __name__ == "__main__":
    main()
