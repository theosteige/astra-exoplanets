#!/usr/bin/env python3
"""Generate ./cfh2000/MANIFEST.json and ./cfh2000/SHA256SUMS.txt with relative paths only
and verify all governance & resource budgets."""

from __future__ import annotations

import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    root = Path("cfh2000")
    tmp_dir = root / "tmp"
    if tmp_dir.exists():
        shutil.rmtree(tmp_dir)

    files = sorted(
        p for p in root.rglob("*")
        if p.is_file() and p.name not in ("MANIFEST.json", "SHA256SUMS.txt")
    )
    entries = []
    sha_lines = []
    total_bytes = 0
    for p in files:
        rel = p.as_posix()
        sz = p.stat().st_size
        sh = sha256_file(p)
        total_bytes += sz
        entries.append({"path": rel, "bytes": sz, "sha256": sh})
        sha_lines.append(f"{sh}  {rel}")

    (root / "SHA256SUMS.txt").write_text("\n".join(sha_lines) + "\n")
    nb = json.loads((root / "data/net_budget.json").read_text())
    plock = json.loads((root / "protocol.lock.json").read_text())
    clock = json.loads((root / "calibration.lock.json").read_text())
    usage = shutil.disk_usage(".")

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "workspace": "./cfh2000",
        "target": {
            "epic": 211904757,
            "tic": 175264879,
            "gaia_dr4_source_id": 660995883467817472,
        },
        "locks": {
            "protocol_locked_utc": plock["locked_utc"],
            "protocol_sha256": plock["protocol_sha256"],
            "calibration_locked_utc": clock["locked_utc"],
            "calibration_sha256": clock["calibration_sha256"],
        },
        "compliance": {
            "cadc_requests_count": nb["request_count"],
            "cumulative_transfer_bytes": nb["total_bytes"],
            "cumulative_transfer_mb": round(nb["total_bytes"] / 1e6, 2),
            "transfer_limit_mb": 1200.0,
            "retained_disk_bytes": total_bytes,
            "retained_disk_mib": round(total_bytes / 1024**2, 2),
            "retained_limit_mb": 65.0,
            "free_disk_gib": round(usage.free / 1024**3, 2),
            "free_disk_min_gib": 10.5,
            "all_budgets_satisfied": bool(
                nb["total_bytes"] <= 1_200_000_000
                and total_bytes <= 65 * 1024 * 1024
                and usage.free > int(10.5 * 1024**3)
            ),
        },
        "n_files": len(entries),
        "files": entries,
    }
    (root / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest["compliance"], indent=2))
    assert manifest["compliance"]["all_budgets_satisfied"], "Budget check failed!"


if __name__ == "__main__":
    main()
