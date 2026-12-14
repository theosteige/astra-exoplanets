#!/usr/bin/env python3
"""Create UTC + SHA-256 pre-retrieval protocol lock BEFORE requesting any new CADC images."""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    files = [
        "cfh2000/PROTOCOL.md",
        "cfh2000/data/gaia_dr4_locked_field.parquet",
        "cfh2000/data/gaia_dr4_locked_summary.json",
        "cfh2000/data/01b_caom2_detail.json",
        "cfh2000/scripts/net_guard.py",
        "image211/data/cutouts/cfht_cfh12k_R_5s_531859.fits",
    ]
    hashes = {}
    for rel in files:
        p = Path(rel)
        assert p.exists(), f"Missing file to lock: {rel}"
        hashes[rel] = {
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        }

    # Verify zero new images requested prior to lock
    log_p = Path("cfh2000/data/network_log.jsonl")
    prior_reqs = [json.loads(ln) for ln in log_p.read_text().splitlines() if ln.strip()] if log_p.exists() else []
    saved_images = [r for r in prior_reqs if r.get("saved_to") is not None]
    assert len(saved_images) == 0, f"Images were downloaded prior to protocol lock: {saved_images}"

    lock = {
        "locked_utc": datetime.now(timezone.utc).isoformat(),
        "stage": "pre_image_retrieval_lock",
        "target": {
            "epic": 211904757,
            "tic": 175264879,
            "gaia_dr4_source_id": 660995883467817472,
            "ra_j2000_deg": 130.146463,
            "dec_j2000_deg": 18.796941,
        },
        "planned_cadc_observations": [
            {"obs_id": "476857", "product_id": "476857o", "uri": "cadc:CFHT/476857o.fits", "exptime_s": 180.0, "filter": "R", "epoch_utc": "1999-02-11"},
            {"obs_id": "476869", "product_id": "476869o", "uri": "cadc:CFHT/476869o.fits", "exptime_s": 180.0, "filter": "R", "epoch_utc": "1999-02-11"},
            {"obs_id": "476881", "product_id": "476881o", "uri": "cadc:CFHT/476881o.fits", "exptime_s": 180.0, "filter": "R", "epoch_utc": "1999-02-11"},
            {"obs_id": "531859", "product_id": "531859p", "uri": "cadc:CFHT/531859p.fits.fz", "exptime_s": 5.0, "filter": "R", "epoch_utc": "2000-05-04"},
            {"obs_id": "531862", "product_id": "531862p", "uri": "cadc:CFHT/531862p.fits.fz", "exptime_s": 300.0, "filter": "R", "epoch_utc": "2000-05-04"},
            {"obs_id": "531870", "product_id": "531870p", "uri": "cadc:CFHT/531870p.fits.fz", "exptime_s": 300.0, "filter": "R", "epoch_utc": "2000-05-04"},
        ],
        "prior_network_requests_count": len(prior_reqs),
        "prior_images_downloaded_count": 0,
        "protocol_sha256": hashes["cfh2000/PROTOCOL.md"]["sha256"],
        "locked_files": hashes,
    }
    out_p = Path("cfh2000/protocol.lock.json")
    out_p.write_text(json.dumps(lock, indent=2) + "\n")
    print(f"Protocol locked at {lock['locked_utc']} -> {out_p}")
    print(f"PROTOCOL.md SHA-256 = {lock['protocol_sha256']}")


if __name__ == "__main__":
    main()
