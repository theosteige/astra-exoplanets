#!/usr/bin/env python3
"""Download ExoFOP UKIRT WFCAM K-band FITS and PNG for EPIC 211904757 / TIC 175264879."""
import hashlib
import json
from pathlib import Path
import requests

DATA_DIR = Path("data/exofop_ukirt")
DATA_DIR.mkdir(parents=True, exist_ok=True)

FILES = [
    ("695699", "211904757I-kc20160122.fits"),
    ("696797", "211904757I-kc20160122.png"),
]

meta = {}
for fid, fname in FILES:
    url = f"https://exofop.ipac.caltech.edu/tess/get_file.php?id={fid}"
    out = DATA_DIR / fname
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    out.write_bytes(r.content)
    sha = hashlib.sha256(r.content).hexdigest()
    meta[fname] = {
        "fid": fid,
        "url": url,
        "status_code": r.status_code,
        "content_type": r.headers.get("Content-Type"),
        "content_disposition": r.headers.get("Content-Disposition"),
        "bytes": len(r.content),
        "sha256": sha,
    }
    print(f"Downloaded {fname}: {len(r.content)} bytes, sha256={sha[:16]}...")

(DATA_DIR / "download_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
