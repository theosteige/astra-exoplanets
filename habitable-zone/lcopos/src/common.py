"""Shared utilities for the independent LCO Sinistro positive control.

Strictly portable: uses only relative paths under ./lcopos/ and never persists
signed URLs, tokens, or absolute filesystem paths.
"""
import datetime as dt
import hashlib
import json
import resource
import sys
from pathlib import Path

ROOT = Path("lcopos")
PROTO = ROOT / "protocol"
DATA = ROOT / "data"
RECEIPTS = ROOT / "receipts"
RESULTS = ROOT / "results"
SRC = ROOT / "src"

LCO_FRAMES_URL = "https://archive-api.lco.global/frames/"
GAVO_TAP_URL = "https://dc.g-vo.org/tap/sync"
ALLOWED_S3_HOSTS = (
    "archive-lco-global.s3.us-west-2.amazonaws.com",
    "archive-lco-global.s3.amazonaws.com",
)

EPIC_RA = 130.34391
EPIC_DEC = 18.93380
PACE_SEC = 1.68  # <= 0.595 req/s (strictly below 0.65 req/s)


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def emit_json(obj) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True) + "\n").encode("utf-8")


def write_immutable(path: Path, data: bytes, overwrite: bool = False) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and not overwrite:
        raise FileExistsError(f"Refusing to overwrite immutable artifact: {path.as_posix()}")
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)
    return sha256_bytes(data)


def peak_rss_mb() -> float:
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports bytes, Linux reports KiB
    if sys.platform == "darwin":
        return r / (1024.0 * 1024.0)
    return r / 1024.0


def stamp_digest(arrays: dict) -> str:
    h = hashlib.sha256()
    for k in ("sid", "xy", "data", "bpm"):
        v = arrays[k]
        h.update(k.encode("ascii"))
        h.update(v.tobytes() if hasattr(v, "tobytes") else bytes(v))
    return h.hexdigest()
