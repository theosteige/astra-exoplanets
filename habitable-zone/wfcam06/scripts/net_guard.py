"""Shared network, rate-limit, policy, and pre-lock guard for ./wfcam06.

Enforces:
- Hard blocklist: arxiv.org, openalex.org, ESA Gaia TAP (esac.esa.int), MAST, ExoFOP.
- Rate limit: <= 1.0 requests/second (strictly <= 1.2 req/s policy ceiling).
- Cumulative public network budget <= 2.0 GB logged in ./wfcam06/raw_meta/network_ledger.jsonl.
- Explicit retrieval mode labeling on EVERY request:
    * HEADER_ONLY_METADATA: TAP queries, catalog metadata, FITS ASCII headers only (zero pixels).
    * PIXEL_POST_LOCK: image/pixel retrieval, strictly blocked until protocol.lock.json
      matches PROTOCOL.md SHA-256.
- Disk space guardrail (free >= 10.0 GiB).
"""

import hashlib
import json
import os
import shutil
import time
from datetime import datetime, timezone
from urllib.parse import urlparse
import requests

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(SCRIPT_DIR)
RAW_META_DIR = os.path.join(BASE_DIR, "raw_meta")
LEDGER_PATH = os.path.join(RAW_META_DIR, "network_ledger.jsonl")
PROTOCOL_PATH = os.path.join(BASE_DIR, "PROTOCOL.md")
LOCK_PATH = os.path.join(BASE_DIR, "protocol.lock.json")

FORBIDDEN_SUBSTRINGS = (
    "arxiv.org",
    "openalex.org",
    "esac.esa.int",
    "mast.stsci.edu",
    "archive.stsci.edu",
    "exofop.ipac.caltech.edu",
)

VALID_MODES = ("HEADER_ONLY_METADATA", "PIXEL_POST_LOCK")

MIN_INTERVAL_SEC = 1.05  # <= 0.95 req/s (safely under 1.2 req/s)
MAX_TOTAL_BYTES = 1_900_000_000  # 1.9 GB safety cap (< 2.0 GB limit)
MIN_FREE_GIB = 10.0

_last_request_ts = 0.0
_session = requests.Session()
_session.headers.update({
    "User-Agent": "wfcam06-archival-geometry-audit/1.0 (public archive query; <=1 req/s)"
})


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_disk_free() -> float:
    usage = shutil.disk_usage(BASE_DIR)
    free_gib = usage.free / (1024 ** 3)
    if free_gib < MIN_FREE_GIB:
        raise RuntimeError(f"Free disk {free_gib:.2f} GiB < {MIN_FREE_GIB:.1f} GiB limit")
    return free_gib


def get_cumulative_network_bytes() -> int:
    if not os.path.exists(LEDGER_PATH):
        return 0
    total = 0
    with open(LEDGER_PATH, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                total += int(json.loads(line).get("bytes", 0))
            except Exception:
                pass
    return total


def check_url_allowed(url: str) -> None:
    parsed = urlparse(url)
    host = (parsed.hostname or "").lower()
    full = url.lower()
    for bad in FORBIDDEN_SUBSTRINGS:
        if bad in host or bad in full:
            raise RuntimeError(f"Blocked forbidden URL/domain ({bad}): {url}")
    if parsed.scheme not in ("http", "https"):
        raise RuntimeError(f"Unsupported scheme: {url}")


def verify_protocol_lock() -> dict:
    if not os.path.exists(PROTOCOL_PATH) or not os.path.exists(LOCK_PATH):
        raise RuntimeError(
            "PIXEL_POST_LOCK blocked: PROTOCOL.md and protocol.lock.json must be frozen first."
        )
    with open(LOCK_PATH, "r", encoding="utf-8") as f:
        lock = json.load(f)
    actual_sha = sha256_file(PROTOCOL_PATH)
    locked_sha = lock.get("protocol_sha256")
    if actual_sha != locked_sha:
        raise RuntimeError(
            f"PIXEL_POST_LOCK blocked: PROTOCOL.md hash mismatch ({actual_sha} != {locked_sha})"
        )
    return lock


def log_network_event(mode: str, method: str, url: str, status: int, nbytes: int, note: str = "") -> None:
    os.makedirs(RAW_META_DIR, exist_ok=True)
    rec = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "mode": mode,
        "method": method,
        "url": url,
        "status": int(status),
        "bytes": int(nbytes),
        "note": note,
    }
    with open(LEDGER_PATH, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, sort_keys=True) + "\n")


def guarded_request(
    method: str,
    url: str,
    mode: str = "HEADER_ONLY_METADATA",
    note: str = "",
    timeout: int = 45,
    stream: bool = False,
    **kwargs,
) -> requests.Response:
    global _last_request_ts
    if mode not in VALID_MODES:
        raise ValueError(f"Invalid mode {mode!r}; expected one of {VALID_MODES}")
    if mode == "PIXEL_POST_LOCK":
        verify_protocol_lock()
    check_url_allowed(url)
    check_disk_free()
    cum_before = get_cumulative_network_bytes()
    if cum_before >= MAX_TOTAL_BYTES:
        raise RuntimeError(f"Cumulative network budget reached: {cum_before} bytes")

    now = time.monotonic()
    wait = MIN_INTERVAL_SEC - (now - _last_request_ts)
    if wait > 0:
        time.sleep(wait)
    _last_request_ts = time.monotonic()

    print(f"[NET:{mode}] {method} {url}" + (f" ({note})" if note else ""), flush=True)
    resp = _session.request(method, url, timeout=timeout, stream=stream, **kwargs)
    check_url_allowed(resp.url)
    if not stream:
        nbytes = len(resp.content)
        log_network_event(mode, method, resp.url, resp.status_code, nbytes, note=note)
        if cum_before + nbytes > MAX_TOTAL_BYTES:
            raise RuntimeError(f"Network budget exceeded: {cum_before + nbytes} bytes")
    return resp


def save_json(path: str, data: dict) -> str:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    payload = json.dumps(data, indent=2, sort_keys=True) + "\n"
    with open(path, "w", encoding="utf-8") as f:
        f.write(payload)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()
