"""Shared network guard for praesepe211 metadata-only archival replay scripts.

Enforces:
- Hard blocklist for forbidden domains (arxiv.org, openalex.org, ESA TAP, MAST, ExoFOP).
- Strict <= 1 request/second rate limit (default 1.25 s minimum interval).
- Network byte budget tracking (< 650 MB limit; script-level cap 50 MB).
- Unauthenticated public metadata requests only.
"""

import hashlib
import json
import os
import time
from urllib.parse import urlparse
import requests

FORBIDDEN_SUBSTRINGS = (
    "arxiv.org",
    "openalex.org",
    "esac.esa.int",
    "mast.stsci.edu",
    "archive.stsci.edu",
    "exofop.ipac.caltech.edu",
)

MIN_INTERVAL_SEC = 1.25
MAX_BYTES_BUDGET = 50 * 1024 * 1024  # 50 MiB safety cap (far below 650 MB)

_last_request_ts = 0.0
_total_bytes = 0
_session = requests.Session()
_session.headers.update({
    "User-Agent": "praesepe211-metadata-audit/1.0 (public archival metadata query; <=1 req/s)"
})


def check_url_allowed(url: str) -> None:
    parsed = urlparse(url)
    host = (parsed.hostname or "").lower()
    full = url.lower()
    for bad in FORBIDDEN_SUBSTRINGS:
        if bad in host or bad in full:
            raise RuntimeError(f"Blocked forbidden URL/domain ({bad}): {url}")
    if parsed.scheme not in ("http", "https"):
        raise RuntimeError(f"Unsupported scheme: {url}")


def rate_limited_request(method: str, url: str, timeout: int = 30, **kwargs) -> requests.Response:
    global _last_request_ts, _total_bytes
    check_url_allowed(url)
    now = time.monotonic()
    wait = MIN_INTERVAL_SEC - (now - _last_request_ts)
    if wait > 0:
        time.sleep(wait)
    _last_request_ts = time.monotonic()
    resp = _session.request(method, url, timeout=timeout, **kwargs)
    # Also check final redirected URL
    check_url_allowed(resp.url)
    _total_bytes += len(resp.content)
    if _total_bytes > MAX_BYTES_BUDGET:
        raise RuntimeError(f"Network byte budget exceeded: {_total_bytes} bytes")
    return resp


def get_total_bytes() -> int:
    return _total_bytes


def save_json(path: str, data: dict) -> str:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    payload = json.dumps(data, indent=2, sort_keys=True) + "\n"
    with open(path, "w", encoding="utf-8") as f:
        f.write(payload)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()
