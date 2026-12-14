"""Rate-limited, host-allowlisted HTTP client for bibc6m static C6 review."""

from __future__ import annotations

import json
import time
import urllib.parse
from pathlib import Path
from typing import Any

import requests

OUT_DIR = Path("bibc6m")
AUDIT_LOG = OUT_DIR / "network_audit.jsonl"
USER_AGENT = "bibc6m-static-c6-review/1.0 (mailto:research-metadata@example.org)"

ALLOWED_HOSTS = frozenset(
    {
        "vizier.cfa.harvard.edu",
        "simbad.cfa.harvard.edu",
        "www.zooniverse.org",
        "talk.zooniverse.org",
        "zenodo.org",
        "api.crossref.org",
        "api.datacite.org",
    }
)

FORBIDDEN_SUBSTRINGS = (
    "exofop",
    "exoplanetarchive",
    "mast.stsci.edu",
    "gea.esac.esa.int",
    "adsabs.harvard.edu",
    "scixplorer.org",
    "arxiv.org",
    "openalex.org",
)

MAX_TOTAL_BYTES = 50 * 1024 * 1024  # Hard safety cap well below 150 MB limit
_LAST_REQ: dict[str, float] = {}
_SESSION = requests.Session()
_SESSION.headers.update({"User-Agent": USER_AGENT})


def _existing_audit_bytes() -> int:
    if not AUDIT_LOG.exists():
        return 0
    total = 0
    for line in AUDIT_LOG.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        try:
            total += int(json.loads(line).get("bytes", 0))
        except Exception:
            pass
    return total


_CUMULATIVE_BYTES = _existing_audit_bytes()


def get(
    url: str,
    params: dict[str, Any] | list[tuple[str, Any]] | None = None,
    headers: dict[str, str] | None = None,
    timeout: float = 45.0,
    min_interval: float = 1.15,
    note: str = "",
) -> requests.Response:
    global _CUMULATIVE_BYTES
    parsed = urllib.parse.urlparse(url)
    host = parsed.netloc.lower()
    if host not in ALLOWED_HOSTS:
        raise ValueError(f"Host not on strict allowlist: {host}")
    low_url = url.lower()
    for bad in FORBIDDEN_SUBSTRINGS:
        if bad in low_url:
            raise ValueError(f"Forbidden service substring in URL: {bad}")
    if _CUMULATIVE_BYTES >= MAX_TOTAL_BYTES:
        raise RuntimeError(f"Network byte cap reached: {_CUMULATIVE_BYTES}")

    now = time.monotonic()
    prev = _LAST_REQ.get(host)
    if prev is not None:
        wait = min_interval - (now - prev)
        if wait > 0:
            time.sleep(wait)

    resp = _SESSION.get(url, params=params, headers=headers, timeout=timeout)
    _LAST_REQ[host] = time.monotonic()
    nbytes = len(resp.content)
    _CUMULATIVE_BYTES += nbytes

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    record = {
        "ts": round(time.time(), 2),
        "host": host,
        "path": parsed.path,
        "status": resp.status_code,
        "bytes": nbytes,
        "cumulative_bytes": _CUMULATIVE_BYTES,
        "note": note,
    }
    with AUDIT_LOG.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(record) + "\n")
    return resp


def cumulative_bytes() -> int:
    return _CUMULATIVE_BYTES
