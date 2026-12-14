#!/usr/bin/env python3
"""Rate-limited, host-guarded, logged HTTP client for bibdeep2."""
from __future__ import annotations

import hashlib
import json
import os
import re
import time
import urllib.parse
from pathlib import Path
from typing import Any, Dict, Optional

import requests

ROOT = Path(__file__).resolve().parent.parent
URLS_LOG = ROOT / "urls.jsonl"
BUDGET_FILE = ROOT / "net_budget.json"

FORBIDDEN_HOST_SUBSTRINGS = (
    "arxiv.org",
    "openalex.org",
    "gea.esac.esa.int",
    "mast.stsci.edu",
    "archive.stsci.edu",
    "exoplanetarchive.ipac.caltech.edu",
    "exofop.ipac.caltech.edu",
    "scixplorer.org",
    "adsabs.harvard.edu",
    "exofinder",
    "skydex",
)

MIN_INTERVAL_PER_HOST = 1.15  # strictly <= 1 req/s per server
MAX_NET_BYTES = 250 * 1024 * 1024  # hard stop below 300 MB limit

_last_host_time: Dict[str, float] = {}
_session = requests.Session()
_session.headers.update({
    "User-Agent": "bibdeep2-static-audit/1.0 (academic metadata audit; <=1 req/s)"
})


def _load_total_bytes() -> int:
    if BUDGET_FILE.exists():
        try:
            return int(json.loads(BUDGET_FILE.read_text()).get("total_bytes", 0))
        except Exception:
            return 0
    return 0


def _add_bytes(n: int) -> int:
    tot = _load_total_bytes() + int(n)
    BUDGET_FILE.write_text(json.dumps({"total_bytes": tot}, indent=2) + "\n")
    return tot


def check_host_allowed(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    host = (parsed.hostname or "").lower()
    if not host:
        raise ValueError(f"Invalid URL (no host): {url}")
    for bad in FORBIDDEN_HOST_SUBSTRINGS:
        if bad in host:
            raise PermissionError(f"Blocked forbidden host '{host}' in URL: {url}")
    return host


def _rate_limit(host: str) -> None:
    now = time.monotonic()
    last = _last_host_time.get(host)
    if last is not None:
        dt = now - last
        if dt < MIN_INTERVAL_PER_HOST:
            time.sleep(MIN_INTERVAL_PER_HOST - dt)
    _last_host_time[host] = time.monotonic()


def fetch(
    url: str,
    *,
    method: str = "GET",
    params: Optional[Dict[str, Any]] = None,
    data: Optional[Dict[str, Any]] = None,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = 45,
    purpose: str = "",
) -> Dict[str, Any]:
    """Perform a guarded, rate-limited HTTP request and log it."""
    host = check_host_allowed(url)
    if _load_total_bytes() >= MAX_NET_BYTES:
        raise RuntimeError("Network byte budget exceeded safe cap (250 MB).")

    _rate_limit(host)
    t0 = time.time()
    req_url = url
    if params:
        req_url = f"{url}?{urllib.parse.urlencode(params, doseq=True)}"
    try:
        resp = _session.request(
            method=method.upper(),
            url=url,
            params=params,
            data=data,
            headers=headers,
            timeout=timeout,
        )
        content = resp.content or b""
        nbytes = len(content)
        tot = _add_bytes(nbytes)
        sha = hashlib.sha256(content).hexdigest()
        entry = {
            "ts": round(t0, 3),
            "method": method.upper(),
            "host": host,
            "url": resp.url,
            "data_keys": sorted(list(data.keys())) if data else None,
            "purpose": purpose,
            "status": resp.status_code,
            "bytes": nbytes,
            "cum_bytes": tot,
            "sha256": sha,
            "ok": resp.ok,
            "error": None if resp.ok else f"HTTP {resp.status_code}",
        }
        with URLS_LOG.open("a", encoding="utf-8") as f:
            f.write(json.dumps(entry) + "\n")
        return {
            "ok": resp.ok,
            "status": resp.status_code,
            "url": resp.url,
            "text": resp.text,
            "bytes": nbytes,
            "sha256": sha,
            "headers": dict(resp.headers),
            "error": entry["error"],
        }
    except Exception as exc:
        entry = {
            "ts": round(t0, 3),
            "method": method.upper(),
            "host": host,
            "url": req_url,
            "data_keys": sorted(list(data.keys())) if data else None,
            "purpose": purpose,
            "status": None,
            "bytes": 0,
            "cum_bytes": _load_total_bytes(),
            "sha256": None,
            "ok": False,
            "error": f"{type(exc).__name__}: {exc}",
        }
        with URLS_LOG.open("a", encoding="utf-8") as f:
            f.write(json.dumps(entry) + "\n")
        return {
            "ok": False,
            "status": None,
            "url": req_url,
            "text": "",
            "bytes": 0,
            "sha256": None,
            "headers": {},
            "error": entry["error"],
        }


# Strict blindness filter for text snippets/titles/abstracts
BLIND_PATTERNS = [
    re.compile(r"\bcampaign\s*16\b", re.I),
    re.compile(r"\bk2\s*c16\b", re.I),
    re.compile(r"\bc16\b", re.I),
    re.compile(r"\btess\b", re.I),
    re.compile(r"\btoi[-\s]?\d+\b", re.I),
    re.compile(r"\btic\s+objects?\s+of\s+interest\b", re.I),
    re.compile(r"\btce\b", re.I),
    re.compile(r"\bsector\s+\d+\b", re.I),
]


def is_blind_excluded_text(text: str) -> Optional[str]:
    """Return matching forbidden pattern string if text mentions C16 or TESS."""
    if not text:
        return None
    for pat in BLIND_PATTERNS:
        m = pat.search(text)
        if m:
            return m.group(0)
    return None
