#!/usr/bin/env python3
"""Strict CADC-only network, rate-limit, transfer, and disk governance guard for ./cfh2000."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Optional

import requests

ROOT = Path("cfh2000")
DATA_DIR = ROOT / "data"
BUDGET_PATH = DATA_DIR / "net_budget.json"
LOG_PATH = DATA_DIR / "network_log.jsonl"

# Strictly public CADC services only
ALLOWED_HOST_SUFFIXES = (
    "cadc-ccda.hia-iha.nrc-cnrc.gc.ca",
    "cadc.nrc.ca",
    "canfar.net",
)

FORBIDDEN_SUBSTRINGS = (
    "arxiv.org",
    "mast.stsci.edu",
    "exofop.ipac.caltech.edu",
    "gea.esac.esa.int",
    "cdn.gea.esac.esa.int",
    "irsa.ipac.caltech.edu",
    "archive.eso.org",
    "archive-api.lco.global",
    "vizier.",
    "simbad.",
    "openalex.org",
)

MIN_INTERVAL_SEC = 1.15  # <= 1 req/s
MAX_TRANSFER_BYTES = 1_200_000_000  # <= 1.2 GB
MAX_PEAK_DISK_BYTES = 240 * 1024 * 1024  # <= 240 MB
MIN_FREE_DISK_BYTES = int(10.5 * 1024 * 1024 * 1024)  # > 10.5 GiB

_LAST_REQ_MONO = 0.0
_SESSION = requests.Session()
_SESSION.headers.update({"User-Agent": "cfh2000-astrometric-audit/1.0 (CADC public static imaging)"})


def _load_budget() -> Dict[str, Any]:
    if BUDGET_PATH.exists():
        return json.loads(BUDGET_PATH.read_text())
    return {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "total_bytes": 0,
        "request_count": 0,
        "max_transfer_bytes": MAX_TRANSFER_BYTES,
    }


def _save_budget(b: Dict[str, Any]) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    b["updated_utc"] = datetime.now(timezone.utc).isoformat()
    BUDGET_PATH.write_text(json.dumps(b, indent=2) + "\n")


def dir_size_bytes(path: Path) -> int:
    if not path.exists():
        return 0
    total = 0
    for p in path.rglob("*"):
        if p.is_file():
            total += p.stat().st_size
    return total


def check_disk_guards(extra_bytes: int = 0) -> Dict[str, int]:
    usage = shutil.disk_usage(".")
    cur_dir = dir_size_bytes(ROOT)
    if usage.free - extra_bytes < MIN_FREE_DISK_BYTES:
        raise RuntimeError(
            f"Free disk guard violated: free={usage.free/1024**3:.2f} GiB, min=10.5 GiB"
        )
    if cur_dir + extra_bytes > MAX_PEAK_DISK_BYTES:
        raise RuntimeError(
            f"Peak disk guard violated: cfh2000={(cur_dir+extra_bytes)/1024**2:.1f} MB > 240 MB"
        )
    return {"free_bytes": usage.free, "cfh2000_bytes": cur_dir}


def validate_url(url: str) -> None:
    parsed = urllib.parse.urlparse(url)
    host = (parsed.hostname or "").lower()
    lower_url = url.lower()
    for bad in FORBIDDEN_SUBSTRINGS:
        if bad in lower_url:
            raise PermissionError(f"Blocked forbidden service URL: {url}")
    if not any(host == suf or host.endswith("." + suf) for suf in ALLOWED_HOST_SUFFIXES):
        raise PermissionError(f"Blocked non-CADC host '{host}' in URL: {url}")


def _throttle() -> None:
    global _LAST_REQ_MONO
    now = time.monotonic()
    wait = MIN_INTERVAL_SEC - (now - _LAST_REQ_MONO)
    if wait > 0:
        time.sleep(wait)
    _LAST_REQ_MONO = time.monotonic()


def cadc_request(
    method: str,
    url: str,
    *,
    params: Optional[Dict[str, Any]] = None,
    data: Optional[Dict[str, Any]] = None,
    timeout: int = 90,
    stream_to: Optional[Path] = None,
    purpose: str = "",
) -> Dict[str, Any]:
    """Execute a rate-limited, budget-checked CADC HTTP request."""
    validate_url(url)
    check_disk_guards()
    budget = _load_budget()
    if budget["total_bytes"] >= MAX_TRANSFER_BYTES:
        raise RuntimeError(f"Transfer budget exceeded: {budget['total_bytes']} >= {MAX_TRANSFER_BYTES}")

    _throttle()
    ts_utc = datetime.now(timezone.utc).isoformat()
    resp = _SESSION.request(
        method,
        url,
        params=params,
        data=data,
        timeout=timeout,
        stream=(stream_to is not None),
        allow_redirects=True,
    )
    # Validate final URL after redirects too
    validate_url(resp.url)

    nbytes = 0
    sha256_hex = None
    text_body = None

    if stream_to is not None:
        stream_to.parent.mkdir(parents=True, exist_ok=True)
        h = hashlib.sha256()
        tmp_p = stream_to.with_suffix(stream_to.suffix + ".part")
        try:
            with open(tmp_p, "wb") as f:
                for chunk in resp.iter_content(chunk_size=65536):
                    if not chunk:
                        continue
                    nbytes += len(chunk)
                    if budget["total_bytes"] + nbytes > MAX_TRANSFER_BYTES:
                        raise RuntimeError("Transfer budget exceeded mid-stream")
                    if nbytes % (4 * 1024 * 1024) < 65536:
                        check_disk_guards(extra_bytes=0)
                    f.write(chunk)
                    h.update(chunk)
            check_disk_guards()
            tmp_p.replace(stream_to)
            sha256_hex = h.hexdigest()
        except Exception:
            if tmp_p.exists():
                tmp_p.unlink()
            raise
    else:
        raw = resp.content
        nbytes = len(raw)
        if budget["total_bytes"] + nbytes > MAX_TRANSFER_BYTES:
            raise RuntimeError("Transfer budget exceeded")
        sha256_hex = hashlib.sha256(raw).hexdigest()
        text_body = resp.text

    budget["total_bytes"] += nbytes
    budget["request_count"] += 1
    _save_budget(budget)

    log_entry = {
        "utc": ts_utc,
        "method": method,
        "url": resp.url,
        "status_code": resp.status_code,
        "bytes": nbytes,
        "sha256": sha256_hex,
        "purpose": purpose,
        "saved_to": str(stream_to) if stream_to is not None else None,
        "cumulative_bytes": budget["total_bytes"],
    }
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    with open(LOG_PATH, "a") as lf:
        lf.write(json.dumps(log_entry) + "\n")

    return {
        "status_code": resp.status_code,
        "url": resp.url,
        "headers": dict(resp.headers),
        "bytes": nbytes,
        "sha256": sha256_hex,
        "text": text_body,
        "saved_to": str(stream_to) if stream_to is not None else None,
    }
