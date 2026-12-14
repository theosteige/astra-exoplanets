"""
Shared network, rate-limit, byte-budget, disk-space, and domain-policy guard for newfirm211.
Enforces:
- Single-stream rate limit <= 1 req/s (min interval 1.15 s)
- Total network budget <= 2.2 GB (2,200,000,000 bytes)
- Free disk floor >= 10.5 GiB
- Strict domain allowlist / blocklist (NO arxiv, OpenAlex, MAST, ESA TAP, ExoFOP, VizieR, etc.)
- Zero private paths in logs/outputs
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path
import requests

BASE_DIR = Path("newfirm211")
DATA_DIR = BASE_DIR / "data"
BUDGET_FILE = DATA_DIR / "net_budget.json"
LOG_FILE = DATA_DIR / "network_log.jsonl"

MAX_NETWORK_BYTES = 2_200_000_000  # 2.2 GB hard cap
MIN_FREE_DISK_BYTES = int(10.5 * (1024 ** 3))  # 10.5 GiB hard floor
MIN_INTERVAL_SEC = 1.15  # <= 1 request/s one stream

ALLOWED_HOSTS = {
    "astroarchive.noirlab.edu",
    "ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca",
    "www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca",
    "dc.g-vo.org",
}

FORBIDDEN_SUBSTRINGS = (
    "arxiv.org",
    "openalex.org",
    "mast.stsci.edu",
    "gea.esac.esa.int",
    "exofop.ipac.caltech.edu",
    "vizier",
    "irsa.ipac.caltech.edu",
    "eso.org",
    "wfaudata.roe.ac.uk",
    "wsa.roe.ac.uk",
    "lco.global",
)

_last_request_ts = 0.0
_session = requests.Session()
_session.headers.update({"User-Agent": "newfirm211-archival-research/1.0"})


def _check_url(url: str) -> None:
    parsed = urllib.parse.urlparse(url)
    host = (parsed.hostname or "").lower()
    low = url.lower()
    for bad in FORBIDDEN_SUBSTRINGS:
        if bad in low:
            raise PermissionError(f"Blocked forbidden archive URL: {url}")
    if host not in ALLOWED_HOSTS:
        raise PermissionError(f"Host not in strict allowlist ({host}): {url}")


def check_disk_floor(path: Path = BASE_DIR) -> float:
    usage = shutil.disk_usage(str(path))
    free_gib = usage.free / (1024 ** 3)
    if usage.free < MIN_FREE_DISK_BYTES:
        raise RuntimeError(
            f"Free disk ({free_gib:.2f} GiB) below 10.5 GiB safety floor!"
        )
    return free_gib


def load_budget() -> dict:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    if BUDGET_FILE.exists():
        return json.loads(BUDGET_FILE.read_text())
    return {
        "total_bytes": 0,
        "total_requests": 0,
        "max_bytes": MAX_NETWORK_BYTES,
        "updated_utc": None,
    }


def _record_usage(url: str, method: str, status: int, nbytes: int, sha256: str | None = None, note: str = "") -> dict:
    budget = load_budget()
    budget["total_bytes"] = int(budget["total_bytes"]) + int(nbytes)
    budget["total_requests"] = int(budget["total_requests"]) + 1
    budget["updated_utc"] = datetime.now(timezone.utc).isoformat()
    if budget["total_bytes"] > MAX_NETWORK_BYTES:
        raise RuntimeError(
            f"Network budget exceeded: {budget['total_bytes']} > {MAX_NETWORK_BYTES}"
        )
    BUDGET_FILE.write_text(json.dumps(budget, indent=2) + "\n")
    entry = {
        "utc": budget["updated_utc"],
        "method": method,
        "url": url,
        "status": status,
        "bytes": int(nbytes),
        "cum_bytes": budget["total_bytes"],
        "sha256": sha256,
        "note": note,
    }
    with LOG_FILE.open("a") as fh:
        fh.write(json.dumps(entry) + "\n")
    return budget


def _pace() -> None:
    global _last_request_ts
    now = time.monotonic()
    dt = now - _last_request_ts
    if dt < MIN_INTERVAL_SEC:
        time.sleep(MIN_INTERVAL_SEC - dt)
    _last_request_ts = time.monotonic()


def request_bytes(
    url: str,
    method: str = "GET",
    params: dict | None = None,
    json_body: dict | None = None,
    data: dict | None = None,
    timeout: int = 120,
    note: str = "",
) -> tuple[int, bytes, str]:
    _check_url(url)
    check_disk_floor()
    budget = load_budget()
    if budget["total_bytes"] >= MAX_NETWORK_BYTES:
        raise RuntimeError("Network budget already exhausted")
    _pace()
    resp = _session.request(
        method=method,
        url=url,
        params=params,
        json=json_body,
        data=data,
        timeout=timeout,
    )
    content = resp.content
    sha = hashlib.sha256(content).hexdigest()
    final_url = resp.url
    # Verify redirect stayed allowed
    _check_url(final_url)
    _record_usage(final_url, method, resp.status_code, len(content), sha256=sha, note=note)
    resp.raise_for_status()
    return resp.status_code, content, sha


def stream_to_file(
    url: str,
    dest_path: Path,
    timeout: int = 300,
    max_file_bytes: int = 250_000_000,
    note: str = "",
) -> dict:
    _check_url(url)
    check_disk_floor()
    budget = load_budget()
    if budget["total_bytes"] >= MAX_NETWORK_BYTES:
        raise RuntimeError("Network budget already exhausted")
    _pace()
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    h = hashlib.sha256()
    nbytes = 0
    with _session.get(url, stream=True, timeout=timeout) as resp:
        _check_url(resp.url)
        resp.raise_for_status()
        with dest_path.open("wb") as fh:
            for chunk in resp.iter_content(chunk_size=1024 * 256):
                if not chunk:
                    continue
                nbytes += len(chunk)
                if nbytes > max_file_bytes:
                    raise RuntimeError(f"Single file exceeded {max_file_bytes} bytes: {url}")
                if budget["total_bytes"] + nbytes > MAX_NETWORK_BYTES:
                    raise RuntimeError("Network budget would be exceeded mid-stream")
                h.update(chunk)
                fh.write(chunk)
        status = resp.status_code
        final_url = resp.url
    sha = h.hexdigest()
    new_budget = _record_usage(final_url, "GET_STREAM", status, nbytes, sha256=sha, note=note)
    return {
        "url": final_url,
        "status": status,
        "bytes": nbytes,
        "sha256": sha,
        "cum_bytes": new_budget["total_bytes"],
    }
