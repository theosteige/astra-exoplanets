"""Probe connectivity and metadata endpoints for allowed static services.

Strictly avoids ExoFOP, NEA, MAST, ESA TAP, ADS/SciX, arxiv.org, OpenAlex.
Enforces <=1 req/s per host and tracks total downloaded bytes.
"""

from __future__ import annotations

import json
import time
import urllib.parse
from pathlib import Path
from typing import Any

import requests

OUT_DIR = Path("bibc6m")
USER_AGENT = "bibc6m-static-c6-review/1.0 (mailto:research-metadata@example.org)"

_LAST_REQ: dict[str, float] = {}
_TOTAL_BYTES = 0


def rate_limited_get(
    url: str,
    params: dict[str, Any] | None = None,
    headers: dict[str, str] | None = None,
    timeout: float = 30.0,
    min_interval: float = 1.15,
) -> requests.Response:
    global _TOTAL_BYTES
    host = urllib.parse.urlparse(url).netloc
    now = time.monotonic()
    prev = _LAST_REQ.get(host)
    if prev is not None:
        wait = min_interval - (now - prev)
        if wait > 0:
            time.sleep(wait)
    hdrs = {"User-Agent": USER_AGENT}
    if headers:
        hdrs.update(headers)
    resp = requests.get(url, params=params, headers=hdrs, timeout=timeout)
    _LAST_REQ[host] = time.monotonic()
    _TOTAL_BYTES += len(resp.content)
    return resp


def main() -> None:
    checks: dict[str, Any] = {}

    # 1. CfA VizieR ASU metadata ping (IV/34/epic header only, -out.max=0)
    try:
        r = rate_limited_get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={"-source": "IV/34/epic", "-out.max": "0", "-out.meta": "hud"},
        )
        checks["cfa_vizier_asu"] = {
            "status": r.status_code,
            "bytes": len(r.content),
            "sample": r.text[:300],
        }
    except Exception as exc:
        checks["cfa_vizier_asu"] = {"error": repr(exc)}

    # 2. CfA SIMBAD TAP ping (schema/table count only)
    try:
        r = rate_limited_get(
            "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
            params={
                "request": "doQuery",
                "lang": "adql",
                "format": "json",
                "query": "SELECT TOP 3 table_name FROM TAP_SCHEMA.tables WHERE schema_name='public'",
            },
        )
        checks["cfa_simbad_tap"] = {
            "status": r.status_code,
            "bytes": len(r.content),
            "sample": r.text[:300],
        }
    except Exception as exc:
        checks["cfa_simbad_tap"] = {"error": repr(exc)}

    # 3. Zooniverse projects lookup (Exoplanet Explorers / Planet Hunters)
    try:
        r = rate_limited_get(
            "https://www.zooniverse.org/api/projects",
            params={"slug": "ianc2/exoplanet-explorers"},
            headers={
                "Accept": "application/vnd.api+json; version=1",
                "Content-Type": "application/json",
            },
        )
        checks["zooniverse_ee"] = {
            "status": r.status_code,
            "bytes": len(r.content),
            "sample": r.text[:300],
        }
    except Exception as exc:
        checks["zooniverse_ee"] = {"error": repr(exc)}

    # 4. Zenodo API ping
    try:
        r = rate_limited_get(
            "https://zenodo.org/api/records",
            params={"q": '"K2 Campaign 6"', "size": 1},
        )
        checks["zenodo"] = {
            "status": r.status_code,
            "bytes": len(r.content),
            "sample": r.text[:300],
        }
    except Exception as exc:
        checks["zenodo"] = {"error": repr(exc)}

    # 5. Crossref API ping
    try:
        r = rate_limited_get(
            "https://api.crossref.org/works",
            params={"query": "212596094", "rows": 1, "select": "DOI,title,published"},
        )
        checks["crossref"] = {
            "status": r.status_code,
            "bytes": len(r.content),
            "sample": r.text[:300],
        }
    except Exception as exc:
        checks["crossref"] = {"error": repr(exc)}

    # 6. DataCite API ping
    try:
        r = rate_limited_get(
            "https://api.datacite.org/dois",
            params={"query": "212596094", "page[size]": 1},
        )
        checks["datacite"] = {
            "status": r.status_code,
            "bytes": len(r.content),
            "sample": r.text[:300],
        }
    except Exception as exc:
        checks["datacite"] = {"error": repr(exc)}

    checks["total_bytes"] = _TOTAL_BYTES
    out_path = OUT_DIR / "endpoint_probe.json"
    out_path.write_text(json.dumps(checks, indent=2), encoding="utf-8")
    for k, v in checks.items():
        if k == "total_bytes":
            print(f"total_bytes: {v}")
        elif "error" in v:
            print(f"{k}: ERROR {v['error']}")
        else:
            print(f"{k}: HTTP {v['status']} ({v['bytes']} B)")


if __name__ == "__main__":
    main()
