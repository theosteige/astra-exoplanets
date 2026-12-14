#!/usr/bin/env python3
"""Strict allowlisted, rate-limited static-metadata HTTP client for bibfb6 audit."""
import hashlib
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

ALLOWED_HOSTS = {
    "simbad.cfa.harvard.edu",
    "vizier.cfa.harvard.edu",
    "api.crossref.org",
    "www.ebi.ac.uk",
    "api.semanticscholar.org",
    "www.zooniverse.org",
    "talk.zooniverse.org",
}

FORBIDDEN_SUBSTRINGS = (
    "arxiv.org",
    "mast.stsci.edu",
    "exofop",
    "exoplanetarchive",
    "esa.int",
    "openalex",
    "adsabs",
    "scixplorer",
    "cdsarc.cds.unistra.fr",
    "simbad.cds.unistra.fr",
    "tapvizier.cds.unistra.fr",
)

TARGETS = [
    {
        "kic": "9991488",
        "tic": "123227386",
        "gaia_dr3": "2119212833229703936",
        "tm": "2MASS J18441633+4658288",
        "ra": 281.06805,
        "dec": 46.974682,
        "hyp_periods_d": [58.063, 68.447],
    },
    {
        "kic": "5442725",
        "tic": "122295332",
        "gaia_dr3": "2101386730386703104",
        "tm": "2MASS J19200933+4039453",
        "ra": 290.03885,
        "dec": 40.662689,
        "hyp_periods_d": [32.035],
    },
    {
        "kic": "5002836",
        "tic": "121947405",
        "gaia_dr3": "2101253861280035200",
        "tm": "2MASS J19170558+4007235",
        "ra": 289.27325,
        "dec": 40.123112,
        "hyp_periods_d": [58.827],
    },
    {
        "kic": "7298281",
        "tic": "272374497",
        "gaia_dr3": "2077257054367690496",
        "tm": "2MASS J19451708+4251208",
        "ra": 296.32117,
        "dec": 42.855789,
        "hyp_periods_d": [42.874],
    },
    {
        "kic": "10426116",
        "tic": "268384686",
        "gaia_dr3": "2085700165490356864",
        "tm": "2MASS J19555189+4733046",
        "ra": 298.96622,
        "dec": 47.551289,
        "hyp_periods_d": [90.335],
    },
    {
        "kic": "11013072",
        "tic": "48031679",
        "gaia_dr3": "2119766853947817856",
        "tm": "2MASS J18474004+4833009",
        "ra": 281.91684,
        "dec": 48.550259,
        "hyp_periods_d": [113.459],
    },
]

MAX_TOTAL_BYTES = 180 * 1024 * 1024  # 180 MB network cap
MIN_INTERVAL_SEC = 1.15  # strictly < 1 req/sec


class AuditClient:
    def __init__(self, receipts_path="bibfb6/receipts.jsonl", state_path="bibfb6/.net_state.json"):
        self.receipts_path = receipts_path
        self.state_path = state_path
        self.rate_limited_hosts = set()
        self.total_bytes = 0
        self.last_req_ts = 0.0
        self._load_state()

    def _load_state(self):
        if os.path.exists(self.state_path):
            try:
                with open(self.state_path, "r") as f:
                    st = json.load(f)
                self.total_bytes = int(st.get("total_bytes", 0))
                self.last_req_ts = float(st.get("last_req_ts", 0.0))
                self.rate_limited_hosts = set(st.get("rate_limited_hosts", []))
            except Exception:
                pass

    def _save_state(self):
        os.makedirs(os.path.dirname(self.state_path), exist_ok=True)
        with open(self.state_path, "w") as f:
            json.dump(
                {
                    "total_bytes": self.total_bytes,
                    "last_req_ts": self.last_req_ts,
                    "rate_limited_hosts": sorted(self.rate_limited_hosts),
                },
                f,
                indent=2,
            )

    def _check_url(self, url):
        parsed = urllib.parse.urlparse(url)
        host = (parsed.hostname or "").lower()
        low = url.lower()
        for bad in FORBIDDEN_SUBSTRINGS:
            if bad in low:
                raise RuntimeError(f"BLOCKED forbidden URL substring {bad!r}: {url}")
        if host not in ALLOWED_HOSTS:
            raise RuntimeError(f"BLOCKED non-allowlisted host {host!r}: {url}")
        return host

    def fetch(self, url, label, save_relpath=None, headers=None, timeout=30, method="GET", data=None):
        host = self._check_url(url)
        if host in self.rate_limited_hosts:
            rec = {
                "ts_utc": datetime.now(timezone.utc).isoformat(),
                "label": label,
                "host": host,
                "url": url,
                "status": "SKIPPED_PRIOR_429",
                "bytes": 0,
                "sha256": None,
                "saved_path": None,
            }
            self._append_receipt(rec)
            return None, rec

        if self.total_bytes >= MAX_TOTAL_BYTES:
            raise RuntimeError(f"Network byte budget exceeded: {self.total_bytes}")

        now = time.time()
        elapsed = now - self.last_req_ts
        if elapsed < MIN_INTERVAL_SEC:
            time.sleep(MIN_INTERVAL_SEC - elapsed)

        req_headers = {
            "User-Agent": "BibFB6StaticAudit/1.0 (mailto:audit@example.org)",
            "Accept": "*/*",
        }
        if headers:
            req_headers.update(headers)

        req = urllib.request.Request(url, data=data, headers=req_headers, method=method)
        self.last_req_ts = time.time()
        status = None
        payload = b""
        err_msg = None
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                status = resp.status
                payload = resp.read()
        except urllib.error.HTTPError as e:
            status = e.code
            try:
                payload = e.read()[:4096]
            except Exception:
                payload = b""
            err_msg = f"HTTPError {e.code}: {e.reason}"
            if e.code == 429:
                # Strict rule: NO retries on 429; disable host immediately
                self.rate_limited_hosts.add(host)
        except Exception as e:
            status = -1
            err_msg = f"{type(e).__name__}: {e}"

        self.total_bytes += len(payload)
        self._save_state()
        sha = hashlib.sha256(payload).hexdigest() if payload else None

        saved_rel = None
        if save_relpath and status == 200 and payload:
            assert not os.path.isabs(save_relpath), "Must use relative path"
            assert save_relpath.startswith("bibfb6/"), "Must write inside bibfb6/"
            os.makedirs(os.path.dirname(save_relpath), exist_ok=True)
            with open(save_relpath, "wb") as f:
                f.write(payload)
            saved_rel = save_relpath

        rec = {
            "ts_utc": datetime.now(timezone.utc).isoformat(),
            "label": label,
            "host": host,
            "url": url,
            "status": status,
            "bytes": len(payload),
            "sha256": sha,
            "saved_path": saved_rel,
            "error": err_msg,
        }
        self._append_receipt(rec)
        return (payload if status == 200 else None), rec

    def _append_receipt(self, rec):
        os.makedirs(os.path.dirname(self.receipts_path), exist_ok=True)
        with open(self.receipts_path, "a") as f:
            f.write(json.dumps(rec, sort_keys=True) + "\n")
