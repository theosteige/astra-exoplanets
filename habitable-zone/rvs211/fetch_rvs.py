#!/usr/bin/env python3
"""Fetch Gaia DR4 RVS mean/epoch spectra and RVS epoch parameter tables for
EPIC 211904757 / TIC 175264879 / Gaia DR4 660995883467817472 from openly
accessible Partner Data Center services (Flatiron Institute Bhumi mirror and
Gaia@AIP TAP), recording full provenance receipts and SHA-256 hashes.

Strictly avoids photometry, TESS, K2, ground light curves, and unrelated stars.
"""
import datetime
import hashlib
import json
import time
from pathlib import Path
import requests

SOURCE_ID = 660995883467817472
FORECAST_SHA256 = "977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3"
OUT_DIR = Path(__file__).resolve().parent / "raw"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def fetch_with_backoff(session: requests.Session, method: str, url: str,
                       params=None, data=None, timeout=45, max_retries=3):
    last_err = None
    for attempt in range(1, max_retries + 1):
        start = utc_now()
        try:
            r = session.request(method, url, params=params, data=data, timeout=timeout)
            end = utc_now()
            if r.status_code == 200:
                return r, start, end, attempt
            last_err = f"HTTP {r.status_code}: {r.text[:300]}"
            if r.status_code in (400, 404, 422):
                return r, start, end, attempt
        except Exception as exc:
            end = utc_now()
            last_err = repr(exc)
        if attempt < max_retries:
            time.sleep(2.0 * (2 ** (attempt - 1)))
    raise RuntimeError(f"Failed after {max_retries} attempts: {last_err}")


def save_artifact(filename: str, r: requests.Response, start: str, end: str,
                  attempt: int, req_info: dict) -> dict:
    path = OUT_DIR / filename
    raw = r.content
    digest = sha256_bytes(raw)
    if r.status_code == 200:
        path.write_bytes(raw)
    meta = {
        "source_id": str(SOURCE_ID),
        "forecast_sha256": FORECAST_SHA256,
        "file": filename if r.status_code == 200 else None,
        "request": req_info,
        "final_url": r.url,
        "status": r.status_code,
        "content_type": r.headers.get("content-type"),
        "bytes": len(raw),
        "sha256": digest,
        "attempts": attempt,
        "start_utc": start,
        "end_utc": end,
    }
    meta_path = OUT_DIR / (filename + ".meta.json")
    meta_path.write_text(json.dumps(meta, indent=2) + "\n")
    return meta


def main():
    s = requests.Session()
    s.headers["User-Agent"] = "epic211904757-rvs211-research/1.0"
    receipts = []

    # 1. Flatiron Institute Bhumi (official Gaia DR4 Partner Data Center mirror)
    bhumi_jobs = [
        ("bhumi_dr4_rvs_mean.json", f"https://bhumi.flatironinstitute.org/dr4/api/rvs/{SOURCE_ID}"),
        ("bhumi_dr4_rvs_epoch_spectra.json", f"https://bhumi.flatironinstitute.org/dr4/api/epoch_spectra/rvs/{SOURCE_ID}"),
        ("bhumi_dr4_source.json", f"https://bhumi.flatironinstitute.org/dr4/api/source/{SOURCE_ID}"),
    ]
    for fname, url in bhumi_jobs:
        print(f"Fetching {url} -> {fname}")
        try:
            r, st, en, att = fetch_with_backoff(s, "GET", url, timeout=60)
            meta = save_artifact(fname, r, st, en, att, {"method": "GET", "url": url})
            print(f"  status={meta['status']} bytes={meta['bytes']} sha256={meta['sha256'][:16]}...")
            receipts.append(meta)
        except Exception as e:
            print(f"  ERROR: {e}")
            receipts.append({"file": fname, "request": {"method": "GET", "url": url}, "error": str(e), "utc": utc_now()})
        time.sleep(1.0)

    # 2. Gaia@AIP TAP (official Gaia DR4 Partner Data Center) - RVS epoch parameter & transit tables
    aip_tap = "https://gaia.aip.de/tap/sync"
    aip_tables = [
        "rvs_epoch_parameters_single",
        "rvs_epoch_parameters_double",
        "rvs_transit_description",
        "onboard_detection_rvs",
        "rv_constrained_single_systems",
        "rv_constrained_multiple_systems",
        "all_source_rvs",
    ]
    for tbl in aip_tables:
        query = f"SELECT * FROM gaiadr4.{tbl} WHERE source_id={SOURCE_ID}"
        fname = f"aip_{tbl}.csv"
        params = {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": query,
        }
        print(f"Querying AIP gaiadr4.{tbl} -> {fname}")
        try:
            r, st, en, att = fetch_with_backoff(s, "GET", aip_tap, params=params, timeout=60)
            meta = save_artifact(fname, r, st, en, att, {"method": "GET", "url": aip_tap, "params": params})
            print(f"  status={meta['status']} bytes={meta['bytes']} sha256={meta['sha256'][:16]}...")
            receipts.append(meta)
        except Exception as e:
            print(f"  ERROR: {e}")
            receipts.append({"file": fname, "request": {"method": "GET", "url": aip_tap, "params": params}, "error": str(e), "utc": utc_now()})
        time.sleep(1.0)

    receipt_path = OUT_DIR / "receipts.json"
    receipt_path.write_text(json.dumps({
        "generated_utc": utc_now(),
        "source_id": str(SOURCE_ID),
        "forecast_sha256": FORECAST_SHA256,
        "receipts": receipts,
    }, indent=2) + "\n")
    print(f"Wrote {receipt_path}")


if __name__ == "__main__":
    main()
