#!/usr/bin/env python3
"""
Step 05: Fetch STRICTLY Epoch 1 (Discovery) NEID L2 RVs from IPAC neidl2 TAP.
ENFORCES:
  1) Seal 1 (protocol/protocol_and_split_lock.json + .sha256) MUST exist and verify!
  2) Queries ONLY the exact locked ep1_cntr_ids (ZERO ep2_cntr_ids ever requested!).
  3) Asserts every returned row's cntr is strictly in ep1_cntr_ids and strictly NOT in ep2_cntr_ids.
  4) Computes exact analytic BERV (KPNO/WIYN) via astropy for every exposure.
  5) Logs exact bytes, URL, and SHA-256 in audit/network_budget_ledger.json.
No personal paths in any output.
"""
import hashlib
import io
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time

ROOT = Path(__file__).resolve().parent.parent
PROTO_DIR = ROOT / "protocol"
AUDIT_DIR = ROOT / "audit"
DATA_EP1 = ROOT / "data/ep1"
DATA_EP1.mkdir(parents=True, exist_ok=True)

NEID_TAP = "https://neid.ipac.caltech.edu/TAP/sync"
KPNO = EarthLocation.of_site("Kitt Peak")

RV_COLS = [
    "cntr", "expid", "l2pid", "l2filename", "l2filepath", "swversion",
    "obsdate", "obsmjd", "exptime", "obsmode", "calobj", "skyobj",
    "extsnr", "seeing", "airmass", "flagged", "rejected", "l2infobits",
    "ccfjdsum", "ccfrvmod", "ccfrvsum", "dvrms", "ccfnoise", "ccflines", "driftval",
]


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def verify_seal1():
    lock_p = PROTO_DIR / "protocol_and_split_lock.json"
    sha_p = PROTO_DIR / "protocol_and_split_lock.sha256"
    assert lock_p.exists() and sha_p.exists(), "Seal 1 missing! Run 04_lock_protocol_and_splits.py first."
    expected = sha_p.read_text().strip().split()[0]
    actual = hashlib.sha256(lock_p.read_bytes()).hexdigest()
    assert expected == actual, f"Seal 1 SHA-256 MISMATCH: {expected} != {actual}"
    print(f"[SEAL 1 VERIFIED] {actual}", flush=True)
    return json.loads(lock_p.read_bytes())


def safe_slug(name: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in name).strip("_")


def compute_berv_kms(ra_deg: float, dec_deg: float, bjd_arr: np.ndarray) -> np.ndarray:
    sc = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
    valid = np.isfinite(bjd_arr) & (bjd_arr > 2400000.0)
    out = np.full(len(bjd_arr), np.nan)
    if np.any(valid):
        t = Time(bjd_arr[valid], format="jd", scale="tdb")
        berv = sc.radial_velocity_correction(kind="barycentric", obstime=t, location=KPNO)
        out[valid] = berv.to_value(u.km / u.s)
    return out


def main():
    lock = verify_seal1()
    ledger_p = AUDIT_DIR / "network_budget_ledger.json"
    ledger = json.loads(ledger_p.read_text())

    # Collect ALL locked ep1_cntr_ids and ep2_cntr_ids globally to assert zero leakage
    all_ep1_ids = {}
    all_ep2_ids = set()
    for t in lock["targets"]:
        for c in t["ep1_cntr_ids"]:
            all_ep1_ids[int(c)] = t["cluster_id"]
        for c in t["ep2_cntr_ids"]:
            all_ep2_ids.add(int(c))
    assert set(all_ep1_ids.keys()).isdisjoint(all_ep2_ids), "CRITICAL: Global Ep1/Ep2 cntr overlap!"

    print(f"[EP1 FETCH] Fetching ONLY {len(all_ep1_ids)} locked Epoch 1 exposures across {len(lock['targets'])} stars "
          f"({len(all_ep2_ids)} Ep2 exposures remain strictly sealed)...", flush=True)

    # Batch query by cntr IN (...) in chunks of 400 cntr IDs (strictly Ep1 IDs ONLY!)
    ep1_list = sorted(all_ep1_ids.keys())
    chunks = []
    cols_sql = ", ".join(RV_COLS)
    sess = requests.Session()
    tot_bytes = 0
    for i in range(0, len(ep1_list), 400):
        batch = ep1_list[i:i + 400]
        assert set(batch).isdisjoint(all_ep2_ids), "CRITICAL: Ep2 ID in query batch!"
        in_clause = ",".join(str(x) for x in batch)
        q = f"SELECT {cols_sql} FROM neidl2 WHERE cntr IN ({in_clause}) ORDER BY obsmjd ASC"
        r = sess.post(
            NEID_TAP,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
            timeout=60,
        )
        r.raise_for_status()
        raw = r.content
        tot_bytes += len(raw)
        df_b = pd.read_csv(io.BytesIO(raw), low_memory=False)
        # Strict post-fetch assertion!
        ret_ids = set(df_b["cntr"].astype(int).tolist())
        assert ret_ids.issubset(set(batch)), "Unexpected cntr returned!"
        assert ret_ids.isdisjoint(all_ep2_ids), "CRITICAL: Ep2 ID returned!"
        chunks.append(df_b)
        ledger["total_bytes"] += len(raw)
        ledger["requests"].append({
            "utc": utc_now(),
            "label": f"neidl2_ep1_rv_batch_{i//400:02d}",
            "url": NEID_TAP,
            "query_summary": f"SELECT {len(RV_COLS)} cols FROM neidl2 WHERE cntr IN ({len(batch)} locked Ep1 IDs)",
            "bytes": len(raw),
            "rows": len(df_b),
            "response_sha256": hashlib.sha256(raw).hexdigest(),
        })
        time.sleep(0.2)

    all_ep1_df = pd.concat(chunks, ignore_index=True)
    all_ep1_df["cluster_id"] = all_ep1_df["cntr"].astype(int).map(all_ep1_ids)
    print(f"[EP1 FETCH] Retrieved {len(all_ep1_df)}/{len(all_ep1_ids)} Ep1 rows ({tot_bytes/1e6:.2f} MB total).", flush=True)

    # Save one compact CSV per star under data/ep1/
    summary = []
    for t in lock["targets"]:
        cid = int(t["cluster_id"])
        nm = t["best_name"]
        slug = f"cl{cid:04d}_{safe_slug(nm)}"
        sub = all_ep1_df[all_ep1_df["cluster_id"] == cid].sort_values("obsmjd").reset_index(drop=True)
        # Verify strict chronological bound
        assert set(sub["cntr"].astype(int)).issubset(set(t["ep1_cntr_ids"]))
        assert set(sub["cntr"].astype(int)).isdisjoint(set(t["ep2_cntr_ids"]))
        bjd_use = pd.to_numeric(sub["ccfjdsum"], errors="coerce").fillna(
            pd.to_numeric(sub["obsmjd"], errors="coerce") + 2400000.5 + pd.to_numeric(sub["exptime"], errors="coerce").fillna(0.0) / 172800.0
        )
        sub["bjd_tdb"] = bjd_use
        sub["berv_kms"] = compute_berv_kms(t["ra_deg"], t["dec_deg"], bjd_use.to_numpy())
        sub["rv_mod_ms"] = pd.to_numeric(sub["ccfrvmod"], errors="coerce") * 1000.0
        sub["rv_sum_ms"] = pd.to_numeric(sub["ccfrvsum"], errors="coerce") * 1000.0
        sub["dvrms_ms"] = pd.to_numeric(sub["dvrms"], errors="coerce") * 1000.0
        sub["ccfnoise_ms"] = pd.to_numeric(sub["ccfnoise"], errors="coerce") * 1000.0
        sub["night_int"] = np.floor(sub["obsmjd"].astype(float)).astype(int)
        out_csv = DATA_EP1 / f"{slug}_ep1.csv"
        sub.to_csv(out_csv, index=False)

        valid_rv = sub["rv_mod_ms"].notna() & (sub["dvrms_ms"] > 0) & (sub["extsnr"] >= 10.0)
        rv_v = sub.loc[valid_rv, "rv_mod_ms"].to_numpy()
        mad_v = 1.4826 * float(np.median(np.abs(rv_v - np.median(rv_v)))) if len(rv_v) else np.nan
        med_err = float(np.median(sub.loc[valid_rv, "dvrms_ms"])) if len(rv_v) else np.nan
        summary.append({
            "cluster_id": cid, "best_name": nm, "slug": slug, "role": t["role"],
            "n_ep1_exp": len(sub), "n_valid_rv": int(valid_rv.sum()),
            "n_valid_nights": int(sub.loc[valid_rv, "night_int"].nunique()),
            "med_dvrms_ms": round(med_err, 3) if np.isfinite(med_err) else np.nan,
            "raw_mad_ms": round(mad_v, 3) if np.isfinite(mad_v) else np.nan,
            "file": f"data/ep1/{slug}_ep1.csv",
        })

    ledger_p.write_text(json.dumps(ledger, indent=2) + "\n")
    s_df = pd.DataFrame(summary)
    s_df.to_csv(DATA_EP1 / "_ep1_fetch_summary.csv", index=False)
    print("\n=== EP1 FETCH SUMMARY (sorted by raw_mad_ms) ===", flush=True)
    print(s_df.sort_values("med_dvrms_ms")[["cluster_id", "best_name", "role", "n_valid_nights", "med_dvrms_ms", "raw_mad_ms"]].to_string(index=False), flush=True)
    print(f"\nCumulative network transfer: {ledger['total_bytes']/1e6:.2f} MB / 2500.00 MB", flush=True)


if __name__ == "__main__":
    main()
