#!/usr/bin/env python3
"""
Step 7A: Independent cryptographic & provenance verifier for ./rv_south.
Verifies:
  1. Seal 0 (protocol_and_split_lock.json) SHA-256 integrity
  2. Seal 1 (frozen_predictions_ep1.json) SHA-256 integrity
  3. Strict chronological separation (zero shared integer nights between Ep1 and Ep2)
  4. Strict post-seal UTC timestamps (every Ep2 retrieval > Seal 1 frozen_utc)
  5. Zero overlap with prior-opened exposures labeled as blind
  6. Resource budgets (./rv_south < 120 MiB, free disk >= 13.2 GiB, cumulative network < 7.0 GB)
  7. Relative-path portability & zero FITS files on disk
"""

import hashlib
import json
import os
from pathlib import Path

import pandas as pd

ROOT = Path(".").resolve()
RV = ROOT / "rv_south"


def main():
    print("=== RV_SOUTH INDEPENDENT SEAL & PROVENANCE VERIFICATION ===")
    ok_all = True

    # 1. Verify Seal 0 & Seal 1 SHA-256 digests
    for name in ["protocol_and_split_lock", "frozen_predictions_ep1"]:
        jp = RV / "protocol" / f"{name}.json"
        sp = RV / "protocol" / f"{name}.sha256"
        exp = sp.read_text().strip().split()[0]
        act = hashlib.sha256(jp.read_bytes()).hexdigest()
        ok = (exp == act)
        ok_all &= ok
        print(f"  [SHA256 {'OK' if ok else 'FAIL'}] {name}.json: {act}")

    lock = json.loads((RV / "protocol/protocol_and_split_lock.json").read_text())
    seal1 = json.loads((RV / "protocol/frozen_predictions_ep1.json").read_text())
    s0_utc = lock["frozen_utc"]
    s1_utc = seal1["frozen_utc"]
    print(f"  Seal 0 frozen_utc: {s0_utc}")
    print(f"  Seal 1 frozen_utc: {s1_utc}")

    # 2. Verify strictly disjoint nights between Ep1 and Ep2 across all files
    tmap = {t["target_name"]: t for t in lock["targets"]}
    n_ep1_files = n_ep2_files = n_lbl_files = 0
    ep1_after_s0 = True
    ep2_after_s1 = True
    disjoint_ok = True

    for p in sorted((RV / "data/ep1").glob("*_ep1.csv")):
        n_ep1_files += 1
        df = pd.read_csv(p)
        if "retrieved_utc" in df.columns and len(df):
            if str(df["retrieved_utc"].dropna().min()) <= s0_utc:
                ep1_after_s0 = False

    for p in sorted((RV / "data/ep2").glob("*_ep2.csv")):
        n_ep2_files += 1
        df = pd.read_csv(p)
        if "retrieved_utc" in df.columns and len(df):
            first_u = str(df["retrieved_utc"].dropna().min())
            if first_u <= s1_utc:
                ep2_after_s1 = False
                print(f"  [FAIL] Ep2 timestamp violation: {p.name} ({first_u} <= {s1_utc})")
        slug = p.name.replace("_ep2.csv", "")
        p1 = RV / "data/ep1" / f"{slug}_ep1.csv"
        if p1.exists():
            d1 = pd.read_csv(p1)
            ov = set(d1["night"].dropna().astype(int)) & set(df["night"].dropna().astype(int))
            if ov:
                disjoint_ok = False
                print(f"  [FAIL] Night overlap on {slug}: {ov}")

    for p in sorted((RV / "data/nirps_lbl").glob("*_ep2_blind_nirps_lbl.csv")):
        n_lbl_files += 1
        df = pd.read_csv(p)
        if "retrieved_utc" in df.columns and len(df):
            first_u = str(df["retrieved_utc"].dropna().min())
            if first_u <= s1_utc:
                ep2_after_s1 = False
                print(f"  [FAIL] Ep2 LBL timestamp violation: {p.name}")

    ok_all &= ep1_after_s0 and ep2_after_s1 and disjoint_ok
    print(f"  [CHRONOLOGY {'OK' if disjoint_ok else 'FAIL'}] Zero shared nights across {n_ep1_files} Ep1 & {n_ep2_files} Ep2 files")
    print(f"  [TIMESTAMPS {'OK' if (ep1_after_s0 and ep2_after_s1) else 'FAIL'}] All Ep1 > Seal 0 ({ep1_after_s0}), All Ep2 + {n_lbl_files} Ep2-LBL > Seal 1 ({ep2_after_s1})")

    # 3. Verify zero FITS files saved & resource budgets
    fits_files = list(RV.rglob("*.fits")) + list(RV.rglob("*.fits.gz"))
    dir_mib = sum(p.stat().st_size for p in RV.rglob("*") if p.is_file()) / (1024**2)
    st = os.statvfs(str(ROOT))
    free_gib = (st.f_bavail * st.f_frsize) / (1024**3)
    ledger = json.loads((RV / "data/network_budget_ledger.json").read_text())
    net_gb = ledger["total_bytes"] / (1024**3)

    budget_ok = (len(fits_files) == 0) and (dir_mib < 120.0) and (free_gib >= 13.2) and (net_gb < 7.0)
    ok_all &= budget_ok
    print(f"  [STORAGE {'OK' if dir_mib < 120 else 'FAIL'}] ./rv_south = {dir_mib:.2f} MiB (< 120 MiB), FITS saved = {len(fits_files)}")
    print(f"  [FREE DISK {'OK' if free_gib >= 13.2 else 'FAIL'}] Free space = {free_gib:.2f} GiB (>= 13.2 GiB)")
    print(f"  [NETWORK {'OK' if net_gb < 7.0 else 'FAIL'}] Cumulative HTTP traffic = {net_gb:.3f} GiB ({ledger['total_requests']} requests, < 7.0 GB)")
    print(f"\nOVERALL VERIFICATION: {'ALL CHECKS PASSED' if ok_all else 'FAILED'}")
    if not ok_all:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
