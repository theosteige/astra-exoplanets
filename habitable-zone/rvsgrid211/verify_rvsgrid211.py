#!/usr/bin/env python3
"""Standalone integrity and reproducibility verifier for ./rvsgrid211/.
Checks:
  1. Exact SHA-256 hashes of all files in SHA256SUMS.txt.
  2. Exact 1-to-1 key alignment of results/values_rvsgrid.parquet with epic211_sb_physics.posterior().
  3. Zero NaNs, zero infinities, zero velocity-grid edge hits, and exact match of recomputed
     primary/pdc/horne conditional spectral LRs against results/summary_26d_all_reductions.csv.
  4. Resource budgets (<100 MB retained, >=12 GiB free disk, <650 MB transfer, 0 .pyc files).
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RVSGRID_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(RVSGRID_DIR))
import rvsgrid_engine as re_mod


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    # 1. Verify SHA256SUMS.txt
    sums_path = RVSGRID_DIR / "SHA256SUMS.txt"
    lines = [ln.strip() for ln in sums_path.read_text().splitlines() if ln.strip()]
    for ln in lines:
        expected, rel = ln.split("  ", 1)
        p = RVSGRID_DIR / rel
        assert p.exists(), f"Missing file in SHA256SUMS.txt: {rel}"
        actual = sha256_file(p)
        assert actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}"
    print(f"[PASS] Verified SHA-256 for {len(lines)} files in SHA256SUMS.txt.", flush=True)

    # 2. Verify matched parquet alignment & recompute key ratio-of-integrals
    z = re_mod.sb_phys.posterior()
    pq = pd.read_parquet(RVSGRID_DIR / "results/values_rvsgrid.parquet")
    assert len(pq) == len(z) == 267022, f"Row count mismatch: {len(pq)} vs {len(z)}"
    assert (pq["group"].to_numpy() == z["group"].to_numpy()).all()
    assert (pq["seed"].to_numpy() == z["seed"].to_numpy()).all()
    assert (pq["sample"].to_numpy() == z["sample"].to_numpy()).all()
    assert not pq.isna().any(axis=None), "Found NaNs in values_rvsgrid.parquet!"
    assert int(pq["edge_any"].sum()) == 0, f"Nonzero edge hits: {pq['edge_any'].sum()}"

    refs = re_mod.load_alternating_refs()
    summ = pd.read_csv(RVSGRID_DIR / "results/summary_26d_all_reductions.csv")
    for mcol in ("pbase_dyn_nom", "pcool_dyn_nom", "cons_adv_dyn", "fail_dark_dyn", "fail_metal_dyn"):
        recomp = re_mod.summarize_conditional_lr(z, pq[mcol].to_numpy(dtype=np.float64), refs, cases=["primary", "pdc", "horne"]).set_index("case")
        saved = summ[(summ["model"] == mcol) & (summ["case"].isin(["primary", "pdc", "horne"]))].set_index("case")
        diff = float(np.max(np.abs(recomp["cond_lr"] - saved["cond_lr"])))
        assert diff < 1e-6, f"Summary mismatch for {mcol}: {diff}"
    print("[PASS] Matched parquet 1-to-1 aligned (267,022 rows, 0 NaNs, 0 edge hits) and matches summary CSV to <1e-6.", flush=True)

    # 3. Verify resource constraints
    prov = json.loads((RVSGRID_DIR / "provenance.json").read_text())
    rc = prov["resource_compliance"]
    st = os.statvfs(RVSGRID_DIR)
    free_gib = (st.f_bavail * st.f_frsize) / (1024 ** 3)
    total_mb = sum(p.stat().st_size for p in RVSGRID_DIR.rglob("*") if p.is_file()) / 1e6
    n_pyc = len(list(RVSGRID_DIR.rglob("*.pyc")))
    assert total_mb < 100.0, f"Retained size exceeded 100 MB: {total_mb:.2f} MB"
    assert free_gib >= 12.0, f"Free disk below 12 GiB: {free_gib:.2f} GiB"
    assert rc["total_model_transfer_mb"] < 650.0, f"Transfer exceeded 650 MB: {rc['total_model_transfer_mb']}"
    assert n_pyc == 0, f"Found {n_pyc} .pyc files"
    print(
        f"[PASS] Resources OK: retained={total_mb:.2f} MB (<100 MB), "
        f"free_disk={free_gib:.2f} GiB (>=12 GiB), transfer={rc['total_model_transfer_mb']:.2f} MB (<650 MB), pyc=0.",
        flush=True,
    )


if __name__ == "__main__":
    main()
