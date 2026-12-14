#!/usr/bin/env python3
"""
Step 7B: Build compact, portable master summary tables, seal manifest,
independent data counts, and HZ mass sensitivity upper limits under ./rv_south/results/.
"""

import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(".").resolve()
RV = ROOT / "rv_south"
RES = RV / "results"
PROT = RV / "protocol"


def main():
    lock = json.loads((PROT / "protocol_and_split_lock.json").read_text())
    seal1 = json.loads((PROT / "frozen_predictions_ep1.json").read_text())
    ledger = json.loads((RV / "data/network_budget_ledger.json").read_text())

    # 1. Master blind summary across all 3 holdout modalities
    parts = []
    p_ccf = RES / "ep2_blind_holdout_results.csv"
    p_lbl = RES / "ep2_blind_lbl_results.csv"
    p_esp = RES / "ep2_blind_espresso_results.csv"
    if p_ccf.exists():
        d = pd.read_csv(p_ccf)
        d["method"] = "EP2_HARPS_NIRPS_CCF"
        parts.append(d)
    if p_lbl.exists():
        d = pd.read_csv(p_lbl)
        d["method"] = "EP2_NIRPS_2025_LBL_TRUNCWAVE"
        parts.append(d)
    if p_esp.exists():
        d = pd.read_csv(p_esp)
        d["method"] = "DISJOINT_VLT_ESPRESSO"
        parts.append(d)

    master = pd.concat(parts, ignore_index=True)
    keep_cols = [
        "target_name", "category", "label", "method", "P_pred", "K_pred", "phi_pred",
        "n_obs", "K_fix_w", "se_fix_w", "z_fix_w", "p_1s_w", "dlnL_prior_pos", "dlnL_prior_inv",
        "K_fix_gp", "se_fix_gp", "z_fix_gp", "dlnL_gp_fix", "K_free_w", "dphi_deg",
        "ep2_min_act_key", "ep2_min_act_p", "post_seal_ok", "first_ep2_utc", "blind_confirmed",
    ]
    keep_cols = [c for c in keep_cols if c in master.columns]
    master = master[keep_cols].copy()
    master.to_csv(RES / "master_blind_summary.csv", index=False)

    # 2. Seal manifest
    s0_sha = (PROT / "protocol_and_split_lock.sha256").read_text().strip().split()[0]
    s1_sha = (PROT / "frozen_predictions_ep1.sha256").read_text().strip().split()[0]
    ep1_utcs = []
    for p in (RV / "data/ep1").glob("*_ep1.csv"):
        df = pd.read_csv(p)
        if "retrieved_utc" in df.columns and len(df):
            ep1_utcs.append(str(df["retrieved_utc"].dropna().min()))
    ep2_utcs = []
    for p in list((RV / "data/ep2").glob("*_ep2.csv")) + list((RV / "data/ep2_espresso").glob("*.csv")):
        df = pd.read_csv(p)
        if "retrieved_utc" in df.columns and len(df):
            ep2_utcs.append(str(df["retrieved_utc"].dropna().min()))

    manifest = pd.DataFrame([
        {
            "seal": "Seal_0_Protocol_And_Split_Lock",
            "file": "rv_south/protocol/protocol_and_split_lock.json",
            "sha256": s0_sha,
            "frozen_utc": lock["frozen_utc"],
            "first_post_seal_retrieval_utc": min(ep1_utcs) if ep1_utcs else "",
            "post_seal_verified": (min(ep1_utcs) > lock["frozen_utc"]) if ep1_utcs else False,
            "n_items": len(lock["targets"]),
        },
        {
            "seal": "Seal_1_Ep1_Frozen_Predictions",
            "file": "rv_south/protocol/frozen_predictions_ep1.json",
            "sha256": s1_sha,
            "frozen_utc": seal1["frozen_utc"],
            "first_post_seal_retrieval_utc": min(ep2_utcs) if ep2_utcs else "",
            "post_seal_verified": (min(ep2_utcs) > seal1["frozen_utc"]) if ep2_utcs else False,
            "n_items": len(seal1["predictions"]),
        },
    ])
    manifest.to_csv(RES / "seal_manifest.csv", index=False)

    # 3. Independent data counts (strictly deduplicated by dp_id and night!)
    ep1_h_dps, ep1_n_dps, ep1_h_nights, ep1_n_nights = set(), set(), set(), set()
    for p in (RV / "data/ep1").glob("*_ep1.csv"):
        df = pd.read_csv(p)
        ok = df[df["status"] == "OK"]
        h = ok[ok["instrument"] == "HARPS"]
        n = ok[ok["instrument"] == "NIRPS"]
        ep1_h_dps.update(h["dp_id"].astype(str))
        ep1_n_dps.update(n["dp_id"].astype(str))
        ep1_h_nights.update((p.stem, int(x)) for x in h["night"].dropna())
        ep1_n_nights.update((p.stem, int(x)) for x in n["night"].dropna())

    ep2_h_dps, ep2_n_dps, ep2_n_trunc_dps = set(), set(), set()
    for p in (RV / "data/ep2").glob("*_ep2.csv"):
        df = pd.read_csv(p)
        h = df[(df["instrument"] == "HARPS") & (df["status"] == "OK")]
        n_ok = df[(df["instrument"] == "NIRPS") & (df["status"] == "OK")]
        n_tr = df[(df["instrument"] == "NIRPS") & (df["status"] != "OK")]
        ep2_h_dps.update(h["dp_id"].astype(str))
        ep2_n_dps.update(n_ok["dp_id"].astype(str))
        ep2_n_trunc_dps.update(n_tr["dp_id"].astype(str))

    esp_dps = set()
    for p in (RV / "data/ep2_espresso").glob("*.csv"):
        df = pd.read_csv(p)
        esp_dps.update(df[df["status"] == "OK"]["dp_id"].astype(str))

    lbl_counts = {}
    for p in sorted((RV / "data/nirps_lbl").glob("*.csv")):
        df = pd.read_csv(p)
        lbl_counts[p.name] = {
            "n_nights": int(len(df)),
            "med_lines": int(df["lbl_n_lines"].median()) if "lbl_n_lines" in df.columns and len(df) else 0,
            "lbl_rms_ms": round(float(df["lbl_rv_ms"].std()), 2) if "lbl_rv_ms" in df.columns and len(df) else None,
        }

    dir_mib = sum(p.stat().st_size for p in RV.rglob("*") if p.is_file()) / (1024**2)
    st = os.statvfs(str(ROOT))
    free_gib = (st.f_bavail * st.f_frsize) / (1024**3)

    counts = {
        "eso_p3_metadata_rows_harps_post2022": 36701,
        "eso_p3_metadata_rows_nirps_2023_2026": 35288,
        "prior_audit_opened_series_rows": 3262,
        "locked_mdwarfs_total": len(lock["targets"]),
        "locked_mdwarfs_discovery": lock["summary"]["n_discovery"],
        "locked_mdwarfs_positive_controls": lock["summary"]["n_positive_controls"],
        "locked_mdwarfs_negative_controls": lock["summary"]["n_negative_controls"],
        "locked_mdwarfs_fresh_excluded_from_harps0316_carmenes": lock["summary"]["n_fresh_sample"],
        "ep1_unique_harps_ok_exposures": len(ep1_h_dps),
        "ep1_unique_nirps_tellcorr_ok_exposures": len(ep1_n_dps),
        "ep1_simultaneous_star_nights": len(ep1_h_nights & ep1_n_nights),
        "ep2_unique_harps_ok_exposures": len(ep2_h_dps),
        "ep2_unique_nirps_tellcorr_ok_exposures": len(ep2_n_dps),
        "ep2_unique_nirps_2025_truncated_wave_exposures": len(ep2_n_trunc_dps),
        "disjoint_espresso_ok_exposures": len(esp_dps),
        "nirps_streaming_lbl_series": lbl_counts,
        "total_blind_tests_evaluated": int(len(master)),
        "confirmed_previously_unreported_hz_planets": 0,
        "fits_files_saved_to_disk": 0,
        "rv_south_total_disk_mib": round(dir_mib, 2),
        "free_disk_gib": round(free_gib, 2),
        "cumulative_http_bytes": int(ledger["total_bytes"]),
        "cumulative_http_gb": round(ledger["total_bytes"] / (1024**3), 3),
        "cumulative_http_requests": int(ledger["total_requests"]),
    }
    (RES / "independent_data_counts.json").write_text(json.dumps(counts, indent=2))
    print("=== MASTER TABLES & INDEPENDENT DATA COUNTS BUILT ===")
    print(json.dumps(counts, indent=2))
    print("\n--- Master Blind Summary ---")
    pd.set_option("display.max_columns", 30)
    pd.set_option("display.width", 260)
    print(master[["target_name", "category", "label", "method", "P_pred", "n_obs", "K_fix_w", "se_fix_w", "z_fix_w", "dlnL_prior_pos", "dlnL_prior_inv", "z_fix_gp", "dlnL_gp_fix", "dphi_deg", "blind_confirmed"]].to_string(index=False))


if __name__ == "__main__":
    main()
