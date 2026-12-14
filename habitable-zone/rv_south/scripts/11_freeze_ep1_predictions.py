#!/usr/bin/env python3
"""
Step 6A: Cryptographically freeze Seal 1 (frozen_predictions_ep1.json + .sha256)
STRICTLY BEFORE fetching a single byte of any Epoch 2 held-out exposure!

Freezes exact (P_pred, a_cos, b_sin, K_pred, phi_pred, t_ref=2460000.0) for:
  - 3 pre-registered promoted Epoch 1 HZ candidates (GJ3618 6.3521d, GJ581 46.9408d, GJ643 21.4306d)
  - 3 exploratory NIRPS-LBL Ep1 HZ leads on our two freshest cool M dwarfs (GJ3737 45.977d & 18.265d; GJ3618 19.149d)
  - 10 positive known-planet controls (spanning HZ Earth-mass Proxima b, GJ 581 c, GJ 682 b, GJ 367 d, HN Lib b, GJ 229 c, plus GJ 581 b, GJ 367 c, TOI-406 c, Barnard b)
  - 2 negative/activity controls (GJ 1 61.4605d, HD 165222 43.6659d)
"""

import hashlib
import importlib.util
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(".").resolve()
PROT_DIR = ROOT / "rv_south" / "protocol"
RES_DIR = ROOT / "rv_south" / "results"
DATA_EP2 = ROOT / "rv_south" / "data" / "ep2"

LOCK_PATH = PROT_DIR / "protocol_and_split_lock.json"
LOCK_SHA = PROT_DIR / "protocol_and_split_lock.sha256"

s8 = importlib.util.spec_from_file_location("ep1", ROOT / "rv_south/scripts/08_ep1_discovery_and_gp.py")
ep1 = importlib.util.module_from_spec(s8); s8.loader.exec_module(ep1)

T_REF = 2460000.0


def fit_lbl_vec(csv_path: Path, P: float):
    df = pd.read_csv(csv_path)
    t, y, e = df["bjd"].to_numpy(), df["lbl_rv_ms"].to_numpy(), df["lbl_err_ms"].to_numpy()
    w = 2.0 * np.pi * (t - T_REF) / P
    X = np.column_stack([np.ones(len(t)), np.cos(w), np.sin(w)])
    _, b, c, _, _ = ep1.profile_white_lnL(t, y, e, np.zeros(len(t), int), X)
    a_c, b_s = float(b[-2]), float(b[-1])
    return a_c, b_s, float(np.hypot(a_c, b_s)), float(np.rad2deg(np.arctan2(b_s, a_c)))


def main():
    # Hard pre-seal guard: assert ZERO Ep2 files exist on disk!
    if DATA_EP2.exists():
        ep2_files = [p for p in DATA_EP2.iterdir() if p.is_file()]
        assert len(ep2_files) == 0, f"PRE-SEAL VIOLATION: Ep2 files already exist: {ep2_files}"

    exp0 = LOCK_SHA.read_text().strip().split()[0]
    act0 = hashlib.sha256(LOCK_PATH.read_bytes()).hexdigest()
    assert exp0 == act0, "Seal 0 mismatch"

    df_pos = pd.read_csv(RES_DIR / "ep1_positive_controls.csv")
    df_hz = pd.read_csv(RES_DIR / "ep1_hz_candidates_all.csv")

    predictions = []

    # 1. Pre-registered promoted Ep1 HZ leads
    prom = df_hz[df_hz["status"] == "PROMOTED"]
    for _, r in prom.iterrows():
        a_c, b_s = float(r["a_cos_gp"]), float(r["b_sin_gp"])
        K = float(np.hypot(a_c, b_s))
        phi = float(np.rad2deg(np.arctan2(b_s, a_c)))
        note = ""
        if r["target_name"] == "GJ3618":
            note = "Pre-registered CCF+HARPS promoted lead (2.62 Me Opt HZ); Ep1 6531-line NIRPS LBL gave K=0.81+/-0.50 m/s (intra-epoch tension flagged prior to Ep2)."
        elif r["target_name"] == "GJ581":
            note = "Pre-registered JOINT promoted lead (4.78 Me Cons HZ); caution: near P_rot/3 of 140 d FWHM period (N_bis p=0.0056)."
        elif r["target_name"] == "GJ643":
            note = "Pre-registered NIRPS promoted lead (7.09 Me Cons HZ); caution: HARPS/NIRPS 87 deg phase offset & BERV p=0.0056; Ep2 > MJD 60570 strictly unopened."
        predictions.append({
            "target_name": str(r["target_name"]),
            "category": "promoted_hz",
            "label": f"{r['target_name']} {r['P_ep1']:.2f}d",
            "P_pred": round(float(r["P_ep1"]), 5),
            "a_cos": round(a_c, 4),
            "b_sin": round(b_s, 4),
            "K_pred": round(K, 3),
            "phi_pred_deg": round(phi, 2),
            "msini_pred_Me": float(r["msini_gp_Me"]),
            "hz_zone": str(r["hz_zone"]),
            "ep1_dlnL_w": float(r["dlnL_w"]),
            "ep1_dlnL_gp": float(r["dlnL_gp"]),
            "note": note,
        })

    # 2. Exploratory 6,500-line NIRPS-LBL Ep1 HZ leads (GJ3737 & GJ3618)
    for tname, P_lbl, ms_est, hz_z, csv_p, desc in [
        ("GJ3737", 45.9770, 3.79, "OPT_HZ", ROOT / "rv_south/data/nirps_lbl/GJ3737_ep1_nirps_lbl.csv", "Fresh M4V 6786-line NIRPS LBL Ep1 peak (dlnL_w=8.05, dlnL_gp=4.08)"),
        ("GJ3737", 18.2650, 2.81, "CONS_HZ", ROOT / "rv_south/data/nirps_lbl/GJ3737_ep1_nirps_lbl.csv", "Fresh M4V 6786-line NIRPS LBL Ep1 peak (<=3 Me Cons HZ, dlnL_w=7.13, dlnL_gp=4.49)"),
        ("GJ3618", 19.1490, 1.94, "CONS_HZ", ROOT / "rv_south/data/nirps_lbl/GJ3618_ep1_nirps_lbl.csv", "Fresh M5.5V 6531-line NIRPS LBL Ep1 top HZ peak (1.94 Me, dlnL_w=5.78)"),
    ]:
        a_c, b_s, K, phi = fit_lbl_vec(csv_p, P_lbl)
        predictions.append({
            "target_name": tname,
            "category": "lbl_hz_lead",
            "label": f"{tname} LBL {P_lbl:.2f}d",
            "P_pred": P_lbl,
            "a_cos": round(a_c, 4),
            "b_sin": round(b_s, 4),
            "K_pred": round(K, 3),
            "phi_pred_deg": round(phi, 2),
            "msini_pred_Me": ms_est,
            "hz_zone": hz_z,
            "ep1_dlnL_w": None,
            "ep1_dlnL_gp": None,
            "note": desc,
        })

    # 3. Positive known-planet controls (exact Ep1 fitted phase & period!)
    want_pos = {
        "Proxima Cen b", "GJ 581 b", "GJ 581 c", "GJ 682 b", "GJ 367 c", "GJ 367 d",
        "TOI-406 c", "HN Lib b", "Barnard b", "GJ 229 c",
    }
    for _, r in df_pos.iterrows():
        if str(r["planet_name"]) not in want_pos:
            continue
        # Use white-jitter joint phase/amp for clean controls (matches GP closely; use GP for GJ 229 c & Barnard b)
        use_gp_vec = str(r["planet_name"]) in {"Barnard b", "GJ 229 c"}
        a_c = float(r["a_cos_gp"] if use_gp_vec else r["a_cos_white"])
        b_s = float(r["b_sin_gp"] if use_gp_vec else r["b_sin_white"])
        K = float(np.hypot(a_c, b_s))
        phi = float(np.rad2deg(np.arctan2(b_s, a_c)))
        predictions.append({
            "target_name": str(r["target_name"]),
            "category": "pos_control",
            "label": str(r["planet_name"]),
            "P_pred": round(float(r["P_ep1"]), 5),
            "P_lit": float(r["P_lit"]),
            "a_cos": round(a_c, 4),
            "b_sin": round(b_s, 4),
            "K_pred": round(K, 3),
            "phi_pred_deg": round(phi, 2),
            "is_hz": bool(r["is_hz"]),
            "ep1_dlnL_w": float(r["dlnL_white"]),
            "ep1_dlnL_gp": float(r["dlnL_gp"]),
            "note": f"Known planet positive control (P_lit={r['P_lit']} d, K_lit={r['K_lit']} m/s); opposite-sign (-a,-b) tested simultaneously.",
        })

    # 4. Negative / activity controls (vetoed in Ep1)
    for tname, P_neg in [("GJ1", 61.4605), ("HD 165222", 43.6659)]:
        sub = df_hz[(df_hz["target_name"] == tname) & (np.abs(df_hz["P_ep1"] - P_neg) < 0.5)]
        if len(sub):
            r = sub.iloc[0]
            a_c, b_s = float(r["a_cos_gp"]), float(r["b_sin_gp"])
            K = float(np.hypot(a_c, b_s))
            phi = float(np.rad2deg(np.arctan2(b_s, a_c)))
            predictions.append({
                "target_name": tname,
                "category": "neg_control",
                "label": f"{tname} {r['P_ep1']:.2f}d",
                "P_pred": round(float(r["P_ep1"]), 5),
                "a_cos": round(a_c, 4),
                "b_sin": round(b_s, 4),
                "K_pred": round(K, 3),
                "phi_pred_deg": round(phi, 2),
                "ep1_dlnL_w": float(r["dlnL_w"]),
                "ep1_dlnL_gp": float(r["dlnL_gp"]),
                "note": f"Ep1-vetoed negative/activity control ({r['status']}).",
            })

    doc = {
        "schema_version": "rv_south_seal1_predictions_v1.0",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "seal0_sha256": act0,
        "sign_convention": "v_pred(t) = a_cos*cos(2*pi*(t - 2460000.0)/P_pred) + b_sin*sin(2*pi*(t - 2460000.0)/P_pred) [m/s]",
        "t_ref_bjd_tdb": T_REF,
        "ep2_files_present_at_freeze": 0,
        "n_predictions": len(predictions),
        "predictions": predictions,
    }

    out_json = PROT_DIR / "frozen_predictions_ep1.json"
    raw = json.dumps(doc, indent=2).encode("utf-8")
    out_json.write_bytes(raw)
    digest = hashlib.sha256(raw).hexdigest()
    (PROT_DIR / "frozen_predictions_ep1.sha256").write_text(f"{digest}  frozen_predictions_ep1.json\n")

    print("=== SEAL 1 FROZEN SUCCESSFULLY (0 Ep2 files on disk) ===")
    print(f"Frozen UTC: {doc['frozen_utc']}")
    print(f"SHA-256:    {digest}")
    print(f"Total frozen predictions: {len(predictions)}")
    for p in predictions:
        print(f"  [{p['category']:11s}] {p['label']:22s} P={p['P_pred']:7.3f}d | K={p['K_pred']:5.2f} m/s, phi={p['phi_pred_deg']:+6.1f} deg (a={p['a_cos']:+6.3f}, b={p['b_sin']:+6.3f})")


if __name__ == "__main__":
    main()
