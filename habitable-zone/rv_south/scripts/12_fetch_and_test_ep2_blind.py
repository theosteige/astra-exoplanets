#!/usr/bin/env python3
"""
Step 6: Cryptographically verified, strictly blind Epoch 2 chronological holdout
acquisition and evaluation (HARPS + telluric-corrected NIRPS CCF_TELL_CORR_A, plus
optional streaming NIRPS LBL when pre-registered precision trigger fires).

Verifies BOTH Seal 0 (protocol_and_split_lock.sha256) and Seal 1 (frozen_predictions_ep1.sha256)
BEFORE fetching a single byte of Epoch 2 data, logs exact post-seal UTC timestamps,
enforces night > split_night_mjd (zero night overlap with Ep1), enforces disk/network/rate
limits, and evaluates BOTH white-jitter AND celerite2 GP models + opposite-sign controls!
"""

import argparse
import hashlib
import importlib.util
import json
import os
import re
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path

import celerite2
from celerite2 import terms
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm

warnings.filterwarnings("ignore")

ROOT = Path(".").resolve()
PROT_DIR = ROOT / "rv_south" / "protocol"
DATA_EP2 = ROOT / "rv_south" / "data" / "ep2"
DATA_EP2.mkdir(parents=True, exist_ok=True)
RES_DIR = ROOT / "rv_south" / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

LOCK_PATH = PROT_DIR / "protocol_and_split_lock.json"
LOCK_SHA = PROT_DIR / "protocol_and_split_lock.sha256"
PRED_PATH = PROT_DIR / "frozen_predictions_ep1.json"
PRED_SHA = PROT_DIR / "frozen_predictions_ep1.sha256"

# Import verified fetchers & statistical helpers from 07 and 08
s7 = importlib.util.spec_from_file_location("f7", ROOT / "rv_south/scripts/07_fetch_ep1_headers.py")
f7 = importlib.util.module_from_spec(s7); s7.loader.exec_module(f7)
s8 = importlib.util.spec_from_file_location("ep1", ROOT / "rv_south/scripts/08_ep1_discovery_and_gp.py")
ep1 = importlib.util.module_from_spec(s8); s8.loader.exec_module(ep1)

T_REF = 2460000.0


def verify_both_seals():
    exp0 = LOCK_SHA.read_text().strip().split()[0]
    act0 = hashlib.sha256(LOCK_PATH.read_bytes()).hexdigest()
    if exp0 != act0:
        raise RuntimeError(f"SEAL 0 MISMATCH: {act0} != {exp0}")
    exp1 = PRED_SHA.read_text().strip().split()[0]
    act1 = hashlib.sha256(PRED_PATH.read_bytes()).hexdigest()
    if exp1 != act1:
        raise RuntimeError(f"SEAL 1 MISMATCH: {act1} != {exp1}")
    lock = json.loads(LOCK_PATH.read_text())
    preds = json.loads(PRED_PATH.read_text())
    return act0, act1, lock, preds


def fetch_ep2_for_targets(lock: dict, target_names: list):
    ledger = f7.load_ledger()
    rl = f7.RateLimitedSession(ledger)
    tmap = {t["target_name"]: t for t in lock["targets"]}

    for tname in target_names:
        t = tmap[tname]
        out_csv = DATA_EP2 / f"{f7.safe_slug(tname)}_ep2.csv"
        existing = {}
        if out_csv.exists():
            edf = pd.read_csv(out_csv)
            for _, er in edf.iterrows():
                if er.get("status") == "OK":
                    existing[str(er["dp_id"])] = er.to_dict()

        split_night = int(t["split"]["split_night_mjd"])
        ep2_h = t["ep2_dp_ids"]["HARPS"]
        ep2_n = t["ep2_dp_ids"]["NIRPS"]
        n_todo = sum(1 for r in ep2_h + ep2_n if r["dp_id"] not in existing)
        free_gib, dir_mib = f7.check_resource_guards(ledger)
        if n_todo == 0:
            print(f"[Ep2 SKIP cached] {tname} ({len(existing)} OK)", flush=True)
            continue

        print(f"[FETCH Ep2 BLIND] {tname}: {len(ep2_h)} HARPS + {len(ep2_n)} NIRPS ({n_todo} new) | free={free_gib:.2f} GiB, dir={dir_mib:.1f} MiB, net={ledger['total_bytes']/1e6:.1f} MB", flush=True)
        rows = list(existing.values())
        t0 = time.time()
        nh_ok = nn_ok = 0
        for rec in ep2_h:
            assert int(rec["night"]) > split_night, f"Ep2 chronology violation on {tname}!"
            if rec["dp_id"] in existing:
                nh_ok += 1
                continue
            row = f7.fetch_harps_row(rl, rec)
            if row["status"] == "OK":
                nh_ok += 1
            rows.append(row)
        for rec in ep2_n:
            assert int(rec["night"]) > split_night, f"Ep2 chronology violation on {tname}!"
            if rec["dp_id"] in existing:
                nn_ok += 1
                continue
            row = f7.fetch_nirps_row(rl, rec)
            if row["status"] == "OK":
                nn_ok += 1
            rows.append(row)

        df_out = pd.DataFrame(rows).drop_duplicates(subset=["dp_id"]).sort_values(["instrument", "t_min"])
        df_out.to_csv(out_csv, index=False)
        ledger["events"].append({
            "utc": datetime.now(timezone.utc).isoformat(),
            "stage": "ep2_blind_headers",
            "target": tname,
            "n_harps_ok": nh_ok,
            "n_nirps_ok": nn_ok,
            "cum_bytes": ledger["total_bytes"],
            "cum_requests": ledger["total_requests"],
        })
        f7.save_ledger(ledger)
        print(f"  -> {tname} Ep2 done in {time.time()-t0:.1f}s: HARPS OK={nh_ok}/{len(ep2_h)}, NIRPS OK={nn_ok}/{len(ep2_n)} | cum_net={ledger['total_bytes']/1e6:.1f} MB", flush=True)


def load_clean_ep2(tname: str, split_night: int):
    p = DATA_EP2 / f"{f7.safe_slug(tname)}_ep2.csv"
    if not p.exists():
        return pd.DataFrame(), pd.DataFrame()
    df = pd.read_csv(p)
    df = df[df["night"] > split_night].copy()

    def clean_inst(sub, inst):
        if len(sub) == 0 or "rv_kms" not in sub.columns:
            return pd.DataFrame()
        sub = sub[sub["status"] == "OK"].copy()
        if len(sub) == 0:
            return pd.DataFrame()
        sub = sub[
            np.isfinite(sub["rv_kms"]) & (sub["rv_kms"].abs() < 500.0) & (sub["rv_kms"] != 0.0)
            & np.isfinite(sub["rv_err_ms"]) & (sub["rv_err_ms"] > 0.0) & (sub["rv_err_ms"] < 150.0)
            & np.isfinite(sub["bjd"]) & (sub["bjd"] > 2459000.0)
            & (sub["snr_meta"].fillna(0.0) > 1.0)
        ].copy()
        if inst == "NIRPS":
            sub = sub[sub["drift_qc"].astype(str).str.contains("CCF_TELL_CORR", na=False)].copy()
            if "drift_noise_ms" in sub.columns:
                tc = pd.to_numeric(sub["drift_noise_ms"], errors="coerce")
                sub = sub[tc.isna() | (tc == 1.0)].copy()
        else:
            dr = pd.to_numeric(sub["drift_rv_ms"], errors="coerce").fillna(0.0)
            sub = sub[dr.abs() < 500.0].copy()
        if len(sub) == 0:
            return sub
        med = float(np.median(sub["rv_kms"]))
        sub["rv_ms"] = (sub["rv_kms"].to_numpy(dtype=float) - med) * 1000.0
        if len(sub) >= 8:
            y = sub["rv_ms"].to_numpy(dtype=float)
            mad = 1.4826 * np.median(np.abs(y - np.median(y)))
            keep = np.abs(y - np.median(y)) <= max(5.5 * mad, 35.0)
            if np.sum(keep) >= 6:
                sub = sub[keep].copy()
        sub["rv_ms"] = sub["rv_ms"] - np.median(sub["rv_ms"])
        return sub.sort_values("bjd").reset_index(drop=True)

    return clean_inst(df[df["instrument"] == "HARPS"], "HARPS"), clean_inst(df[df["instrument"] == "NIRPS"], "NIRPS")


def eval_blind_prediction(t_arr, y_arr, e_arr, inst_arr, other_known_ps, has_outer, P_pred, a_pred, b_pred):
    """
    Evaluate a frozen prediction (P_pred, a_pred, b_pred) on held-out Ep2 data:
      - White-jitter fixed-phase amplitude K_fix, z_fix, p_1sided, dlnL_prior (+1 and -1 sign!)
      - Free-phase fit at P_pred (K_free, phi_free, dphi_deg, dlnL_free_w)
      - celerite2 RotationTerm GP fixed-phase amplitude K_fix_gp, z_fix_gp, dlnL_gp_fix, dlnL_gp_free
    """
    K_pred = float(np.hypot(a_pred, b_pred))
    phi_pred = float(np.rad2deg(np.arctan2(b_pred, a_pred)))
    X0 = ep1.build_nuisance_X(t_arr, inst_arr, other_known_ps, include_trend=has_outer)
    w = 2.0 * np.pi * (t_arr - T_REF) / P_pred
    u_unit = (a_pred * np.cos(w) + b_pred * np.sin(w)) / max(K_pred, 1e-9)

    # 1. White-jitter null, fixed-phase free K, fixed-phase prior (+K_pred and -K_pred), and free-phase
    lnL0_w, _, _, j0_w, _ = ep1.profile_white_lnL(t_arr, y_arr, e_arr, inst_arr, X0)
    # Fixed-phase free K: y = X0*beta + K * u_unit
    X_fix = np.column_stack([X0, u_unit])
    lnL_fix_w, b_fix, c_fix, _, _ = ep1.profile_white_lnL(t_arr, y_arr, e_arr, inst_arr, X_fix)
    K_fix_w = float(b_fix[-1])
    se_fix_w = float(np.sqrt(max(c_fix[-1, -1], 1e-12)))
    z_fix_w = K_fix_w / se_fix_w
    p_1s_w = float(norm.sf(z_fix_w))

    # Exact prior-weighted dlnL at K = +K_pred vs K = 0 (subtracting +K_pred*u_unit from y!)
    lnL_pos_prior, _, _, _, _ = ep1.profile_white_lnL(t_arr, y_arr - K_pred * u_unit, e_arr, inst_arr, X0)
    lnL_inv_prior, _, _, _, _ = ep1.profile_white_lnL(t_arr, y_arr + K_pred * u_unit, e_arr, inst_arr, X0)
    dlnL_prior_pos = lnL_pos_prior - lnL0_w
    dlnL_prior_inv = lnL_inv_prior - lnL0_w

    # Free-phase white fit at P_pred
    X_free = np.column_stack([X0, np.cos(w), np.sin(w)])
    lnL_free_w, b_fr, c_fr, _, _ = ep1.profile_white_lnL(t_arr, y_arr, e_arr, inst_arr, X_free)
    a_fr, b_frs = float(b_fr[-2]), float(b_fr[-1])
    K_free_w = float(np.hypot(a_fr, b_frs))
    phi_free = float(np.rad2deg(np.arctan2(b_frs, a_fr)))
    dphi = ((phi_free - phi_pred + 180.0) % 360.0) - 180.0

    # 2. celerite2 RotationTerm GP: null vs fixed-phase template u_unit vs free-phase
    gp0 = ep1.fit_celerite_gp(t_arr, y_arr, e_arr, inst_arr, X0, P_cand=None)
    # Fixed-phase GP (pass X_fix as X_base with P_cand=None so u_unit is linearly profiled under GP!)
    gp_fix = ep1.fit_celerite_gp(t_arr, y_arr, e_arr, inst_arr, X_fix, P_cand=None)
    K_fix_gp = float(gp_fix["beta"][-1])
    se_fix_gp = float(np.sqrt(max(gp_fix["cov"][-1, -1], 1e-12))) if gp_fix["cov"] is not None else np.nan
    z_fix_gp = K_fix_gp / se_fix_gp if np.isfinite(se_fix_gp) else np.nan
    dlnL_gp_fix = gp_fix["lnL"] - gp0["lnL"]
    # Free-phase GP
    gp_free = ep1.fit_celerite_gp(t_arr, y_arr, e_arr, inst_arr, X0, P_cand=P_pred)
    dlnL_gp_free = gp_free["lnL"] - gp0["lnL"]
    K_free_gp = float(np.hypot(gp_free["beta"][-2], gp_free["beta"][-1]))

    return {
        "n_obs": int(len(t_arr)),
        "K_pred": round(K_pred, 2),
        "phi_pred": round(phi_pred, 1),
        "K_fix_w": round(K_fix_w, 2),
        "se_fix_w": round(se_fix_w, 2),
        "z_fix_w": round(z_fix_w, 2),
        "p_1s_w": round(p_1s_w, 6),
        "dlnL_prior_pos": round(dlnL_prior_pos, 2),
        "dlnL_prior_inv": round(dlnL_prior_inv, 2),
        "K_free_w": round(K_free_w, 2),
        "phi_free": round(phi_free, 1),
        "dphi_deg": round(dphi, 1),
        "K_fix_gp": round(K_fix_gp, 2),
        "se_fix_gp": round(se_fix_gp, 2) if np.isfinite(se_fix_gp) else np.nan,
        "z_fix_gp": round(z_fix_gp, 2) if np.isfinite(z_fix_gp) else np.nan,
        "dlnL_gp_fix": round(dlnL_gp_fix, 2),
        "dlnL_gp_free": round(dlnL_gp_free, 2),
        "K_free_gp": round(K_free_gp, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no_fetch", action="store_true", help="Only evaluate already-fetched Ep2 files")
    args = ap.parse_args()

    s0, s1, lock, preds = verify_both_seals()
    print(f"Verified Seal 0 ({s0[:12]}...) & Seal 1 ({s1[:12]}...), Seal 1 frozen_utc={preds['frozen_utc']}")

    target_list = sorted(set(p["target_name"] for p in preds["predictions"]))
    if not args.no_fetch:
        fetch_ep2_for_targets(lock, target_list)

    tmap = {t["target_name"]: t for t in lock["targets"]}
    out_rows = []
    print("\n=== BLIND EPOCH 2 EVALUATION (STRICTLY DISJOINT LATER NIGHTS) ===")
    for pred in preds["predictions"]:
        tname = pred["target_name"]
        t = tmap[tname]
        split_night = int(t["split"]["split_night_mjd"])
        dh, dn = load_clean_ep2(tname, split_night)
        nh, nn = len(dh), len(dn)
        if nh + nn < 8:
            print(f"  [LOW-N Ep2] {tname:12s} {pred['label']:20s}: nh={nh}, nn={nn}")
            continue

        # Verify post-seal UTC timestamps on Ep2 file!
        raw_ep2 = pd.read_csv(DATA_EP2 / f"{f7.safe_slug(tname)}_ep2.csv")
        first_ret = str(raw_ep2["retrieved_utc"].dropna().min())
        post_seal_ok = first_ret > preds["frozen_utc"]

        dfs = []
        if nh >= 4:
            dfs.append(dh.assign(inst_idx=0))
        if nn >= 4:
            dfs.append(dn.assign(inst_idx=1))
        dc = pd.concat(dfs, ignore_index=True).sort_values("bjd").reset_index(drop=True)
        span2 = float(np.ptp(dc["bjd"]))
        known_ps = [kp["P_days"] for kp in t["known_nea_planets"] if kp["P_days"] is not None]
        # Exclude the target control period itself from nuisance subtraction!
        other_ps = [p for p in known_ps if p <= 0.85 * span2 and abs(p - pred["P_pred"]) / pred["P_pred"] > 0.05]
        has_outer = any(p > 0.85 * span2 for p in known_ps)

        res = eval_blind_prediction(
            dc["bjd"].to_numpy(), dc["rv_ms"].to_numpy(), dc["rv_err_ms"].to_numpy(),
            dc["inst_idx"].to_numpy(), other_ps, has_outer,
            pred["P_pred"], pred["a_cos"], pred["b_sin"],
        )

        # Ep2 activity vetting at P_pred
        act_p = {}
        if nh >= 8:
            for c in ["fwhm", "contrast", "bis", "berv", "drift_rv_ms"]:
                act_p[f"H_{c}"], _ = ep1.gls_activity_pvalue(dh["bjd"].to_numpy(), dh[c].to_numpy(dtype=float), pred["P_pred"])
        if nn >= 8:
            for c in ["fwhm", "contrast", "bis", "flux_asym", "berv", "drift_rv_ms"]:
                act_p[f"N_{c}"], _ = ep1.gls_activity_pvalue(dn["bjd"].to_numpy(), dn[c].to_numpy(dtype=float), pred["P_pred"])
        min_ak = min(act_p, key=lambda k: act_p[k]) if act_p else "none"
        min_ap = float(act_p[min_ak]) if act_p else 1.0

        # Pre-registered blind verdict
        passed = (
            res["z_fix_w"] >= 3.0
            and res["dlnL_prior_pos"] >= 3.0
            and res["dlnL_gp_fix"] >= 3.0
            and res["dlnL_prior_inv"] < 0.0
            and min_ap >= 0.005
        )
        # Check LBL trigger: promoted novel lead or HZ control with NIRPS CCF se_K > 0.6 * K_pred
        lbl_trigger = (nn >= 12) and (res["se_fix_w"] > 0.6 * res["K_pred"])

        row = {
            "target_name": tname,
            "category": pred["category"],
            "label": pred["label"],
            "P_pred": pred["P_pred"],
            "gap_days": int(t["split"]["gap_days"]),
            "ep2_harps_n": nh,
            "ep2_nirps_n": nn,
            "ep2_union_nights": int(dc["night"].nunique()),
            "post_seal_ok": post_seal_ok,
            "first_ep2_utc": first_ret,
            **res,
            "ep2_min_act_key": min_ak,
            "ep2_min_act_p": round(min_ap, 5),
            "lbl_trigger": lbl_trigger,
            "blind_confirmed": passed,
        }
        out_rows.append(row)
        print(
            f"  [{pred['category']:12s}] {tname:10s} {pred['label']:16s} P={pred['P_pred']:6.2f}d (H={nh:2d},N={nn:2d}) | "
            f"K_w={res['K_fix_w']:+5.2f}±{res['se_fix_w']:4.2f} (z={res['z_fix_w']:+5.2f}, dlnL_pr={res['dlnL_prior_pos']:+5.1f}, inv={res['dlnL_prior_inv']:+5.1f}) | "
            f"GP: K={res['K_fix_gp']:+5.2f} (z={res['z_fix_gp']:+5.2f}, dlnL={res['dlnL_gp_fix']:+4.1f}) | dphi={res['dphi_deg']:+6.1f}d | act={min_ak}:{min_ap:.4f} | PASS={passed}",
            flush=True,
        )

    out_df = pd.DataFrame(out_rows)
    out_df.to_csv(RES_DIR / "ep2_blind_holdout_results.csv", index=False)
    print(f"\nSaved {len(out_df)} blind Epoch 2 test results to rv_south/results/ep2_blind_holdout_results.csv")


if __name__ == "__main__":
    main()
