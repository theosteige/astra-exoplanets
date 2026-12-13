#!/usr/bin/env python3
"""Step 17: Verify SHA-256 cryptographic seal on frozen_predictions_prongF.json,
read STRICTLY DISJOINT CLS Epoch 2 RVs (BJD >= split_bjd, including independent APF where available),
assert zero temporal overlap, and run blind confirmation + sign/quadrature controls + SVal/GP checks."""
import hashlib
import json
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
PRIOR_RV = (Path(__import__('os').environ['PREV']) / 'data' / 'rv')


def verify_seal() -> dict:
    p_path = PRED / "frozen_predictions_prongF.json"
    s_path = PRED / "seal_prongF.json"
    raw = p_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    print(f"SEAL PRONG F VERIFIED OK: {sha} (frozen {seal['frozen_utc']})", flush=True)
    return json.loads(raw.decode("utf-8"))


def prep_cls_ep2(sub: pd.DataFrame, pred: dict, apf_only: bool = False) -> pd.DataFrame:
    d = sub[sub["BJD"] >= float(pred["split_bjd"])].copy()
    if apf_only:
        d = d[d["Inst"].astype(str).str.lower() == "apf"].copy()
    if len(d) < 8:
        return pd.DataFrame()
    assert float(d["BJD"].min()) > float(pred["bjd_max_ep1"]), f"EP2 OVERLAP on {pred['SimbadName']}!"
    d = d[np.isfinite(d["BJD"]) & np.isfinite(d["RVel"]) & np.isfinite(d["e_RVel"]) & (d["e_RVel"] > 0)].copy()
    d["group"] = "CLS_EP2_" + d["Inst"].fillna("k").astype(str)
    gc = d["group"].value_counts()
    d = d[d["group"].isin(gc[gc >= 4].index)].copy()
    if len(d) < 8:
        return pd.DataFrame()
    parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["e_RVel"].median())
        g = g[g["e_RVel"] <= max(25.0, 5.0 * med_e)].copy()
        for _ in range(2):
            if len(g) < 4:
                break
            med = float(g["RVel"].median())
            mad = 1.4826 * float(np.median(np.abs(g["RVel"] - med)))
            g = g[np.abs(g["RVel"] - med) <= 5.0 * max(mad, 3.0 * med_e, 10.0)].copy()
        if len(g) >= 4:
            parts.append(g)
    if not parts:
        return pd.DataFrame()
    d = pd.concat(parts, ignore_index=True)
    d["night"] = np.floor(d["BJD"]).astype(np.int64)
    rows = []
    for (grp, ng), g in d.groupby(["group", "night"], sort=True):
        w = 1.0 / np.maximum(g["e_RVel"].to_numpy(), 0.2)**2
        ws = float(np.sum(w))
        rows.append({
            "group": grp,
            "bjd": float(np.sum(w * g["BJD"].to_numpy()) / ws),
            "rv": float(np.sum(w * g["RVel"].to_numpy()) / ws),
            "err": float(1.0 / np.sqrt(ws)),
            "sval": float(g["SVal"].mean()) if g["SVal"].notna().any() else np.nan,
        })
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    out["rv"] = out["rv"] - out["rv"].median()
    return out


def check_sval(d: pd.DataFrame, pred: dict) -> float:
    sub = d.dropna(subset=["sval"]).copy()
    vc = sub["group"].value_counts()
    sub = sub[sub["group"].isin(vc[vc >= 4].index)].copy()
    if len(sub) < sub["group"].nunique() + 6 or sub["sval"].std() <= 0:
        return 1.0
    t_ref = float(pred["t_ref_bjd"])
    ts = sub["bjd"].to_numpy() - t_ref
    vs = sub["sval"].to_numpy()
    om = 2.0 * np.pi * float(pred["freq_pred_dinv"])
    X0 = rve.build_X0(sub, t_ref, [])
    X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
    b0, _, _, _ = np.linalg.lstsq(X0, vs, rcond=None)
    b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
    rss0 = float(np.sum((vs - X0 @ b0)**2))
    rss1 = float(np.sum((vs - X1 @ b1)**2))
    df2 = len(sub) - X1.shape[1]
    if df2 >= 3 and rss1 > 0:
        F = ((rss0 - rss1) / 2.0) / (rss1 / df2)
        return float(stats.f.sf(F, 2, df2))
    return 1.0


def main():
    payload = verify_seal()
    need_cps = {p["CPS"] for p in payload["predictions"]}
    c6 = pd.read_parquet(PRIOR_RV / "cls6.parquet")
    c6 = c6[c6["CPS"].isin(need_cps)].copy()

    rows = []
    for pred in payload["predictions"]:
        sub = c6[c6["CPS"] == pred["CPS"]]
        for tag, apf_only in [("CLS_EP2", False), ("APF_ONLY", True)]:
            d = prep_cls_ep2(sub, pred, apf_only=apf_only)
            if len(d) < 12:
                continue
            ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=(20 <= len(d) <= 260))
            if ev is None:
                continue
            sp = check_sval(d, pred)
            rec = {
                "tier": pred["tier"], "CPS": pred["CPS"], "SimbadName": pred["SimbadName"],
                "holdout_set": tag, "n_ep1": pred["n_ep1_nights"],
                "P_pred": round(pred["period_pred_d"], 4), "sigma_P": round(pred["sigma_period_d"], 4),
                "K_pred": round(pred["K_pred_ms"], 2), "msini_me": round(pred["msini_pred_me"], 2),
                "dlnl_disc": round(pred["dlnl_disc"], 2),
                **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
                "sval_p": round(sp, 5),
            }
            rows.append(rec)
            print(
                f"  [{pred['tier']:20s}] {pred['SimbadName']:12s} ({tag:8s} n={ev['n_hold_nights']:3d} dt={ev['dt_mean_yr']:+4.1f}y) "
                f"| P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f}->{ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
                f"| z={ev['z_fixed']:+5.2f} (p={ev['p_fixed_1sided']:.4f}) dlnL_pr={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
                f"| flip={ev['ctrl_z_signflip']:+5.2f} quad={ev['ctrl_z_quad90']:+5.2f} GP={ev.get('dlnl_fixed_gp', np.nan):+5.2f} | sval_p={sp:.4f}",
                flush=True,
            )

    df = pd.DataFrame(rows)
    df.to_csv(REPORTS / "prongF_blind_holdout_results.csv", index=False)
    print(f"\nSaved {REPORTS / 'prongF_blind_holdout_results.csv'} ({len(df)} tests)", flush=True)


if __name__ == "__main__":
    main()
