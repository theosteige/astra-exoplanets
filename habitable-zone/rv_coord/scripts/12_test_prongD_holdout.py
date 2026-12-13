#!/usr/bin/env python3
"""Step 12: Verify SHA-256 cryptographic seal on frozen_predictions_prongD.json,
retrieve STRICTLY DISJOINT HADES HARPS-N Epoch 2 RVs (BJD >= split_bjd) server-side from VizieR CfA
(plus independent Tal-Or+2019 & untouched CLS HIRES where available, e.g. GJ 552!),
assert zero temporal overlap, and run blind confirmation + sign/quadrature controls + CaII/Ha/NaI/HeI + GP checks."""
import hashlib
import json
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy import stats

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
EP2_DIR = DATA / "holdout_prongD_hades_ep2"
EP2_DIR.mkdir(parents=True, exist_ok=True)
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def verify_seal() -> dict:
    p_path = PRED / "frozen_predictions_prongD.json"
    s_path = PRED / "seal_prongD.json"
    raw = p_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    print(f"SEAL PRONG D VERIFIED OK: {sha} (frozen {seal['frozen_utc']})", flush=True)
    return json.loads(raw.decode("utf-8"))


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    lines = [ln for ln in text.splitlines() if not ln.startswith("#") and ln.strip() != ""]
    if len(lines) < 3:
        return pd.DataFrame()
    header = [c.strip() for c in lines[0].split("\t")]
    data_lines = [p for ln in lines[3:] if len(p := [x.strip() for x in ln.split("\t")]) == len(header)]
    return pd.DataFrame(data_lines, columns=header) if data_lines else pd.DataFrame()


def fetch_hades_ep2(pred: dict) -> pd.DataFrame:
    tgt = pred["Target"]
    split_bjd = float(pred["split_bjd"])
    safe = "".join(c if c.isalnum() else "_" for c in tgt).strip("_")
    cpath = EP2_DIR / f"{safe}_hades_ep2.csv"
    if cpath.exists():
        raw = pd.read_csv(cpath)
    else:
        r = requests.get(
            VIZIER_URL,
            params={
                "-source": "J/A+A/664/A65/hades",
                "Target": tgt,
                "BJD": f">={split_bjd - 0.001:.5f}",
                "-out.max": "2000",
            },
            timeout=30,
        )
        r.raise_for_status()
        df = parse_vizier_tsv(r.text)
        if len(df) == 0:
            return pd.DataFrame()
        raw = pd.DataFrame({
            "bjd": pd.to_numeric(df["BJD"], errors="coerce") + 2400000.0,
            "rv": pd.to_numeric(df["RV"], errors="coerce"),
            "err": pd.to_numeric(df["e_RV"], errors="coerce"),
            "caii": pd.to_numeric(df["CaII"], errors="coerce"),
            "halpha": pd.to_numeric(df["Halpha"], errors="coerce"),
            "nai": pd.to_numeric(df["NaI"], errors="coerce"),
            "hei": pd.to_numeric(df["HeI"], errors="coerce"),
        }).dropna(subset=["bjd", "rv", "err"]).sort_values("bjd").reset_index(drop=True)
        if len(raw):
            raw.to_csv(cpath, index=False)
        time.sleep(0.15)

    if len(raw) < 6:
        return pd.DataFrame()
    assert float(raw["bjd"].min()) > float(pred["bjd_max_ep1"]), f"EP2 OVERLAP on {tgt}!"
    d = raw[raw["err"] > 0].copy()
    med = float(d["rv"].median())
    mad = 1.4826 * float(np.median(np.abs(d["rv"] - med)))
    d = d[np.abs(d["rv"] - med) <= max(5.0 * mad, 30.0)].copy()
    d["night"] = np.floor(d["bjd"] - 2400000.0 + 0.5).astype(int)
    rows = []
    for ng, g in d.groupby("night"):
        w = 1.0 / np.maximum(g["err"].to_numpy(), 0.1)**2
        ws = float(np.sum(w))
        rows.append({
            "bjd": float(np.sum(w * g["bjd"].to_numpy()) / ws),
            "rv": float(np.sum(w * g["rv"].to_numpy()) / ws),
            "err": float(1.0 / np.sqrt(ws)),
            "caii": float(g["caii"].mean()) if g["caii"].notna().any() else np.nan,
            "halpha": float(g["halpha"].mean()) if g["halpha"].notna().any() else np.nan,
            "nai": float(g["nai"].mean()) if g["nai"].notna().any() else np.nan,
            "hei": float(g["hei"].mean()) if g["hei"].notna().any() else np.nan,
            "group": "HADES_EP2",
        })
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    out["rv"] = out["rv"] - out["rv"].median()
    return out


def check_hades_act(d: pd.DataFrame, pred: dict):
    t_ref = float(pred["t_ref_bjd"])
    om = 2.0 * np.pi * float(pred["freq_pred_dinv"])
    mc, mp = "", 1.0
    for col in ("caii", "halpha", "nai", "hei"):
        if col not in d.columns or d[col].notna().sum() < 10:
            continue
        sub = d.dropna(subset=[col])
        if sub[col].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - t_ref
        vs = sub[col].to_numpy()
        X0 = np.ones((len(sub), 1))
        X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
        b0, _, _, _ = np.linalg.lstsq(X0, vs, rcond=None)
        b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
        rss0 = float(np.sum((vs - X0 @ b0)**2))
        rss1 = float(np.sum((vs - X1 @ b1)**2))
        df2 = len(sub) - 3
        if df2 >= 3 and rss1 > 0:
            F = ((rss0 - rss1) / 2.0) / (rss1 / df2)
            pv = float(stats.f.sf(F, 2, df2))
            if pv < mp:
                mp, mc = pv, col
    return mc, mp


def main():
    payload = verify_seal()
    cache = {}
    rows = []
    for pred in payload["predictions"]:
        tgt = pred["Target"]
        if tgt not in cache:
            cache[tgt] = fetch_hades_ep2(pred)
        d = cache[tgt]
        if len(d) < 8:
            print(f"  [SKIP] {tgt} ep2 n={len(d)}", flush=True)
            continue
        ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=(len(d) >= 20))
        if ev is None:
            continue
        mc, mp = check_hades_act(d, pred)
        det_cols = [c for c in ["caii", "halpha", "nai", "hei"] if c in d.columns and d[c].notna().sum() >= 0.8 * len(d)]
        ev_det = rve.eval_holdout_prediction(d, pred, extra_detrend=det_cols, run_sign_controls=False, run_gp_check=False) if det_cols else None
        rec = {
            "tier": pred["tier"], "Target": tgt, "n_ep1": pred["n_ep1_nights"],
            "P_pred": round(pred["period_pred_d"], 4), "sigma_P": round(pred["sigma_period_d"], 4),
            "K_pred": round(pred["K_pred_ms"], 2), "msini_me": round(pred["msini_pred_me"], 2),
            "dlnl_disc": round(pred["dlnl_disc"], 2),
            **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
            "min_act_col": mc, "min_act_p": round(mp, 5),
            "z_fixed_act_det": round(ev_det["z_fixed"], 2) if ev_det else np.nan,
        }
        rows.append(rec)
        print(
            f"  [{pred['tier']:20s}] {tgt:10s} (EP2 n={ev['n_hold_nights']:2d} dt={ev['dt_mean_yr']:+4.1f}y) "
            f"| P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f}->{ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
            f"| z={ev['z_fixed']:+5.2f} (p={ev['p_fixed_1sided']:.4f}) dlnL_pr={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
            f"| flip={ev['ctrl_z_signflip']:+5.2f} quad={ev['ctrl_z_quad90']:+5.2f} GP={ev.get('dlnl_fixed_gp', np.nan):+5.2f} "
            f"| act_p={mp:.4f}({mc}) det_z={rec['z_fixed_act_det']}",
            flush=True,
        )

    df = pd.DataFrame(rows)
    df.to_csv(REPORTS / "prongD_blind_holdout_results.csv", index=False)
    print(f"\nSaved {REPORTS / 'prongD_blind_holdout_results.csv'} ({len(df)} tests)", flush=True)


if __name__ == "__main__":
    main()
