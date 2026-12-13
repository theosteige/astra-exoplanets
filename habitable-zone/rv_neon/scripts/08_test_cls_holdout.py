#!/usr/bin/env python3
"""Prong 1B: Verify BOTH cryptographic seals (seal.json & seal_cls.json) and execute
strictly blind disjoint holdout confirmation against Keck/HIRES + APF (CLS Rosenthal+2021)
with SVal chromospheric activity vetting."""
import hashlib
import json
import math
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.special import logsumexp
from scipy.stats import t as t_dist, f as f_dist

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
s02 = import_module("02_carmenes_search")
s06 = import_module("06_fetch_and_test_holdout")

ROOT = Path(__file__).resolve().parent.parent
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
PRIOR_RV = (Path(__import__('os').environ.get('PREV','previous')) / 'data/rv')


def load_verified(pred_file: str, seal_file: str) -> list:
    raw = (PRED / pred_file).read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads((PRED / seal_file).read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH on {pred_file}!"
    print(f"VERIFIED SEAL {pred_file}: {sha} (frozen {seal['frozen_utc']})")
    return json.loads(raw.decode("utf-8"))["predictions"]


def prep_cls_star(df_star: pd.DataFrame) -> pd.DataFrame:
    d = df_star.copy()
    d = d[np.isfinite(d["BJD"]) & np.isfinite(d["RVel"]) & np.isfinite(d["e_RVel"]) & (d["e_RVel"] > 0)].copy()
    if len(d) < 8:
        return pd.DataFrame()
    d["group"] = d["Inst"].fillna("CLS").astype(str)
    gc = d["group"].value_counts()
    d = d[d["group"].isin(gc[gc >= 3].index)].copy()
    parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["e_RVel"].median())
        g = g[g["e_RVel"] <= max(25.0, 5.0 * med_e)].copy()
        for _ in range(2):
            med = float(g["RVel"].median())
            mad = 1.4826 * float(np.median(np.abs(g["RVel"] - med)))
            g = g[np.abs(g["RVel"] - med) <= 5.0 * max(mad, 3.0 * med_e, 10.0)].copy()
        if len(g) >= 3:
            parts.append(g)
    if not parts:
        return pd.DataFrame()
    d = pd.concat(parts, ignore_index=True)
    # Note: CLS BJD is already full BJD (verify > 2400000)
    if d["BJD"].median() < 2000000.0:
        d["bjd"] = d["BJD"] + 2400000.0
    else:
        d["bjd"] = d["BJD"]
    d["night"] = np.floor(d["bjd"]).astype(np.int64)
    rows = []
    for (grp, night), g in d.groupby(["group", "night"], sort=True):
        w = 1.0 / (g["e_RVel"].to_numpy() ** 2)
        wsum = np.sum(w)
        sv = g["SVal"].dropna().to_numpy()
        rows.append({
            "group": grp,
            "instrument": grp,
            "night": night,
            "n_exp": len(g),
            "bjd": float(np.sum(w * g["bjd"].to_numpy()) / wsum),
            "rv": float(np.sum(w * g["RVel"].to_numpy()) / wsum),
            "err": float(1.0 / np.sqrt(wsum)),
            "sval": float(np.mean(sv)) if len(sv) else np.nan,
        })
    return pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)


def check_sval(d: pd.DataFrame, pred: dict) -> float:
    sub = d.dropna(subset=["sval"]).copy()
    vc = sub["group"].value_counts()
    sub = sub[sub["group"].isin(vc[vc >= 3].index)].copy()
    if len(sub) < sub["group"].nunique() + 6 or sub["sval"].std() <= 0:
        return 1.0
    ts = sub["bjd"].to_numpy() - pred["t_ref_bjd"]
    vs = sub["sval"].to_numpy()
    X0 = s06.build_holdout_X0(sub, pred["t_ref_bjd"], [])
    om = 2.0 * np.pi * pred["freq_pred_dinv"]
    X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
    b0, _, _, _ = np.linalg.lstsq(X0, vs, rcond=None)
    b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
    rss0 = float(np.sum((vs - X0 @ b0) ** 2))
    rss1 = float(np.sum((vs - X1 @ b1) ** 2))
    nu1 = len(sub) - X1.shape[1]
    if nu1 <= 2 or rss1 <= 0:
        return 1.0
    fval = (nu1 / 2.0) * max(rss0 - rss1, 0.0) / rss1
    return float(f_dist.sf(fval, 2, nu1))


def main():
    preds1 = load_verified("frozen_predictions.json", "seal.json")
    preds2 = load_verified("frozen_predictions_cls.json", "seal_cls.json")
    # Combine unique (carmenes_id, round(period_pred_d, 2))
    seen = set()
    all_preds = []
    for p in preds2 + preds1:
        key = (p["carmenes_id"], round(p["period_pred_d"], 1))
        if key not in seen:
            seen.add(key)
            all_preds.append(p)

    cls2 = pd.read_parquet(PRIOR_RV / "cls2.parquet")
    cls6 = pd.read_parquet(PRIOR_RV / "cls6.parquet")
    c_cls = SkyCoord(cls2["_RA"].to_numpy() * u.deg, cls2["_DE"].to_numpy() * u.deg)

    rows = []
    for pred in all_preds:
        sc = SkyCoord(pred["ra_j2000"] * u.deg, pred["dec_j2000"] * u.deg)
        seps = sc.separation(c_cls).arcsec
        im = int(np.argmin(seps))
        if seps[im] > 30.0:
            continue
        cps = str(cls2.iloc[im]["CPS"])
        d = prep_cls_star(cls6[cls6["CPS"] == cps])
        if len(d) < 8:
            continue
        ev = s06.eval_holdout_prediction(d, pred)
        if ev is None:
            continue
        p_sval = check_sval(d, pred)
        det = ["sval"] if d["sval"].notna().sum() >= 0.7 * len(d) else None
        ev_det = s06.eval_holdout_prediction(d, pred, extra_detrend=det) if det else None
        insts = ",".join(sorted(d["instrument"].unique()))
        rec = {
            "tier": pred["tier"], "carmenes_id": pred["carmenes_id"], "star": pred["star"],
            "cls_cps": cps, "instruments": insts,
            "P_pred": round(pred["period_pred_d"], 4), "K_pred": round(pred["K_pred_ms"], 2),
            "msini_me": round(pred["msini_pred_me"], 2), "dlnl_carm": round(pred["dlnl_carmenes"], 2),
            **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
            "p_sval": round(p_sval, 5),
            "z_fixed_sval_det": round(ev_det["z_fixed"], 2) if ev_det else np.nan,
        }
        rows.append(rec)
        print(
            f"[{pred['tier']:20s}] {pred['carmenes_id']:11s} {pred['star']:14s} (CLS {cps:10s} n={ev['n_hold_nights']:3d} dt={ev['dt_mean_yr']:+5.1f}y) "
            f"| K_pred={pred['K_pred_ms']:4.2f} -> K_hold={ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
            f"| z_fix={ev['z_fixed']:+5.2f} p={ev['p_fixed_1sided']:.4f} "
            f"| dlnL_prior={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
            f"| free: K={ev['K_free']:4.2f} dphi={ev['dphi_deg']:5.1f}d dlnL={ev['dlnl_free_prof']:4.2f} | p_sval={p_sval:.4f}",
            flush=True,
        )

    out_df = pd.DataFrame(rows)
    out_df.to_csv(REPORTS / "blind_holdout_cls_results.csv", index=False)
    print(f"\nSaved {REPORTS / 'blind_holdout_cls_results.csv'} ({len(out_df)} stars tested)")


if __name__ == "__main__":
    main()
