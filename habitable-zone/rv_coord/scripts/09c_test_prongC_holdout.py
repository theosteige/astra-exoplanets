#!/usr/bin/env python3
"""Step 9c: Verify SHA-256 cryptographic seal on frozen_predictions_prongC.json,
retrieve strictly unretrieved Northern Keck/HIRES RVs from Tal-Or+2019 (J/MNRAS/484/L8/table1)
and untouched CLS HIRES (Rosenthal+2021, verified absent from $PREV 557-star search & rv_neon),
and execute blind confirmation tests + sign-flip/quadrature controls + S/H chromospheric vetting."""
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
HOLD_DIR = DATA / "holdout_prongC_hires"
HOLD_DIR.mkdir(parents=True, exist_ok=True)
PRIOR_RV = (Path(__import__('os').environ['PREV']) / 'data' / 'rv')
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def verify_seal() -> dict:
    p_path = PRED / "frozen_predictions_prongC.json"
    s_path = PRED / "seal_prongC.json"
    raw = p_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    seal = json.loads(s_path.read_text())
    assert sha == seal["sha256"], f"SEAL MISMATCH! {sha} != {seal['sha256']}"
    print(f"SEAL PRONG C VERIFIED OK: {sha} (frozen {seal['frozen_utc']})", flush=True)
    return json.loads(raw.decode("utf-8"))


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    lines = [ln for ln in text.splitlines() if not ln.startswith("#") and ln.strip() != ""]
    if len(lines) < 3:
        return pd.DataFrame()
    header = [c.strip() for c in lines[0].split("\t")]
    data_lines = [p for ln in lines[3:] if len(p := [x.strip() for x in ln.split("\t")]) == len(header)]
    return pd.DataFrame(data_lines, columns=header) if data_lines else pd.DataFrame()


def fetch_talor19(name: str) -> pd.DataFrame:
    safe = "".join(c if c.isalnum() else "_" for c in name).strip("_")
    cpath = HOLD_DIR / f"{safe}_talor19.csv"
    if cpath.exists():
        raw = pd.read_csv(cpath)
    else:
        r = requests.get(
            VIZIER_URL,
            params={"-source": "J/MNRAS/484/L8/table1", "Name": name, "-out.max": "2000"},
            timeout=30,
        )
        r.raise_for_status()
        df = parse_vizier_tsv(r.text)
        if len(df) == 0:
            return pd.DataFrame()
        raw = pd.DataFrame({
            "bjd": pd.to_numeric(df["BJD"], errors="coerce"),
            "rv": pd.to_numeric(df["RVcor"], errors="coerce"),
            "err": pd.to_numeric(df["e_RVcor"], errors="coerce"),
            "sval": pd.to_numeric(df["S"], errors="coerce"),
            "hval": pd.to_numeric(df["H"], errors="coerce"),
        }).dropna(subset=["bjd", "rv", "err"]).sort_values("bjd").reset_index(drop=True)
        if len(raw):
            raw.to_csv(cpath, index=False)
        time.sleep(0.15)
    return prep_hires(raw, "TALOR19")


def prep_hires(df: pd.DataFrame, tag: str) -> pd.DataFrame:
    if len(df) < 6:
        return pd.DataFrame()
    d = df[np.isfinite(df["bjd"]) & np.isfinite(df["rv"]) & np.isfinite(df["err"]) & (df["err"] > 0)].copy()
    if d["bjd"].median() < 2000000.0:
        d["bjd"] = d["bjd"] + 2400000.0
    if "group" not in d.columns:
        # Split HIRES pre-2004 August CCD upgrade (BJD 2453237) vs post-2004
        d["group"] = np.where(d["bjd"] < 2453237.0, f"{tag}_PRE04", f"{tag}_POST04")
    gc = d["group"].value_counts()
    d = d[d["group"].isin(gc[gc >= 3].index)].copy()
    if len(d) < 6:
        return pd.DataFrame()
    parts = []
    for grp, g in d.groupby("group"):
        g = g.copy()
        med_e = float(g["err"].median())
        g = g[g["err"] <= max(25.0, 5.0 * med_e)].copy()
        for _ in range(2):
            if len(g) < 3:
                break
            med = float(g["rv"].median())
            mad = 1.4826 * float(np.median(np.abs(g["rv"] - med)))
            g = g[np.abs(g["rv"] - med) <= 5.0 * max(mad, 3.0 * med_e, 10.0)].copy()
        if len(g) >= 3:
            parts.append(g)
    if not parts:
        return pd.DataFrame()
    d = pd.concat(parts, ignore_index=True)
    d["night"] = np.floor(d["bjd"]).astype(np.int64)
    rows = []
    for (grp, ng), g in d.groupby(["group", "night"], sort=True):
        w = 1.0 / np.maximum(g["err"].to_numpy(), 0.2)**2
        ws = float(np.sum(w))
        rec = {
            "group": grp, "bjd": float(np.sum(w * g["bjd"].to_numpy()) / ws),
            "rv": float(np.sum(w * g["rv"].to_numpy()) / ws),
            "err": float(1.0 / np.sqrt(ws)),
        }
        for c in ("sval", "hval"):
            if c in g.columns and g[c].notna().any():
                rec[c] = float(g[c].mean())
            else:
                rec[c] = np.nan
        rows.append(rec)
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    out["rv"] = out["rv"] - out["rv"].median()
    return out


def fetch_cls(cps: str, cls_df: pd.DataFrame) -> pd.DataFrame:
    if not cps:
        return pd.DataFrame()
    sub = cls_df[cls_df["CPS"].astype(str).str.lower() == cps.lower()].copy()
    if len(sub) < 6:
        return pd.DataFrame()
    raw = pd.DataFrame({
        "bjd": pd.to_numeric(sub["BJD"], errors="coerce"),
        "rv": pd.to_numeric(sub["RVel"], errors="coerce"),
        "err": pd.to_numeric(sub["e_RVel"], errors="coerce"),
        "sval": pd.to_numeric(sub["SVal"], errors="coerce"),
        "group": "CLS_" + sub["Inst"].fillna("k").astype(str),
    })
    return prep_hires(raw, "CLS")


def check_sh_activity(d: pd.DataFrame, pred: dict):
    t_ref = float(pred["t_ref_bjd"])
    om = 2.0 * np.pi * float(pred["freq_pred_dinv"])
    mc, mp = "", 1.0
    for col in ("sval", "hval"):
        if col not in d.columns or d[col].notna().sum() < 10:
            continue
        sub = d.dropna(subset=[col]).copy()
        vc = sub["group"].value_counts()
        sub = sub[sub["group"].isin(vc[vc >= 3].index)].copy()
        if len(sub) < sub["group"].nunique() + 5 or sub[col].std() <= 0:
            continue
        ts = sub["bjd"].to_numpy() - t_ref
        vs = sub[col].to_numpy()
        X0 = rve.build_X0(sub, t_ref, [])
        X1 = np.column_stack([X0, np.cos(om * ts), np.sin(om * ts)])
        b0, _, _, _ = np.linalg.lstsq(X0, vs, rcond=None)
        b1, _, _, _ = np.linalg.lstsq(X1, vs, rcond=None)
        rss0 = float(np.sum((vs - X0 @ b0)**2))
        rss1 = float(np.sum((vs - X1 @ b1)**2))
        df2 = len(sub) - X1.shape[1]
        if df2 >= 3 and rss1 > 0:
            F = ((rss0 - rss1) / 2.0) / (rss1 / df2)
            pv = float(stats.f.sf(F, 2, df2))
            if pv < mp:
                mp, mc = pv, col
    return mc, mp


def main():
    payload = verify_seal()
    cls_df = pd.read_parquet(PRIOR_RV / "cls6.parquet")

    t_cache, c_cache = {}, {}
    rows = []
    for pred in payload["predictions"]:
        tn = pred.get("talor_name", "").strip()
        cps = pred.get("cls_cps", "").strip()
        if tn and tn not in t_cache:
            t_cache[tn] = fetch_talor19(tn)
        if cps and cps not in c_cache:
            c_cache[cps] = fetch_cls(cps, cls_df)

        datasets = []
        if tn and len(t_cache[tn]) >= 8:
            datasets.append(("TALOR19", t_cache[tn]))
        if cps and len(c_cache[cps]) >= 8:
            datasets.append(("CLS_UNTOUCHED", c_cache[cps]))
            # Also strictly disjoint post-2014 CLS nights (beyond Tal-Or19 max BJD) combined with Tal-Or19!
            if tn and len(t_cache[tn]) >= 8:
                bmax_t = float(t_cache[tn]["bjd"].max())
                cls_extra = c_cache[cps][c_cache[cps]["bjd"] > bmax_t + 1.0].copy()
                if len(cls_extra) >= 3:
                    comb = pd.concat([t_cache[tn], cls_extra], ignore_index=True).sort_values("bjd").reset_index(drop=True)
                    datasets.append(("TALOR+CLS_EXT", comb))

        for tag, d in datasets:
            ev = rve.eval_holdout_prediction(d, pred, run_sign_controls=True, run_gp_check=(len(d) >= 20))
            if ev is None:
                continue
            mc, mp = check_sh_activity(d, pred)
            rec = {
                "tier": pred["tier"], "carmenes_id": pred["carmenes_id"], "star_name": pred["star_name"],
                "holdout_set": tag, "P_pred": round(pred["period_pred_d"], 4),
                "sigma_P": round(pred["sigma_period_d"], 4), "K_pred": round(pred["K_pred_ms"], 2),
                "msini_me": round(pred["msini_pred_me"], 2), "dlnl_disc": round(pred["dlnl_disc"], 2),
                **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ev.items()},
                "min_act_col": mc, "min_act_p": round(mp, 5),
            }
            rows.append(rec)
            print(
                f"  [{pred['tier']:20s}] {pred['star_name']:12s} ({tag:13s} n={ev['n_hold_nights']:3d} dt={ev['dt_mean_yr']:+5.1f}y) "
                f"| P={pred['period_pred_d']:6.2f}d K={pred['K_pred_ms']:4.2f}->{ev['K_hold_fixed']:+5.2f}+/-{ev['se_K_fixed']:4.2f} "
                f"| z={ev['z_fixed']:+5.2f} (p={ev['p_fixed_1sided']:.4f}) dlnL_pr={ev['dlnl_prior_marg']:+6.2f} (z_pb={ev['z_prior_best']:+5.2f}) "
                f"| flip={ev['ctrl_z_signflip']:+5.2f} quad={ev['ctrl_z_quad90']:+5.2f} GP={ev.get('dlnl_fixed_gp', np.nan):+5.2f} | act_p={mp:.4f}({mc})",
                flush=True,
            )

    df_out = pd.DataFrame(rows)
    df_out.to_csv(REPORTS / "prongC_blind_holdout_results.csv", index=False)
    print(f"\nSaved {REPORTS / 'prongC_blind_holdout_results.csv'} ({len(df_out)} tests)", flush=True)


if __name__ == "__main__":
    main()
