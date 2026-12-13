#!/usr/bin/env python3
"""Step 4B: Deep CARMENES-only vetting (CAB CSV CRX + blue-vs-red order chromaticity +
nonlinear period/phase/covariance optimization) on the 16 candidates with disjoint
DACE/ESO archival coverage. Does NOT access any holdout RV data."""
import io
import json
import math
import time
import urllib.parse
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.optimize import minimize
from scipy.stats import f as f_dist

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
CAB_DIR = DATA / "cab_vet"
CAB_DIR.mkdir(parents=True, exist_ok=True)

TARGETS = [
    ("J13457+148", "HD 119850", 33.8901),
    ("J17378+185", "BD+18 3421", 121.1967),
    ("J16554-083N", "GJ 643", 22.0691),
    ("J01048-181", "GJ 1028", 18.2719),
    ("J05421+124", "V1352 Ori", 13.2321),
    ("J14342-125", "HN Lib", 52.7840),
    ("J07287-032", "GJ 1097", 25.7307),
    ("J01433+043", "GJ 70", 43.7089),
    ("J23351-023", "GJ 1286", 7.4845),
    ("J13299+102", "BD+11 2576", 47.8158),
    ("J12479+097", "Wolf 437", 30.6018),
    ("J19169+051N", "V1428 Aql", 34.8430),
    ("J03133+047", "CD Cet", 12.7386),
    ("J21019-063", "Wolf 906", 47.3469),
    ("J02002+130", "TZ Ari", 14.5904),
    ("J05033-173", "LP 776-46", 50.8451),
]


def fetch_cab_summary(cid: str) -> pd.DataFrame:
    """Download CAB SERVAL+RACOON csv, compute blue/red chromatic RVs in memory, discard order cols."""
    out = CAB_DIR / f"{cid}.parquet"
    if out.exists():
        return pd.read_parquet(out)
    enc = urllib.parse.quote(f"{cid}_SERVAL+RACOON.csv", safe="")
    url = f"https://carmenes.cab.inta-csic.es/gto/getDR1DataPublic.action?id={enc}"
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    df = pd.read_csv(io.BytesIO(r.content), low_memory=False)
    # Compute inverse-variance weighted blue (orders 118..88, ~520-700nm) vs red (orders 87..58, ~700-960nm) RVs
    blue_rv, red_rv = [], []
    blue_orders = [f"RVO_{o:03d}" for o in range(88, 119) if f"RVO_{o:03d}" in df.columns and f"E_RVO_{o:03d}" in df.columns]
    red_orders = [f"RVO_{o:03d}" for o in range(58, 88) if f"RVO_{o:03d}" in df.columns and f"E_RVO_{o:03d}" in df.columns]

    def wmean_orders(orders):
        vals = df[orders].to_numpy(dtype=float)
        errs = df[[f"E_{o}" for o in orders]].to_numpy(dtype=float)
        good = np.isfinite(vals) & np.isfinite(errs) & (errs > 0) & (errs < 200.0)
        w = np.where(good, 1.0 / np.maximum(errs, 1e-3)**2, 0.0)
        wsum = np.sum(w, axis=1)
        mean = np.where(wsum > 0, np.sum(np.where(good, w * vals, 0.0), axis=1) / np.maximum(wsum, 1e-30), np.nan)
        err = np.where(wsum > 0, 1.0 / np.sqrt(np.maximum(wsum, 1e-30)), np.nan)
        return mean, err

    brv, berr = wmean_orders(blue_orders)
    rrv, rerr = wmean_orders(red_orders)
    keep = [c for c in ["BJD", "AVC", "E_AVC", "RVC", "E_RVC", "CRX", "E_CRX", "DLW", "E_DLW",
                        "CCF_RV", "CCF_E_RV", "CCF_FWHM", "CCF_CONTRAST", "CCF_BIS",
                        "HALPHA", "CAIRT1", "CAIRT2", "CAIRT3", "NAD1", "NAD2", "FLAG", "BERV", "DRIFT"]
            if c in df.columns]
    slim = df[keep].copy()
    slim["RV_BLUE"] = brv
    slim["E_RV_BLUE"] = berr
    slim["RV_RED"] = rrv
    slim["E_RV_RED"] = rerr
    slim.to_parquet(out, index=False)
    return slim


def fit_sin_fixed_p(t_rel, y, err, X0, P):
    om = 2.0 * np.pi / P
    X = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    w = 1.0 / (err**2 + max(np.var(y) * 0.2, 0.5**2))
    sw = np.sqrt(w)
    Xw = X * sw[:, None]
    yw = y * sw
    beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    cov = np.linalg.pinv(Xw.T @ Xw)
    # Rescale cov by reduced chi2
    resid = y - X @ beta
    nu = max(len(y) - X.shape[1], 1)
    s2 = float(np.sum(w * resid**2)) / nu
    cov = cov * s2
    a, b = float(beta[-2]), float(beta[-1])
    K = math.hypot(a, b)
    c_ab = cov[-2:, -2:]
    se_K = math.sqrt(max(float(np.array([a, b]) @ c_ab @ np.array([a, b])) / max(K**2, 1e-12), 1e-12))
    phi = math.atan2(b, a)
    # F-test p-value vs X0
    X0w = X0 * sw[:, None]
    b0, _, _, _ = np.linalg.lstsq(X0w, yw, rcond=None)
    rss0 = float(np.sum((yw - X0w @ b0)**2))
    rss1 = float(np.sum((yw - Xw @ beta)**2))
    fval = (nu / 2.0) * max(rss0 - rss1, 0.0) / max(rss1, 1e-12)
    pval = float(f_dist.sf(fval, 2, nu))
    return a, b, K, se_K, phi, pval


def main():
    with open(DATA / "strict_known_planets.json") as f:
        known_map = json.load(f)

    rows = []
    for cid, name, P0 in TARGETS:
        try:
            df = fetch_cab_summary(cid)
        except Exception as e:
            print(f"ERR {cid}: {e}")
            continue
        d = df[(df["FLAG"] == 0) & np.isfinite(df["BJD"]) & np.isfinite(df["AVC"]) & np.isfinite(df["E_AVC"]) & (df["E_AVC"] > 0)].copy()
        med_e = float(d["E_AVC"].median())
        d = d[d["E_AVC"] <= max(15.0, 4.0 * med_e)].copy()
        for _ in range(2):
            med = float(d["AVC"].median())
            mad = 1.4826 * float(np.median(np.abs(d["AVC"] - med)))
            d = d[np.abs(d["AVC"] - med) <= 5.0 * max(mad, 3.0 * med_e, 5.0)].copy()
        # Nightly bin
        d["night"] = np.floor(d["BJD"]).astype(np.int64)
        g = d.groupby("night", as_index=False).mean(numeric_only=True).sort_values("BJD").reset_index(drop=True)
        t_ref = float(g["BJD"].mean())
        t_rel = g["BJD"].to_numpy() - t_ref
        span = float(np.ptp(t_rel))
        known_p = [p["period"] for p in known_map.get(cid, []) if p["period"] is not None and p["period"] < 1.5 * span]
        cols0 = [np.ones_like(t_rel), t_rel / max(span, 1.0)]
        for kp in known_p:
            omk = 2.0 * np.pi / kp
            cols0.extend([np.cos(omk * t_rel), np.sin(omk * t_rel)])
        X0 = np.column_stack(cols0)

        a0, b0, K0, se0, phi0, p_avc = fit_sin_fixed_p(t_rel, g["AVC"].to_numpy(), g["E_AVC"].to_numpy(), X0, P0)

        # Check CRX at P0
        gc = g.dropna(subset=["CRX", "E_CRX"])
        if len(gc) >= 12:
            tc = gc["BJD"].to_numpy() - t_ref
            X0c = np.column_stack([np.ones_like(tc), tc / max(span, 1.0)])
            _, _, K_crx, _, _, p_crx = fit_sin_fixed_p(tc, gc["CRX"].to_numpy(), gc["E_CRX"].clip(lower=1.0).to_numpy(), X0c, P0)
            r_crx = float(np.corrcoef(gc["CRX"], gc["AVC"])[0, 1])
        else:
            K_crx, p_crx, r_crx = np.nan, np.nan, np.nan

        # Check Blue vs Red RV amplitude & phase at P0!
        gb = g.dropna(subset=["RV_BLUE", "E_RV_BLUE", "RV_RED", "E_RV_RED"])
        if len(gb) >= X0.shape[1] + 5:
            tb = gb["BJD"].to_numpy() - t_ref
            colsb = [np.ones_like(tb), tb / max(span, 1.0)]
            for kp in known_p:
                omk = 2.0 * np.pi / kp
                colsb.extend([np.cos(omk * tb), np.sin(omk * tb)])
            X0b = np.column_stack(colsb)
            _, _, Kb, seb, phib, pb = fit_sin_fixed_p(tb, gb["RV_BLUE"].to_numpy(), gb["E_RV_BLUE"].to_numpy(), X0b, P0)
            _, _, Kr, ser, phir, pr = fit_sin_fixed_p(tb, gb["RV_RED"].to_numpy(), gb["E_RV_RED"].to_numpy(), X0b, P0)
            dphi_br = abs(math.degrees(math.atan2(math.sin(phib - phir), math.cos(phib - phir))))
            br_ratio = Kb / max(Kr, 1e-6)
        else:
            Kb, Kr, dphi_br, br_ratio, pb, pr = np.nan, np.nan, np.nan, np.nan, np.nan, np.nan

        rows.append({
            "carmenes_id": cid, "star": name, "n": len(g), "P0": P0,
            "K_avc": round(K0, 3), "p_avc": p_avc,
            "K_blue": round(Kb, 3), "K_red": round(Kr, 3), "K_b_over_r": round(br_ratio, 2),
            "dphi_br_deg": round(dphi_br, 1), "p_blue": pb, "p_red": pr,
            "p_crx": p_crx, "r_crx_rv": round(r_crx, 3),
        })
        time.sleep(0.2)

    res = pd.DataFrame(rows)
    res.to_csv(REPORTS / "carmenes_chromatic_vet.csv", index=False)
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
