#!/usr/bin/env python3
"""Step 11c: Full ALL-EXPOSURE (1,083 public SPIRou v.fits headers, 4/night) + CARMENES CAB
Blue/Red/NZP/BJD audit + high-PM TIC/ExoFOP check for PM_J21463+3813 (LSPM J2146+3813, P~17.38 d)!
Strictly max 2 download workers, zero FITS saved."""
import concurrent.futures
import io
import json
import math
import re
import time
import urllib.parse
import warnings
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA_FULL = ROOT / "data" / "prong2b_pmj21463_full"
REPORTS = ROOT / "reports"
DATA_FULL.mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import rv_engine as rve
from importlib import import_module
m4 = import_module("04_test_prong1_lp462_spirou")

CADC_TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"


def fetch_all_pmj21463_headers() -> pd.DataFrame:
    cpath = DATA_FULL / "PM_J21463_3813_all1083_vfits_headers.csv"
    if cpath.exists():
        return pd.read_csv(cpath)

    # Seed from already-downloaded Ep1 + Ep2 headers so we NEVER re-download them!
    ep1 = pd.read_csv(ROOT / "data/prong2b_spirou_ep1_only/PM_J21463_3813_ep1_vfits_headers.csv")
    ep2 = pd.read_csv(ROOT / "data/prong2b_spirou_ep2_holdout/PM_J21463_3813_ep2_vfits_headers.csv")
    existing = pd.concat([ep1, ep2], ignore_index=True).drop_duplicates(subset=["uri"])
    done_uris = set(existing["uri"].astype(str))

    q = (
        "SELECT o.obsID, p.productID, p.time_bounds_lower, a.uri "
        "FROM caom2.Observation AS o "
        "JOIN caom2.Plane AS p ON o.obsID = p.obsID "
        "JOIN caom2.Artifact AS a ON p.planeID = a.planeID "
        "WHERE o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' "
        "AND o.target_name = 'PM_J21463+3813' "
        "AND p.productID LIKE '%v' AND a.uri LIKE '%v.fits' AND p.dataRelease <= '2026-12-13' "
        "ORDER BY p.time_bounds_lower ASC"
    )
    r = requests.get(CADC_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=45)
    r.raise_for_status()
    meta = pd.read_csv(io.BytesIO(r.content)).drop_duplicates(subset=["uri"])
    todo = [u for u in meta["uri"].astype(str).tolist() if u not in done_uris]
    print(f"Streaming remaining {len(todo)}/{len(meta)} unique v.fits headers for PM_J21463+3813 (max 2 workers, 0 FITS saved)...", flush=True)
    t0 = time.time()
    sess = requests.Session()
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(m4.parse_vfits_header_range, u, sess) for u in todo]
        for f in concurrent.futures.as_completed(futs):
            rows.append(f.result())
    new_df = pd.DataFrame(rows)
    new_ok = new_df[new_df["ok"]].copy() if len(new_df) else pd.DataFrame()
    all_ok = pd.concat([existing, new_ok], ignore_index=True).drop_duplicates(subset=["uri"]).sort_values("bjd").reset_index(drop=True)
    print(f"Total PM_J21463+3813 headers: {len(all_ok)}/{len(meta)} ok in {time.time()-t0:.1f}s", flush=True)
    all_ok.to_csv(cpath, index=False)
    return all_ok


def main():
    all_raw = fetch_all_pmj21463_headers()
    d_sp = m4.build_nightly_rv(all_raw, "PM_J21463+3813", use_drift=True)
    dt = np.diff(d_sp["bjd"].to_numpy())
    p2p = 1.4826 * float(np.median(np.abs(np.diff(d_sp["rv"].to_numpy())[dt <= 3.0]))) / np.sqrt(2.0)
    print(f"\n=== FULL 4-EXP/NIGHT SPIRou PM_J21463+3813: n={len(d_sp)} nights ({int(d_sp['n_exp'].sum())} exp), RMS={d_sp['rv'].std():.2f}, MAD={1.4826*np.median(np.abs(d_sp['rv'])):.2f}, p2p={p2p:.2f} m/s ===", flush=True)

    # Evaluate frozen Prong 2B prediction on FULL 4-exp/night Ep1 & Ep2!
    lock = json.loads((ROOT / "locks/prong2b_spirou_temporal_lock.json").read_text())
    e_pm = [e for e in lock["targets"] if e["target_name"] == "PM_J21463+3813"][0]
    p2b = json.loads((ROOT / "predictions/frozen_predictions_prong2b_spirou.json").read_text())
    pred_frozen = [p for p in p2b["predictions"] if p["spirou_target_name"] == "PM_J21463+3813"][0]

    d_ep1 = d_sp[d_sp["bjd"] - 2400000.5 <= e_pm["ep1_mjd_max"] + 1.5].copy().reset_index(drop=True)
    d_ep2 = d_sp[d_sp["bjd"] - 2400000.5 >= e_pm["ep2_mjd_min"] - 1.5].copy().reset_index(drop=True)
    d_ep1["rv"] -= d_ep1["rv"].median()
    d_ep2["rv"] -= d_ep2["rv"].median()

    print("\n--- 1. FROZEN PRONG 2B EPHEMERIS (P=17.382 d) ON FULL 4-EXP/NIGHT Ep2 ---", flush=True)
    ev2 = rve.eval_holdout_prediction(d_ep2, pred_frozen, run_sign_controls=True, run_gp_check=False)
    gp2 = m4.eval_gp_fixed_phase(d_ep2, pred_frozen)
    print(f"  Ep2 FULL (n={len(d_ep2)}n/{int(d_ep2['n_exp'].sum())}exp, RMS={d_ep2['rv'].std():.2f}): W={ev2['K_hold_fixed']:+.2f}+/-{ev2['se_K_fixed']:.2f} (z={ev2['z_fixed']:+.2f}, dL_pr={ev2['dlnl_prior_marg']:+.2f}) | GP={gp2['K_gp_fix_ms']:+.2f}+/-{gp2['se_K_gp_ms']:.2f} (z={gp2['z_gp_fix']:+.2f}, dL={gp2['dlnl_gp_fixed']:+.2f}, sj={gp2['gp_sj_ms']:.2f}) | quad={ev2['ctrl_z_quad90']:+.2f}", flush=True)

    # Full 5.8-yr GP-whitened fit on ALL 4-exp/night data!
    t_ref = float(d_sp["bjd"].mean())
    t_sp = d_sp["bjd"].to_numpy() - t_ref
    X0 = rve.build_X0(d_sp, t_ref, [])
    gp0 = rve.fit_gp_model(t_sp, d_sp["rv"].to_numpy(), d_sp["err"].to_numpy(), X0, p_rot_hints=(30., 75., 150.), maxiter=80)
    f_loc = np.linspace(1.0 / 18.5, 1.0 / 16.5, 1001)
    pg_loc = rve.gp_whitened_periodogram(t_sp, d_sp["rv"].to_numpy(), d_sp["err"].to_numpy(), X0, f_loc, gp0["params"])
    bi = int(np.argmax(pg_loc["dlnl_gp"]))
    p_best = 1.0 / float(f_loc[bi])
    om = 2.0 * np.pi / p_best
    X1 = np.column_stack([X0, np.cos(om * t_sp), np.sin(om * t_sp)])
    gp1 = rve.fit_gp_model(t_sp, d_sp["rv"].to_numpy(), d_sp["err"].to_numpy(), X1, p_rot_hints=(gp0["period_gp"], 75.), maxiter=80)
    A, B = float(gp1["beta"][-2]), float(gp1["beta"][-1])
    K = float(np.hypot(A, B)); phi = float(np.arctan2(-B, A))
    print(f"\n--- 2. FULL 5.8-YR 4-EXP/NIGHT SPIRou FIT (n={len(d_sp)}n / {int(d_sp['n_exp'].sum())}exp) ---", flush=True)
    print(f"  P_best = {p_best:.5f} d | K_GP = {K:.3f} m/s | dlnL_GP = {gp1['ll']-gp0['ll']:.2f} (Prot_gp={gp0['period_gp']:.1f}d, sj={gp0['sigma_jit']:.2f}m/s)", flush=True)

    # Check top 8 peaks in full 2-200 d GP periodogram on 4-exp/night data!
    freqs_all = np.linspace(1.0 / 200.0, 1.0 / 2.0, 5000)
    pg_all = rve.gp_whitened_periodogram(t_sp, d_sp["rv"].to_numpy(), d_sp["err"].to_numpy(), X0, freqs_all, gp0["params"])
    idx = np.argsort(pg_all["dlnl_gp"])[::-1]
    picked = []
    print("  Top 8 GP-whitened peaks (4-exp/night, 2-200 d):", flush=True)
    for i in idx:
        pp = 1.0 / float(freqs_all[i])
        if all(abs(1.0 / pp - 1.0 / q) > 0.002 for q in picked):
            picked.append(pp)
            print(f"    P={pp:7.3f} d | dlnL_GP={pg_all['dlnl_gp'][i]:6.2f}", flush=True)
        if len(picked) >= 8: break

    # Year-by-year phase check on 4-exp/night SPIRou!
    print("\n--- 3. YEAR-BY-YEAR PHASE EVOLUTION (4-EXP/NIGHT SPIRou) AT P={:.5f} d ---".format(p_best), flush=True)
    for lbl, ds in [
        ("SP 2019-2020 (MJD<59150)", d_sp[d_sp["bjd"] < 2459150.5]),
        ("SP 2020-2022 (59150-59750)", d_sp[(d_sp["bjd"] >= 2459150.5) & (d_sp["bjd"] < 2459750.5)]),
        ("SP 2022-2025 (MJD>=59750)", d_sp[d_sp["bjd"] >= 2459750.5]),
    ]:
        ts = ds["bjd"].to_numpy() - t_ref
        X0s = rve.build_X0(ds, t_ref, [])
        X1s = np.column_stack([X0s, np.cos(om * ts), np.sin(om * ts)])
        l0s, _, _, _ = rve.fit_profile_jitter_loglik(ds["rv"].to_numpy(), ds["err"].to_numpy(), X0s)
        l1s, _, b1s, _ = rve.fit_profile_jitter_loglik(ds["rv"].to_numpy(), ds["err"].to_numpy(), X1s)
        Ks = float(np.hypot(b1s[-2], b1s[-1])); phis = math.degrees(math.atan2(-b1s[-1], b1s[-2]))
        print(f"  {lbl:28s} (n={len(ds):3d}n/{int(ds['n_exp'].sum()):3d}exp): K={Ks:5.2f} m/s | phi={phis:+7.1f} deg | dlnL_w={l1s-l0s:5.2f}", flush=True)

    # 4. CAB CARMENES Blue/Red chromaticity + AVC vs raw RV audit at p_best!
    print("\n--- 4. CAB CARMENES VIS BLUE/RED CHROMATICITY AUDIT (J21463+382) ---", flush=True)
    enc = urllib.parse.quote("J21463+382_SERVAL+RACOON.csv", safe="")
    rcab = requests.get(f"https://carmenes.cab.inta-csic.es/gto/getDR1DataPublic.action?id={enc}", timeout=25)
    cdf = pd.read_csv(io.BytesIO(rcab.content), low_memory=False)
    bjd_c = pd.to_numeric(cdf["BJD"], errors="coerce").to_numpy()
    blue_orders = [f"RVO_{o:03d}" for o in range(88, 119) if f"RVO_{o:03d}" in cdf.columns and f"E_RVO_{o:03d}" in cdf.columns]
    red_orders = [f"RVO_{o:03d}" for o in range(58, 88) if f"RVO_{o:03d}" in cdf.columns and f"E_RVO_{o:03d}" in cdf.columns]
    def wmean(orders):
        vals = cdf[orders].to_numpy(dtype=float); errs = cdf[[f"E_{o}" for o in orders]].to_numpy(dtype=float)
        ok = np.isfinite(vals) & np.isfinite(errs) & (errs > 0) & (errs < 200)
        w = np.where(ok, 1.0 / np.maximum(errs, 0.5)**2, 0.0); ws = np.sum(w, axis=1)
        return np.where(ws > 0, np.sum(w * np.where(ok, vals, 0.0), axis=1) / np.maximum(ws, 1e-12), np.nan)
    b_rv, r_rv = wmean(blue_orders), wmean(red_orders)
    avc_rv = pd.to_numeric(cdf["AVC"], errors="coerce").to_numpy() if "AVC" in cdf.columns else np.full(len(cdf), np.nan)
    u_pred = (A * np.cos(om * (bjd_c - t_ref)) + B * np.sin(om * (bjd_c - t_ref))) / K
    for lbl, arr in [("CAB_AVC", avc_rv), ("CAB_BLUE", b_rv), ("CAB_RED", r_rv), ("CAB_BLUE_MINUS_RED", b_rv - r_rv)]:
        m = np.isfinite(bjd_c) & np.isfinite(arr)
        ts = bjd_c[m] - t_ref; vs = arr[m] - np.median(arr[m])
        mad = 1.4826 * np.median(np.abs(vs)); k = np.abs(vs) <= max(5.0 * mad, 30.0)
        ts, vs, up = ts[k], vs[k], u_pred[m][k]
        X0c = np.column_stack([np.ones(len(ts)), ts / 365.25])
        X1c = np.column_stack([X0c, up])
        b1 = np.linalg.lstsq(X1c, vs, rcond=None)[0]
        resid = vs - X1c @ b1
        s2 = float(np.sum(resid**2)) / max(len(ts) - 3, 1)
        se = float(np.sqrt(s2 * np.linalg.pinv(X1c.T @ X1c)[-1, -1]))
        print(f"  {lbl:20s} (n={len(ts):2d}): K_proj={b1[-1]:+6.2f}+/-{se:4.2f} (z={b1[-1]/se:+5.2f})", flush=True)

    # 5. Resolve true TIC ID (wider 60" search for high-PM star ~0.9"/yr -> ~15" between 2000 & 2016) & check ExoFOP!
    print("\n--- 5. HIGH-PM TIC & EXOFOP AUDIT FOR LSPM J2146+3813 ---", flush=True)
    rr = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                      params={"-source": "IV/39/tic82", "-c": "326.59197 +38.21805", "-c.rs": "60",
                              "-out": "TIC,Tmag,Vmag,Jmag,Hmag,Kmag,Mass,Rad,Teff,_r", "-out.max": "5", "-sort": "Tmag"}, timeout=20)
    lines = [l for l in rr.text.splitlines() if l and not l.startswith("#")]
    for ln in lines[:6]:
        print(" ", ln, flush=True)
    if len(lines) >= 4:
        tic = int(float(lines[3].split("\t")[0].strip()))
        ef = requests.get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json", timeout=20).json()
        print(f"  ExoFOP TIC {tic}: basic={ef.get('basic_info')} | tois={len(ef.get('tois',[]) or [])} ctois={len(ef.get('ctois',[]) or [])} tags={ef.get('tags')} notes={len(ef.get('notes',[]) or [])} files={len(ef.get('files',[]) or [])}", flush=True)


if __name__ == "__main__":
    main()
