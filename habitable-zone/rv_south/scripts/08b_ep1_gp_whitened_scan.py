#!/usr/bin/env python3
"""
Step 4D (Epoch 1 ONLY): GP-whitened HZ discovery scan across all 32 quiet M dwarfs
(plus diagnosis of the 4 high-RMS TIC stars and eccentric-planet baseline check).

Finds any low-mass (<=3 or <=10 M_earth) Optimistic-HZ candidate that might have been
masked below dlnL_white = 5.5 by correlated stellar-rotation noise.
"""

import importlib.util
import json
import warnings
from pathlib import Path

import celerite2
from celerite2 import terms
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = Path(".").resolve()
LOCK_PATH = ROOT / "rv_south" / "protocol" / "protocol_and_split_lock.json"
RES_DIR = ROOT / "rv_south" / "results"

# Import helpers from 08_ep1_discovery_and_gp.py
spec = importlib.util.spec_from_file_location("ep1mod", ROOT / "rv_south/scripts/08_ep1_discovery_and_gp.py")
ep1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ep1)


def gp_whitened_periodogram(t, y, err, inst_idx, X0, P_grid):
    """Fit null GP (gp0), then scan exact GP-covariance-weighted GLS delta-lnL across P_grid."""
    order = np.argsort(t)
    t_s = t[order].copy()
    for i in range(1, len(t_s)):
        if t_s[i] <= t_s[i - 1]:
            t_s[i] = t_s[i - 1] + 1e-5
    y_s = y[order]
    err_s = err[order]
    inst_s = inst_idx[order]
    X_s = X0[order]
    uniq_inst = sorted(set(inst_s))

    gp0 = ep1.fit_celerite_gp(t_s, y_s, err_s, inst_s, X_s, P_cand=None)
    # Reconstruct C_0 at null MAP hyperparameters
    diag = err_s**2 + 0.0
    for u in uniq_inst:
        diag[inst_s == u] += gp0["jits"][int(u)] ** 2
    kernel = terms.RotationTerm(
        sigma=gp0["gp_sigma"], period=gp0["gp_period"], Q0=gp0["gp_Q0"], dQ=0.5, f=0.5
    )
    gp = celerite2.GaussianProcess(kernel, mean=0.0)
    gp.compute(t_s, diag=diag)

    Cinv_X = gp.apply_inverse(X_s)
    Cinv_y = gp.apply_inverse(y_s[:, None])[:, 0]
    A0 = X_s.T @ Cinv_X
    A0[np.diag_indices_from(A0)] += 1e-9
    A0_inv = np.linalg.inv(A0)
    beta0 = A0_inv @ (X_s.T @ Cinv_y)
    r0 = y_s - X_s @ beta0
    Cinv_r0 = gp.apply_inverse(r0[:, None])[:, 0]

    dt = t_s - ep1.T_REF
    dlnL_arr = np.zeros(len(P_grid))
    for i, P in enumerate(P_grid):
        w = 2.0 * np.pi * dt / P
        S = np.column_stack([np.cos(w), np.sin(w)])
        Cinv_S = gp.apply_inverse(S)
        # Schur complement for exact GLS with X_s profiled out under C_0
        M = S.T @ Cinv_S - (S.T @ Cinv_X) @ A0_inv @ (Cinv_X.T @ S)
        M[0, 0] += 1e-9
        M[1, 1] += 1e-9
        rhs = S.T @ Cinv_r0
        ab = np.linalg.solve(M, rhs)
        dlnL_arr[i] = 0.5 * max(0.0, float(np.dot(ab, rhs)))
    return gp0, dlnL_arr


def main():
    lock = json.loads(LOCK_PATH.read_text())
    print("=== STEP 4D: GP-WHITENED HZ SCAN & HIGH-RMS DIAGNOSTICS (Ep1 ONLY) ===")

    # First diagnose the 4 high-RMS TIC stars (period & optical/NIR ratio)
    print("\n--- High-RMS Fresh TIC Targets Diagnosis ---")
    for tname in ["TIC464410508", "TIC71274771", "TIC427346731", "TIC151584725"]:
        t = next(x for x in lock["targets"] if x["target_name"] == tname)
        dh, dn = ep1.load_clean_ep1(tname, int(t["split"]["split_night_mjd"]))
        P_fast = 1.0 / np.linspace(1.0 / 120.0, 1.0 / 1.5, 4000)
        Xh = np.ones((len(dh), 1))
        _, _, d_h, _, _ = ep1.fast_periodogram_white(dh["bjd"].to_numpy(), dh["rv_ms"].to_numpy(), dh["rv_err_ms"].to_numpy(), np.zeros(len(dh), int), Xh, P_fast)
        Ph = float(P_fast[np.argmax(d_h)])
        # Check HARPS vs NIRPS amplitude at Ph
        wh = 2 * np.pi * (dh["bjd"].to_numpy() - ep1.T_REF) / Ph
        _, bh, _, _, _ = ep1.profile_white_lnL(dh["bjd"].to_numpy(), dh["rv_ms"].to_numpy(), dh["rv_err_ms"].to_numpy(), np.zeros(len(dh), int), np.column_stack([Xh, np.cos(wh), np.sin(wh)]))
        wn = 2 * np.pi * (dn["bjd"].to_numpy() - ep1.T_REF) / Ph
        Xn = np.ones((len(dn), 1))
        _, bn, _, _, _ = ep1.profile_white_lnL(dn["bjd"].to_numpy(), dn["rv_ms"].to_numpy(), dn["rv_err_ms"].to_numpy(), np.ones(len(dn), int), np.column_stack([Xn, np.cos(wn), np.sin(wn)]))
        kh, kn = np.hypot(bh[-2], bh[-1]), np.hypot(bn[-2], bn[-1])
        fwhm_p, _ = ep1.gls_activity_pvalue(dh["bjd"].to_numpy(), dh["fwhm"].to_numpy(), Ph)
        bis_p, _ = ep1.gls_activity_pvalue(dh["bjd"].to_numpy(), dh["bis"].to_numpy(), Ph)
        print(f"  {tname:14s}: dominant P={Ph:6.2f}d (dlnL_h={np.max(d_h):5.1f}) | K_HARPS={kh:6.1f} m/s, K_NIRPS={kn:6.1f} m/s (ratio={kh/max(kn,0.1):.2f}) | H_fwhm p={fwhm_p:.4f}, H_bis p={bis_p:.4f}")

    # Now run GP-whitened HZ scan across ALL quiet M dwarfs (harps_rms < 40 m/s or known eccentric subtracted)
    print("\n--- GP-Whitened HZ Scan (dlnL_gp_white >= 5.0) ---")
    gp_hits = []
    for t in lock["targets"]:
        tname = t["target_name"]
        role = t["role"]
        dh, dn = ep1.load_clean_ep1(tname, int(t["split"]["split_night_mjd"]))
        nh, nn = len(dh), len(dn)
        if nh < 12 and nn < 12:
            continue
        # Skip the 4 ~100-340 m/s young active stars (huge spot rotation)
        if nh >= 10 and np.std(dh["rv_ms"]) > 50.0 and tname != "LP804-27":
            continue

        hz = t["hz_kopparapu2014"]
        p_in, p_out = float(hz["p_opt_in_d"]), float(hz["p_opt_out_d"])
        known_ps = [kp["P_days"] for kp in t["known_nea_planets"] if kp["P_days"] is not None]
        # Add 2nd harmonic for eccentric HIP 79431 b (111.7 d -> 55.85 d)
        extra_harm = [55.85] if tname == "LP804-27" else []

        # Primary channel for GP-whitening: HARPS if nh >= 22 (highest precision!), else JOINT
        channels_to_scan = []
        if nh >= 22:
            channels_to_scan.append(("HARPS", dh["bjd"].to_numpy(), dh["rv_ms"].to_numpy(), dh["rv_err_ms"].to_numpy(), np.zeros(nh, int)))
        if nh >= 10 and nn >= 10:
            dc = pd.concat([dh.assign(inst_idx=0), dn.assign(inst_idx=1)], ignore_index=True).sort_values("bjd")
            channels_to_scan.append(("JOINT", dc["bjd"].to_numpy(), dc["rv_ms"].to_numpy(), dc["rv_err_ms"].to_numpy(), dc["inst_idx"].to_numpy()))
        elif nn >= 18:
            channels_to_scan.append(("NIRPS", dn["bjd"].to_numpy(), dn["rv_ms"].to_numpy(), dn["rv_err_ms"].to_numpy(), np.ones(nn, int)))

        for ch_name, tc, yc, ec, ic in channels_to_scan:
            span = float(np.ptp(tc))
            p_lo = max(3.0, p_in)
            p_hi = min(p_out, 0.90 * span)
            if p_hi <= p_lo * 1.05:
                continue
            inner_k = [p for p in known_ps if p <= 0.85 * span] + [p for p in extra_harm if p <= 0.85 * span]
            has_outer = any(p > 0.85 * span for p in known_ps)
            X0 = ep1.build_nuisance_X(tc, ic, inner_k, include_trend=has_outer)
            df_step = 1.0 / (6.0 * max(span, 100.0))
            P_grid = 1.0 / np.arange(1.0 / p_hi, 1.0 / p_lo, df_step)[::-1]
            gp0, d_arr = gp_whitened_periodogram(tc, yc, ec, ic, X0, P_grid)

            mask_ok = np.ones(len(P_grid), dtype=bool)
            for kp in known_ps + extra_harm:
                mask_ok &= (np.abs(P_grid - kp) / kp > 0.05)
            vals = np.where(mask_ok, d_arr, -1.0)
            idx = int(np.argmax(vals))
            if vals[idx] < 5.0:
                continue
            Pp = float(P_grid[idx])
            # Exact full GP refit at Pp!
            gp1 = ep1.fit_celerite_gp(tc, yc, ec, ic, X0, P_cand=Pp)
            dlnL_gp_exact = gp1["lnL"] - gp0["lnL"]
            a_gp, b_gp = float(gp1["beta"][-2]), float(gp1["beta"][-1])
            K_gp = float(np.hypot(a_gp, b_gp))
            se_gp = float(np.sqrt(0.5 * (gp1["cov"][-2, -2] + gp1["cov"][-1, -1]))) if gp1["cov"] is not None else np.nan
            ms_gp = ep1.msini_mearth(K_gp, Pp, float(t["mass_msun"]))

            # Activity check
            act_ps = {}
            if nh >= 10:
                for col in ["fwhm", "contrast", "bis", "berv", "drift_rv_ms"]:
                    act_ps[f"H_{col}"], _ = ep1.gls_activity_pvalue(dh["bjd"].to_numpy(), dh[col].to_numpy(dtype=float), Pp)
            if nn >= 10:
                for col in ["fwhm", "contrast", "bis", "flux_asym", "berv", "drift_rv_ms"]:
                    act_ps[f"N_{col}"], _ = ep1.gls_activity_pvalue(dn["bjd"].to_numpy(), dn[col].to_numpy(dtype=float), Pp)
            min_ak = min(act_ps, key=lambda k: act_ps[k]) if act_ps else "none"
            min_ap = float(act_ps[min_ak]) if act_ps else 1.0

            print(f"  [GP-WHITE] {tname:12s} ({ch_name:5s}) P={Pp:6.2f}d | dlnL_fast={vals[idx]:4.1f} -> exact dlnL_gp={dlnL_gp_exact:+5.2f} | K_gp={K_gp:4.2f}±{se_gp:4.2f} ({ms_gp:4.1f}Me) | gp_P={gp0['gp_period']:5.1f}d | act={min_ak}:{min_ap:.4f}", flush=True)
            gp_hits.append({
                "target_name": tname, "role": role, "is_fresh": t["is_fresh_sample"], "channel": ch_name,
                "P_ep1": round(Pp, 4), "dlnL_gp_fast": round(float(vals[idx]), 2), "dlnL_gp_exact": round(dlnL_gp_exact, 2),
                "K_gp": round(K_gp, 2), "se_gp": round(se_gp, 2), "a_cos_gp": round(a_gp, 3), "b_sin_gp": round(b_gp, 3),
                "msini_gp_Me": round(ms_gp, 2), "gp0_period": round(gp0["gp_period"], 1), "gp0_sigma": round(gp0["gp_sigma"], 2),
                "min_act_key": min_ak, "min_act_p": round(min_ap, 5),
            })

    out_df = pd.DataFrame(gp_hits).sort_values("dlnL_gp_exact", ascending=False) if gp_hits else pd.DataFrame()
    out_df.to_csv(RES_DIR / "ep1_gp_whitened_hz_hits.csv", index=False)
    print(f"\nSaved {len(out_df)} GP-whitened HZ hits to rv_south/results/ep1_gp_whitened_hz_hits.csv")


if __name__ == "__main__":
    main()
