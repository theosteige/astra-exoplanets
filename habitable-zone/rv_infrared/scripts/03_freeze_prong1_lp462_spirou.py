#!/usr/bin/env python3
"""Step 3: Explicitly freeze and cryptographically SHA-256 seal Prong 1 blind predictions
(LP 462-27 / GJ 4333 primary lead + 25.16 d 1-yr/Prot/3 alias + untested CARMENES HZ leads
+ strictly unopened SPIRou positive & negative controls) BEFORE opening ANY new SPIRou velocities!

All discovery ephemerides are fit strictly on existing discovery-only CARMENES DR1 data
(../rv_neon/data/carmenes_rvs.parquet). Sign convention, disjoint dataset rules, RV estimator,
and pass/refute/underpowered criteria are explicitly sealed inside the JSON payload."""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
PRED = ROOT / "predictions"
PRED.mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
import rv_engine as rve


def fit_carmenes_ephem(cid: str, p_init: float, tier: str, spirou_target: str,
                       use_gp: bool, known_p: list, note: str,
                       cat: pd.DataFrame, rv_all: pd.DataFrame) -> dict:
    s = cat[cat["carmenes_id"] == cid].iloc[0]
    d = rv_all[rv_all["object"] == cid].copy()
    rv_col = "a_rv" if ("a_rv" in d.columns and d["a_rv"].notna().sum() >= 20) else "rv"
    err_col = "err_a_rv" if rv_col == "a_rv" else "err_rv"
    d = d.dropna(subset=["bjd", rv_col, err_col]).sort_values("bjd").reset_index(drop=True)
    med = float(np.median(d[rv_col]))
    mad = 1.4826 * float(np.median(np.abs(d[rv_col] - med)))
    d = d[np.abs(d[rv_col] - med) <= max(5.0 * mad, 30.0)].reset_index(drop=True)

    # Nightly inverse-variance bin (matching rv_coord/scripts/08c_freeze_prongC_seal.py)
    d["night"] = np.floor(d["bjd"] - 2400000.0 + 0.5).astype(int)
    rows = []
    for ng, g in d.groupby("night"):
        w = 1.0 / np.maximum(g[err_col].to_numpy(), 0.2) ** 2
        ws = float(np.sum(w))
        rows.append({
            "bjd": float(np.sum(w * g["bjd"].to_numpy()) / ws),
            "rv": float(np.sum(w * g[rv_col].to_numpy()) / ws),
            "err": float(1.0 / np.sqrt(ws)),
            "group": "CARMENES",
        })
    d = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    d["rv"] = d["rv"] - d["rv"].median()

    t_ref = float(d["bjd"].mean())
    t_rel = d["bjd"].to_numpy() - t_ref
    span = float(np.ptp(t_rel))
    known_p = known_p or []
    X0 = rve.build_X0(d, t_ref, known_p)
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)
    gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(15.0, 40.0, 75.0), maxiter=60)

    f0 = 1.0 / p_init
    df_half = min(1.5 / span, 0.05 * f0)
    f_prof = np.linspace(max(1e-4, f0 - df_half), f0 + df_half, 121)

    if use_gp:
        res_g = rve.gp_whitened_periodogram(t_rel, y, err, X0, f_prof, gp0["params"])
        bi = int(np.argmax(res_g["dlnl_gp"]))
        f_best = float(f_prof[bi])
        d_arr = res_g["dlnl_gp"]
        above = f_prof[d_arr >= float(d_arr[bi]) - 0.5]
        sigma_f = max(float(0.5 * (above[-1] - above[0])) if len(above) >= 2 else 0.25 / span, 0.05 / span)
        w = 2.0 * np.pi * f_best
        X1 = np.column_stack([X0, np.cos(w * t_rel), np.sin(w * t_rel)])
        gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"], 40.0), maxiter=60)
        A, B = float(gp1["beta"][-2]), float(gp1["beta"][-1])
        K = float(np.hypot(A, B))
        ll1_w, sj1_w, _, _ = rve.fit_profile_jitter_loglik(y, err, X1)
        wt = 1.0 / (err**2 + sj1_w**2)
        cov1_w = np.linalg.pinv((X1 * wt[:, None]).T @ X1)
        se_K = float(np.sqrt(max(cov1_w[-2, -2], cov1_w[-1, -1], 1e-6)))
        dlnl_disc = float(gp1["ll"] - gp0["ll"])
        dlnl_white = float(ll1_w - ll0)
    else:
        lls = []
        for ff in f_prof:
            ww = 2.0 * np.pi * ff
            X1 = np.column_stack([X0, np.cos(ww * t_rel), np.sin(ww * t_rel)])
            l1, _, _, _ = rve.fit_profile_jitter_loglik(y, err, X1)
            lls.append(l1)
        lls = np.asarray(lls)
        bi = int(np.argmax(lls))
        f_best = float(f_prof[bi])
        above = f_prof[lls >= float(lls[bi]) - 0.5]
        sigma_f = max(float(0.5 * (above[-1] - above[0])) if len(above) >= 2 else 0.25 / span, 0.05 / span)
        w = 2.0 * np.pi * f_best
        X1 = np.column_stack([X0, np.cos(w * t_rel), np.sin(w * t_rel)])
        ll1_w, sj1_w, b1_w, _ = rve.fit_profile_jitter_loglik(y, err, X1)
        wt = 1.0 / (err**2 + sj1_w**2)
        cov1_w = np.linalg.pinv((X1 * wt[:, None]).T @ X1)
        A, B = float(b1_w[-2]), float(b1_w[-1])
        K = float(np.hypot(A, B))
        se_K = float(np.sqrt((A**2 * cov1_w[-2, -2] + B**2 * cov1_w[-1, -1]) / max(K**2, 1e-9)))
        gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"], 40.0), maxiter=60)
        dlnl_disc = float(ll1_w - ll0)
        dlnl_white = dlnl_disc

    p_best = 1.0 / f_best
    sigma_p = float(sigma_f / (f_best**2))
    phi = float(np.arctan2(-B, A))
    t0_max = float(t_ref + (phi / (2.0 * np.pi)) * p_best)
    msini = rve.rv_amp_to_mearth(K, p_best, float(s["mass"]))

    return {
        "tier": tier,
        "carmenes_id": cid,
        "star_name": str(s["name"]),
        "spirou_target_name": spirou_target,
        "ra_deg": float(s["ra"]),
        "dec_deg": float(s["dec"]),
        "mass_msun": float(s["mass"]),
        "p_rot_cat_d": float(s["p_rot"]) if pd.notna(s["p_rot"]) else None,
        "n_disc_nights": int(len(d)),
        "span_disc_d": float(span),
        "t_ref_bjd": float(t_ref),
        "period_pred_d": float(p_best),
        "sigma_period_d": float(sigma_p),
        "freq_pred_dinv": float(f_best),
        "sigma_freq_dinv": float(sigma_f),
        "A_pred": A,
        "B_pred": B,
        "K_pred_ms": K,
        "se_K_pred_ms": se_K,
        "phi_pred_rad": phi,
        "t0_rvmax_bjd": t0_max,
        "msini_pred_me": float(msini),
        "dlnl_disc": dlnl_disc,
        "dlnl_white": dlnl_white,
        "dlnl_gp": float(gp1["ll"] - gp0["ll"]),
        "gp_per_d": float(gp0["period_gp"]),
        "known_periods_subtracted": known_p,
        "ephem_mode": "GP_ROT" if use_gp else "WHITE",
        "note": note,
    }


def main():
    cat = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_catalog_hz.parquet")
    rv_all = pd.read_parquet(WORKSPACE / "rv_neon/data/carmenes_rvs.parquet")

    # Verify exact CARMENES IDs for positive/negative controls
    for check_nm in ["J23216+172", "J06011+595", "J23351-023", "J12479+097", "J00067-075", "J06548+332", "J11033+359", "J00183+440", "J13299+102", "J11054+435"]:
        hit = cat[cat["carmenes_id"] == check_nm]
        assert len(hit) == 1, f"Missing {check_nm} in CARMENES catalog!"

    specs = [
        # --- PRIMARY TARGET (LP 462-27 / GJ 4333) + 1-yr / Prot/3 ALIAS ---
        ("J23216+172", 23.4589, "primary_lead", "GJ4333", True, [],
         "LP 462-27 / GJ 4333 primary CARMENES GP lead (23.4705d, 3.55 Me, Opt HZ; achromatic in CAB VIS p=0.934; 191 untouched SPIRou nights)"),
        ("J23216+172", 25.1491, "primary_alias_1yr_prot3", "GJ4333", True, [],
         "LP 462-27 1-yr alias (25.1624d) near Prot/3 = 74.7/3 = 24.90 d"),

        # --- UNTESTED / UNDERPOWERED NORTHERN CARMENES HZ LEADS WITH DEEP PUBLIC SPIROU ---
        ("J06011+595", 36.51, "secondary_lead", "GJ3378", False, [21.45],
         "G 192-13 / GJ 3378 Cons HZ 36.51d lead (underpowered in HIRES; 869 untouched SPIRou obs)"),
        ("J23351-023", 7.4845, "secondary_lead", "GJ1286", False, [],
         "GJ 1286 untested CARMENES 7.48d Opt HZ lead (969 untouched SPIRou obs)"),
        ("J12479+097", 30.6018, "secondary_lead", "GJ 486", False, [1.4671],
         "Wolf 437 / GJ 486 untested CARMENES 30.60d lead (known 1.467d b subtracted; 211 untouched SPIRou obs)"),

        # --- STRICTLY UNOPENED POSITIVE CONTROLS (ZERO SPIROU RVs OPENED!) ---
        ("J06011+595", 21.45, "positive_control", "GJ3378", False, [],
         "Known HZ super-Earth GJ 3378 b (21.45d, 2.3 Me; 869 untouched SPIRou obs)"),
        ("J00067-075", 10.3465, "positive_control", "GJ1002", False, [21.202],
         "Known HZ Earth-mass planet GJ 1002 b (10.35d, 1.08 Me; 884 untouched SPIRou obs)"),
        ("J00067-075", 21.202, "positive_control", "GJ1002", False, [10.3465],
         "Known HZ Earth-mass planet GJ 1002 c (21.20d, 1.36 Me; 884 untouched SPIRou obs)"),
        ("J06548+332", 14.238, "positive_control", "Gl251", False, [],
         "Known super-Earth GJ 251 b (14.24d, 4.0 Me; 773 untouched SPIRou obs)"),
        ("J11033+359", 12.946, "positive_control", "Gl411", False, [],
         "Known super-Earth Lalande 21185 / GJ 411 b (12.95d, 2.69 Me; 1,476 untouched SPIRou obs)"),
        ("J00183+440", 11.4407, "calibration_positive_control", "Gl15A", False, [],
         "Known super-Earth GJ 15 A b (11.44d, 3.03 Me; 1-exp/night used for APERO drift-sign calibration; full 4-exp/night binned test)"),

        # --- STRICTLY UNOPENED NEGATIVE CONTROLS (REFUTED OPTICAL LEADS IN DEEP SPIROU!) ---
        ("J13299+102", 47.8158, "negative_control", "Gl514", False, [140.43],
         "Gl 514 / BD+11 2576 47.82d optical lead refuted by 171 HARPS nights (z=-2.33; 1,122 untouched SPIRou obs)"),
        ("J11054+435", 35.80, "negative_control", "Gl412A", False, [],
         "Gl 412 A / BD+44 2051A 35.80d CLS lead refuted in rv_coord Prong F (926 untouched SPIRou obs)"),
    ]

    preds = []
    for cid, p0, tier, sp_tgt, use_gp, kp, note in specs:
        p = fit_carmenes_ephem(cid, p0, tier, sp_tgt, use_gp, kp, note, cat, rv_all)
        preds.append(p)
        print(
            f"  [{tier:28s}] {cid:11s} {p['star_name']:14s} -> SPIRou={sp_tgt:8s} | "
            f"P={p['period_pred_d']:7.4f}+/-{p['sigma_period_d']:.4f}d K={p['K_pred_ms']:4.2f}+/-{p['se_K_pred_ms']:.2f} "
            f"phi={p['phi_pred_rad']:+5.2f} dlnL={p['dlnl_disc']:5.2f} (GP={p['dlnl_gp']:5.2f})",
            flush=True,
        )

    payload = {
        "campaign": "rv_infrared_prong1_LP462_27_and_CARMENES_to_CADC_SPIRou",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "sign_convention": "v_pred(t) = A_pred * cos(2*pi*(t - t_ref_bjd)/P) + B_pred * sin(2*pi*(t - t_ref_bjd)/P) = K_pred * cos(2*pi*(t - t_ref_bjd)/P - phi_pred_rad), with positive RV receding (m/s), t in BJD TDB.",
        "disjoint_data_choice": {
            "archive": "CADC CFHT/SPIRou public APERO 0.7.295 v.fits (HTTP Range header streaming, zero FITS stored)",
            "query_filter": "collection='CFHT', instrument_name='SPIRou', productID LIKE '%v', uri LIKE '%v.fits', dataRelease <= '2026-12-13', exact target_name + header DRSOBJN match (no wide-binary contamination), VERSION == '0.7.295'",
            "rv_estimator_primary": "Nightly inverse-variance-weighted MKT_ARV + RV_DRIFT*1000.0 (m/s), weighted by 1/max(MKT_AERV, 1.0)^2, 5-MAD outlier clipping, evaluated under both profile-jitter white noise and celerite2 RotationTerm GP + telemetry vetting (CCF_FWHM, CCF_BIS, CCF_CONT, BERV, TLPEH2O, AIRMASS, RV_DRIFT)",
            "rv_estimator_secondary_trigger": "If LP 462-27 has se_K > 0.55 m/s OR |z_fixed| >= 2.0 OR |z_gp| >= 2.0, execute independent streaming t.fits Line-by-Line (LBL / Bouchy+2001 template-matching) extraction in memory as secondary validation.",
            "strict_exclusions": "Zero CARMENES DR1, zero Tal-Or+19 HIRES, zero CLS HIRES, zero ESO/HARPS/ESPRESSO/NIRPS, zero Gaia, zero TESS/K2/Kepler/ground photometry.",
        },
        "decision_criteria": {
            "confirm": "z_fixed >= 3.0 (or z_gp >= 3.0 with dlnL_prior >= 3.0), K_hold in [0.4, 2.5]*K_pred, sign-flip z_flip < 0, |z_quad| < |z_fixed|, all activity/telemetry p > 0.01 (or survives detrending at z >= 3.0), stronger than 1-yr/Prot/3 alias, and corroborated by streaming t.fits LBL.",
            "refute": "se_K <= 0.55 m/s AND (z_fixed < 1.5 AND z_gp < 1.5 AND dlnL_prior < 1.0) OR activity/rotation/alias veto.",
            "underpowered": "se_K > 0.55 m/s without refutation (triggers streaming t.fits LBL upgrade).",
        },
        "blind_assertion": "ALL predictions fit exclusively on discovery-only CARMENES DR1. ZERO CADC SPIRou velocities have been retrieved or inspected for GJ4333 (LP 462-27), GJ3378, GJ1286, GJ 486, GJ1002, Gl251, Gl411, Gl514, or Gl412A. Only Gl15A (tagged calibration_positive_control, 1-exp/night) was inspected prior to this seal to verify APERO 0.7.295 header schema and RV_DRIFT sign convention.",
        "n_predictions": len(preds),
        "predictions": preds,
    }

    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_path = PRED / "frozen_predictions_prong1_lp462_spirou.json"
    p_path.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    seal = {
        "file": p_path.name,
        "sha256": sha,
        "frozen_utc": payload["frozen_utc"],
        "n_predictions": len(preds),
    }
    (PRED / "seal_prong1_lp462_spirou.json").write_text(json.dumps(seal, indent=2))
    (PRED / "seal_prong1_lp462_spirou.sha256").write_text(f"{sha}  {p_path.name}\n")
    print(f"\nCRYPTOGRAPHIC SEAL FROZEN (PRONG 1): {sha}", flush=True)
    print(f"FROZEN UTC: {payload['frozen_utc']} ({len(preds)} predictions)", flush=True)


if __name__ == "__main__":
    main()
