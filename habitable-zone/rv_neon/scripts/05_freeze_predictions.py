#!/usr/bin/env python3
"""Step 4C: Freeze exact CARMENES DR1 discovery predictions (period, phase, amplitude,
uncertainties, sign convention, nuisance model, and holdout test rules) and seal
with SHA-256 hash BEFORE retrieving any disjoint archival holdout RV series."""
import datetime
import hashlib
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize

# Reuse exact CARMENES cleaning & baseline logic from 02_carmenes_search.py
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
s02 = import_module("02_carmenes_search")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
PRED = ROOT / "predictions"
PRED.mkdir(parents=True, exist_ok=True)

T_REF_BJD = 2458000.0  # Universal fixed reference epoch (BJD TDB)

# All 16 CARMENES HZ candidates with verified disjoint DACE/ESO metadata coverage,
# explicitly stratified into primary_clean vs secondary_caution BEFORE seeing holdout RVs,
# plus 2 end-to-end disjoint positive controls (GJ 273 b, HN Lib b).
FREEZE_LIST = [
    # --- PRIMARY CLEAN NOVEL HZ CANDIDATES (no CRX/activity/Prot/harmonic veto) ---
    ("J05421+124", "V1352 Ori", 13.2321, "primary_clean", "M4.0V, 2.26 Me, p_crx=0.85, DACE=129 HARPS"),
    ("J12479+097", "Wolf 437", 30.6018, "primary_clean", "GJ 486, 2.42 Me, p_crx=0.042, DACE=65 ESPRESSO+HARPS"),
    ("J03133+047", "CD Cet", 12.7386, "primary_clean", "1.37 Me, p_crx=0.53, DACE=26 ESPRESSO+HARPS"),
    ("J23351-023", "GJ 1286", 7.4845, "primary_clean", "0.87 Me, p_crx=0.53, DACE=12 ESPRESSO"),
    ("J01048-181", "GJ 1028", 18.2719, "primary_clean", "3.03 Me, p_crx=0.88, ESO=42 NIRPS (no DACE)"),
    ("J19169+051N", "V1428 Aql", 34.8430, "primary_clean", "GJ 752 A, 4.76 Me, p_crx=0.17, DACE=159 HARPS"),
    ("J14342-125", "HN Lib", 52.7840, "primary_clean", "4.67 Me (note Prot~96d -> Prot/2~48d caution), DACE=15 HARPS+ESPRESSO, ESO=31H/47N"),
    ("J21019-063", "Wolf 906", 47.3469, "primary_clean", "GJ 816, 7.60 Me, p_crx=0.40, DACE=19 HARPS"),
    ("J07287-032", "GJ 1097", 25.7307, "primary_clean", "7.63 Me, p_crx=0.61, DACE=10 HARPS"),
    ("J01433+043", "GJ 70", 43.7089, "primary_clean", "7.28 Me, p_crx=0.88, DACE=10 HARPS"),
    ("J05033-173", "LP 776-46", 50.8451, "primary_clean", "9.03 Me, p_crx=0.42, DACE=10 HARPS"),
    # --- SECONDARY / VETTING-CAUTION CANDIDATES (tracked for calibration honesty) ---
    ("J16554-083N", "GJ 643", 22.0691, "secondary_caution", "3.05 Me, CRX caution p=0.0013, DACE=33 HARPS + ESO=55H/90N"),
    ("J13299+102", "BD+11 2576", 47.8158, "secondary_caution", "GJ 514, 3.21 Me, caution: near P_b/3=46.8d of eccentric GJ 514 b, DACE=178"),
    ("J13457+148", "HD 119850", 33.8901, "secondary_caution", "GJ 526, 5.43 Me, caution: low CCF z=0.27 & Stefanov+2025 negative prior art, DACE=111"),
    ("J17378+185", "BD+18 3421", 121.1967, "secondary_vetoed_crx", "GJ 686, 8.60 Me, vetoed by CRX p=5.8e-5, DACE=20 HARPS"),
    ("J02002+130", "TZ Ari", 14.5904, "secondary_vetoed_crx", "6.11 Me, vetoed by CRX-RV r=-0.59, DACE=28 HARPS+ESPRESSO"),
    # --- POSITIVE CONTROLS (known temperate planets predicted from CARMENES DR1 alone) ---
    ("J07274+052", "Luyten's Star", 18.6739, "positive_control", "Known planet GJ 273 b (P=18.650 d, 2.89 Me) — tests sign/epoch/pipeline"),
    ("J16303-126", "V2306 Oph", 17.9130, "positive_control", "Known planet Wolf 1061 c (P=17.872 d, 3.41 Me) — tests sign/epoch/pipeline"),
]


def refine_nonlinear_carmenes(d: pd.DataFrame, known_periods: list, P_init: float):
    """Exact profile-likelihood refinement of (freq, sigma_j, a_cos, b_sin) at T_REF_BJD."""
    t_bjd = d["bjd"].to_numpy()
    t_rel = t_bjd - T_REF_BJD
    span = float(np.ptp(t_bjd))
    y = d["a_rv"].to_numpy()
    err = d["err_a_rv"].to_numpy()
    err2 = err ** 2
    X0 = s02.build_design_matrix(t_rel, known_periods, trend=True)
    ll0, sj0, _, _ = s02.fit_profile_jitter_loglik(y, err, X0)

    f0 = 1.0 / P_init
    # Search fine local grid around f0 +- 1.5/span to locate exact global peak of profile LL
    f_grid = np.linspace(max(1e-4, f0 - 1.2 / span), f0 + 1.2 / span, 81)
    best_ll = -np.inf
    best_f = f0
    for fg in f_grid:
        om = 2.0 * np.pi * fg
        Xg = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
        llg, _, _, _ = s02.fit_profile_jitter_loglik(y, err, Xg)
        if llg > best_ll:
            best_ll = llg
            best_f = float(fg)

    # Polish with Nelder-Mead on (f, log_sj)
    def neg_ll_f(f_val):
        om = 2.0 * np.pi * f_val
        Xg = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
        llg, _, _, _ = s02.fit_profile_jitter_loglik(y, err, Xg)
        return -llg

    from scipy.optimize import minimize_scalar
    df_step = 0.15 / span
    opt = minimize_scalar(neg_ll_f, bounds=(max(1e-5, best_f - df_step), best_f + df_step), method="bounded")
    f_best = float(opt.x)
    om = 2.0 * np.pi * f_best
    X1 = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    ll1, sj1, beta1, _ = s02.fit_profile_jitter_loglik(y, err, X1)

    # Estimate sigma_f from second derivative (curvature) of profile log-likelihood
    h = max(1e-6, 0.02 / span)
    ll_p = -neg_ll_f(f_best + h)
    ll_m = -neg_ll_f(f_best - h)
    d2 = (ll_p - 2.0 * ll1 + ll_m) / (h ** 2)
    sigma_f = float(1.0 / math.sqrt(max(-d2, 1e-12))) if d2 < 0 else float(0.25 / span)
    sigma_f = min(sigma_f, 0.5 / span)
    P_best = 1.0 / f_best
    sigma_P = sigma_f / (f_best ** 2)

    # Covariance of (a_cos, b_sin) at f_best, sj1
    var = err2 + sj1 ** 2
    inv_s = 1.0 / np.sqrt(var)
    Xw = X1 * inv_s[:, None]
    cov = np.linalg.pinv(Xw.T @ Xw)
    a_cos = float(beta1[-2])
    b_sin = float(beta1[-1])
    K = math.hypot(a_cos, b_sin)
    c_ab = cov[-2:, -2:]
    g = np.array([a_cos / max(K, 1e-9), b_sin / max(K, 1e-9)])
    se_K = float(math.sqrt(max(float(g @ c_ab @ g), 1e-12)))
    phi_rad = math.atan2(b_sin, a_cos)
    # Time of RV maximum nearest T_REF_BJD: cos(2pi*(t-t_ref)/P - phi) = 1 -> t_max = t_ref + phi/(2pi)*P
    t_rv_max_bjd = T_REF_BJD + (phi_rad / (2.0 * math.pi)) * P_best

    return {
        "n_carmenes_nights": int(len(d)),
        "carmenes_bjd_min": float(t_bjd.min()),
        "carmenes_bjd_max": float(t_bjd.max()),
        "carmenes_bjd_mean": float(t_bjd.mean()),
        "carmenes_span_days": span,
        "t_ref_bjd": T_REF_BJD,
        "freq_pred_dinv": f_best,
        "sigma_freq_dinv": sigma_f,
        "period_pred_d": P_best,
        "sigma_period_d": sigma_P,
        "a_cos_ms": a_cos,
        "b_sin_ms": b_sin,
        "K_pred_ms": K,
        "se_K_ms": se_K,
        "cov_ab": [[float(c_ab[0, 0]), float(c_ab[0, 1])], [float(c_ab[1, 0]), float(c_ab[1, 1])]],
        "phi_rad": phi_rad,
        "t_rv_max_bjd": t_rv_max_bjd,
        "sigma_jit0_ms": sj0,
        "sigma_jit1_ms": sj1,
        "dlnl_carmenes": float(ll1 - ll0),
    }


def main():
    cat = pd.read_parquet(DATA / "carmenes_catalog_hz.parquet").set_index("carmenes_id")
    rvs = pd.read_parquet(DATA / "carmenes_rvs.parquet")
    with open(DATA / "strict_known_planets.json") as f:
        known_map = json.load(f)

    preds = []
    for cid, name, P_init, tier, note in FREEZE_LIST:
        star = cat.loc[cid]
        d = s02.clean_and_bin_star(rvs[rvs["object"] == cid])
        plist = known_map.get(cid, [])
        # For positive controls, exclude the target planet itself from baseline subtraction!
        if tier == "positive_control":
            known_p = [p["period"] for p in plist if p["period"] is not None and abs(p["period"] - P_init) / P_init > 0.05]
        else:
            known_p = [p["period"] for p in plist if p["period"] is not None and p["period"] < 1.5 * float(np.ptp(d["bjd"]))]

        fit = refine_nonlinear_carmenes(d, known_p, P_init)
        msini = s02.rv_amp_to_mearth(fit["K_pred_ms"], fit["period_pred_d"], float(star["mass"]))
        rec = {
            "carmenes_id": cid,
            "star": name,
            "ra_j2000": float(star["ra"]),
            "dec_j2000": float(star["dec"]),
            "mass_msun": float(star["mass"]),
            "p_hz_in_opt": float(star["p_hz_in_opt"]),
            "p_hz_out_opt": float(star["p_hz_out_opt"]),
            "tier": tier,
            "note": note,
            "known_periods_subtracted": known_p,
            "msini_pred_me": float(msini),
            **fit,
        }
        preds.append(rec)
        print(f"FROZEN [{tier:20s}] {cid:11s} {name:14s} P={fit['period_pred_d']:8.4f} +/- {fit['sigma_period_d']:6.4f} d | K={fit['K_pred_ms']:5.2f} +/- {fit['se_K_ms']:4.2f} m/s ({msini:4.2f} Me) | dlnL={fit['dlnl_carmenes']:5.2f} | phi={math.degrees(fit['phi_rad']):+6.1f} deg")

    payload = {
        "protocol_version": "rv_neon_blind_holdout_v1",
        "frozen_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "discovery_dataset": "CARMENES DR1 (GAVO TAP carmenes.rvs + CAB SERVAL+RACOON, 2016-2020)",
        "holdout_rule": "Strictly disjoint spectrographs (DACE HARPS/ESPRESSO/HARPS-N/SOPHIE/CORALIE and/or ESO Phase 3 NIRPS/HARPS/ESPRESSO). No CARMENES exposures in holdout.",
        "sign_convention": "v_pred(t) = a_cos * cos(2*pi*(t - t_ref_bjd)/P) + b_sin * sin(2*pi*(t - t_ref_bjd)/P), with t in BJD (TDB) and v in m/s. Note DACE rjd = BJD - 2400000.0 (verify against positive controls).",
        "primary_test_definition": {
            "test_1_fixed_phase": "Project holdout RVs (after instrument offsets, linear trend, and known_periods_subtracted) onto frozen unit template u(t) = (a_cos/K)*cos + (b_sin/K)*sin at exact frozen P. Report K_hold, se_K, signed z_fixed = K_hold/se_K, one-sided p_fixed, and exact Student-t dlnL_fixed.",
            "test_2_prior_freq_marg": "Integrate holdout predictive log-likelihood over Gaussian frequency prior N(freq_pred, sigma_freq^2) across +-3 sigma_f (61 points) with fixed discovery (a_cos, b_sin) phase propagated analytically from t_ref_bjd (no free phase retiming), plus report free-phase K_free, dphi_deg at f_best.",
            "test_3_holdout_ccf_veto": "Check holdout CCF FWHM, BIS, contrast, R'HK, Halpha, Na D periodogram power at frozen P and re-evaluate z_fixed after linearly detrending holdout RVs against available CCF indicators.",
            "confirmation_criteria": "A candidate is considered archivally confirmed ONLY if: (a) z_fixed >= 3.0 (or prior-integrated dlnL >= 4.5 with K_hold consistent within 2 sigma of K_pred and |dphi| < 45 deg), (b) no significant holdout CCF/activity peak at P and signal survives CCF detrending, (c) positive controls pass with correct phase sign.",
        },
        "predictions": preds,
    }

    pred_bytes = json.dumps(payload, indent=2, sort_keys=False).encode("utf-8")
    pred_path = PRED / "frozen_predictions.json"
    pred_path.write_bytes(pred_bytes)
    sha256 = hashlib.sha256(pred_bytes).hexdigest()

    seal = {
        "file": str(pred_path),
        "sha256": sha256,
        "bytes": len(pred_bytes),
        "frozen_utc": payload["frozen_utc"],
        "n_predictions": len(preds),
        "n_primary_clean": sum(1 for p in preds if p["tier"] == "primary_clean"),
        "n_positive_controls": sum(1 for p in preds if p["tier"] == "positive_control"),
    }
    seal_path = PRED / "seal.json"
    seal_path.write_text(json.dumps(seal, indent=2) + "\n")
    (PRED / "seal.sha256").write_text(f"{sha256}  frozen_predictions.json\n")
    print(f"\n=== CRYPTOGRAPHIC SEAL WRITTEN ===")
    print(f"File:   {pred_path}")
    print(f"SHA256: {sha256}")
    print(f"UTC:    {payload['frozen_utc']}")


if __name__ == "__main__":
    main()
