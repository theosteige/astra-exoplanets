#!/usr/bin/env python3
"""Step 6: Freeze exact Prong A HARPS discovery predictions (with nonlinear profile-likelihood
refinement of P, sigma_P, a_cos, b_sin, phi_rad at T_REF_BJD = 2458000.0) plus
positive & activity-vetoed negative controls, and write SHA-256 cryptographic seal
BEFORE retrieving ANY Prong A holdout RVs (ESPRESSO or post-2021 ESO Phase 3 HARPS)."""
import datetime
import hashlib
import json
import math
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.optimize import minimize_scalar

warnings.filterwarnings("ignore")

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve
s03 = __import__("03_prongA_harps_discovery")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
PRIOR = Path(__import__('os').environ['PREV'])
RV_NEON = Path(__file__).resolve().parent.parent.parent / "rv_neon"

T_REF_BJD = rve.T_REF_BJD

# Explicitly stratified BEFORE retrieving any holdout RVs!
PRONG_A_FREEZE = [
    # --- PRIMARY CLEAN NOVEL HZ CANDIDATES ---
    ("V* YZ Cet",   "V YZ Cet",   19.83,  "primary_clean", "M4V, 1.48 Me CONS HZ, dlnL=8.8 det=7.9 loo3=8.4 ccf_p=0.049 -> 57 ESPRESSO + 89 HARPS21", "ESPRESSO+HARPS21"),
    ("V* YZ Cet",   "V YZ Cet",   17.00,  "primary_clean", "M4V, 1.29 Me CONS HZ (note Prot/4~17.1d caution), dlnL=7.5 ccf_p=0.069 -> 57 ESPRESSO", "ESPRESSO+HARPS21"),
    ("G 268-38",    "LHS1140",     8.66,  "primary_clean", "M4.5V, 3.01 Me OPT HZ, dlnL=12.1 det=10.1 GP=7.7 loo3=8.5 cos=+1.00 -> 101 ESPRESSO + 69 HARPS21", "ESPRESSO+HARPS21"),
    ("G 268-38",    "LHS1140",    10.89,  "primary_clean", "M4.5V, 2.71 Me OPT HZ, dlnL=8.2 GP=5.3 ccf_p=0.0056 cos=+1.00 -> 101 ESPRESSO", "ESPRESSO+HARPS21"),
    ("BD-17   588", "TOI-455",    35.57,  "primary_clean", "LTT 1445 A, 6.61 Me CONS HZ, dlnL=7.7 det=7.6 GP=6.3 loo3=8.3 ccf_p=0.0105 -> 98 ESPRESSO + 43 HARPS21", "ESPRESSO+HARPS21"),
    ("HD  72673",   "HD  72673", 103.78,  "primary_clean", "K1V, 4.79 Me OPT HZ, dlnL=11.0 det=7.4 loo3=11.5 ccf_p=0.0020 cos=+1.00 -> 96 ESPRESSO + 38 HARPS21", "ESPRESSO+HARPS21"),
    ("HD     55",   "HD55",       64.28,  "primary_clean", "K5V, 5.82 Me OPT HZ, dlnL=7.4 det=8.4 GP=6.5 loo3=6.0 ccf_p=0.0115 cos=+1.00 -> 16 HARPS21", "HARPS21"),
    # --- SECONDARY / GP-OR-CCF CAUTION CALIBRATION TARGETS ---
    ("HD 161098",   "HD 161098", 241.13,  "secondary_caution", "K0V, 9.97 Me CONS HZ, dlnL=11.2 det=10.6 GP=4.7 (caution) -> 52 ESPRESSO + 99 HARPS21", "ESPRESSO+HARPS21"),
    ("HD 204961",   "GJ 832",     36.61,  "negative_rot_control", "Known retracted GJ 832 c (Prot~36d, GP=5.7, ccf_p=0.0003) -> 39 HARPS21", "HARPS21"),
    ("BD-05  5715", "Gl849",      39.77,  "negative_rot_control", "Known Prot~40d rotation (GP=5.3, ccf_p=0.0011) -> 22 HARPS21", "HARPS21"),
    ("CD-45  5378", "GJ367",      62.63,  "negative_ccf_control", "CCF-contrast vetoed (p<1e-5, GP=7.5) -> 132 HARPS21", "HARPS21"),
    # --- END-TO-END POSITIVE CONTROLS (KNOWN TEMPERATE HZ PLANETS) ---
    ("HD  85512",   "HD 85512",   58.43,  "positive_control", "Known HD 85512 b (58.43d, 3.6 Me) -> fixes rv_neon commissioning + km/s bugs!", "ESPRESSO_DACE_FIX"),
    ("L   98-59",   "TOI-175",    23.064, "positive_control", "Known L 98-59 f (23.06d, 2.8 Me HZ) -> 66 ESPRESSO nights!", "ESPRESSO"),
    ("BD-07  4003", "GJ581",      12.914, "positive_control", "Known GJ 581 c (12.91d, 5.5 Me) -> 80 ESO P3 HARPS 2021-2026 nights!", "HARPS21"),
]


def refine_harps_pred(d: pd.DataFrame, known_p: list, P_init: float):
    t_bjd = d["bjd"].to_numpy()
    t_rel = t_bjd - T_REF_BJD
    span = float(np.ptp(t_bjd))
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    X0 = rve.build_X0(d, T_REF_BJD, known_p)
    ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)

    f0 = 1.0 / P_init
    f_grid = np.linspace(max(1e-4, f0 - 1.2 / span), f0 + 1.2 / span, 81)
    best_ll, best_f = -np.inf, f0
    for fg in f_grid:
        om = 2.0 * np.pi * fg
        Xg = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
        llg, _, _, _ = rve.fit_profile_jitter_loglik(y, err, Xg)
        if llg > best_ll:
            best_ll, best_f = llg, float(fg)

    def nll(fv):
        om = 2.0 * np.pi * fv
        Xg = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
        llg, _, _, _ = rve.fit_profile_jitter_loglik(y, err, Xg)
        return -llg

    step = 0.15 / span
    opt = minimize_scalar(nll, bounds=(max(1e-5, best_f - step), best_f + step), method="bounded")
    f_best = float(opt.x)
    om = 2.0 * np.pi * f_best
    X1 = np.column_stack([X0, np.cos(om * t_rel), np.sin(om * t_rel)])
    ll1, sj1, beta1, _ = rve.fit_profile_jitter_loglik(y, err, X1)

    h = max(1e-6, 0.02 / span)
    d2 = (-nll(f_best + h) - 2.0 * ll1 - nll(f_best - h)) / (h ** 2)
    sigma_f = float(1.0 / math.sqrt(max(-d2, 1e-12))) if d2 < 0 else float(0.25 / span)
    sigma_f = min(sigma_f, 0.5 / span)
    P_best = 1.0 / f_best
    sigma_P = sigma_f / (f_best ** 2)

    var = err ** 2 + sj1 ** 2
    Xw = X1 / np.sqrt(var)[:, None]
    cov = np.linalg.pinv(Xw.T @ Xw)
    a_cos, b_sin = float(beta1[-2]), float(beta1[-1])
    K = math.hypot(a_cos, b_sin)
    c_ab = cov[-2:, -2:]
    g = np.array([a_cos / max(K, 1e-9), b_sin / max(K, 1e-9)])
    se_K = float(math.sqrt(max(float(g @ c_ab @ g), 1e-12)))
    phi_rad = math.atan2(b_sin, a_cos)

    return {
        "n_disc_nights": int(len(d)),
        "disc_bjd_min": float(t_bjd.min()),
        "disc_bjd_max": float(t_bjd.max()),
        "disc_bjd_mean": float(t_bjd.mean()),
        "disc_span_days": span,
        "t_ref_bjd": T_REF_BJD,
        "freq_pred_dinv": f_best,
        "sigma_freq_dinv": sigma_f,
        "period_pred_d": P_best,
        "sigma_period_d": sigma_P,
        "a_cos_ms": a_cos,
        "b_sin_ms": b_sin,
        "K_pred_ms": K,
        "se_K_ms": se_K,
        "phi_rad": phi_rad,
        "sj0_disc": sj0,
        "sj1_disc": sj1,
        "dlnl_disc": float(ll1 - ll0),
    }


def main():
    harps = pd.read_parquet(PRIOR / "data/rv/harps.parquet", columns=[
        "main_id_simbad", "ra_simbad", "dec_simbad", "ins_mode", "drs_mask",
        "drs_bjd", "drs_ccf_rvc", "drs_dvrms", "drs_ccf_fwhm", "drs_bis_span",
        "drs_ccf_contrast", "drs_berv"
    ])
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)
    eso_esp = pd.read_parquet(DATA / "eso_p3_espresso_enriched.parquet")
    eso_hp = pd.read_parquet(DATA / "eso_p3_harps_post2017_enriched.parquet")
    dace_esp = pd.read_parquet(DATA / "dace_espresso_coord_clusters.parquet")

    mass_map = {}
    for df in [eso_esp, eso_hp]:
        for r in df.itertuples():
            if r.harps_main_id and pd.notna(r.mass_est):
                mass_map[r.harps_main_id] = (float(r.mass_est), float(r.p_hz_in_opt), float(r.p_hz_out_opt))
    mass_map["HD  85512"] = (0.69, 77.0, 300.0)

    sc_de = SkyCoord(dace_esp["ra_deg"].to_numpy() * u.deg, dace_esp["dec_deg"].to_numpy() * u.deg)

    preds = []
    for main_id, eso_name, P_init, tier, note, hold_mode in PRONG_A_FREEZE:
        sub_h = harps[harps["main_id_simbad"] == main_id]
        ra = float(sub_h["ra_simbad"].median())
        dec = float(sub_h["dec_simbad"].median())
        max_bjd = s03.HARPS_SPLIT_BJD if "HARPS21" in hold_mode else None
        d = s03.clean_harps_qi416(sub_h, max_bjd=max_bjd)
        span = float(np.ptp(d["bjd"]))
        known_p = s03.get_known_periods(ra, dec, [main_id, eso_name], nea, sc_nea, span)
        if tier == "positive_control":
            known_p = [kp for kp in known_p if abs(kp - P_init) / P_init > 0.05]

        fit = refine_harps_pred(d, known_p, P_init)
        mass, pin, pout = mass_map.get(main_id, (0.5, np.nan, np.nan))
        ms_pred = rve.rv_amp_to_mearth(fit["K_pred_ms"], fit["period_pred_d"], mass)

        # Match DACE query target if available
        sc = SkyCoord(ra * u.deg, dec * u.deg)
        seps = sc.separation(sc_de).arcsec
        im = int(np.argmin(seps))
        dace_t = (str(dace_esp.iloc[im]["target_name"]).strip() or str(dace_esp.iloc[im]["target_catname"]).strip()) if seps[im] < 90.0 else ""

        rec = {
            "main_id": main_id, "eso_name": eso_name, "dace_target": dace_t,
            "ra_j2000": ra, "dec_j2000": dec, "mass_msun": mass,
            "p_hz_in_opt": pin, "p_hz_out_opt": pout,
            "tier": tier, "holdout_mode": hold_mode, "note": note,
            "known_periods_subtracted": known_p, "msini_pred_me": float(ms_pred),
            "harps21_mjd_min": s03.HARPS_SPLIT_BJD - 2400000.5,
            **fit,
        }
        preds.append(rec)
        print(
            f"  [{tier:20s}] {main_id:13s} ({eso_name:10s}) P={fit['period_pred_d']:7.3f}+/-{fit['sigma_period_d']:5.3f}d "
            f"K={fit['K_pred_ms']:4.2f}+/-{fit['se_K_ms']:4.2f} ({ms_pred:4.2f} Me) dlnL={fit['dlnl_disc']:5.2f} | hold={hold_mode} dace={dace_t!r}",
            flush=True,
        )

    payload = {
        "protocol_version": "rv_coord_prongA_harps_to_espresso_and_harps21_v1",
        "frozen_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "discovery_dataset": "ESO QI 416 HARPS (harps.parquet, km/s unit bug fixed; strictly BJD<2459215.5 for HARPS21 holdout stars)",
        "holdout_rule": "Strictly disjoint ESPRESSO (DACE + ESO P3 2018-2026, rjd>=58390) and/or ESO P3 HARPS (2021-2026, MJD>=59215). Zero holdout RVs accessed before seal.",
        "sign_convention": "v_pred(t) = a_cos * cos(2*pi*(t - t_ref_bjd)/P) + b_sin * sin(2*pi*(t - t_ref_bjd)/P), t in BJD TDB, t_ref_bjd=2458000.0, v in m/s.",
        "predictions": preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_out = PRED / "frozen_predictions_prongA.json"
    p_out.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    (PRED / "seal_prongA.json").write_text(json.dumps({"file": str(p_out), "sha256": sha, "frozen_utc": payload["frozen_utc"], "n": len(preds)}, indent=2) + "\n")
    (PRED / "seal_prongA.sha256").write_text(f"{sha}  frozen_predictions_prongA.json\n")
    print(f"\n=== PRONG A CRYPTOGRAPHIC SEAL WRITTEN ===\nSHA256: {sha}\nUTC:    {payload['frozen_utc']}")


if __name__ == "__main__":
    main()
