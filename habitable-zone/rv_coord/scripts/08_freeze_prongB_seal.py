#!/usr/bin/env python3
"""Step 8: Freeze Prong B ESPRESSO Epoch-1 predictions + ESPRESSO temporal-split positive & negative controls
with SHA-256 cryptographic seal BEFORE retrieving ANY Epoch-2 (MJD >= split_mjd) ESPRESSO data."""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
import importlib.util

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
LOCKS = ROOT / "locks"
PRED = ROOT / "predictions"
PRED.mkdir(parents=True, exist_ok=True)
EP1_DIR = DATA / "prongB_epoch1_only"
RV_NEON = ROOT.parent / "rv_neon"

spec = importlib.util.spec_from_file_location("s03", Path(__file__).resolve().parent / "03_prongA_harps_discovery.py")
s03 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s03)


def load_ep1(s: dict) -> pd.DataFrame:
    safe = "".join(c if c.isalnum() else "_" for c in s["star_id"]).strip("_")
    if s["ep1_source"] == "DACE":
        raw = pd.read_parquet(EP1_DIR / f"{safe}_dace_ep1.parquet")
        assert float(raw["rjd"].max()) < float(s["split_mjd"]), f"EP1 LEAKAGE on {s['star_id']}!"
        return rve.clean_and_bin_dace(raw, s["ra_deg"], s["dec_deg"], inst_allow=["ESPRESSO18", "ESPRESSO19"], rjd_max=float(s["split_mjd"]) - 0.05)
    else:
        raw = pd.read_csv(EP1_DIR / f"{safe}_esop3_ep1.csv")
        assert float(raw["bjd"].max()) < float(s["split_mjd"]) + 2400000.5, f"EP1 LEAKAGE on {s['star_id']}!"
        return rve.prep_eso_p3_ccf(raw)


def fit_ep1_prediction(s: dict, p_init: float, tier: str, note: str, nea, sc_nea, drop_known_near: float = None) -> dict:
    d = load_ep1(s)
    t_ref = float(d["bjd"].mean())
    t_rel = d["bjd"].to_numpy() - t_ref
    span = float(np.ptp(t_rel))
    known_p = s03.get_known_periods(s["ra_deg"], s["dec_deg"], [s["star_id"], s["dace_target"]], nea, sc_nea, span)
    if drop_known_near is not None:
        known_p = [kp for kp in known_p if abs(kp - drop_known_near) / drop_known_near > 0.08]
    X0 = rve.build_X0(d, t_ref, known_p)
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)

    f0 = 1.0 / p_init
    # Search narrow window around p_init for exact Ep1 MLE frequency
    df_half = min(1.5 / span, 0.06 * f0)
    f_grid = np.linspace(max(1e-4, f0 - df_half), f0 + df_half, 401)
    res_f = rve.vectorized_gls(t_rel, y, err, X0, f_grid, sj0)
    best_idx = int(np.argmax(res_f["dlnl_t"]))
    f_best = float(f_grid[best_idx])
    p_best = 1.0 / f_best

    # Profile loglik around f_best for exact sigma_f
    f_prof = np.linspace(max(1e-4, f_best - 1.0 / span), f_best + 1.0 / span, 81)
    lls = []
    for ff in f_prof:
        ww = 2.0 * np.pi * ff
        X1 = np.column_stack([X0, np.cos(ww * t_rel), np.sin(ww * t_rel)])
        l1, _, _, _ = rve.fit_profile_jitter_loglik(y, err, X1)
        lls.append(l1)
    lls = np.asarray(lls)
    bi = int(np.argmax(lls))
    f_best = float(f_prof[bi])
    p_best = 1.0 / f_best
    ll_best = float(lls[bi])
    above = f_prof[lls >= ll_best - 0.5]
    sigma_f = max(float(0.5 * (above[-1] - above[0])) if len(above) >= 2 else 0.25 / span, 0.05 / span)
    sigma_p = float(sigma_f / (f_best**2))

    w = 2.0 * np.pi * f_best
    X1 = np.column_stack([X0, np.cos(w * t_rel), np.sin(w * t_rel)])
    ll1, sj1, b1, _ = rve.fit_profile_jitter_loglik(y, err, X1)
    wt = 1.0 / (err**2 + sj1**2)
    cov1 = np.linalg.pinv((X1 * wt[:, None]).T @ X1)
    A, B = float(b1[-2]), float(b1[-1])
    K = float(np.hypot(A, B))
    se_A = float(np.sqrt(max(cov1[-2, -2], 1e-12)))
    se_B = float(np.sqrt(max(cov1[-1, -1], 1e-12)))
    se_K = float(np.sqrt((A * se_A)**2 + (B * se_B)**2) / max(K, 1e-9))
    phi = float(np.arctan2(-B, A))
    t0_max = float(t_ref + (phi / (2.0 * np.pi)) * p_best)
    msini = rve.rv_amp_to_mearth(K, p_best, float(s["mass"]))

    # Also fit GP amplitude/phase if GP improves null
    gp_info = {}
    if len(d) >= 24:
        try:
            gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(15.0, 40.0, 90.0), maxiter=60)
            gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"], 40.0), maxiter=60)
            A_g, B_g = float(gp1["beta"][-2]), float(gp1["beta"][-1])
            gp_info = {
                "dlnl_gp": float(gp1["ll"] - gp0["ll"]),
                "K_gp_ms": float(np.hypot(A_g, B_g)),
                "A_gp": A_g, "B_gp": B_g,
                "gp_per_d": float(gp0["period_gp"]),
            }
        except Exception:
            pass

    return {
        "tier": tier,
        "star_id": s["star_id"],
        "dace_target": s["dace_target"],
        "ep1_source": s["ep1_source"],
        "ra_deg": float(s["ra_deg"]),
        "dec_deg": float(s["dec_deg"]),
        "mass": float(s["mass"]),
        "split_mjd": float(s["split_mjd"]),
        "n_ep1_nights": int(len(d)),
        "span_ep1_d": float(span),
        "bjd_max_ep1": float(d["bjd"].max()),
        "t_ref_bjd": float(t_ref),
        "period_pred_d": float(p_best),
        "sigma_period_d": float(sigma_p),
        "freq_pred_dinv": float(f_best),
        "sigma_freq_dinv": float(sigma_f),
        "A_pred": A, "B_pred": B,
        "K_pred_ms": K, "se_K_pred_ms": se_K,
        "phi_pred_rad": phi, "t0_rvmax_bjd": t0_max,
        "msini_pred_me": float(msini),
        "dlnl_disc": float(ll1 - ll0),
        "known_p_subtracted": known_p,
        "gp_ep1": gp_info,
        "note": note,
    }


def main():
    lock = json.loads((LOCKS / "prongB_temporal_lock.json").read_text())
    by_id = {s["star_id"]: s for s in lock["stars"]}
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    specs = [
        # Novel/primary & secondary Prong B ESPRESSO Epoch-1 candidates
        ("TOI-198", 23.941, "primary_clean", "Near inner opt HZ (25.0d); Zapatero Osorio+2026 Prot=105.1d; survives GP (dlnL_GP=10.1), LOO-3 (11.7), half-split (+0.85)", None),
        ("GJ9827", 52.699, "secondary_highmass", "Opt HZ, dlnL_GP=14.6, clean CCF (p=0.19), M~11-16 Me (>10 Me fallback)", None),
        # Negative activity / BERV calibration controls
        ("TOI-455", 35.405, "negative_activity_ctrl", "LTT 1445 A: strong Ep1 white peak (21.5) collapsing under GP (6.2); Prong A showed phase drift", None),
        ("CD-34 1169", 53.814, "negative_berv_ctrl", "ESO_P3: white peak (16.3) crushed by GP (2.2) & BERV (p=6e-44)", None),
        # Positive HZ planet controls (Epoch 1 -> blind Epoch 2 on ESPRESSO!)
        ("LHS1140", 24.737, "positive_control", "Known conservative HZ super-Earth LHS 1140 b (24.737d, 5.6 Me)", 24.737),
        ("TOI-175", 23.15, "positive_control", "Known HZ super-Earth L 98-59 f (23.15d, 2.8 Me)", 23.064),
        ("GJ  1002", 10.347, "positive_control", "Known conservative HZ Earth-mass GJ 1002 b (10.347d, 1.08 Me)", 10.347),
        ("GJ  1002", 21.202, "positive_control", "Known conservative HZ Earth-mass GJ 1002 c (21.202d, 1.36 Me)", 21.202),
        ("TOI-700", 37.423, "positive_control", "Known conservative HZ Earth-size TOI-700 d (37.42d, ~1.2 Me)", 37.423),
    ]

    preds = []
    for sid, p0, tier, note, drop_k in specs:
        if sid not in by_id:
            print(f"  [SKIP] {sid} not in lock", flush=True)
            continue
        p = fit_ep1_prediction(by_id[sid], p0, tier, note, nea, sc_nea, drop_known_near=drop_k)
        preds.append(p)
        print(f"  [{tier:22s}] {sid:12s} | Ep1 n={p['n_ep1_nights']:2d} maxBJD={p['bjd_max_ep1']-2400000:.1f} < split={p['split_mjd']:.1f} | P={p['period_pred_d']:.4f}+/-{p['sigma_period_d']:.4f}d K={p['K_pred_ms']:.2f}+/-{p['se_K_pred_ms']:.2f} dlnL={p['dlnl_disc']:.2f}", flush=True)

    payload = {
        "campaign": "rv_coord_prongB_ESPRESSO_temporal_split",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "blind_assertion": "ALL predictions fit exclusively on Epoch 1 (MJD < split_mjd). ZERO Epoch 2 ESPRESSO RVs (MJD >= split_mjd) have been fetched or inspected.",
        "n_predictions": len(preds),
        "predictions": preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_path = PRED / "frozen_predictions_prongB.json"
    p_path.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    seal = {
        "file": str(p_path.name),
        "sha256": sha,
        "frozen_utc": payload["frozen_utc"],
        "n_predictions": len(preds),
    }
    (PRED / "seal_prongB.json").write_text(json.dumps(seal, indent=2))
    (PRED / "seal_prongB.sha256").write_text(f"{sha}  {p_path.name}\n")
    print(f"\nFROZEN PRONG B SEAL: {sha} ({len(preds)} predictions)", flush=True)


if __name__ == "__main__":
    main()
