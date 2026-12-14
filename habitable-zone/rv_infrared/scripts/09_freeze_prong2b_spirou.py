#!/usr/bin/env python3
"""Step 9: Early novelty audit + cryptographic SHA-256 freeze of Prong 2B pure near-IR SPIRou
Epoch-1 -> Unretrieved Epoch-2 predictions (PM_J21463+3813 17.41d, Gl 905 13.92d & 13.42d,
Gl 725 B 10.70d caution + 37.9d HZ positive control, Gl 480 b 9.56d & GJ 1289 b 111.7d positive controls,
and PM_J08402+3127 null negative control) BEFORE retrieving ANY Epoch-2 SPIRou headers!"""
import hashlib
import json
import re
import warnings
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = ROOT.parent
DATA_EP1 = ROOT / "data" / "prong2b_spirou_ep1_only"
LOCKS = ROOT / "locks"
PRED = ROOT / "predictions"
REPORTS = ROOT / "reports"
PRED.mkdir(parents=True, exist_ok=True)

import sys
sys.path.insert(0, str(WORKSPACE / "rv_coord/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import rv_engine as rve
import novelty_check as nc
from importlib import import_module
m4 = import_module("04_test_prong1_lp462_spirou")


def fit_ep1_pred(entry: dict, p_init: float, tier: str, use_gp: bool, note: str) -> dict:
    tgt = entry["target_name"]
    safe = re.sub(r"[^A-Za-z0-9]+", "_", tgt).strip("_")
    raw = pd.read_csv(DATA_EP1 / f"{safe}_ep1_vfits_headers.csv")
    d = m4.build_nightly_rv(raw, tgt, use_drift=True)
    # Verify boundary strictly!
    assert float(d["bjd"].max()) - 2400000.5 <= entry["ep1_mjd_max"] + 1.5

    t_ref = float(d["bjd"].mean())
    t_rel = d["bjd"].to_numpy() - t_ref
    span = float(np.ptp(t_rel))
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    X0 = rve.build_X0(d, t_ref, [])
    ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)
    gp0 = rve.fit_gp_model(t_rel, y, err, X0, p_rot_hints=(20.0, 60.0, 140.0), maxiter=60)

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
        gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"], 60.0), maxiter=60)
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
        gp1 = rve.fit_gp_model(t_rel, y, err, X1, p_rot_hints=(gp0["period_gp"], 60.0), maxiter=60)
        dlnl_disc = float(ll1_w - ll0)
        dlnl_white = dlnl_disc

    p_best = 1.0 / f_best
    sigma_p = float(sigma_f / (f_best**2))
    phi = float(np.arctan2(-B, A))
    t0_max = float(t_ref + (phi / (2.0 * np.pi)) * p_best)
    msini = rve.rv_amp_to_mearth(K, p_best, float(entry["mass"]))

    return {
        "tier": tier,
        "spirou_target_name": tgt,
        "ra_deg": float(entry["ra_deg"]),
        "dec_deg": float(entry["dec_deg"]),
        "mass_msun": float(entry["mass"]),
        "n_disc_nights": int(len(d)),
        "span_disc_d": float(span),
        "ep1_mjd_max_lock": float(entry["ep1_mjd_max"]),
        "ep2_mjd_min_lock": float(entry["ep2_mjd_min"]),
        "gap_d": float(entry["gap_d"]),
        "span_ep2_d": float(entry["span_ep2_d"]),
        "t_ref_bjd": float(t_ref),
        "period_pred_d": float(p_best),
        "sigma_period_d": float(sigma_p),
        "freq_pred_dinv": float(f_best),
        "sigma_freq_dinv": float(sigma_f),
        "A_pred": A, "B_pred": B,
        "K_pred_ms": K, "se_K_pred_ms": se_K,
        "phi_pred_rad": phi, "t0_rvmax_bjd": t0_max,
        "msini_pred_me": float(msini),
        "dlnl_disc": dlnl_disc, "dlnl_white": dlnl_white,
        "dlnl_gp": float(gp1["ll"] - gp0["ll"]),
        "gp_per_d": float(gp0["period_gp"]),
        "known_periods_subtracted": [],
        "ephem_mode": "GP_ROT" if use_gp else "WHITE",
        "note": note,
    }


def main():
    lock = json.loads((LOCKS / "prong2b_spirou_temporal_lock.json").read_text())
    by_name = {e["target_name"]: e for e in lock["targets"]}

    # Quick NEA + local tree novelty audit on PM_J21463+3813 and Gl905
    nov = {}
    for tgt, names, per in [
        ("PM_J21463+3813", ["PM J21463+3813", "J21463+382", "LHS 3713", "G 214-14"], 17.41),
        ("Gl905", ["Gl 905", "GJ 905", "HH And", "Ross 248", "J23419+441"], 13.92),
    ]:
        e = by_name[tgt]
        nov[tgt] = {
            "nea": nc.check_nea_all(e["ra_deg"], e["dec_deg"]),
            "trees": nc.check_local_trees(names, -1),
        }
        print(f"NOVELTY {tgt}: NEA={nov[tgt]['nea']} | trees={nov[tgt]['trees']}", flush=True)
    (REPORTS / "prong2b_novelty_audit.json").write_text(json.dumps(nov, indent=2, default=str))

    specs = [
        ("PM_J21463+3813", 17.41, "primary_novel_cons_hz", True,
         "PM J21463+3813 pure near-IR SPIRou Ep1 Cons HZ lead (17.41d, 2.50 Me, dlnL_GP=7.20; 146d gap -> 87 Ep2 nights + 38 CARMENES)"),
        ("Gl905", 13.92, "primary_novel_cons_hz", True,
         "Gl 905 (Ross 248, 10.3 ly) pure near-IR SPIRou Ep1 Cons HZ lead (13.92d, 1.38 Me, dlnL_GP=7.19; 142d gap -> 165 Ep2 nights + 99 CARMENES)"),
        ("Gl905", 13.42, "alias_1yr_test", True,
         "Gl 905 1-yr alias (13.42d) companion peak"),
        ("Gl725B", 10.70, "caution_ep1_peak", True,
         "Gl 725 B Ep1 GP peak (10.70d, 3.85 Me; 134d gap -> 78 Ep2 nights)"),
        ("Gl725B", 37.90, "positive_control", False,
         "Known HZ super-Earth Gl 725 B c (37.90d; Ep1 -> unretrieved Ep2 across 134d gap)"),
        ("Gl480", 9.567, "positive_control", False,
         "Known Neptune-mass planet Gl 480 b (9.567d; Ep1 -> unretrieved Ep2 across 229d gap)"),
        ("GJ1289", 111.74, "positive_control", False,
         "Known planet GJ 1289 b (111.74d; Ep1 -> unretrieved Ep2 across 162d gap)"),
        ("PM_J08402+3127", 25.0, "negative_null_control", False,
         "Null-star negative control (no Ep1 peak; 136d gap -> 73 Ep2 nights)"),
    ]

    preds = []
    for tgt, p0, tier, use_gp, note in specs:
        p = fit_ep1_pred(by_name[tgt], p0, tier, use_gp, note)
        preds.append(p)
        print(
            f"  [{tier:22s}] {tgt:15s} (Ep1={p['n_disc_nights']:3d}n, gap={p['gap_d']:3.0f}d) | "
            f"P={p['period_pred_d']:7.3f}+/-{p['sigma_period_d']:.3f}d K={p['K_pred_ms']:4.2f}+/-{p['se_K_pred_ms']:.2f} "
            f"dlnL={p['dlnl_disc']:5.2f} (GP={p['dlnl_gp']:5.2f})",
            flush=True,
        )

    payload = {
        "campaign": "rv_infrared_prong2b_SPIRou_Ep1_to_Unretrieved_Gapped_Ep2",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "sign_convention": "v_pred(t) = A_pred * cos(2*pi*(t - t_ref_bjd)/P) + B_pred * sin(2*pi*(t - t_ref_bjd)/P), positive RV receding (m/s), t in BJD TDB.",
        "disjoint_data_choice": {
            "archive": "Strictly unretrieved CADC CFHT/SPIRou APERO 0.7.295 v.fits Epoch 2 (enforcing seasonal gap >= 134 d and Ep2 span >= 245 d) + independent CARMENES DR1 cross-check on PM_J21463+3813 & Gl 905.",
            "rv_estimator": "Nightly MKT_ARV + RV_DRIFT*1000.0 (VERSION == 0.7.295, exact DRSOBJN match, 5-MAD clip), white + celerite2 RotationTerm GP + telemetry vetting.",
        },
        "blind_assertion": "ALL predictions fit exclusively on SPIRou Epoch 1 (MJD <= ep1_mjd_max_lock). ZERO Epoch-2 SPIRou headers (MJD >= ep2_mjd_min_lock) have been retrieved or inspected.",
        "n_predictions": len(preds),
        "predictions": preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_path = PRED / "frozen_predictions_prong2b_spirou.json"
    p_path.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    seal = {"file": p_path.name, "sha256": sha, "frozen_utc": payload["frozen_utc"], "n_predictions": len(preds)}
    (PRED / "seal_prong2b_spirou.json").write_text(json.dumps(seal, indent=2))
    (PRED / "seal_prong2b_spirou.sha256").write_text(f"{sha}  {p_path.name}\n")
    print(f"\nCRYPTOGRAPHIC SEAL FROZEN (PRONG 2B): {sha} ({len(preds)} predictions)", flush=True)


if __name__ == "__main__":
    main()
