#!/usr/bin/env python3
"""Step 16: Freeze Prong F (Bright Northern CLS M/K Dwarfs) Epoch-1 predictions + positive/negative controls
with SHA-256 cryptographic seal BEFORE reading ANY Epoch-2 (BJD >= split_bjd) RVs."""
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
LOCKS = ROOT / "locks"
PRED = ROOT / "predictions"
PRIOR = Path(__import__('os').environ['PREV'])
PRIOR_RV = PRIOR / "data/rv"
RV_NEON = ROOT.parent / "rv_neon"

spec3 = importlib.util.spec_from_file_location("s03", Path(__file__).resolve().parent / "03_prongA_harps_discovery.py")
s03 = importlib.util.module_from_spec(spec3)
spec3.loader.exec_module(s03)

spec15 = importlib.util.spec_from_file_location("s15", Path(__file__).resolve().parent / "15_prongF_cls_northern_discovery.py")
s15 = importlib.util.module_from_spec(spec15)
spec15.loader.exec_module(s15)


def fit_cls_ep1_pred(s: dict, c6_ep1: pd.DataFrame, p_init: float, tier: str, note: str,
                     nea, sc_nea, drop_known_near: float = None) -> dict:
    sub = c6_ep1[c6_ep1["CPS"] == s["CPS"]]
    d = s15.prep_cls_ep1(sub, float(s["split_bjd"]))
    assert float(d["bjd"].max()) < float(s["split_bjd"]), f"LEAKAGE on {s['SimbadName']}!"
    t_ref = float(d["bjd"].mean())
    t_rel = d["bjd"].to_numpy() - t_ref
    span = float(np.ptp(t_rel))
    known_p = s03.get_known_periods(s["ra_deg"], s["dec_deg"], [s["SimbadName"], s["CPS"]], nea, sc_nea, span)
    if drop_known_near is not None:
        known_p = [kp for kp in known_p if abs(kp - drop_known_near) / drop_known_near > 0.08]
    X0 = rve.build_X0(d, t_ref, known_p)
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)

    f0 = 1.0 / p_init
    df_half = min(1.5 / span, 0.05 * f0)
    f_prof = np.linspace(max(1e-4, f0 - df_half), f0 + df_half, 121)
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
    above = f_prof[lls >= float(lls[bi]) - 0.5]
    sigma_f = max(float(0.5 * (above[-1] - above[0])) if len(above) >= 2 else 0.25 / span, 0.05 / span)
    sigma_p = float(sigma_f / (f_best**2))

    w = 2.0 * np.pi * f_best
    X1 = np.column_stack([X0, np.cos(w * t_rel), np.sin(w * t_rel)])
    ll1, sj1, b1, _ = rve.fit_profile_jitter_loglik(y, err, X1)
    wt = 1.0 / (err**2 + sj1**2)
    cov1 = np.linalg.pinv((X1 * wt[:, None]).T @ X1)
    A, B = float(b1[-2]), float(b1[-1])
    K = float(np.hypot(A, B))
    se_K = float(np.sqrt((A**2 * cov1[-2, -2] + B**2 * cov1[-1, -1]) / max(K**2, 1e-9)))
    phi = float(np.arctan2(B, A))
    msini = rve.rv_amp_to_mearth(K, p_best, float(s["mass"]))

    return {
        "tier": tier, "CPS": s["CPS"], "SimbadName": s["SimbadName"],
        "ra_deg": float(s["ra_deg"]), "dec_deg": float(s["dec_deg"]),
        "mass": float(s["mass"]), "split_bjd": float(s["split_bjd"]),
        "ep2_has_apf": bool(s["ep2_has_apf"]),
        "n_ep1_nights": int(len(d)), "span_ep1_d": float(span),
        "bjd_max_ep1": float(d["bjd"].max()),
        "t_ref_bjd": float(t_ref), "disc_bjd_mean": float(t_ref),
        "period_pred_d": float(p_best), "sigma_period_d": float(sigma_p),
        "freq_pred_dinv": float(f_best), "sigma_freq_dinv": float(sigma_f),
        "a_cos_ms": A, "b_sin_ms": B, "K_pred_ms": K, "se_K_pred_ms": se_K,
        "phi_rad": phi, "msini_pred_me": float(msini), "dlnl_disc": float(ll1 - ll0),
        "known_periods_subtracted": known_p, "note": note,
    }


def main():
    lock = json.loads((LOCKS / "prongF_cls_northern_lock.json").read_text())
    by_cps = {s["CPS"]: s for s in lock["stars"]}
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    specs = [
        # Primary & secondary novel CLS Epoch-1 HZ leads
        ("185144", 466.102, "primary_clean", "HD 185144 (sigma Dra): cons HZ (10.1 Me, K=0.97), n1=374->n2=367+APF, dlnL=16.7, loo3=18.2, cos=+0.93", None),
        ("95735", 79.795, "primary_clean", "HD 95735 (Lalande 21185): cons HZ (5.8 Me, K=1.60), n1=235->n2=232+APF, dlnL=12.9, sval_p=0.17", None),
        ("95735", 52.656, "secondary_caution", "HD 95735: cons HZ (4.5 Me), dlnL=11.6, sval_p=0.83, cos=+1.00 (caution: near ~56d Prot)", None),
        ("156668", 159.909, "primary_clean", "HD 156668: opt HZ (7.6 Me, K=1.05), n1=178->n2=181+APF, dlnL=9.6, GP=8.4, sval_p=0.22, cos=+0.92", None),
        ("gl699", 12.169, "primary_clean", "GL 699 (Barnard's Star): opt HZ (1.92 Me, K=1.84), n1=122->n2=122+APF, dlnL=11.5, GP=9.8, sval_p=0.63, cos=+0.98", None),
        ("gl908", 40.559, "primary_clean", "GL 908 (BR Psc): cons HZ (4.68 Me, K=1.58), n1=120->n2=121+APF, dlnL=9.5, sval_p=0.60, cos=+0.99", None),
        ("165222", 40.767, "secondary_caution", "HD 165222 (GJ 701): opt HZ (10.0 Me), dlnL=15.3, GP=9.6 (caution: near ~40d Prot)", None),
        ("165222", 89.771, "primary_clean", "HD 165222 (GJ 701): cons HZ (10.1 Me), dlnL=9.4, sval_p=0.64, cos=+0.99", None),
        ("gl412a", 35.805, "primary_clean", "GL 412 A: opt HZ (6.8 Me), dlnL=10.2, GP=7.8, loo3=10.0, cos=+0.96", None),
        ("199305", 42.214, "primary_clean", "HD 199305 (GJ 809): opt HZ (7.8 Me), n1=60->n2=61+APF, dlnL=9.4, sval_p=0.11, cos=+0.89", None),
        ("122064", 165.961, "secondary_caution", "HD 122064: cons HZ (8.8 Me), dlnL=9.4, GP=3.2", None),
        # Negative retracted-activity control
        ("hip74995", 33.199, "negative_act_ctrl", "GJ 581: classic retracted 33.2d (=66.8d/2) stellar activity harmonic", None),
        # Positive controls (Epoch 1 -> blind Epoch 2 + APF!)
        ("95735", 12.946, "positive_control", "Known super-Earth Lalande 21185 b (12.946d, 2.69 Me), n1=235->n2=232+APF", 12.946),
        ("219134", 46.859, "positive_control", "Known planet HD 219134 d (46.86d, 16.2 Me), n1=259->n2=260+APF", 46.859),
        ("156668", 4.646, "positive_control", "Known super-Earth HD 156668 b (4.646d, 4.15 Me), n1=178->n2=181+APF", 4.646),
        ("hip74995", 12.914, "positive_control", "Known HZ super-Earth GJ 581 c (12.914d, 5.5 Me), n1=85->n2=87", 12.914),
    ]

    need_cps = {sp[0] for sp in specs}
    split_map = {c: by_cps[c]["split_bjd"] for c in need_cps}
    c6 = pd.read_parquet(PRIOR_RV / "cls6.parquet")
    c6 = c6[c6["CPS"].isin(need_cps)].copy()
    c6_ep1 = c6[c6["BJD"] < c6["CPS"].map(split_map) - 0.05].copy()
    del c6

    preds = []
    for cps, p0, tier, note, drop_k in specs:
        p = fit_cls_ep1_pred(by_cps[cps], c6_ep1, p0, tier, note, nea, sc_nea, drop_known_near=drop_k)
        preds.append(p)
        print(f"  [{tier:20s}] {p['SimbadName']:12s} | Ep1 n={p['n_ep1_nights']:3d} maxBJD={p['bjd_max_ep1']-2400000:.1f} < split={p['split_bjd']-2400000:.1f} | P={p['period_pred_d']:.4f}+/-{p['sigma_period_d']:.4f}d K={p['K_pred_ms']:.2f} dlnL={p['dlnl_disc']:.2f}", flush=True)

    payload = {
        "campaign": "rv_coord_prongF_CLS_Northern_MK_temporal_split",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "blind_assertion": "ALL predictions fit exclusively on CLS Epoch 1 (BJD < split_bjd). ZERO CLS Epoch 2 RVs (BJD >= split_bjd, incl. APF) were read or inspected.",
        "n_predictions": len(preds),
        "predictions": preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_path = PRED / "frozen_predictions_prongF.json"
    p_path.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    seal = {"file": str(p_path.name), "sha256": sha, "frozen_utc": payload["frozen_utc"], "n_predictions": len(preds)}
    (PRED / "seal_prongF.json").write_text(json.dumps(seal, indent=2))
    (PRED / "seal_prongF.sha256").write_text(f"{sha}  {p_path.name}\n")
    print(f"\nFROZEN PRONG F SEAL: {sha} ({len(preds)} predictions)", flush=True)


if __name__ == "__main__":
    main()
