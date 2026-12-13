#!/usr/bin/env python3
"""Step 11: Freeze Prong D HADES HARPS-N Epoch-1 predictions + HADES temporal-split positive & negative controls
with SHA-256 cryptographic seal BEFORE retrieving ANY HADES Epoch-2 (BJD >= split_bjd) RVs."""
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
EP1_DIR = DATA / "prongD_hades_ep1_only"
RV_NEON = ROOT.parent / "rv_neon"

spec = importlib.util.spec_from_file_location("s03", Path(__file__).resolve().parent / "03_prongA_harps_discovery.py")
s03 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s03)


def load_hades_ep1(s: dict) -> pd.DataFrame:
    safe = "".join(c if c.isalnum() else "_" for c in s["Target"]).strip("_")
    d = pd.read_csv(EP1_DIR / f"{safe}_hades_ep1.csv")
    assert float(d["bjd"].max()) < float(s["split_bjd"]) + 2400000.0, f"LEAKAGE on {s['Target']}!"
    d = d[d["err"] > 0].copy()
    med = float(d["rv"].median())
    mad = 1.4826 * float(np.median(np.abs(d["rv"] - med)))
    d = d[np.abs(d["rv"] - med) <= max(5.0 * mad, 30.0)].copy()
    d["night"] = np.floor(d["bjd"] - 2400000.0 + 0.5).astype(int)
    rows = []
    for ng, g in d.groupby("night"):
        w = 1.0 / np.maximum(g["err"].to_numpy(), 0.1)**2
        ws = float(np.sum(w))
        rows.append({
            "bjd": float(np.sum(w * g["bjd"].to_numpy()) / ws),
            "rv": float(np.sum(w * g["rv"].to_numpy()) / ws),
            "err": float(1.0 / np.sqrt(ws)),
            "group": "HADES_EP1",
        })
    out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    out["rv"] = out["rv"] - out["rv"].median()
    return out


def fit_hades_pred(s: dict, p_init: float, tier: str, note: str, nea, sc_nea, drop_known_near: float = None) -> dict:
    d = load_hades_ep1(s)
    t_ref = float(d["bjd"].mean())
    t_rel = d["bjd"].to_numpy() - t_ref
    span = float(np.ptp(t_rel))
    known_p = s03.get_known_periods(s["ra"], s["dec"], [s["Target"], s["SName"]], nea, sc_nea, span)
    if drop_known_near is not None:
        known_p = [kp for kp in known_p if abs(kp - drop_known_near) / drop_known_near > 0.08]
    X0 = rve.build_X0(d, t_ref, known_p)
    y = d["rv"].to_numpy()
    err = d["err"].to_numpy()
    ll0, sj0, _, _ = rve.fit_profile_jitter_loglik(y, err, X0)

    f0 = 1.0 / p_init
    df_half = min(1.5 / span, 0.06 * f0)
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
        "tier": tier,
        "Target": s["Target"],
        "SName": s["SName"],
        "ra_deg": float(s["ra"]),
        "dec_deg": float(s["dec"]),
        "mass": float(s["mass"]),
        "split_bjd": float(s["split_bjd"]),
        "n_ep1_nights": int(len(d)),
        "span_ep1_d": float(span),
        "bjd_max_ep1": float(d["bjd"].max()),
        "t_ref_bjd": float(t_ref),
        "disc_bjd_mean": float(t_ref),
        "period_pred_d": float(p_best),
        "sigma_period_d": float(sigma_p),
        "freq_pred_dinv": float(f_best),
        "sigma_freq_dinv": float(sigma_f),
        "a_cos_ms": A, "b_sin_ms": B,
        "K_pred_ms": K, "se_K_pred_ms": se_K,
        "phi_rad": phi,
        "msini_pred_me": float(msini),
        "dlnl_disc": float(ll1 - ll0),
        "known_periods_subtracted": known_p,
        "talor_n": int(s["talor_n"]),
        "cls_n": int(s["cls_n"]),
        "cls_untouched": bool(s["cls_untouched"]),
        "note": note,
    }


def main():
    lock = json.loads((LOCKS / "prongD_hades_lock.json").read_text())
    by_id = {s["Target"]: s for s in lock["stars"]}
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    specs = [
        # Novel primary & secondary HADES HARPS-N Epoch-1 leads
        ("GJ4306", 156.484, "primary_clean", "100% novel, opt HZ (~9.4-10.8 Me), Prot=27d cleanly separated, dlnL_w=12.4, det=12.8, loo3=13.0, cos=+0.997, n1=72->n2=73", None),
        ("GJ16", 33.969, "primary_clean", "100% novel, opt HZ (6.85 Me), dlnL_w=11.5, loo3=12.9, all act clean (p=0.136), cos=+0.987, n1=61->n2=62", None),
        ("GJ552", 59.071, "primary_clean", "100% novel, cons HZ (~9.8-11.0 Me), dlnL_w=13.1, GP=9.5, loo3=12.0, cos=+0.998; triple blind holdout (HADES Ep2 + TalOr52 + CLS43)", None),
        ("GJ150.1B", 35.897, "primary_clean", "100% novel, opt HZ (~7.7 Me GP), all act clean (p=0.141), far from GP_P=11.4d, cos=+0.974, n1=57->n2=58", None),
        ("GJ720A", 45.104, "secondary_caution", "Opt HZ (7.8 Me), dlnL_w=15.7, GP=11.3, but half-split cos=-0.42 & Prot=34d", None),
        ("GJ685", 82.870, "secondary_highmass", "Cons HZ (22 Me >10 Me fallback), all act clean (p=0.51), GP=7.5, cos=+0.968", None),
        # Negative rotation/activity controls
        ("V*BRPsc", 48.797, "negative_rot_ctrl", "P=48.8d matches known Prot=49.9d", None),
        ("GJ47", 34.882, "negative_act_ctrl", "P=34.9d matches known Prot=34.7d & Halpha p=3.6e-8", None),
        # HADES HARPS-N positive controls (Epoch 1 -> strictly unretrieved Epoch 2!)
        ("GJ625", 14.628, "positive_control", "Known HZ super-Earth GJ 625 b (14.628d, 2.82 Me), n1=78->n2=78", 14.628),
        ("GJ3998", 13.727, "positive_control", "Known super-Earth GJ 3998 c (13.727d, 6.26 Me), n1=93->n2=94", 13.727),
        ("GJ3998", 41.78, "positive_control", "Known HZ super-Earth GJ 3998 d (41.78d, 6.07 Me, Stefanov+2025), n1=93->n2=94", 41.78),
        ("GJ15A", 11.441, "positive_control", "Known super-Earth GJ 15 A b (11.441d, 3.03 Me), n1=58->n2=58", 11.441),
        ("GJ686", 15.532, "positive_control", "Known super-Earth GJ 686 b (15.532d, 6.6 Me), n1=29->n2=30", 15.532),
    ]

    preds = []
    for tgt, p0, tier, note, drop_k in specs:
        p = fit_hades_pred(by_id[tgt], p0, tier, note, nea, sc_nea, drop_known_near=drop_k)
        preds.append(p)
        print(f"  [{tier:20s}] {tgt:10s} | Ep1 n={p['n_ep1_nights']:2d} maxBJD={p['bjd_max_ep1']-2400000:.1f} < split={p['split_bjd']:.1f} | P={p['period_pred_d']:.4f}+/-{p['sigma_period_d']:.4f}d K={p['K_pred_ms']:.2f} dlnL={p['dlnl_disc']:.2f}", flush=True)

    payload = {
        "campaign": "rv_coord_prongD_HADES_HARPN_temporal_split",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "blind_assertion": "ALL predictions fit exclusively on HADES HARPS-N Epoch 1 (BJD < split_bjd). ZERO HADES Epoch 2 RVs (BJD >= split_bjd) have been fetched or inspected.",
        "n_predictions": len(preds),
        "predictions": preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_path = PRED / "frozen_predictions_prongD.json"
    p_path.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    seal = {
        "file": str(p_path.name),
        "sha256": sha,
        "frozen_utc": payload["frozen_utc"],
        "n_predictions": len(preds),
    }
    (PRED / "seal_prongD.json").write_text(json.dumps(seal, indent=2))
    (PRED / "seal_prongD.sha256").write_text(f"{sha}  {p_path.name}\n")
    print(f"\nFROZEN PRONG D SEAL: {sha} ({len(preds)} predictions)", flush=True)


if __name__ == "__main__":
    main()
