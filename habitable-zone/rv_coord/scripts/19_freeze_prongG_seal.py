#!/usr/bin/env python3
"""Step 19: Freeze Prong G (72 Virgin Sub-m/s HARPS M/K Dwarfs) Epoch-1 predictions +
5 famous 1-4 Me HZ positive controls (Proxima b, Ross 128 b, GJ 273 b, Wolf 1061 c, GJ 667 C c)
with SHA-256 cryptographic seal BEFORE reading ANY HARPS Epoch-2 (mjd_obs >= split_mjd) RVs."""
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

spec18 = importlib.util.spec_from_file_location("s18", Path(__file__).resolve().parent / "18_prongG_harps_temporal_discovery.py")
s18 = importlib.util.module_from_spec(spec18)
spec18.loader.exec_module(s18)


def fit_harps_ep1_pred(s: dict, hp_ep1: pd.DataFrame, p_init: float, tier: str, note: str,
                       nea, sc_nea, drop_known_near: float = None) -> dict:
    sub = hp_ep1[hp_ep1["main_id_simbad"] == s["main_id"]]
    assert float(sub["mjd_obs"].max()) < float(s["split_mjd"]), f"LEAKAGE on {s['main_id']}!"
    d = s18.prep_harps_slice(sub)
    t_ref = float(d["bjd"].mean())
    t_rel = d["bjd"].to_numpy() - t_ref
    span = float(np.ptp(t_rel))
    known_p = s03.get_known_periods(s["ra_deg"], s["dec_deg"], [s["main_id"]], nea, sc_nea, span)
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
        "tier": tier, "main_id": s["main_id"], "sp": s["sp"],
        "ra_deg": float(s["ra_deg"]), "dec_deg": float(s["dec_deg"]),
        "mass": float(s["mass"]), "split_mjd": float(s["split_mjd"]),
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
    lock = json.loads((LOCKS / "prongG_harps_temporal_lock.json").read_text())
    by_id = {s["main_id"]: s for s in lock["stars"]}
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)

    specs = [
        # Novel Prong G HARPS Epoch-1 HZ candidates (M = 1.2 - 5.6 Me!)
        ("Ross   47", 12.88, "primary_clean", "Ross 47 (GJ 213): opt HZ 2.85 Me (<=3 Me priority!), dlnL_w=10.9, det=11.4, GP=7.4, ccf_p=0.074, cos=+0.86", None),
        ("L  347-14", 28.08, "primary_clean", "L 347-14: cons HZ 4.00 Me, dlnL_w=9.7, GP=8.3, ccf_p=0.130, cos=+0.96", None),
        ("L  347-14", 23.90, "primary_clean", "L 347-14: cons HZ 3.40 Me, dlnL_w=8.8, GP=7.6, ccf_p=0.264", None),
        ("L  205-128", 39.78, "primary_clean", "L 205-128 (GJ 693): cons HZ 4.62 Me, dlnL_w=14.9, det=14.5, GP=6.8, loo3=11.8, ccf_p=0.096, cos=+0.98", None),
        ("HD 225213", 68.03, "primary_clean", "HD 225213 (GJ 1): cons HZ 5.64 Me, dlnL_w=12.3, det=10.8, GP=6.7, loo3=11.7, ccf_p=0.093, cos=+1.00", None),
        ("G 113-20", 39.56, "primary_clean", "G 113-20: cons HZ 4.85 Me, dlnL_w=10.3, det=10.1, GP=6.4, cos=+0.96", None),
        ("BD+02   348", 51.45, "primary_clean", "BD+02 348 (GJ 87): cons HZ 5.04 Me, dlnL_w=12.2, det=11.4, loo3=11.2, ccf_p=0.131", None),
        ("LP  816-60", 31.66, "secondary_caution", "LP 816-60: cons HZ 4.56 Me, dlnL_w=10.0, GP=4.5, ccf_p=0.028", None),
        ("Ross  128", 14.99, "secondary_caution", "Ross 128: cons HZ 1.16 Me, dlnL_w=8.4, GP collapses to 3.1", None),
        # 5 Famous 1-4 Me Conservative-HZ Positive Controls (HARPS Ep1 -> blind Ep2!)
        ("NAME Proxima Centauri", 11.186, "positive_control", "Proxima Centauri b (11.186d, 1.07 Me conservative HZ Earth-mass!)", 11.186),
        ("Ross  128", 9.866, "positive_control", "Ross 128 b (9.866d, 1.40 Me HZ Earth-mass!)", 9.866),
        ("BD+05  1668", 18.65, "positive_control", "Luyten's Star / GJ 273 b (18.65d, 2.89 Me conservative HZ!)", 18.65),
        ("BD-12  4523", 17.87, "positive_control", "Wolf 1061 c (17.87d, 3.41 Me HZ super-Earth!)", 17.87),
        ("HD 156384C", 28.14, "positive_control", "GJ 667 C c (28.14d, 3.80 Me conservative HZ super-Earth!)", 28.14),
    ]

    need_ids = {sp[0] for sp in specs if sp[0] in by_id}
    split_map = {m: by_id[m]["split_mjd"] for m in need_ids}
    hp = pd.read_parquet(PRIOR_RV / "harps.parquet")
    hp = hp[hp["main_id_simbad"].isin(need_ids)].copy()
    hp_ep1 = hp[hp["mjd_obs"] < hp["main_id_simbad"].map(split_map) - 0.05].copy()
    del hp

    preds = []
    for mid, p0, tier, note, drop_k in specs:
        if mid not in by_id:
            print(f"  [SKIP] {mid} not in lock", flush=True)
            continue
        p = fit_harps_ep1_pred(by_id[mid], hp_ep1, p0, tier, note, nea, sc_nea, drop_known_near=drop_k)
        preds.append(p)
        print(f"  [{tier:20s}] {mid:21s} | Ep1 n={p['n_ep1_nights']:3d} maxBJD={p['bjd_max_ep1']-2400000:.1f} < split={p['split_mjd']:.1f} | P={p['period_pred_d']:.4f}+/-{p['sigma_period_d']:.4f}d K={p['K_pred_ms']:.2f} dlnL={p['dlnl_disc']:.2f}", flush=True)

    payload = {
        "campaign": "rv_coord_prongG_HARPS_MK_temporal_split",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "blind_assertion": "ALL predictions fit exclusively on HARPS Epoch 1 (mjd_obs < split_mjd). ZERO HARPS Epoch 2 RVs (mjd_obs >= split_mjd) were read or inspected.",
        "n_predictions": len(preds),
        "predictions": preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_path = PRED / "frozen_predictions_prongG.json"
    p_path.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    seal = {"file": str(p_path.name), "sha256": sha, "frozen_utc": payload["frozen_utc"], "n_predictions": len(preds)}
    (PRED / "seal_prongG.json").write_text(json.dumps(seal, indent=2))
    (PRED / "seal_prongG.sha256").write_text(f"{sha}  {p_path.name}\n")
    print(f"\nFROZEN PRONG G SEAL: {sha} ({len(preds)} predictions)", flush=True)


if __name__ == "__main__":
    main()
