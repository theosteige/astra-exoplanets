#!/usr/bin/env python3
"""Step 8c: Freeze Prong C Northern CARMENES GP-whitened + untested G 192-13 predictions
+ Northern HIRES positive & negative controls with SHA-256 cryptographic seal BEFORE retrieving
ANY Tal-Or+2019 HIRES (J/MNRAS/484/L8) or untouched CLS HIRES RVs."""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rv_engine as rve

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PRED = ROOT / "predictions"
PRED.mkdir(parents=True, exist_ok=True)
RV_NEON = ROOT.parent / "rv_neon"


def fit_carmenes_pred(cid: str, p_init: float, tier: str, talor_name: str, cls_cps: str,
                      use_gp_ephem: bool, note: str, cat: pd.DataFrame, rv_all: pd.DataFrame,
                      known_p: list = None) -> dict:
    s = cat[cat["carmenes_id"] == cid].iloc[0]
    d = rv_all[rv_all["object"] == cid].copy()
    rv_col = "a_rv" if ("a_rv" in d.columns and d["a_rv"].notna().sum() >= 20) else "rv"
    err_col = "err_a_rv" if rv_col == "a_rv" else "err_rv"
    d = d.dropna(subset=["bjd", rv_col, err_col]).sort_values("bjd").reset_index(drop=True)
    med = float(np.median(d[rv_col]))
    mad = 1.4826 * float(np.median(np.abs(d[rv_col] - med)))
    d = d[np.abs(d[rv_col] - med) <= max(5.0 * mad, 30.0)].reset_index(drop=True)
    # Nightly bin
    d["night"] = np.floor(d["bjd"] - 2400000.0 + 0.5).astype(int)
    rows = []
    for ng, g in d.groupby("night"):
        w = 1.0 / np.maximum(g[err_col].to_numpy(), 0.2)**2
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

    if use_gp_ephem:
        # Refine frequency under fixed GP0 kernel (exact whitening!) then fit joint GP+planet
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
        # Uncertainty from WLS covariance at best params
        ll1_w, sj1_w, b1_w, _ = rve.fit_profile_jitter_loglik(y, err, X1)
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
        "talor_name": talor_name,
        "cls_cps": cls_cps,
        "ra_deg": float(s["ra"]),
        "dec_deg": float(s["dec"]),
        "mass": float(s["mass"]),
        "n_disc_nights": int(len(d)),
        "span_disc_d": float(span),
        "t_ref_bjd": float(t_ref),
        "period_pred_d": float(p_best),
        "sigma_period_d": float(sigma_p),
        "freq_pred_dinv": float(f_best),
        "sigma_freq_dinv": float(sigma_f),
        "A_pred": A, "B_pred": B,
        "K_pred_ms": K, "se_K_pred_ms": se_K,
        "phi_pred_rad": phi, "t0_rvmax_bjd": t0_max,
        "msini_pred_me": float(msini),
        "dlnl_disc": dlnl_disc,
        "dlnl_white": dlnl_white,
        "dlnl_gp": float(gp1["ll"] - gp0["ll"]),
        "gp_per_d": float(gp0["period_gp"]),
        "known_periods_subtracted": known_p,
        "ephem_mode": "GP_ROT" if use_gp_ephem else "WHITE",
        "note": note,
    }


def main():
    cat = pd.read_parquet(RV_NEON / "data/carmenes_catalog_hz.parquet")
    rv_all = pd.read_parquet(RV_NEON / "data/carmenes_rvs.parquet")

    specs = [
        # Primary novel northern GP-CARMENES candidate
        ("J23216+172", 23.4589, "primary_clean", "HIP115332", "hip115332", True, [], "LP 462-27 / GJ 4333: 100% novel, opt HZ (3.48 Me), dlnL_GP=10.5 (GP absorbs 68d Prot), all 8 act clean (min_p=0.061), half-split cos=+0.90; 40 untouched HIRES RVs (17 TalOr + 23 CLS)"),
        ("J23216+172", 25.1491, "secondary_caution", "HIP115332", "hip115332", True, [], "LP 462-27 neighboring GP peak (25.15d, near Prot/3 ~ 24.9d)"),
        # Untested northern CARMENES candidate from rv_neon (conservative HZ 2.93 Me)
        ("J06011+595", 36.51, "secondary_caution", "GJ3378", "", False, [21.45], "G 192-13 / GJ 3378: conservative HZ 2.93 Me, white dlnL=8.5, GP=4.85 (Prot~42d); 24 untouched Tal-Or19 HIRES RVs"),
        # Negative activity controls
        ("J22115+184", 39.006, "negative_act_ctrl", "HIP109555", "", True, [], "Ross 271: dlw p=3e-9 activity signal (39d ~ Prot 36.3d)"),
        ("J04376+528", 58.014, "negative_berv_ctrl", "HD232979", "232979", True, [], "BD+52 857: berv p=0.0002 seasonal/activity signal"),
        # Northern HIRES positive controls (CARMENES -> strictly untouched Tal-Or19 / CLS HIRES!)
        ("J00183+440", 11.4407, "positive_control", "GL15A", "1326", False, [], "Known super-Earth GJ 15 A b (11.44d, 3.03 Me) -> untouched Tal-Or19 + CLS HIRES"),
        ("J17378+185", 15.532, "positive_control", "GL686", "", False, [], "Known super-Earth GJ 686 b (15.53d, 6.6 Me) -> untouched Tal-Or19 HIRES (114 obs)"),
        ("J06011+595", 21.45, "positive_control", "GJ3378", "", False, [], "Known HZ super-Earth GJ 3378 b (Robertson+2026 21.45d, 2.3 Me) -> untouched Tal-Or19 HIRES (24 obs)"),
    ]

    # Verify exact Tal-Or+2019 target names from our cached metadata parquet!
    talor = pd.read_parquet(DATA / "talor19_hires_stars_meta.parquet")
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    sc_t = SkyCoord(talor["ra"].to_numpy() * u.deg, talor["dec"].to_numpy() * u.deg)

    preds = []
    for cid, p0, tier, tname, cps, use_gp, kp, note in specs:
        s = cat[cat["carmenes_id"] == cid].iloc[0]
        sc = SkyCoord(float(s["ra"]) * u.deg, float(s["dec"]) * u.deg)
        sep = sc.separation(sc_t).arcsec
        idx = int(np.argmin(sep))
        exact_tname = str(talor.iloc[idx]["Name"]).strip() if sep[idx] < 90.0 else tname
        n_talor = int(talor.iloc[idx]["Nobs"]) if sep[idx] < 90.0 else 0
        p = fit_carmenes_pred(cid, p0, tier, exact_tname, cps, use_gp, note, cat, rv_all, known_p=kp)
        p["talor_nobs_meta"] = n_talor
        preds.append(p)
        print(f"  [{tier:20s}] {cid:11s} {p['star_name']:12s} (TalOr={exact_tname}:{n_talor:3d}, CLS={cps or '-':10s}) | P={p['period_pred_d']:.4f}+/-{p['sigma_period_d']:.4f}d K={p['K_pred_ms']:.2f} dlnL={p['dlnl_disc']:.2f} (GP={p['dlnl_gp']:.2f})", flush=True)

    payload = {
        "campaign": "rv_coord_prongC_Northern_CARMENES_GP_to_HIRES",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "blind_assertion": "ALL predictions fit exclusively on CARMENES DR1. ZERO Tal-Or+2019 HIRES RVs (J/MNRAS/484/L8) and ZERO untouched CLS HIRES RVs (HIP115332, HD232979, GL15A) have been retrieved or inspected.",
        "n_predictions": len(preds),
        "predictions": preds,
    }
    raw = json.dumps(payload, indent=2).encode("utf-8")
    p_path = PRED / "frozen_predictions_prongC.json"
    p_path.write_bytes(raw)
    sha = hashlib.sha256(raw).hexdigest()
    seal = {
        "file": str(p_path.name),
        "sha256": sha,
        "frozen_utc": payload["frozen_utc"],
        "n_predictions": len(preds),
    }
    (PRED / "seal_prongC.json").write_text(json.dumps(seal, indent=2))
    (PRED / "seal_prongC.sha256").write_text(f"{sha}  {p_path.name}\n")
    print(f"\nFROZEN PRONG C SEAL: {sha} ({len(preds)} predictions)", flush=True)


if __name__ == "__main__":
    main()
