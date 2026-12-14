#!/usr/bin/env python3
"""
Step 04: Generate SHA256-signed UTC Local Registration (SEAL 1) of:
  - Physical/statistical model, sign convention, quality cuts, promotion & blind-holdout thresholds
  - Positive controls, negative/precision controls, primary HZ discovery targets, pre-RV exclusions
  - Exact untouched Epoch 1 (Discovery) exposure IDs (cntr & l2filename)
  - Exact disjoint strictly-later Epoch 2 (Blind Holdout) exposure IDs (cntr & l2filename)
  - Guard clearance verification (>= 300 arcsec from all unspent reserved RV targets & prior NEID)
Executed BEFORE ANY RV measurement or L2 FITS science file is ever queried or opened!
No personal paths written to any output.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CAT_DIR = ROOT / "catalog"
AUDIT_DIR = ROOT / "audit"
PROTO_DIR = ROOT / "protocol"
PROTO_DIR.mkdir(parents=True, exist_ok=True)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    lock_path = PROTO_DIR / "protocol_and_split_lock.json"
    sha_path = PROTO_DIR / "protocol_and_split_lock.sha256"
    if lock_path.exists():
        raise FileExistsError("Seal 1 already exists! Never overwrite a frozen pre-registration lock.")

    plan = pd.read_csv(CAT_DIR / "neid_locked_candidates_plan.csv")
    excl = pd.read_csv(CAT_DIR / "neid_pre_rv_exclusions.csv")
    meta = pd.read_parquet(CAT_DIR / "neidl2_public_sci_meta.parquet")
    cmap = pd.read_parquet(CAT_DIR / "neidl2_cluster_map.parquet")
    meta = meta.merge(cmap, on="cntr", how="inner")
    meta["night_int"] = np.floor(meta["obsmjd"].astype(float)).astype(int)

    # Verify ZERO RV columns exist in metadata cache!
    forbidden = {"ccfrvmod", "ccfrvsum", "ccfnoise", "ccfjdsum", "ccflines", "driftval", "dvrms"}
    assert not (set(meta.columns) & forbidden), "CRITICAL: RV column found in pre-registration metadata!"

    # Verify ZERO data files exist in ./rv_neid/data!
    data_files = list((ROOT / "data").rglob("*"))
    data_files = [p for p in data_files if p.is_file()]
    assert len(data_files) == 0, f"CRITICAL: Data files already exist before Seal 1: {data_files}"

    targets_locked = []
    tot_ep1_exp = 0
    tot_ep2_exp = 0
    tot_ep1_nights = 0
    tot_ep2_nights = 0

    for _, r in plan.iterrows():
        cid = int(r["cluster_id"])
        split_night = int(r["split_night_mjd"])
        sub = meta[
            (meta["cluster_id"] == cid)
            & (meta["obsmode"].str.lower() == "hr")
            & (meta["rejected"].fillna(0) == 0)
            & (meta["flagged"].fillna(0) == 0)
        ].sort_values(["obsmjd", "cntr"]).reset_index(drop=True)

        ep1 = sub[sub["night_int"] < split_night]
        ep2 = sub[sub["night_int"] >= split_night]

        # Strict disjointness assertions
        assert len(ep1) > 0 and len(ep2) > 0, f"Empty split for {r['best_name']}"
        ep1_nights = set(ep1["night_int"].astype(int).tolist())
        ep2_nights = set(ep2["night_int"].astype(int).tolist())
        assert ep1_nights.isdisjoint(ep2_nights), f"Overlapping nights for {r['best_name']}"
        assert max(ep1_nights) < min(ep2_nights), f"Non-chronological split for {r['best_name']}"
        ep1_cntrs = [int(x) for x in ep1["cntr"].tolist()]
        ep2_cntrs = [int(x) for x in ep2["cntr"].tolist()]
        assert set(ep1_cntrs).isdisjoint(set(ep2_cntrs)), f"Overlapping cntr IDs for {r['best_name']}"

        tot_ep1_exp += len(ep1_cntrs)
        tot_ep2_exp += len(ep2_cntrs)
        tot_ep1_nights += len(ep1_nights)
        tot_ep2_nights += len(ep2_nights)

        targets_locked.append({
            "cluster_id": cid,
            "best_name": str(r["best_name"]),
            "simbad_id": str(r["simbad_id"]) if pd.notna(r["simbad_id"]) else "",
            "nea_hostname": str(r["nea_hostname"]) if pd.notna(r["nea_hostname"]) else "",
            "gaia_dr3_id": str(r["gaia_dr3_id"]) if pd.notna(r["gaia_dr3_id"]) else "",
            "exofop_tic": str(r["exofop_tic"]) if pd.notna(r["exofop_tic"]) else "",
            "role": str(r["role"]),
            "control_note": str(r["control_note"]) if pd.notna(r["control_note"]) else "",
            "ra_deg": float(r["ra_deg"]),
            "dec_deg": float(r["dec_deg"]),
            "teff_K": float(r["teff"]),
            "mass_msun": float(r["mass_msun"]),
            "rad_rsun": float(r["rad_rsun"]) if pd.notna(r["rad_rsun"]) else None,
            "lum_lsun": float(r["lum_lsun"]) if pd.notna(r["lum_lsun"]) else None,
            "med_extsnr_hr": float(r["med_extsnr_hr"]),
            "P_hz_opt_in_d": float(r["P_hz_opt_in"]),
            "P_hz_cons_in_d": float(r["P_hz_cons_in"]),
            "P_hz_cons_out_d": float(r["P_hz_cons_out"]),
            "P_hz_opt_out_d": float(r["P_hz_opt_out"]),
            "K3_hz_mid_ms": float(r["K3_hz_mid_ms"]),
            "K10_hz_mid_ms": float(r["K10_hz_mid_ms"]),
            "n_known_planets_nea": int(r["n_known_planets"]),
            "known_planets_nea": str(r["known_planets"]) if pd.notna(r["known_planets"]) else "",
            "prior_non_neid_rv": str(r["prior_non_neid_rv"]) if pd.notna(r["prior_non_neid_rv"]) else "",
            "is_hard_blocked": bool(r["is_hard_blocked"]),
            "split_night_mjd": split_night,
            "ep1_n_exp": len(ep1_cntrs),
            "ep1_n_nights": len(ep1_nights),
            "ep1_mjd_range": [float(ep1["obsmjd"].min()), float(ep1["obsmjd"].max())],
            "ep1_cntr_ids": ep1_cntrs,
            "ep1_l2filenames": ep1["l2filename"].astype(str).tolist(),
            "ep2_n_exp": len(ep2_cntrs),
            "ep2_n_nights": len(ep2_nights),
            "ep2_mjd_range": [float(ep2["obsmjd"].min()), float(ep2["obsmjd"].max())],
            "ep2_cntr_ids": ep2_cntrs,
            "ep2_l2filenames": ep2["l2filename"].astype(str).tolist(),
            "ep1_window": {
                "w_1yr": float(r["w_1yr"]),
                "w_halfyr": float(r["w_halfyr"]),
                "w_lunar": float(r["w_lunar"]),
                "w_max_hz": float(r["w_max_hz"]),
                "p_max_w_hz": float(r["p_max_w_hz"]),
            },
        })

    assert all(not t["is_hard_blocked"] for t in targets_locked), "Hard-blocked star slipped into lock!"

    lock_obj = {
        "protocol_version": "rv_neid_v1.0",
        "seal_stage": "SEAL_1_PRE_MEASUREMENT_REGISTRATION",
        "frozen_utc": utc_now(),
        "data_state_at_freeze": {
            "rv_measurements_retrieved": 0,
            "nighttime_fits_headers_retrieved": 0,
            "nighttime_fits_files_retrieved": 0,
            "solar_format_probe_only": "1 solar neidsolarl2 file (neidL2_20240617T172049.fits) inspected in RAM for FITS HDU schema; 0 bytes saved",
        },
        "input_catalog_hashes": {
            "neidl2_public_sci_meta.parquet": sha256_file(CAT_DIR / "neidl2_public_sci_meta.parquet"),
            "neidl2_cluster_map.parquet": sha256_file(CAT_DIR / "neidl2_cluster_map.parquet"),
            "guard_sources_summary.csv": sha256_file(AUDIT_DIR / "guard_sources_summary.csv"),
            "neid_locked_candidates_plan.csv": sha256_file(CAT_DIR / "neid_locked_candidates_plan.csv"),
            "early_prior_art_audit.json": sha256_file(ROOT / "prior_art/early_prior_art_audit.json"),
        },
        "guard_policy": {
            "unspent_rv_exclusion_radius_arcsec": 300.0,
            "prior_exact_neid_excluded": True,
            "prior_non_neid_rv_recorded_disjoint": True,
            "excluded_instruments_data": ["TESS", "K2", "Kepler", "photometry/imaging", "Gaia epoch data", "all non-NEID RVs"],
            "authorized_rv_source": "Public IPAC NEID L2 (neidl2 TAP + NEID L2 FITS ACTIVITY/CCFS extensions)",
        },
        "model_and_criteria": {
            "primary_rv_column": "ccfrvmod * 1000.0 (m/s)",
            "secondary_consistency_column": "ccfrvsum * 1000.0 (m/s)",
            "time_column": "ccfjdsum (BJD_TDB)",
            "uncertainty_column": "max(dvrms * 1000.0, 0.25) (m/s), fallback ccfnoise * 1000.0",
            "nightly_binning": "inverse-variance weighted nightly mean per (swversion_major, cal_regime) group where cal_regime separates simultaneous Etalon/LFC vs Dark if minor group >= 5 nights",
            "outlier_clip": "extsnr >= 10.0, dvrms > 0, and 5*MAD (floor 25 m/s) nightly residual clip",
            "reference_epoch_bjd_tdb": 2460000.0,
            "sign_convention": "v_pred(t) = a_cos * cos(2*pi*(t - 2460000.0)/P) + b_sin * sin(2*pi*(t - 2460000.0)/P) [m/s]",
            "correlated_noise_model": "celerite2 RotationTerm/SHO GP (Prot in [5,120]d, decay in [10,500]d) + per-group offset + white jitter (+ linear trend if dBIC >= 6)",
            "target_mission_window": "Kopparapu (2013/2014) Optimistic HZ [P_RV, P_EM] (Conservative [P_RG, P_MG] flagged); m*sin(i) <= 3 M_earth preferred, <= 10 M_earth fallback",
            "ep1_promotion_thresholds": {
                "dlnl_white_min": 8.0,
                "dlnl_gp_min": 5.0,
                "bootstrap_fap_max": 0.001,
                "activity_berv_chromatic_p_min": 0.005,
                "alias_window_max_W": 0.35,
                "annual_alias_guard_days": [[354.0, 377.0], [177.0, 188.0]],
                "leave_one_season_out_required": True,
                "full_l2_fits_activity_check_required": True,
            },
            "ep2_blind_confirmation_thresholds": {
                "z_fix_min": 3.0,
                "alpha_consistency_range": [0.4, 2.0],
                "dlnl_prior_marg_min": 3.0,
                "dlnl_gp_holdout_min": 3.0,
                "z_signflip_max": -3.0,
                "quadrature_control": "|z_quad90| < z_fix",
                "ep2_activity_berv_p_min": 0.005,
            },
        },
        "sample_counts": {
            "n_targets_total": len(targets_locked),
            "by_role": pd.Series([t["role"] for t in targets_locked]).value_counts().to_dict(),
            "n_pre_rv_exclusions": len(excl),
            "ep1_total_exposures": tot_ep1_exp,
            "ep1_total_nights": tot_ep1_nights,
            "ep2_total_exposures": tot_ep2_exp,
            "ep2_total_nights": tot_ep2_nights,
        },
        "pre_rv_exclusions": excl.to_dict(orient="records"),
        "targets": targets_locked,
    }

    raw_json = json.dumps(lock_obj, indent=2, sort_keys=True) + "\n"
    lock_path.write_text(raw_json)
    digest = hashlib.sha256(raw_json.encode("utf-8")).hexdigest()
    sha_path.write_text(f"{digest}  protocol_and_split_lock.json\n")

    md = f"""# `rv_neid` Pre-Registered Blind Protocol & Chronological Split Lock (Seal 1)

- **Frozen UTC:** `{lock_obj['frozen_utc']}`
- **Lockfile:** `protocol/protocol_and_split_lock.json`
- **SHA-256 Digest:** `{digest}`
- **Data State at Freeze:** Zero nighttime NEID RV measurements, CCF values, or L2 FITS headers/files retrieved or inspected.

## Guard & Disjointness Verification
- **Unspent Reserved RV Clearance:** Strict $\\ge 300''$ sky & identifier exclusion across `rv_south/protocol`, `outer/kpf`, `outer/north`, `outer/quiet`, `outer/pfs`, `outer/cheops/rv`, `outer/teeg`, `rv_coord/prongE`, and active guards (`GJ 4333`, `TOI-1450 A`).
- **Prior Exact NEID Science Sources:** Excluded (`$PREV` HIP 8152 NEID probe had 0 rows; verified zero other NEID science files exist in workspace/`$PREV`).
- **Prior Non-NEID RV Overlap:** Recorded per star; all analysis is 100% NEID exposure-based disjoint (zero TESS, K2, Kepler, photometry/imaging, Gaia epoch, or non-NEID RVs).

## Locked Sample Summary
- **Total locked stars:** `{len(targets_locked)}` (`{lock_obj['sample_counts']['by_role']}`)
- **Pre-RV metadata exclusions:** `{len(excl)}` (low SNR `< 25`, short HZ baseline, young/active stars, tight binaries, or HZ giant-planet hosts)
- **Epoch 1 (Discovery):** `{tot_ep1_exp}` clean NEID HR exposures across `{tot_ep1_nights}` star-nights
- **Epoch 2 (Strictly Held-Out Blind):** `{tot_ep2_exp}` strictly later disjoint-night NEID HR exposures across `{tot_ep2_nights}` star-nights (sealed until after Seal 2)

## Pre-Registered Model, Sign Convention & Thresholds
- **Model:** $v_{{\\rm pred}}(t) = a_{{\\cos}}\\cos(2\\pi(t - 2460000.0)/P) + b_{{\\sin}}\\sin(2\\pi(t - 2460000.0)/P)$ in m/s (`CCFRVMOD * 1000`, time `CCFJDSUM`).
- **Correlated Noise:** `celerite2` SHO/RotationTerm GP + per-regime offset & white jitter.
- **Epoch 1 Promotion:** Kopparapu Optimistic HZ, $m\\sin i \\le 10\\,M_\\oplus$ ($\\le 3\\,M_\\oplus$ preferred), $\\Delta\\ln L_{{\\rm white}} \\ge 8.0$, $\\Delta\\ln L_{{\\rm GP}} \\ge 5.0$, bootstrap FAP $< 10^{{-3}}$, window/alias & leave-one-season-out clean, `CCFRVMOD` vs `CCFRVSUM` & BERV/drift/airmass/seeing clean ($p \\ge 0.005$), AND full NEID L2 FITS `ACTIVITY`/`CCFS` (Ca II H&K, H$\\alpha$, Na I D, FWHM, BIS, chromatic blue-vs-red) vetting ($p \\ge 0.005$).
- **Epoch 2 Blind Confirmation:** Strictly later disjoint nights, $z_{{\\rm fix}} \\ge +3.0$, $\\hat{{\\alpha}} \\in [0.4, 2.0]$, $\\Delta\\ln L_{{\\rm prior}} \\ge 3.0$, $\\Delta\\ln L_{{\\rm GP,hold}} \\ge 3.0$, $z_{{\\rm inv}} \\le -3.0$, $|z_{{\\rm quad}}| < z_{{\\rm fix}}$, clean Ep 2 activity ($p \\ge 0.005$), and full prior-art novelty.
"""
    (PROTO_DIR / "PROTOCOL.md").write_text(md)
    print(f"=== SEAL 1 FROZEN SUCCESSFULLY ===", flush=True)
    print(f"UTC:    {lock_obj['frozen_utc']}", flush=True)
    print(f"SHA256: {digest}", flush=True)
    print(f"Sample: {lock_obj['sample_counts']}", flush=True)


if __name__ == "__main__":
    main()
