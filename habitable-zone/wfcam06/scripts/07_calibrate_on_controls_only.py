"""Step 7 (STRICTLY NON-TARGET CONTROLS ONLY — NEVER OPENS target_sealed_stamps_f32.npz!):
1. Linearity / saturation audit across K06, H06, J09, Y06, Z06 on non-target singles.
2. K06 (2006-11-19 K leavstack, 0.2011"/pix) 4-sublattice microstep characterization,
   TRAIN-LOO PSF model selection (M0_const, M1_linear_xy, M2_linear_xy_color),
   blind AUDIT evaluation, positive-control recovery, and 13x12 binary refit calibration.
3. J09 (2009-05-03 J stack) + H06 (if linear) PSF model & binary refit calibration.
4. Chromatic astrometry calibration (K06-G, J09-G, Y06-G, Z06-G, internal K06-Y06 & K06-Z06,
   and H06-G if linear) with exact barycentric Earth parallax, TRAIN->AUDIT plate validation,
   all-clean LOO covariance, boot84 conservative floor, systematics audit, and positive controls.
5. Control covariance audit between K06 PSF contrast and K06 chromatic astrometry.
6. Writes ./wfcam06/calibration.lock.json BEFORE target unblind.
"""

import hashlib
import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from scipy import stats
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wfcam06_core import (
    build_wcs_from_hdr,
    propagate_gaia_with_parallax,
    local_wcs_jacobian,
    sky_offset_to_dpix,
    fit_single_moffat,
    fit_4sublattice_moffat,
    build_empirical_residual_map,
    fit_hybrid_single_and_binary_4sub,
    fit_hybrid_single_and_binary_1lat,
    poly_design_matrix,
    fit_wls_plate_loo,
)
from net_guard import verify_protocol_lock, save_json, sha256_file

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_META = os.path.join(BASE_DIR, "raw_meta")
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)

SEPS_AS = [0.12, 0.16, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.65, 0.80, 1.00, 1.50]
PAS_DEG = [0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 180.0, 210.0, 240.0, 270.0, 300.0, 330.0]

# Target static 2MASS / approximate Y,Z magnitudes (for evaluating linearity gate objectively)
TARGET_MAGS = {"K06": 11.249, "H06": 11.450, "J09": 12.038, "Y06": 12.60, "Z06": 13.00}
BAND_2MASS_COL = {"K06": "Kmag", "H06": "Hmag", "J09": "Jmag", "Y06": "Jmag", "Z06": "Jmag"}


def fit_shape_regression(train_df: pd.DataFrame, model_name: str, nx_full: int, ny_full: int) -> dict:
    """Weighted linear regression of (fwhm, e1, e2, beta) on TRAIN stars only."""
    xn = 2.0 * (train_df["x_full"].to_numpy() / nx_full) - 1.0
    yn = 2.0 * (train_df["y_full"].to_numpy() / ny_full) - 1.0
    cc = (train_df["bp_rp"].fillna(1.2).to_numpy() - 1.5)
    snr = np.clip(train_df["peak_snr"].to_numpy(), 10.0, 1e6)
    w = 1.0 / ((1.0 / snr) ** 2 + (1.0 / 400.0) ** 2)

    if model_name == "M0_const":
        X = np.ones((len(train_df), 1))
    elif model_name == "M1_linear_xy":
        X = np.column_stack([np.ones(len(train_df)), xn, yn])
    elif model_name == "M2_linear_xy_color":
        X = np.column_stack([np.ones(len(train_df)), xn, yn, cc])
    else:
        raise ValueError(model_name)

    XtW = X.T * w
    coefs = {}
    for col in ("fwhm", "e1", "e2", "beta"):
        y = train_df[col].to_numpy()
        coefs[col] = np.linalg.solve(XtW @ X, XtW @ y).tolist()
    return {"model": model_name, "nx_full": nx_full, "ny_full": ny_full, "coefs": coefs}


def predict_shape(reg: dict, x_full: float, y_full: float, bp_rp: float) -> tuple[float, float, float, float]:
    xn = 2.0 * (x_full / reg["nx_full"]) - 1.0
    yn = 2.0 * (y_full / reg["ny_full"]) - 1.0
    cc = (bp_rp if np.isfinite(bp_rp) else 1.2) - 1.5
    m = reg["model"]
    if m == "M0_const":
        v = np.array([1.0])
    elif m == "M1_linear_xy":
        v = np.array([1.0, xn, yn])
    else:
        v = np.array([1.0, xn, yn, cc])
    c = reg["coefs"]
    fwhm = float(np.clip(np.dot(v, c["fwhm"]), 1.3, 10.0))
    e1 = float(np.clip(np.dot(v, c["e1"]), -0.4, 0.4))
    e2 = float(np.clip(np.dot(v, c["e2"]), -0.4, 0.4))
    beta = float(np.clip(np.dot(v, c["beta"]), 1.8, 10.0))
    return (fwhm, e1, e2, beta)


def main():
    print("=== STEP 7: STRICTLY NON-TARGET CONTROL CALIBRATION (TARGET SEALED & UNOPENED) ===", flush=True)
    lock = verify_protocol_lock()
    print(f"Protocol lock verified: {lock['protocol_sha256'][:16]}...", flush=True)

    cat = pd.read_csv(os.path.join(DATA_DIR, "cam2_frozen_catalog.csv"))
    ctrl_cat = cat[cat["role"] != "TARGET_BLIND"].copy().reset_index(drop=True)
    ctrl_npz = np.load(os.path.join(DATA_DIR, "nontarget_control_stamps_f32.npz"))
    with open(os.path.join(RAW_META, "wsa_fits_header_receipts.json"), "r", encoding="utf-8") as f:
        rec = json.load(f)

    # =========================================================================
    # 7A. LINEARITY & SATURATION GATE ACROSS ALL 5 BANDS (NON-TARGET ONLY!)
    # =========================================================================
    print("\n--- 7A. NON-TARGET LINEARITY & SATURATION GATE ---", flush=True)
    linearity_summary = {}
    band_fits = {}
    for band in ("K06", "H06", "J09", "Y06", "Z06"):
        finfo = rec["frames"][band]
        hdr = finfo["headers"]
        sky_hdr = float(hdr.get("SKYLEVEL") or 0.0)
        magzpt = float(hdr.get("MAGZPT") or 23.0)
        exptime = float(hdr.get("EXPTIME") or hdr.get("EXP_TIME") or 10.0)
        gain = float(hdr.get("GAIN") or 4.5)
        is_k = (band == "K06")
        r_fit = 14.0 if is_k else 8.0
        sky_r = (20.0, 32.0) if is_k else (10.0, 17.0)
        pixscale = 0.2011 if is_k else 0.4022

        rows_b = []
        for _, row in ctrl_cat.iterrows():
            sid = str(row["source_id"])
            key = f"{band}_{sid}"
            st = ctrl_npz[key]
            orig = rec["control_origins"][key]
            if is_k:
                fit = fit_4sublattice_moffat(
                    st, orig["x0_full_0idx"], orig["y0_full_0idx"],
                    orig["x_wcs_stamp_0idx"], orig["y_wcs_stamp_0idx"],
                    r_fit=r_fit, gain=gain, sky_r=sky_r,
                )
            else:
                fit = fit_single_moffat(
                    st, orig["x_wcs_stamp_0idx"], orig["y_wcs_stamp_0idx"],
                    r_fit=r_fit, gain=gain, sky_r=sky_r,
                )
            peak_sub = fit["peak_sub"]
            # Check raw detector counts: CASU stacked images are sky-subtracted (sky0 ~ 0),
            # so detector raw peak per exposure ~ peak_sub + sky_hdr (for J/H/Y/Z averaged stack,
            # check whether stack flux is sum or average of njitter via ZP!).
            # Specifically, m_inst = magzpt - 2.5*log10(flux_ap / exptime)
            m_inst = magzpt - 2.5 * math.log10(max(fit["flux_ap"], 1.0) / exptime)
            m_ref = float(row[BAND_2MASS_COL[band]]) if pd.notna(row[BAND_2MASS_COL[band]]) else np.nan
            rows_b.append({
                "source_id": sid,
                "role": str(row["role"]),
                "stratum": str(row["stratum"]) if pd.notna(row["stratum"]) else "",
                "x_full": orig["x0_full_0idx"] + fit["xc"],
                "y_full": orig["y0_full_0idx"] + fit["yc"],
                "x0_full": orig["x0_full_0idx"],
                "y0_full": orig["y0_full_0idx"],
                "x_wcs_stamp": orig["x_wcs_stamp_0idx"],
                "y_wcs_stamp": orig["y_wcs_stamp_0idx"],
                "xc": fit["xc"], "yc": fit["yc"],
                "amp": fit["amp"], "bg": fit["bg"],
                "fwhm": fit["fwhm"], "fwhm_as": fit["fwhm"] * pixscale,
                "e1": fit["e1"], "e2": fit["e2"], "beta": fit["beta"],
                "peak_sub": peak_sub,
                "peak_raw_est": peak_sub + sky_hdr,
                "sky0": fit["sky0"], "sig_sky": fit["sig_sky"],
                "peak_snr": fit["peak_snr"],
                "flux_ap": fit["flux_ap"],
                "m_inst": m_inst,
                "m_ref": m_ref,
                "dm_inst_minus_ref": m_inst - m_ref if np.isfinite(m_ref) else np.nan,
                "Kmag": float(row["Kmag"]), "Hmag": float(row["Hmag"]), "Jmag": float(row["Jmag"]),
                "Gmag": float(row["Gmag"]), "bp_rp": float(row["bp_rp"]),
                "ra_ref": float(row["ra_ref"]), "dec_ref": float(row["dec_ref"]),
                "mjd_ref": float(row["mjd_ref"]), "pmra": float(row["pmra"]),
                "pmdec": float(row["pmdec"]), "parallax": float(row["parallax"]),
                "e_pmra": float(row["e_pmra"]), "e_pmdec": float(row["e_pmdec"]),
                "nn_sep_as": float(row["nn_sep_as"]), "ruwe_max": float(row["ruwe_max"]),
                "xs": fit.get("xs"), "ys": fit.get("ys"), "amps": fit.get("amps"),
                "dx_jit": fit.get("dx_jit"), "dy_jit": fit.get("dy_jit"), "amp_ratio": fit.get("amp_ratio"),
            })
        dfb = pd.DataFrame(rows_b)
        band_fits[band] = dfb

        singles = dfb[dfb["role"].isin(["TRAIN", "AUDIT", "BRIGHT_LINEARITY_PROBE"])].copy()
        faint = singles[singles["m_ref"] >= 13.0]
        faint_dm = float(np.nanmedian(faint["dm_inst_minus_ref"]))
        faint_fwhm = float(np.nanmedian(faint["fwhm_as"]))
        singles["dm_resid"] = singles["dm_inst_minus_ref"] - faint_dm

        # Interpolate/evaluate at target magnitude
        tm = TARGET_MAGS[band]
        near_tgt = singles[singles["m_ref"].between(tm - 0.55, tm + 0.55)].sort_values("m_ref")
        bright_est_peak_raw = float(np.interp(tm, singles.sort_values("m_ref")["m_ref"], singles.sort_values("m_ref")["peak_raw_est"]))
        bright_est_peak_sub = float(np.interp(tm, singles.sort_values("m_ref")["m_ref"], singles.sort_values("m_ref")["peak_sub"]))
        # Check brightest linear star (peak_raw_est <= 38000 and |dm_resid| <= 0.08)
        if band in ("K06", "H06", "J09"):
            near_dm = float(np.nanmedian(near_tgt["dm_resid"])) if len(near_tgt) else np.nan
        else:
            near_dm = 0.0  # Y/Z don't have direct 2MASS Y/Z band; check peak & FWHM only
        near_fwhm = float(np.nanmedian(near_tgt["fwhm_as"])) if len(near_tgt) else faint_fwhm
        fwhm_ratio = near_fwhm / max(faint_fwhm, 0.1)

        # Gate check per PROTOCOL.md Section 3
        pass_peak = bright_est_peak_raw <= 38000.0
        pass_dm = (abs(near_dm) <= 0.06) if (band in ("K06", "H06", "J09") and np.isfinite(near_dm)) else True
        pass_fwhm = (fwhm_ratio <= 1.05)
        gate_pass = bool(pass_peak and pass_dm and pass_fwhm)

        # Print top-6 brightest singles in this band
        print(f"\n[{band}] sky_hdr={sky_hdr:.1f}, faint_FWHM={faint_fwhm:.3f}\", target_mag={tm:.2f}:", flush=True)
        for _, sr in singles.sort_values("m_ref").head(8).iterrows():
            print(
                f"   {sr['role'][:5]:<5s} {sr['source_id']} | m_ref={sr['m_ref']:5.2f} | "
                f"peak_sub={sr['peak_sub']:7.0f} raw_est={sr['peak_raw_est']:7.0f} | "
                f"dm_res={sr['dm_resid']:+6.3f} | FWHM={sr['fwhm_as']:.3f}\" (ratio={sr['fwhm_as']/faint_fwhm:.3f})",
                flush=True,
            )
        print(
            f"  => [{band}] GATE at m={tm:.2f}: est_peak_raw={bright_est_peak_raw:.0f} (<=38k:{pass_peak}), "
            f"dm_resid={near_dm:+.3f} (<=0.06:{pass_dm}), fwhm_ratio={fwhm_ratio:.3f} (<=1.05:{pass_fwhm}) "
            f"==> {'PASS (LINEAR)' if gate_pass else 'FAIL (SATURATED/NONLINEAR)'}",
            flush=True,
        )
        linearity_summary[band] = {
            "sky_hdr": sky_hdr,
            "faint_fwhm_arcsec": round(faint_fwhm, 4),
            "target_mag_ref": tm,
            "est_target_peak_sub": round(bright_est_peak_sub, 1),
            "est_target_peak_raw": round(bright_est_peak_raw, 1),
            "near_target_dm_resid": round(near_dm, 4) if np.isfinite(near_dm) else None,
            "near_target_fwhm_ratio": round(fwhm_ratio, 4),
            "pass_peak": pass_peak,
            "pass_dm": pass_dm,
            "pass_fwhm": pass_fwhm,
            "gate_pass": gate_pass,
        }

    # =========================================================================
    # 7B. PRIMARY K06 4-SUBLATTICE HYBRID PSF SELECTION, BLIND AUDIT & POSITIVES
    # =========================================================================
    print("\n--- 7B. K06 (2006-11-19 K, 0.2011\"/pix) 4-SUBLATTICE PSF CALIBRATION ---", flush=True)
    dfk = band_fits["K06"].copy()
    nx_k, ny_k = rec["frames"]["K06"]["shape"][1], rec["frames"]["K06"]["shape"][0]
    wcs_k = build_wcs_from_hdr(rec["frames"]["K06"]["headers"], (ny_k, nx_k))
    gain_k = float(rec["frames"]["K06"]["headers"].get("GAIN") or 4.5)

    # Apply pre-registered non-target linear cut: peak_raw_est <= 38000 and peak_snr >= 40
    dfk["is_linear"] = (dfk["peak_raw_est"] <= 38000.0) & (dfk["peak_snr"] >= 40.0)
    tr_k = dfk[(dfk["role"] == "TRAIN") & (dfk["is_linear"])].copy().reset_index(drop=True)
    au_k = dfk[(dfk["role"] == "AUDIT") & (dfk["is_linear"])].copy().reset_index(drop=True)
    pos_k = dfk[dfk["role"] == "POSITIVE_CONTROL"].copy().reset_index(drop=True)
    print(f"K06 linear clean controls: TRAIN={len(tr_k)}/23, AUDIT={len(au_k)}/11, POS={len(pos_k)}", flush=True)
    dropped_k = dfk[(dfk["role"].isin(["TRAIN", "AUDIT"])) & (~dfk["is_linear"])]
    if len(dropped_k):
        print("  Dropped from K06 linear pool:", dropped_k[["source_id", "role", "Kmag", "peak_raw_est", "peak_snr"]].to_dict("records"), flush=True)

    # Characterize K06 global 4-sublattice microstep offsets on TRAIN stars
    dx_jits = np.array(tr_k["dx_jit"].tolist())
    dy_jits = np.array(tr_k["dy_jit"].tolist())
    ar_jits = np.array(tr_k["amp_ratio"].tolist())
    w_jit = np.clip(tr_k["peak_snr"].to_numpy(), 20.0, 500.0) ** 2
    dx_jit_med = np.average(dx_jits, axis=0, weights=w_jit)
    dy_jit_med = np.average(dy_jits, axis=0, weights=w_jit)
    ar_jit_med = np.average(ar_jits, axis=0, weights=w_jit)
    print("K06 4-sublattice microstep offsets on TRAIN (pix; 1 pix = 201.1 mas):", flush=True)
    for ksub in range(4):
        print(
            f"  sub {ksub} (px={ksub%2}, py={ksub//2}): dx={dx_jit_med[ksub]:+.4f} ({dx_jit_med[ksub]*201.1:+.1f} mas), "
            f"dy={dy_jit_med[ksub]:+.4f} ({dy_jit_med[ksub]*201.1:+.1f} mas), amp_ratio={ar_jit_med[ksub]:.4f}",
            flush=True,
        )

    # Strict TRAIN-LOO selection among M0_const, M1_linear_xy, M2_linear_xy_color (Hybrid + R_emp)
    model_loo_scores = {}
    for mname in ("M0_const", "M1_linear_xy", "M2_linear_xy_color"):
        rms_full_list = []
        rms_core_list = []
        for i in range(len(tr_k)):
            tr_sub = tr_k.drop(index=i).reset_index(drop=True)
            row_i = tr_k.iloc[i]
            reg_i = fit_shape_regression(tr_sub, mname, nx_k, ny_k)
            # Build R_emp strictly excluding star i
            tr_items = []
            for _, rj in tr_sub.iterrows():
                kj = f"K06_{rj['source_id']}"
                tr_items.append({
                    "stamp": ctrl_npz[kj], "x0_full": int(rj["x0_full"]), "y0_full": int(rj["y0_full"]),
                    "xs": rj["xs"], "ys": rj["ys"], "amps": rj["amps"], "bg": float(rj["bg"]),
                    "peak_snr": float(rj["peak_snr"]), "is_4sub": True,
                    "pred_shape": predict_shape(reg_i, float(rj["x_full"]), float(rj["y_full"]), float(rj["bp_rp"])),
                })
            rmap_i = build_empirical_residual_map(tr_items, half_pix=14, oversamp=2, kern_sig=0.65)
            shape_i = predict_shape(reg_i, float(row_i["x_full"]), float(row_i["y_full"]), float(row_i["bp_rp"]))
            ki = f"K06_{row_i['source_id']}"
            res_i = fit_hybrid_single_and_binary_4sub(
                ctrl_npz[ki], int(row_i["x0_full"]), int(row_i["y0_full"]),
                float(row_i["x_wcs_stamp"]), float(row_i["y_wcs_stamp"]),
                shape_i, rmap_i, dx_jit_fix=dx_jit_med, dy_jit_fix=dy_jit_med, amp_ratio_fix=ar_jit_med,
                gain=gain_k,
            )
            rms_full_list.append(res_i["rms_full"])
            rms_core_list.append(res_i["rms_core"])
        med_f = float(np.median(rms_full_list))
        med_c = float(np.median(rms_core_list))
        model_loo_scores[mname] = {"median_rms_full": round(med_f, 5), "median_rms_core": round(med_c, 5)}
        print(f"  TRAIN-LOO {mname:<18s}: median RMS(r<=2\")={med_f*100:.3f}%, core(r<=1\")={med_c*100:.3f}%", flush=True)

    best_k_model = min(model_loo_scores.keys(), key=lambda m: model_loo_scores[m]["median_rms_full"])
    print(f"  ==> Selected K06 PSF model (strict TRAIN-LOO): {best_k_model}", flush=True)

    # Fit frozen winning model on ALL linear TRAIN stars (zero Audit peeking!)
    reg_k_frozen = fit_shape_regression(tr_k, best_k_model, nx_k, ny_k)
    tr_items_full = []
    for _, rj in tr_k.iterrows():
        kj = f"K06_{rj['source_id']}"
        tr_items_full.append({
            "stamp": ctrl_npz[kj], "x0_full": int(rj["x0_full"]), "y0_full": int(rj["y0_full"]),
            "xs": rj["xs"], "ys": rj["ys"], "amps": rj["amps"], "bg": float(rj["bg"]),
            "peak_snr": float(rj["peak_snr"]), "is_4sub": True,
            "pred_shape": predict_shape(reg_k_frozen, float(rj["x_full"]), float(rj["y_full"]), float(rj["bp_rp"])),
        })
    rmap_k_frozen = build_empirical_residual_map(tr_items_full, half_pix=14, oversamp=2, kern_sig=0.65)

    # Run full 13 x 12 binary refit grid on:
    #  - TRAIN (strict LOO: excluding star i from reg & rmap!)
    #  - AUDIT (strictly blind, using frozen TRAIN model!)
    #  - POSITIVE_CONTROL (strictly blind, using frozen TRAIN model!)
    n_sep, n_pa = len(SEPS_AS), len(PAS_DEG)

    def eval_k06_star_grid(row_s, reg_use, rmap_use):
        ks = f"K06_{row_s['source_id']}"
        J_loc = local_wcs_jacobian(wcs_k, float(row_s["x_full"]), float(row_s["y_full"]))
        dpix_list = [sky_offset_to_dpix(J_loc, sep, pa) for sep in SEPS_AS for pa in PAS_DEG]
        sh = predict_shape(reg_use, float(row_s["x_full"]), float(row_s["y_full"]), float(row_s["bp_rp"]))
        res = fit_hybrid_single_and_binary_4sub(
            ctrl_npz[ks], int(row_s["x0_full"]), int(row_s["y0_full"]),
            float(row_s["x_wcs_stamp"]), float(row_s["y_wcs_stamp"]),
            sh, rmap_use, dx_jit_fix=dx_jit_med, dy_jit_fix=dy_jit_med, amp_ratio_fix=ar_jit_med,
            gain=gain_k, grid_dpix=dpix_list,
        )
        return res

    print("\nRunning 13x12 binary refit grid on TRAIN (LOO), AUDIT (blind), and POSITIVE_CONTROL...", flush=True)
    oos_records_k = []
    c_hat_train = np.zeros((len(tr_k), n_sep, n_pa))
    s_phot_train = np.zeros((len(tr_k), n_sep, n_pa))
    for i in range(len(tr_k)):
        tr_sub = tr_k.drop(index=i).reset_index(drop=True)
        reg_i = fit_shape_regression(tr_sub, best_k_model, nx_k, ny_k)
        tr_items_i = [
            {
                "stamp": ctrl_npz[f"K06_{rj['source_id']}"], "x0_full": int(rj["x0_full"]), "y0_full": int(rj["y0_full"]),
                "xs": rj["xs"], "ys": rj["ys"], "amps": rj["amps"], "bg": float(rj["bg"]),
                "peak_snr": float(rj["peak_snr"]), "is_4sub": True,
                "pred_shape": predict_shape(reg_i, float(rj["x_full"]), float(rj["y_full"]), float(rj["bp_rp"])),
            }
            for _, rj in tr_sub.iterrows()
        ]
        rmap_i = build_empirical_residual_map(tr_items_i, half_pix=14, oversamp=2, kern_sig=0.65)
        res = eval_k06_star_grid(tr_k.iloc[i], reg_i, rmap_i)
        c_hat_train[i] = res["c_hat"].reshape(n_sep, n_pa)
        s_phot_train[i] = res["sig_phot"].reshape(n_sep, n_pa)
        oos_records_k.append({
            "source_id": str(tr_k.iloc[i]["source_id"]), "split": "TRAIN_LOO",
            "Kmag": float(tr_k.iloc[i]["Kmag"]), "bp_rp": float(tr_k.iloc[i]["bp_rp"]),
            "x_full": float(tr_k.iloc[i]["x_full"]), "y_full": float(tr_k.iloc[i]["y_full"]),
            "peak_snr": res["peak_snr"], "rms_full": res["rms_full"], "rms_core": res["rms_core"],
            "xc_fix": res["xc_fix"], "yc_fix": res["yc_fix"], "sx_fix": res["sx_fix"], "sy_fix": res["sy_fix"],
            "xc_free": res["xc_free"], "yc_free": res["yc_free"],
        })

    c_hat_audit = np.zeros((len(au_k), n_sep, n_pa))
    s_phot_audit = np.zeros((len(au_k), n_sep, n_pa))
    for i in range(len(au_k)):
        res = eval_k06_star_grid(au_k.iloc[i], reg_k_frozen, rmap_k_frozen)
        c_hat_audit[i] = res["c_hat"].reshape(n_sep, n_pa)
        s_phot_audit[i] = res["sig_phot"].reshape(n_sep, n_pa)
        oos_records_k.append({
            "source_id": str(au_k.iloc[i]["source_id"]), "split": "AUDIT_BLIND",
            "Kmag": float(au_k.iloc[i]["Kmag"]), "bp_rp": float(au_k.iloc[i]["bp_rp"]),
            "x_full": float(au_k.iloc[i]["x_full"]), "y_full": float(au_k.iloc[i]["y_full"]),
            "peak_snr": res["peak_snr"], "rms_full": res["rms_full"], "rms_core": res["rms_core"],
            "xc_fix": res["xc_fix"], "yc_fix": res["yc_fix"], "sx_fix": res["sx_fix"], "sy_fix": res["sy_fix"],
            "xc_free": res["xc_free"], "yc_free": res["yc_free"],
        })

    df_oos_k = pd.DataFrame(oos_records_k)
    aud_med_full = float(df_oos_k[df_oos_k["split"] == "AUDIT_BLIND"]["rms_full"].median())
    aud_med_core = float(df_oos_k[df_oos_k["split"] == "AUDIT_BLIND"]["rms_core"].median())
    print(f"K06 BLIND AUDIT (N={len(au_k)}): median RMS(r<=2\")={aud_med_full*100:.3f}%, core(r<=1\")={aud_med_core*100:.3f}%", flush=True)

    # Calibrate empirical PSF-mismatch systematic floor sigma_sys(sep, pa) and sigma_sys_iso(sep)
    c_all = np.concatenate([c_hat_train, c_hat_audit], axis=0)
    s_all = np.concatenate([s_phot_train, s_phot_audit], axis=0)

    def est_sigma_sys(c_arr, s_arr):
        # Conservative excess RMS: sqrt(max(mean(c^2) - mean(s^2), 0))
        return np.sqrt(np.maximum(np.mean(c_arr ** 2, axis=0) - np.mean(s_arr ** 2, axis=0), 1e-10))

    sig_sys_pa_aud = est_sigma_sys(c_hat_audit, s_phot_audit)
    sig_sys_pa_all = est_sigma_sys(c_all, s_all)
    sig_sys_pa = np.maximum(sig_sys_pa_aud, sig_sys_pa_all)
    sig_sys_iso_aud = np.sqrt(np.maximum(np.mean(c_hat_audit ** 2, axis=(0, 2)) - np.mean(s_phot_audit ** 2, axis=(0, 2)), 1e-10))
    sig_sys_iso_all = np.sqrt(np.maximum(np.mean(c_all ** 2, axis=(0, 2)) - np.mean(s_all ** 2, axis=(0, 2)), 1e-10))
    sig_sys_iso = np.maximum(sig_sys_iso_aud, sig_sys_iso_all)

    # Calibrated T statistics on AUDIT and ALL OOS controls
    T_aud = c_hat_audit / np.sqrt(s_phot_audit ** 2 + sig_sys_pa[None, :, :] ** 2)
    T_all = c_all / np.sqrt(s_all ** 2 + sig_sys_pa[None, :, :] ** 2)
    T_all_iso = c_all / np.sqrt(s_all ** 2 + sig_sys_iso[None, :, None] ** 2)

    dof_aud = max(len(au_k) - 1, 2)
    dof_all = max(len(c_all) - 1, 2)
    t_3s_fpf = float(stats.t.ppf(1.0 - 1.35e-3, df=dof_all)) * math.sqrt(1.0 + 1.0 / len(c_all))
    t_5s_fpf = float(stats.t.ppf(1.0 - 2.87e-7, df=dof_all)) * math.sqrt(1.0 + 1.0 / len(c_all))

    tau_cons = np.zeros(n_sep)
    tau_3sig = np.zeros(n_sep)
    print("\nK06 Calibrated PSF-Mismatch Floor & Thresholds (strictly from controls):", flush=True)
    for si, sep in enumerate(SEPS_AS):
        max_aud = float(np.max(np.abs(T_aud[:, si, :])))
        max_all = float(np.max(np.abs(T_all[:, si, :])))
        p995_all = float(np.percentile(np.abs(T_all[:, si, :]), 99.5))
        tau_cons[si] = max(5.0, t_5s_fpf, 1.15 * max_aud)
        tau_3sig[si] = max(3.5, t_3s_fpf, p995_all)
        approx_dK_cons = -2.5 * math.log10(max(tau_cons[si] * sig_sys_iso[si], 1e-6))
        approx_dK_3s = -2.5 * math.log10(max(tau_3sig[si] * sig_sys_iso[si], 1e-6))
        print(
            f"  sep={sep:4.2f}\" | sig_sys_iso={sig_sys_iso[si]:.4f} (PA {np.min(sig_sys_pa[si]):.4f}..{np.max(sig_sys_pa[si]):.4f}) | "
            f"max|T_aud|={max_aud:.2f} max|T_all|={max_all:.2f} | tau_3s={tau_3sig[si]:.2f} (~dK={approx_dK_3s:.2f}) | "
            f"tau_cons={tau_cons[si]:.2f} (~dK={approx_dK_cons:.2f})",
            flush=True,
        )

    # Evaluate POSITIVE CONTROLS blindly on K06 PSF!
    print("\nK06 Positive-Control Blind PSF Recovery:", flush=True)
    pos_psf_results = []
    for i in range(len(pos_k)):
        rp = pos_k.iloc[i]
        res = eval_k06_star_grid(rp, reg_k_frozen, rmap_k_frozen)
        c_g = res["c_hat"].reshape(n_sep, n_pa)
        s_g = res["sig_phot"].reshape(n_sep, n_pa)
        T_g = c_g / np.sqrt(s_g ** 2 + sig_sys_pa ** 2)
        idx_max = np.unravel_index(int(np.argmax(T_g)), T_g.shape)
        best_sep = SEPS_AS[idx_max[0]]
        best_pa = PAS_DEG[idx_max[1]]
        best_T = float(T_g[idx_max])
        best_c = float(c_g[idx_max])
        pos_psf_results.append({
            "source_id": str(rp["source_id"]), "Kmag": float(rp["Kmag"]),
            "nn_sep_as": float(rp["nn_sep_as"]), "ruwe_max": float(rp["ruwe_max"]),
            "rms_full": round(res["rms_full"], 5), "peak_T": round(best_T, 2),
            "peak_sep_as": best_sep, "peak_pa_deg": best_pa, "peak_c": round(best_c, 4),
            "xc_fix": res["xc_fix"], "yc_fix": res["yc_fix"], "sx_fix": res["sx_fix"], "sy_fix": res["sy_fix"],
        })
        print(
            f"  POS {rp['source_id']} (nn={rp['nn_sep_as']:.3f}\", RUWE={rp['ruwe_max']:.2f}): "
            f"RMS={res['rms_full']*100:.2f}%, peak T={best_T:6.2f} at sep={best_sep:.2f}\", PA={best_pa:5.1f}°, c={best_c:+.4f}",
            flush=True,
        )

    # =========================================================================
    # 7C. CHROMATIC ASTROMETRY CALIBRATION (STRICTLY NON-TARGET CONTROLS!)
    # =========================================================================
    print("\n--- 7C. CHROMATIC ASTROMETRY CALIBRATION (WITH EXACT EARTH PARALLAX) ---", flush=True)
    astrom_cal = {}
    band_control_astrom = {}  # store per-star astrometric residuals for internal K-Y, K-Z & covariance audit

    for band in ("K06", "J09", "Y06", "Z06", "H06"):
        if not linearity_summary[band]["gate_pass"]:
            print(f"\n[{band} - Gaia DR4 G] SKIPPED primary astrometry (failed Linearity Gate: est_peak_raw={linearity_summary[band]['est_target_peak_raw']:.0f})", flush=True)
            astrom_cal[band] = {"gate_pass": False, "reason": "Failed non-target Linearity Gate"}
            continue

        finfo = rec["frames"][band]
        mjd_obs = float(finfo["mjd_obs"])
        ny_b, nx_b = finfo["shape"]
        wcs_b = build_wcs_from_hdr(finfo["headers"], (ny_b, nx_b))
        gain_b = float(finfo["headers"].get("GAIN") or 4.5)
        eb = get_body_barycentric("earth", Time(mjd_obs, format="mjd", scale="tcb"))
        earth_xyz = np.array([eb.x.to("au").value, eb.y.to("au").value, eb.z.to("au").value], dtype=float)

        dfb = band_fits[band].copy()
        dfb["is_linear"] = (dfb["peak_raw_est"] <= 38000.0) & (dfb["peak_snr"] >= 35.0)

        # For K06, use our frozen hybrid 4-sublattice fixed-jitter centroids;
        # for J09/Y06/Z06, build single-lattice spatial Moffat + R_emp on TRAIN and measure fixed-shape centroids!
        if band == "K06":
            k_cent_map = {r["source_id"]: (r["xc_fix"], r["yc_fix"], r["sx_fix"], r["sy_fix"]) for r in oos_records_k}
            for r in pos_psf_results:
                k_cent_map[r["source_id"]] = (r["xc_fix"], r["yc_fix"], r["sx_fix"], r["sy_fix"])
            reg_b = reg_k_frozen
            rmap_b = rmap_k_frozen
        else:
            tr_b = dfb[(dfb["role"] == "TRAIN") & (dfb["is_linear"])].copy().reset_index(drop=True)
            reg_b = fit_shape_regression(tr_b, "M1_linear_xy", nx_b, ny_b)
            tr_items_b = [
                {
                    "stamp": ctrl_npz[f"{band}_{rj['source_id']}"],
                    "xc": float(rj["xc"]), "yc": float(rj["yc"]),
                    "amp": float(rj["amp"]), "bg": float(rj["bg"]),
                    "peak_snr": float(rj["peak_snr"]), "is_4sub": False,
                    "pred_shape": predict_shape(reg_b, float(rj["x_full"]), float(rj["y_full"]), float(rj["bp_rp"])),
                }
                for _, rj in tr_b.iterrows()
            ]
            rmap_b = build_empirical_residual_map(tr_items_b, half_pix=8, oversamp=2, kern_sig=0.55, taper_in=6.0, taper_out=7.5)
            k_cent_map = {}
            for _, rj in dfb[dfb["role"].isin(["TRAIN", "AUDIT", "POSITIVE_CONTROL"])].iterrows():
                sid = str(rj["source_id"])
                sh = predict_shape(reg_b, float(rj["x_full"]), float(rj["y_full"]), float(rj["bp_rp"]))
                res1 = fit_hybrid_single_and_binary_1lat(
                    ctrl_npz[f"{band}_{sid}"], float(rj["x_wcs_stamp"]), float(rj["y_wcs_stamp"]),
                    sh, rmap_b, r_fit=8.0, gain=gain_b, sky_r=(10.0, 17.0),
                )
                k_cent_map[sid] = (res1["xc"], res1["yc"], res1["sx_phot"], res1["sy_phot"])

        # Compute raw ZPN-WCS minus parallax-propagated Gaia DR4 residuals (mas) for every control & positive!
        ast_rows = []
        for _, rj in dfb[dfb["role"].isin(["TRAIN", "AUDIT", "POSITIVE_CONTROL"])].iterrows():
            sid = str(rj["source_id"])
            if sid not in k_cent_map:
                continue
            xc, yc, sx, sy = k_cent_map[sid]
            xf = float(rj["x0_full"]) + xc
            yf = float(rj["y0_full"]) + yc
            ra_img, dec_img = wcs_b.all_pix2world(xf, yf, 0)
            ra_g, dec_g, da_plx, dd_plx = propagate_gaia_with_parallax(
                float(rj["ra_ref"]), float(rj["dec_ref"]),
                float(rj["pmra"]), float(rj["pmdec"]), float(rj["parallax"]),
                float(rj["mjd_ref"]), mjd_obs, earth_xyz_au=earth_xyz,
            )
            cosd = math.cos(math.radians(dec_g))
            dra_mas = (float(ra_img) - ra_g) * cosd * 3600000.0
            ddec_mas = (float(dec_img) - dec_g) * 3600000.0

            J_loc = local_wcs_jacobian(wcs_b, xf, yf)
            # Propagate pixel photon error + Gaia PM propagation error
            sig_img_ea = math.hypot(J_loc[0, 0] * sx, J_loc[0, 1] * sy) * 1000.0
            sig_img_no = math.hypot(J_loc[1, 0] * sx, J_loc[1, 1] * sy) * 1000.0
            dt_yr = abs(mjd_obs - float(rj["mjd_ref"])) / 365.25
            sig_g_ea = float(rj["e_pmra"]) * dt_yr if np.isfinite(rj["e_pmra"]) else 0.5
            sig_g_no = float(rj["e_pmdec"]) * dt_yr if np.isfinite(rj["e_pmdec"]) else 0.5
            s_ea = math.hypot(sig_img_ea, sig_g_ea)
            s_no = math.hypot(sig_img_no, sig_g_no)

            ast_rows.append({
                "source_id": sid, "role": str(rj["role"]), "is_linear": bool(rj["is_linear"]),
                "x_full": xf, "y_full": yf,
                "xn": 2.0 * (xf / nx_b) - 1.0, "yn": 2.0 * (yf / ny_b) - 1.0,
                "dra_raw_mas": dra_mas, "ddec_raw_mas": ddec_mas,
                "s_ea_mas": s_ea, "s_no_mas": s_no,
                "da_plx_mas": da_plx, "dd_plx_mas": dd_plx,
                "Kmag": float(rj["Kmag"]), "Jmag": float(rj["Jmag"]), "bp_rp": float(rj["bp_rp"]),
                "peak_snr": float(rj["peak_snr"]), "nn_sep_as": float(rj["nn_sep_as"]), "ruwe_max": float(rj["ruwe_max"]),
            })
        dfa = pd.DataFrame(ast_rows)
        clean_a = dfa[dfa["role"].isin(["TRAIN", "AUDIT"]) & dfa["is_linear"]].copy().reset_index(drop=True)
        tr_a = clean_a[clean_a["role"] == "TRAIN"].copy().reset_index(drop=True)
        au_a = clean_a[clean_a["role"] == "AUDIT"].copy().reset_index(drop=True)
        pos_a = dfa[dfa["role"] == "POSITIVE_CONTROL"].copy().reset_index(drop=True)

        # Evaluate P1_lin, P2_quad, P3_cub strictly on TRAIN LOO -> BLIND AUDIT -> ALL-CLEAN LOO!
        print(f"\n[{band} - Gaia DR4 G] (MJD={mjd_obs:.3f}, N_train={len(tr_a)}, N_audit={len(au_a)}, N_all={len(clean_a)}):", flush=True)
        plate_models = {}
        for deg, pname in ((1, "P1_lin"), (2, "P2_quad"), (3, "P3_cub")):
            X_tr = poly_design_matrix(tr_a["xn"].to_numpy(), tr_a["yn"].to_numpy(), deg)
            fit_tr = fit_wls_plate_loo(
                X_tr, tr_a["dra_raw_mas"].to_numpy(), tr_a["ddec_raw_mas"].to_numpy(),
                tr_a["s_ea_mas"].to_numpy(), tr_a["s_no_mas"].to_numpy(),
            )
            # Blind AUDIT evaluation using frozen TRAIN plate!
            X_au = poly_design_matrix(au_a["xn"].to_numpy(), au_a["yn"].to_numpy(), deg)
            r_au_ea = au_a["dra_raw_mas"].to_numpy() - X_au @ fit_tr["beta_ea"]
            r_au_no = au_a["ddec_raw_mas"].to_numpy() - X_au @ fit_tr["beta_no"]
            aud_rms = (float(np.sqrt(np.mean(r_au_ea ** 2))), float(np.sqrt(np.mean(r_au_no ** 2))))

            # All-clean strict LOO (N_train + N_audit)
            X_all = poly_design_matrix(clean_a["xn"].to_numpy(), clean_a["yn"].to_numpy(), deg)
            fit_all = fit_wls_plate_loo(
                X_all, clean_a["dra_raw_mas"].to_numpy(), clean_a["ddec_raw_mas"].to_numpy(),
                clean_a["s_ea_mas"].to_numpy(), clean_a["s_no_mas"].to_numpy(),
            )
            # Bootstrap 84th percentile conservative floor (500 resamples of all-clean LOO residuals)
            rng = np.random.default_rng(20061119 + deg)
            n_c = len(clean_a)
            b_ea, b_no = [], []
            for _ in range(500):
                ii = rng.integers(0, n_c, size=n_c)
                b_ea.append(math.sqrt(max(float(np.mean(fit_all["loo_ea"][ii] ** 2)) - float(np.mean(clean_a["s_ea_mas"].to_numpy()[ii] ** 2)), 0.25)))
                b_no.append(math.sqrt(max(float(np.mean(fit_all["loo_no"][ii] ** 2)) - float(np.mean(clean_a["s_no_mas"].to_numpy()[ii] ** 2)), 0.25)))
            boot84_ea = float(np.percentile(b_ea, 84))
            boot84_no = float(np.percentile(b_no, 84))

            # Shapiro-Wilk Gaussianity + Spearman systematic checks on all-clean LOO
            sw_ea = float(stats.shapiro(fit_all["loo_ea"]).pvalue)
            sw_no = float(stats.shapiro(fit_all["loo_no"]).pvalue)
            sp_bprp_ea = float(stats.spearmanr(clean_a["bp_rp"].fillna(1.2), fit_all["loo_ea"]).pvalue)
            sp_bprp_no = float(stats.spearmanr(clean_a["bp_rp"].fillna(1.2), fit_all["loo_no"]).pvalue)

            # Max Mahalanobis on clean LOO controls
            cov_loo = np.array([
                [fit_all["rms_loo_ea"] ** 2, fit_all["rho"] * fit_all["rms_loo_ea"] * fit_all["rms_loo_no"]],
                [fit_all["rho"] * fit_all["rms_loo_ea"] * fit_all["rms_loo_no"], fit_all["rms_loo_no"] ** 2],
            ])
            inv_cov = np.linalg.inv(cov_loo)
            d2_loo = np.einsum("ij,jk,ik->i", np.column_stack([fit_all["loo_ea"], fit_all["loo_no"]]), inv_cov, np.column_stack([fit_all["loo_ea"], fit_all["loo_no"]]))

            print(
                f"  {pname:<8s} (dof={fit_all['dof']:2d}): TRAIN-LOO=({fit_tr['rms_loo_ea']:.2f},{fit_tr['rms_loo_no']:.2f}) | "
                f"BLIND-AUD=({aud_rms[0]:.2f},{aud_rms[1]:.2f}) | ALL-LOO=({fit_all['rms_loo_ea']:.2f},{fit_all['rms_loo_no']:.2f}) mas "
                f"(floor=({fit_all['floor_ea']:.2f},{fit_all['floor_no']:.2f}), boot84=({boot84_ea:.2f},{boot84_no:.2f}), "
                f"rho={fit_all['rho']:+.2f}, max_d={math.sqrt(float(np.max(d2_loo))):.2f}s, SW_p=({sw_ea:.2f},{sw_no:.2f}), bprp_p=({sp_bprp_ea:.2f},{sp_bprp_no:.2f}))",
                flush=True,
            )

            plate_models[pname] = {
                "degree": deg, "dof": fit_all["dof"],
                "beta_ea": fit_all["beta_ea"].tolist(), "beta_no": fit_all["beta_no"].tolist(),
                "cov_beta_ea": fit_all["cov_beta_ea"].tolist(), "cov_beta_no": fit_all["cov_beta_no"].tolist(),
                "beta_ea_train": fit_tr["beta_ea"].tolist(), "beta_no_train": fit_tr["beta_no"].tolist(),
                "train_loo_rms": [round(fit_tr["rms_loo_ea"], 3), round(fit_tr["rms_loo_no"], 3)],
                "blind_audit_rms": [round(aud_rms[0], 3), round(aud_rms[1], 3)],
                "all_loo_rms": [round(fit_all["rms_loo_ea"], 3), round(fit_all["rms_loo_no"], 3)],
                "all_loo_mad": [round(fit_all["mad_loo_ea"], 3), round(fit_all["mad_loo_no"], 3)],
                "floor": [round(fit_all["floor_ea"], 3), round(fit_all["floor_no"], 3)],
                "boot84_floor": [round(boot84_ea, 3), round(boot84_no, 3)],
                "rho": round(fit_all["rho"], 4),
                "max_loo_mahal": round(math.sqrt(float(np.max(d2_loo))), 3),
                "shapiro_p": [round(sw_ea, 4), round(sw_no, 4)],
                "spearman_bprp_p": [round(sp_bprp_ea, 4), round(sp_bprp_no, 4)],
                "loo_ea_list": fit_all["loo_ea"].tolist(),
                "loo_no_list": fit_all["loo_no"].tolist(),
            }

        # Select primary plate strictly from TRAIN-LOO quadrature RMS
        best_p = min(plate_models.keys(), key=lambda pn: math.hypot(*plate_models[pn]["train_loo_rms"]))
        print(f"  ==> Selected {band} primary plate (strict TRAIN-LOO): {best_p}", flush=True)

        # Evaluate POSITIVE CONTROLS blindly on selected plate!
        bm = plate_models[best_p]
        X_pos = poly_design_matrix(pos_a["xn"].to_numpy(), pos_a["yn"].to_numpy(), bm["degree"])
        pos_ea = pos_a["dra_raw_mas"].to_numpy() - X_pos @ np.array(bm["beta_ea"])
        pos_no = pos_a["ddec_raw_mas"].to_numpy() - X_pos @ np.array(bm["beta_no"])
        pos_ast_res = []
        for pi in range(len(pos_a)):
            amp = math.hypot(pos_ea[pi], pos_no[pi])
            pa_obs = math.degrees(math.atan2(pos_ea[pi], pos_no[pi])) % 360.0
            sig_eff = math.hypot(bm["all_loo_rms"][0], bm["all_loo_rms"][1]) / math.sqrt(2.0)
            snr_p = amp / max(sig_eff, 1.0)
            pos_ast_res.append({
                "source_id": str(pos_a.iloc[pi]["source_id"]),
                "nn_sep_as": float(pos_a.iloc[pi]["nn_sep_as"]),
                "ruwe_max": float(pos_a.iloc[pi]["ruwe_max"]),
                "dra_mas": round(float(pos_ea[pi]), 2), "ddec_mas": round(float(pos_no[pi]), 2),
                "amp_mas": round(amp, 2), "pa_deg": round(pa_obs, 1), "snr": round(snr_p, 2),
            })
            if band == "K06":
                print(
                    f"    POS {pos_a.iloc[pi]['source_id']} (nn={pos_a.iloc[pi]['nn_sep_as']:.3f}\", RUWE={pos_a.iloc[pi]['ruwe_max']:.2f}): "
                    f"({pos_ea[pi]:+6.1f}, {pos_no[pi]:+6.1f}) mas | amp={amp:5.1f} mas ({snr_p:4.1f}s) PA={pa_obs:5.1f}°",
                    flush=True,
                )

        # Save per-band clean LOO table
        clean_a["loo_ea_primary"] = plate_models[best_p]["loo_ea_list"]
        clean_a["loo_no_primary"] = plate_models[best_p]["loo_no_list"]
        clean_a.to_csv(os.path.join(RES_DIR, f"controls_astrom_loo_{band}.csv"), index=False)
        band_control_astrom[band] = clean_a

        astrom_cal[band] = {
            "gate_pass": True,
            "mjd_obs": mjd_obs,
            "n_train": len(tr_a), "n_audit": len(au_a), "n_all": len(clean_a),
            "primary_plate": best_p,
            "plates": {k: {kk: vv for kk, vv in v.items() if kk not in ("loo_ea_list", "loo_no_list")} for k, v in plate_models.items()},
            "positive_controls": pos_ast_res,
            "psf_reg": reg_b,
        }

    # Same-2006-epoch internal chromatic astrometry (K06 - Y06 and K06 - Z06) on clean controls
    internal_cal = {}
    for b2 in ("Y06", "Z06"):
        if "K06" in band_control_astrom and b2 in band_control_astrom:
            m_df = pd.merge(
                band_control_astrom["K06"][["source_id", "role", "xn", "yn", "dra_raw_mas", "ddec_raw_mas", "s_ea_mas", "s_no_mas", "bp_rp"]],
                band_control_astrom[b2][["source_id", "dra_raw_mas", "ddec_raw_mas", "s_ea_mas", "s_no_mas"]],
                on="source_id", suffixes=("_k", "_b2"),
            )
            diff_ea = m_df["dra_raw_mas_k"].to_numpy() - m_df["dra_raw_mas_b2"].to_numpy()
            diff_no = m_df["ddec_raw_mas_k"].to_numpy() - m_df["ddec_raw_mas_b2"].to_numpy()
            s_d_ea = np.hypot(m_df["s_ea_mas_k"].to_numpy(), m_df["s_ea_mas_b2"].to_numpy())
            s_d_no = np.hypot(m_df["s_no_mas_k"].to_numpy(), m_df["s_no_mas_b2"].to_numpy())
            X_d = poly_design_matrix(m_df["xn"].to_numpy(), m_df["yn"].to_numpy(), 2)
            fit_d = fit_wls_plate_loo(X_d, diff_ea, diff_no, s_d_ea, s_d_no)
            print(
                f"\n[Internal Same-2006-Epoch K06 - {b2}] (N={len(m_df)}, P2_quad): "
                f"LOO RMS=({fit_d['rms_loo_ea']:.2f}, {fit_d['rms_loo_no']:.2f}) mas, floor=({fit_d['floor_ea']:.2f}, {fit_d['floor_no']:.2f}) mas",
                flush=True,
            )
            internal_cal[f"K06_minus_{b2}"] = {
                "n": len(m_df), "degree": 2, "dof": fit_d["dof"],
                "beta_ea": fit_d["beta_ea"].tolist(), "beta_no": fit_d["beta_no"].tolist(),
                "cov_beta_ea": fit_d["cov_beta_ea"].tolist(), "cov_beta_no": fit_d["cov_beta_no"].tolist(),
                "all_loo_rms": [round(fit_d["rms_loo_ea"], 3), round(fit_d["rms_loo_no"], 3)],
                "floor": [round(fit_d["floor_ea"], 3), round(fit_d["floor_no"], 3)],
                "rho": round(fit_d["rho"], 4),
            }

    # =========================================================================
    # 7D. SAME-FRAME CONTROL COVARIANCE AUDIT (K06 PSF vs K06 ASTROMETRY)
    # =========================================================================
    print("\n--- 7D. K06 SAME-FRAME CONTROL COVARIANCE (PSF T_cal vs ASTROM z_par) ---", flush=True)
    # Match order of df_oos_k to band_control_astrom["K06"]
    k_ast_map = {
        str(r["source_id"]): (float(r["loo_ea_primary"]), float(r["loo_no_primary"]))
        for _, r in band_control_astrom["K06"].iterrows()
    }
    rms_ea_k, rms_no_k = astrom_cal["K06"]["plates"][astrom_cal["K06"]["primary_plate"]]["all_loo_rms"]
    cov_audit = []
    for si, sep in enumerate(SEPS_AS):
        t_vals = []
        z_vals = []
        for idx_s, s_rec in enumerate(oos_records_k):
            ea, no = k_ast_map[s_rec["source_id"]]
            for pi, pa in enumerate(PAS_DEG):
                rad = math.radians(pa)
                z_par = (ea * math.sin(rad) / rms_ea_k + no * math.cos(rad) / rms_no_k)
                t_vals.append(float(T_all[idx_s, si, pi]))
                z_vals.append(z_par)
        r_par, p_par = stats.pearsonr(t_vals, z_vals)
        cov_audit.append({"sep_as": sep, "r_parallel": round(float(r_par), 4), "p_val": round(float(p_par), 4)})
    max_r = max(abs(x["r_parallel"]) for x in cov_audit)
    print(f"Max |r_parallel| across all 13 separations (N={len(oos_records_k)} OOS controls): {max_r:.4f}", flush=True)

    # =========================================================================
    # 7E. SAVE CALIBRATED ARTIFACTS & WRITE PRE-UNBLIND CALIBRATION LOCK!
    # =========================================================================
    cal_npz_path = os.path.join(RES_DIR, "calibrated_nontarget_models.npz")
    np.savez_compressed(
        cal_npz_path,
        seps_as=np.array(SEPS_AS),
        pas_deg=np.array(PAS_DEG),
        dx_jit_med=dx_jit_med,
        dy_jit_med=dy_jit_med,
        ar_jit_med=ar_jit_med,
        rmap_k=rmap_k_frozen["rmap"],
        sig_sys_pa=sig_sys_pa,
        sig_sys_iso=sig_sys_iso,
        tau_cons=tau_cons,
        tau_3sig=tau_3sig,
        c_hat_audit=c_hat_audit,
        s_phot_audit=s_phot_audit,
        c_hat_train=c_hat_train,
        s_phot_train=s_phot_train,
        T_all=T_all,
    )

    cal_summary_path = os.path.join(RES_DIR, "control_calibration_summary.json")
    cal_summary = {
        "mode": "STRICTLY_NONTARGET_CALIBRATION_PRE_UNBLIND",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "protocol_sha256": lock["protocol_sha256"],
        "target_pixels_opened": False,
        "linearity_gate": linearity_summary,
        "k06_psf_calibration": {
            "n_train_linear": len(tr_k),
            "n_audit_linear": len(au_k),
            "n_pos_control": len(pos_k),
            "train_loo_model_selection": model_loo_scores,
            "selected_model": best_k_model,
            "frozen_reg": reg_k_frozen,
            "dx_jit_med_pix": dx_jit_med.tolist(),
            "dy_jit_med_pix": dy_jit_med.tolist(),
            "ar_jit_med": ar_jit_med.tolist(),
            "blind_audit_median_rms_full": round(aud_med_full, 5),
            "blind_audit_median_rms_core": round(aud_med_core, 5),
            "seps_as": SEPS_AS,
            "sig_sys_iso": [round(float(x), 5) for x in sig_sys_iso],
            "tau_3sig": [round(float(x), 3) for x in tau_3sig],
            "tau_cons": [round(float(x), 3) for x in tau_cons],
            "positive_controls": pos_psf_results,
        },
        "chromatic_astrometry_calibration": astrom_cal,
        "internal_same_epoch_calibration": internal_cal,
        "same_frame_control_covariance": cov_audit,
    }
    sha_cal_json = save_json(cal_summary_path, cal_summary)
    sha_cal_npz = sha256_file(cal_npz_path)

    cal_lock = {
        "lock_stage": "STAGE_2_PRE_TARGET_UNBLIND_CALIBRATION_LOCK",
        "locked_utc": datetime.now(timezone.utc).isoformat(),
        "target_pixels_opened_prior_to_lock": 0,
        "protocol_sha256": lock["protocol_sha256"],
        "calibration_summary_path": "wfcam06/results/control_calibration_summary.json",
        "calibration_summary_sha256": sha_cal_json,
        "calibration_models_npz_path": "wfcam06/results/calibrated_nontarget_models.npz",
        "calibration_models_npz_sha256": sha_cal_npz,
    }
    cal_lock_path = os.path.join(BASE_DIR, "calibration.lock.json")
    save_json(cal_lock_path, cal_lock)
    print(f"\n=== STAGE 2 CALIBRATION LOCK LOGGED: {cal_lock_path} ===", flush=True)
    print(json.dumps(cal_lock, indent=2), flush=True)


if __name__ == "__main__":
    main()
