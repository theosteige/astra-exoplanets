#!/usr/bin/env python3
"""Stage D: Sub-Pixel Empirical Injection-Recovery, Gaia DR4 Fitted Position Absorption,
and PA-Dependent Response / Exclusion Export for EPIC 211904757.

Uses independent real same-exposure star PSFs (EPIC_211905604 primary; EPIC_211904735 red M-dwarf
cross-check) injected with + and - signs across 12 seps x 12 PAs x 8 dK = 2,304 full C3_hyb4_fixjit
refits, plus exact 47-transit Gaia DR4 fitted-position absorption under 3 tracking regimes
(primary-tracking, unresolved photocenter, and anisotropic AL/AC scan-angle window transition).
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ncx2

sys.path.insert(0, str(Path(__file__).resolve().parent))
from irpos_core import (
    IRPOS_ROOT,
    TARGET_CUTOUT_ORIGIN,
    TARGET_CUTOUT_PARITY,
    eval_hybrid_val_and_grad,
    fit_4sub_hybrid_fixed_jit,
    fit_4sub_hybrid_with_cov,
    fit_single_naive_moffat,
    fit_star_moffat_4sub,
    hotelling_t2_crit,
    load_cam3_context,
    local_jacobian_arcsec_per_pix,
    match_star_to_gaia,
    moffat_val_and_grad,
    predict_hybrid_psf_at,
    prep_substamp_from_full,
    train_hybrid_psf_model,
    verify_irpos_lock,
    GAIN_EFF,
    PAR_MASKS_FIT,
    UU,
    VV,
    FIT_MASK,
)
sys.path.insert(0, str(Path("wfcam211/scripts").resolve()))
import wfcam_psf_core as wfcore
PAR_MASKS_ALL = wfcore.PAR_MASKS_ALL
FULL_MASK = wfcore.FULL_MASK

RES_DIR = IRPOS_ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

SEPS_AS = [0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 1.00, 1.20, 1.40]
PAS_DEG = [float(p) for p in range(0, 360, 30)]
DK_GRID = [2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5]
DG_GRID = [3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 99.0]  # 99.0 = dark/negligible G flux


def build_single_star_emp_psf(star_id: str, stamps: dict, pp_ref: dict) -> dict:
    """Build an independent continuous empirical PSF (Moffat + 2x-oversampled residual) from one real star."""
    sub, _, sky_rms = prep_substamp_from_full(stamps[star_id])
    mf = fit_star_moffat_4sub(sub, sky_rms)
    ell = float(np.clip(math.hypot(mf["e1"], mf["e2"]), 0.0, 0.4))
    th = 0.5 * math.atan2(mf["e2"], mf["e1"])
    ab = mf["fwhm"] / (2.0 * math.sqrt(2.0 ** (1.0 / mf["beta"]) - 1.0))
    ax = ab / math.sqrt(1.0 - ell)
    ay = ab * math.sqrt(1.0 - ell)

    num = np.zeros_like(wfcore.GGX)
    den = np.zeros_like(wfcore.GGX)
    sig_k = 0.65
    for k, pm in enumerate(PAR_MASKS_FIT):
        Ak, xk, yk = mf["sub_fits"][k]
        mv, _, _ = moffat_val_and_grad(UU[pm], VV[pm], xk, yk, ax, ay, th, mf["beta"])
        rn = (sub[pm] - (mf["b"] + Ak * mv)) / Ak
        ux = UU[pm] - xk
        uy = VV[pm] - yk
        for xi, yi, vi in zip(ux, uy, rn):
            if abs(xi) > 14.5 or abs(yi) > 14.5:
                continue
            ixc = int(round((xi + 15.0) * 2.0))
            iyc = int(round((yi + 15.0) * 2.0))
            x1, x2 = max(0, ixc - 3), min(61, ixc + 4)
            y1, y2 = max(0, iyc - 3), min(61, iyc + 4)
            kw = np.exp(-0.5 * ((wfcore.GGX[y1:y2, x1:x2] - xi) ** 2 + (wfcore.GGY[y1:y2, x1:x2] - yi) ** 2) / (sig_k ** 2))
            num[y1:y2, x1:x2] += kw * vi
            den[y1:y2, x1:x2] += kw
    remp = np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0.0)
    remp *= np.clip((14.5 - wfcore.GRR) / 2.5, 0.0, 1.0)
    remp_dv, remp_du = np.gradient(remp, 0.5)
    p_s = {"ax": ax, "ay": ay, "th": th, "beta": mf["beta"], "remp": remp, "remp_du": remp_du, "remp_dv": remp_dv}
    v_s, _, _ = eval_hybrid_val_and_grad(UU, VV, 0.0, 0.0, p_s)
    v_r, _, _ = eval_hybrid_val_and_grad(UU, VV, 0.0, 0.0, pp_ref)
    p_s["flux_scale_to_ref"] = float(np.sum(v_r[FULL_MASK]) / np.sum(v_s[FULL_MASK]))
    return p_s


def inject_companion_4sub(base_sub: np.ndarray, state13_base: np.ndarray, inj_psf: dict, off_x: float, off_y: float, c_signed: float, rng=None) -> np.ndarray:
    out = base_sub.copy()
    fscale = inj_psf["flux_scale_to_ref"]
    for k, pm in enumerate(PAR_MASKS_ALL):
        xk, yk, Ak = float(state13_base[3 * k]), float(state13_base[3 * k + 1]), float(state13_base[3 * k + 2])
        pv, _, _ = eval_hybrid_val_and_grad(UU[pm], VV[pm], xk + off_x, yk + off_y, inj_psf)
        add_adu = c_signed * Ak * fscale * pv
        if rng is not None and c_signed > 0:
            add_adu = add_adu + rng.normal(0.0, np.sqrt(np.maximum(add_adu, 0.0) / GAIN_EFF))
        out[pm] += add_adu
    return out


def build_gaia_absorption_operator(dt_ukirt_yr: float, pf_ra_ukirt: float, pf_dec_ukirt: float):
    """Build exact 2x47 projection matrix A_{K|G} from Gaia DR4's 47 real AGIS transits of EPIC 211904757
    to the Gaia 6p predicted position at UKIRT epoch 2016.057370 TCB.
    """
    tr = pd.read_csv("astrom211/results/target_transits.csv")
    t_yr = tr["t_yr"].to_numpy(dtype=float)
    spsi = tr["sin_psi"].to_numpy(dtype=float)
    cpsi = tr["cos_psi"].to_numpy(dtype=float)
    pf_al = tr["pf_al"].to_numpy(dtype=float)
    cf_al = tr["cf_al"].to_numpy(dtype=float)
    sig_al = tr["err_cal_mas"].to_numpy(dtype=float)
    psi_rad = np.arctan2(spsi, cpsi)  # AL scan angle East of North

    # 6-parameter Gaia AL design matrix: [ra*, dec, plx, pmra, pmdec, pseudocolour]
    Xg = np.column_stack([spsi, cpsi, pf_al, t_yr * spsi, t_yr * cpsi, cf_al])
    Wg = np.diag(1.0 / (sig_al ** 2))
    cov_beta_g = np.linalg.inv(Xg.T @ Wg @ Xg)
    # 2x6 prediction matrix at UKIRT epoch (note pseudocolour does not shift ICRS sky position)
    Xk = np.array([
        [1.0, 0.0, pf_ra_ukirt, dt_ukirt_yr, 0.0, 0.0],
        [0.0, 1.0, pf_dec_ukirt, 0.0, dt_ukirt_yr, 0.0],
    ], dtype=float)
    A_kg = Xk @ cov_beta_g @ Xg.T @ Wg  # shape (2, 47)
    return {
        "n_transits": len(tr),
        "t_yr": t_yr,
        "psi_rad": psi_rad,
        "psi_deg": np.degrees(psi_rad) % 360.0,
        "spsi": spsi,
        "cpsi": cpsi,
        "sig_al": sig_al,
        "Xg": Xg,
        "Wg": Wg,
        "A_kg": A_kg,
    }


def gaia_absorbed_offset_mas(
    gaia_op: dict,
    sep_as: float,
    pa_deg: float,
    dg_mag: float,
    regime: str,
    sig_al_pull_as: float = 0.14,
    sig_ac_win_as: float = 0.35,
) -> tuple[np.ndarray, float]:
    """Compute exact 2D Gaia DR4 fitted-position absorption vector (m_xi, m_eta) in mas at UKIRT epoch,
    plus induced Gaia AL residual RMS (mas) as a diagnostic cross-check (not double-counted!).
    """
    if dg_mag >= 50.0 or regime == "G_primary":
        return np.zeros(2, dtype=float), 0.0

    f_g = 10.0 ** (-0.4 * dg_mag)
    th = math.radians(pa_deg)
    rho_mas = sep_as * 1000.0
    d_al_as = sep_as * np.cos(th - gaia_op["psi_rad"])
    d_ac_as = sep_as * np.sin(th - gaia_op["psi_rad"])

    if regime == "G_unres_phot":
        m_al = (f_g / (1.0 + f_g)) * (d_al_as * 1000.0)
    elif regime == "G_al_ac_window":
        # Anisotropic Gaia AF window response: AL LSF pull peaks at ~0.14", AC window Gaussian half-width ~0.35" (FWHM ~0.82", full ~0.70")
        w_ac = np.exp(-0.5 * (d_ac_as / sig_ac_win_as) ** 2)
        g_al = np.exp(-0.5 * (d_al_as / sig_al_pull_as) ** 2)
        m_al = (f_g * w_ac * g_al / (1.0 + f_g * w_ac * g_al)) * (d_al_as * 1000.0)
    else:
        raise ValueError(f"Unknown Gaia regime: {regime}")

    m_abs_2d = gaia_op["A_kg"] @ m_al
    # Also compute orthogonal AL residual RMS after 6p fit (diagnostic only!)
    beta_abs = np.linalg.solve(gaia_op["Xg"].T @ gaia_op["Wg"] @ gaia_op["Xg"], gaia_op["Xg"].T @ gaia_op["Wg"] @ m_al)
    r_perp = m_al - gaia_op["Xg"] @ beta_abs
    rms_perp = float(np.sqrt(np.mean(r_perp ** 2)))
    return m_abs_2d, rms_perp


def main():
    lock = verify_irpos_lock()
    print(f"Verified protocol lock: {lock['protocol_sha256'][:16]}...")
    ctx = load_cam3_context()
    irpos_sum = json.loads((RES_DIR / "target_irpos_summary.json").read_text())

    # Reconstruct 22-star Hybrid v1.1 PSF model & global jitter
    clean_df = ctx["split_df"].copy().reset_index(drop=True)
    items22 = []
    for _, r in clean_df.iterrows():
        sid = str(r["star_id"])
        g = match_star_to_gaia(r, ctx["gaia"])
        sub, _, sky_rms = prep_substamp_from_full(ctx["stamps"][sid])
        mof4 = fit_star_moffat_4sub(sub, sky_rms)
        items22.append({
            "star_id": sid, "sub": sub, "sky_rms": sky_rms, "moffat": mof4,
            "x_full": float(g["x_wcs"]), "y_full": float(g["y_wcs"]),
            "peak_snr": float(r["peak_snr"]), "bp_rp": float(r["bp_rp"]),
        })
    psf_model_22 = train_hybrid_psf_model(items22, use_spatial=True, use_color=False)
    gj22 = {
        tuple(int(x) for x in k.split("_")): (float(v[0]), float(v[1]))
        for k, v in irpos_sum["global_jit_all22_pix"].items()
    }

    # Target setup
    t_row = ctx["stars_all"][ctx["stars_all"]["star_id"] == "EPIC_211904757"].iloc[0]
    g_t = match_star_to_gaia(t_row, ctx["gaia"])
    t_sub, t_sky, t_sky_rms = prep_substamp_from_full(ctx["stamps"]["EPIC_211904757"])
    px_t = int(round(float(t_row["cx_cutout"]) - (float(t_row["cx_stamp"]) - 60.0)))
    py_t = int(round(float(t_row["cy_cutout"]) - (float(t_row["cy_stamp"]) - 60.0)))
    pp_t = predict_hybrid_psf_at(psf_model_22, float(g_t["x_wcs"]), float(g_t["y_wcs"]), float(t_row["bp_rp"]))
    J_mas = local_jacobian_arcsec_per_pix(ctx["w_cam3"], float(g_t["x_wcs"]), float(g_t["y_wcs"])) * 1000.0
    J_as = J_mas / 1000.0
    J_as_inv = np.linalg.inv(J_as)

    # Baseline target fit (both 4-sub free for injection anchor & C3_hyb4_fixjit baseline)
    sf_t, _, _ = fit_4sub_hybrid_with_cov(t_sub, t_sky_rms, pp_t)
    xc0_t, yc0_t, _, _ = fit_4sub_hybrid_fixed_jit(
        t_sub, t_sky_rms, pp_t, px_t, py_t, TARGET_CUTOUT_PARITY[0], TARGET_CUTOUT_PARITY[1], gj22
    )

    # Build independent real empirical injection PSFs (EPIC_211905604 primary; EPIC_211904735 red M-dwarf check)
    inj_psf_5604 = build_single_star_emp_psf("EPIC_211905604", ctx["stamps"], pp_t)
    inj_psf_4735 = build_single_star_emp_psf("EPIC_211904735", ctx["stamps"], pp_t)
    print(f"Built real empirical injection PSFs: EPIC_211905604 (fscale={inj_psf_5604['flux_scale_to_ref']:.4f}), "
          f"EPIC_211904735 red M-dwarf (fscale={inj_psf_4735['flux_scale_to_ref']:.4f})")

    # 1. SUB-PIXEL PHASE CENTROID BIAS AUDIT ON THE 2x2 MICROSTEP GRID (5x5 phases in [0, 2)^2)
    print("\n=== 1. SUB-PIXEL PHASE CENTROID BIAS AUDIT (5x5 phases across 2x2 microstep cell) ===")
    phases = np.linspace(0.0, 1.6, 5)
    bias_c3_x, bias_c3_y, bias_nm_x, bias_nm_y = [], [], [], []
    A_ref = float(sf_t["A_mean"])
    for du in phases:
        for dv in phases:
            syn = np.zeros_like(t_sub)
            for k, (oy, ox) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
                pm = PAR_MASKS_ALL[k]
                fp = ((px_t + ox + TARGET_CUTOUT_PARITY[0]) % 2, (py_t + oy + TARGET_CUTOUT_PARITY[1]) % 2)
                dxk, dyk = gj22[fp]
                # Synthesize using INDEPENDENT EPIC_211905604 PSF (anti-inverse-crime!)
                pv, _, _ = eval_hybrid_val_and_grad(UU[pm], VV[pm], du + dxk, dv + dyk, inj_psf_5604)
                syn[pm] = A_ref * pv
            xc_s, yc_s, _, _ = fit_4sub_hybrid_fixed_jit(
                syn, t_sky_rms, pp_t, px_t, py_t, TARGET_CUTOUT_PARITY[0], TARGET_CUTOUT_PARITY[1], gj22, init_xy=(du, dv)
            )
            xm_s, ym_s, _ = fit_single_naive_moffat(syn, t_sky_rms)
            d_c3 = J_mas @ np.array([xc_s - du, yc_s - dv])
            d_nm = J_mas @ np.array([xm_s - du, ym_s - dv])
            bias_c3_x.append(d_c3[0]); bias_c3_y.append(d_c3[1])
            bias_nm_x.append(d_nm[0]); bias_nm_y.append(d_nm[1])
    subpix_audit = {
        "c3_hyb4_fixjit_mean_mas": [float(np.mean(bias_c3_x)), float(np.mean(bias_c3_y))],
        "c3_hyb4_fixjit_rms_about_mean_mas": [float(np.std(bias_c3_x)), float(np.std(bias_c3_y))],
        "c3_hyb4_fixjit_ptp_mas": [float(np.ptp(bias_c3_x)), float(np.ptp(bias_c3_y))],
        "naive_mof_mean_mas": [float(np.mean(bias_nm_x)), float(np.mean(bias_nm_y))],
        "naive_mof_rms_about_mean_mas": [float(np.std(bias_nm_x)), float(np.std(bias_nm_y))],
        "naive_mof_ptp_mas": [float(np.ptp(bias_nm_x)), float(np.ptp(bias_nm_y))],
    }
    print(f"  C3_hyb4_fixjit sub-pixel phase RMS: ({subpix_audit['c3_hyb4_fixjit_rms_about_mean_mas'][0]:.3f}, "
          f"{subpix_audit['c3_hyb4_fixjit_rms_about_mean_mas'][1]:.3f}) mas, PTP: "
          f"({subpix_audit['c3_hyb4_fixjit_ptp_mas'][0]:.3f}, {subpix_audit['c3_hyb4_fixjit_ptp_mas'][1]:.3f}) mas")
    print(f"  Naive Moffat   sub-pixel phase RMS: ({subpix_audit['naive_mof_rms_about_mean_mas'][0]:.3f}, "
          f"{subpix_audit['naive_mof_rms_about_mean_mas'][1]:.3f}) mas, PTP: "
          f"({subpix_audit['naive_mof_ptp_mas'][0]:.3f}, {subpix_audit['naive_mof_ptp_mas'][1]:.3f}) mas")

    # 2. FULL + AND - EMPIRICAL COMPANION INJECTION-RECOVERY ON EPIC 211904757 (12 seps x 12 PAs x 8 dK x +/-)
    print(f"\n=== 2. RUNNING FULL +/- EMPIRICAL INJECTION-RECOVERY ({len(SEPS_AS)}x{len(PAS_DEG)}x{len(DK_GRID)}x2 = {len(SEPS_AS)*len(PAS_DEG)*len(DK_GRID)*2} refits) ===")
    rng = np.random.default_rng(20260122)
    inj_rows = []
    for sep in SEPS_AS:
        for pa in PAS_DEG:
            th = math.radians(pa)
            u_pa = np.array([math.sin(th), math.cos(th)])     # unit vector along companion PA (+xi, +eta)
            u_perp = np.array([math.cos(th), -math.sin(th)])   # unit vector perpendicular
            d_sky = sep * u_pa
            off_x, off_y = [float(v) for v in (J_as_inv @ d_sky)]
            for dk in DK_GRID:
                fk = 10.0 ** (-0.4 * dk)
                phot_ideal_mas = (fk / (1.0 + fk)) * (sep * 1000.0)
                # + injection (physical companion + shot noise)
                sub_p = inject_companion_4sub(t_sub, sf_t["state"], inj_psf_5604, off_x, off_y, +fk, rng=rng)
                xcp, ycp, _, _ = fit_4sub_hybrid_fixed_jit(
                    sub_p, t_sky_rms, pp_t, px_t, py_t, TARGET_CUTOUT_PARITY[0], TARGET_CUTOUT_PARITY[1], gj22, init_xy=(xc0_t, yc0_t)
                )
                d_plus = J_mas @ np.array([xcp - xc0_t, ycp - yc0_t])
                # - injection (sign-flipped control for bias/symmetry!)
                sub_m = inject_companion_4sub(t_sub, sf_t["state"], inj_psf_5604, off_x, off_y, -fk, rng=None)
                xcm, ycm, _, _ = fit_4sub_hybrid_fixed_jit(
                    sub_m, t_sky_rms, pp_t, px_t, py_t, TARGET_CUTOUT_PARITY[0], TARGET_CUTOUT_PARITY[1], gj22, init_xy=(xc0_t, yc0_t)
                )
                d_minus = -(J_mas @ np.array([xcm - xc0_t, ycm - yc0_t]))

                # Use physical + injection as primary response, report +/- asymmetry verbatim!
                mu_par_p = float(d_plus @ u_pa)
                mu_perp_p = float(d_plus @ u_perp)
                mu_par_m = float(d_minus @ u_pa)
                asym_mas = float(np.linalg.norm(d_plus - d_minus))
                eff_p = mu_par_p / phot_ideal_mas if phot_ideal_mas > 0 else 0.0
                eff_m = mu_par_m / phot_ideal_mas if phot_ideal_mas > 0 else 0.0

                inj_rows.append({
                    "sep_as": sep,
                    "proj_au": sep * 79.426,
                    "pa_deg": pa,
                    "dK_mag": dk,
                    "fK": fk,
                    "phot_ideal_mas": phot_ideal_mas,
                    "mu_K_xi_plus_mas": float(d_plus[0]),
                    "mu_K_eta_plus_mas": float(d_plus[1]),
                    "mu_K_par_plus_mas": mu_par_p,
                    "mu_K_perp_plus_mas": mu_perp_p,
                    "mu_K_par_minus_mas": mu_par_m,
                    "pm_asym_mas": asym_mas,
                    "pull_eff_plus": eff_p,
                    "pull_eff_minus": eff_m,
                })

    inj_df = pd.DataFrame(inj_rows)
    inj_df.to_csv(RES_DIR / "ukirt_k_centroid_response_grid.csv", index=False)

    # Print summary of K-band centroid pull efficiency & amplitude vs separation at dK=3.0, 3.5, 4.0, 5.0
    print("\n=== EMPIRICAL K-BAND CENTROID PULL RESPONSE SUMMARY (EPIC 211904757, PA-averaged +/- min-max) ===")
    print(f"{'Sep\"':>5s} {'eff(3.0)':>9s} {'eff(4.0)':>9s} {'dK=2.5':>9s} {'dK=3.0':>9s} {'dK=3.5':>9s} {'dK=4.0':>9s} {'dK=4.5':>9s} {'dK=5.0':>9s} {'PA_aniso':>8s} {'pm_asym':>8s}")
    for sep in SEPS_AS:
        sub_s = inj_df[inj_df["sep_as"] == sep]
        vals = {}
        for dk in [2.5, 3.0, 3.5, 4.0, 4.5, 5.0]:
            vals[dk] = sub_s[sub_s["dK_mag"] == dk]["mu_K_par_plus_mas"].mean()
        e30 = sub_s[sub_s["dK_mag"] == 3.0]["pull_eff_plus"].mean()
        e40 = sub_s[sub_s["dK_mag"] == 4.0]["pull_eff_plus"].mean()
        s35 = sub_s[sub_s["dK_mag"] == 3.5]["mu_K_par_plus_mas"]
        pa_an = float(s35.max() / max(s35.min(), 0.01))
        asym35 = float(sub_s[sub_s["dK_mag"] == 3.5]["pm_asym_mas"].mean())
        print(f"{sep:5.2f} {e30:9.3f} {e40:9.3f} {vals[2.5]:8.2f}m {vals[3.0]:8.2f}m {vals[3.5]:8.2f}m {vals[4.0]:8.2f}m {vals[4.5]:8.2f}m {vals[5.0]:8.2f}m {pa_an:7.2f}x {asym35:7.3f}m")

    # 2b. Cross-check injection response with red M-dwarf PSF (EPIC_211904735) & on 3 Held-Out Audit controls!
    red_psf_ratios = []
    for sep in [0.25, 0.40, 0.60, 0.80, 1.00]:
        for pa in [0.0, 90.0, 180.0, 270.0]:
            th = math.radians(pa); u_pa = np.array([math.sin(th), math.cos(th)])
            ox, oy = [float(v) for v in (J_as_inv @ (sep * u_pa))]
            fk = 10.0 ** (-0.4 * 3.0)
            s_r = inject_companion_4sub(t_sub, sf_t["state"], inj_psf_4735, ox, oy, +fk, rng=None)
            xcr, ycr, _, _ = fit_4sub_hybrid_fixed_jit(
                s_r, t_sky_rms, pp_t, px_t, py_t, TARGET_CUTOUT_PARITY[0], TARGET_CUTOUT_PARITY[1], gj22, init_xy=(xc0_t, yc0_t)
            )
            mu_r = float((J_mas @ np.array([xcr - xc0_t, ycr - yc0_t])) @ u_pa)
            mu_5 = float(inj_df[(inj_df["sep_as"] == sep) & (inj_df["pa_deg"] == pa) & (inj_df["dK_mag"] == 3.0)]["mu_K_par_plus_mas"].iloc[0])
            red_psf_ratios.append(mu_r / mu_5 if abs(mu_5) > 0.1 else np.nan)
    print(f"\nRed M-dwarf PSF (EPIC_211904735) vs EPIC_211905604 pull ratio (dK=3.0, 0.25-1.0\"): "
          f"median={np.nanmedian(red_psf_ratios):.4f}, range=[{np.nanmin(red_psf_ratios):.4f}, {np.nanmax(red_psf_ratios):.4f}]")

    # Audit control injection cross-check on 3 brightest Audit controls!
    aud_ctrl_ids = ["FIELD_659494156742749056", "EPIC_211896811", "EPIC_211904735"]
    ctrl_loo_df = pd.read_csv(RES_DIR / "all22_controls_loo.csv")
    aud_inj_ratios = []
    for cid in aud_ctrl_ids:
        crow = ctrl_loo_df[ctrl_loo_df["star_id"] == cid].iloc[0]
        srow = ctx["stars_all"][ctx["stars_all"]["star_id"] == cid].iloc[0]
        c_sub, _, c_srms = prep_substamp_from_full(ctx["stamps"][cid])
        px_c = int(round(float(srow["cx_cutout"]) - (float(srow["cx_stamp"]) - 60.0)))
        py_c = int(round(float(srow["cy_cutout"]) - (float(srow["cy_stamp"]) - 60.0)))
        pp_c = predict_hybrid_psf_at(psf_model_22, float(crow["x_full"]), float(crow["y_full"]), float(crow["bp_rp"]))
        sf_c, _, _ = fit_4sub_hybrid_with_cov(c_sub, c_srms, pp_c)
        xc0_c, yc0_c, _, _ = fit_4sub_hybrid_fixed_jit(
            c_sub, c_srms, pp_c, px_c, py_c, int(crow["px0"]), int(crow["py0"]), gj22
        )
        Jc_mas = local_jacobian_arcsec_per_pix(ctx["w_cam3"], float(crow["x_full"]), float(crow["y_full"])) * 1000.0
        Jc_inv = np.linalg.inv(Jc_mas / 1000.0)
        for sep in [0.30, 0.50, 0.70]:
            for pa in [0.0, 90.0, 180.0, 270.0]:
                th = math.radians(pa); u_pa = np.array([math.sin(th), math.cos(th)])
                ox, oy = [float(v) for v in (Jc_inv @ (sep * u_pa))]
                fk = 10.0 ** (-0.4 * 3.0)
                s_c = inject_companion_4sub(c_sub, sf_c["state"], inj_psf_5604, ox, oy, +fk, rng=None)
                xcc, ycc, _, _ = fit_4sub_hybrid_fixed_jit(
                    s_c, c_srms, pp_c, px_c, py_c, int(crow["px0"]), int(crow["py0"]), gj22, init_xy=(xc0_c, yc0_c)
                )
                mu_c = float((Jc_mas @ np.array([xcc - xc0_c, ycc - yc0_c])) @ u_pa)
                mu_t = float(inj_df[(inj_df["sep_as"] == sep) & (inj_df["pa_deg"] == pa) & (inj_df["dK_mag"] == 3.0)]["mu_K_par_plus_mas"].iloc[0])
                aud_inj_ratios.append(mu_c / mu_t if abs(mu_t) > 0.1 else np.nan)
    print(f"Held-Out Audit Controls (N=3) vs Target pull ratio (dK=3.0, 0.3-0.7\"): "
          f"median={np.nanmedian(aud_inj_ratios):.4f}, IQR=[{np.nanpercentile(aud_inj_ratios,25):.4f}, {np.nanpercentile(aud_inj_ratios,75):.4f}]")

    # 3. EXACT GAIA DR4 FITTED POSITION ABSORPTION (47 REAL TRANSITS, 3 REGIMES!)
    gaia_op = build_gaia_absorption_operator(
        ctx["geom"]["dt_yr_from_2017_5"], ctx["geom"]["parallax_factor_ra"], ctx["geom"]["parallax_factor_dec"]
    )
    # Audit Gaia scan-angle PA distribution!
    psi_mod180 = gaia_op["psi_deg"] % 180.0
    # Compute axial concentration: ratio of max/min directional coverage
    pa_test = np.linspace(0, 180, 36, endpoint=False)
    al_weights = [float(np.mean(np.cos(np.radians(p) - gaia_op["psi_rad"]) ** 2)) for p in pa_test]
    print(f"\n=== 3. GAIA DR4 47-TRANSIT SCAN-ANGLE GEOMETRY AUDIT ===")
    print(f"  Mean cos^2(PA - psi_k) across PA: min={min(al_weights):.3f} (at PA={pa_test[int(np.argmin(al_weights))]:.0f} deg), "
          f"max={max(al_weights):.3f} (at PA={pa_test[int(np.argmax(al_weights))]:.0f} deg), ratio={max(al_weights)/min(al_weights):.2f}x")

    # Target observed vectors & covariances (Primary P2_quad + Conservative boot84 + Cubic P3_cub!)
    models_eval = {
        "pri_q2": {
            "d_obs": np.array([irpos_sum["primary_all22_q2"]["d_xi_mas"], irpos_sum["primary_all22_q2"]["d_eta_mas"]]),
            "cov": np.array(irpos_sum["primary_all22_q2"]["cov_tot_mas2"]),
            "t2_2s": irpos_sum["hotelling_thresholds"]["dof16_2sig_fpf0455"],
            "t2_3s": irpos_sum["hotelling_thresholds"]["dof16_3sig_fpf0027"],
            "t2_cons": irpos_sum["hotelling_thresholds"]["ctrl_cons_q2_1p15max"],
        },
        "cons_q2": {
            "d_obs": np.array([irpos_sum["primary_all22_q2_cons_boot84"]["d_xi_mas"], irpos_sum["primary_all22_q2_cons_boot84"]["d_eta_mas"]]),
            "cov": np.array(irpos_sum["primary_all22_q2_cons_boot84"]["cov_tot_mas2"]),
            "t2_2s": irpos_sum["hotelling_thresholds"]["dof16_2sig_fpf0455"],
            "t2_3s": irpos_sum["hotelling_thresholds"]["dof16_3sig_fpf0027"],
            "t2_cons": irpos_sum["hotelling_thresholds"]["ctrl_cons_q2_1p15max"],
        },
        "cub_c3": {
            "d_obs": np.array([irpos_sum["cubic_all22_c3"]["d_xi_mas"], irpos_sum["cubic_all22_c3"]["d_eta_mas"]]),
            "cov": np.array(irpos_sum["cubic_all22_c3"]["cov_tot_mas2"]),
            "t2_2s": irpos_sum["hotelling_thresholds"]["dof12_2sig_fpf0455"],
            "t2_3s": irpos_sum["hotelling_thresholds"]["dof12_3sig_fpf0027"],
            "t2_cons": irpos_sum["hotelling_thresholds"]["ctrl_cons_c3_1p15max"],
        },
    }
    for m in models_eval.values():
        m["inv_cov"] = np.linalg.inv(m["cov"])
        m["d2_null"] = float(m["d_obs"] @ m["inv_cov"] @ m["d_obs"])

    # Export full (sep, PA, dK, dG, regime) response & exclusion table!
    # Keep compact: evaluate representative dG in {4.0, 5.0, 6.0, 8.0, 99.0} for all (sep, PA, dK) x 3 Gaia regimes
    DG_EXPORT = [4.0, 5.0, 6.0, 8.0, 99.0]
    resp_rows = []
    # Precompute Gaia absorption cache
    gaia_cache = {}
    for sep in SEPS_AS:
        for pa in PAS_DEG:
            for dg in DG_EXPORT:
                for reg in ["G_primary", "G_unres_phot", "G_al_ac_window"]:
                    gaia_cache[(sep, pa, dg, reg)] = gaia_absorbed_offset_mas(gaia_op, sep, pa, dg, reg)

    for _, r in inj_df.iterrows():
        sep, pa, dk = float(r["sep_as"]), float(r["pa_deg"]), float(r["dK_mag"])
        mu_k = np.array([float(r["mu_K_xi_plus_mas"]), float(r["mu_K_eta_plus_mas"])])
        for dg in DG_EXPORT:
            # Skip unphysical blue blends where dG < dK (cool blends have dG >= dK + 1)
            if dg < dk + 0.5:
                continue
            for reg in ["G_primary", "G_unres_phot", "G_al_ac_window"]:
                if dg >= 50.0 and reg != "G_primary":
                    continue
                m_g, g_rms_perp = gaia_cache[(sep, pa, dg, reg)]
                mu_net = mu_k - m_g
                row_out = {
                    "sep_as": sep, "proj_au": sep * 79.426, "pa_deg": pa,
                    "dK_mag": dk, "dG_mag": dg, "gaia_regime": reg,
                    "mu_K_xi_mas": float(mu_k[0]), "mu_K_eta_mas": float(mu_k[1]),
                    "m_G_xi_mas": float(m_g[0]), "m_G_eta_mas": float(m_g[1]),
                    "mu_net_xi_mas": float(mu_net[0]), "mu_net_eta_mas": float(mu_net[1]),
                    "mu_net_amp_mas": float(np.linalg.norm(mu_net)),
                    "gaia_al_resid_rms_diag_mas": g_rms_perp,
                }
                for mname, m in models_eval.items():
                    nc = float(mu_net @ m["inv_cov"] @ mu_net)  # non-centrality parameter lambda^2 = SNR^2
                    snr_exp = math.sqrt(max(nc, 0.0))
                    # Exact signed target dchi2 & dlogL = -0.5 * dchi2
                    diff = m["d_obs"] - mu_net
                    dchi2 = float(diff @ m["inv_cov"] @ diff) - m["d2_null"]
                    # Detection probability at 2sig & 3sig Hotelling thresholds via noncentral chi2(df=2, nc)
                    p_det_2s = float(1.0 - ncx2.cdf(m["t2_2s"], df=2, nc=nc))
                    p_det_3s = float(1.0 - ncx2.cdf(m["t2_cons"], df=2, nc=nc))
                    row_out[f"snr_{mname}"] = snr_exp
                    row_out[f"dchi2_{mname}"] = dchi2
                    row_out[f"dlogL_{mname}"] = -0.5 * dchi2
                    row_out[f"pdet2s_{mname}"] = p_det_2s
                    row_out[f"pdet3s_{mname}"] = p_det_3s
                resp_rows.append(row_out)

    resp_df = pd.DataFrame(resp_rows)
    resp_df.to_csv(RES_DIR / "irpos_pa_response_and_exclusion_grid.csv", index=False)

    # 4. PHYSICAL COOL / ULTRACOOL BLEND TRACKS FROM ultra211 (5 Gyr & 1 Gyr)!
    ucd = pd.read_csv("ultra211/results/ucd_contrasts_mass_age.csv")
    phys_rows = []
    # Also include slightly higher-mass cool M-dwarfs from ultra211 up to 0.120 Msun (where dK~2.3-4.8, dG~3.3-8.0!)
    m_list = [0.075, 0.080, 0.085, 0.090, 0.095, 0.100, 0.110, 0.120]
    for age in [5.0, 1.0]:
        sub_a = ucd[np.isclose(ucd["age_gyr"], age)]
        for m2 in m_list:
            sub_m = sub_a[np.isclose(sub_a["mass_msun"], m2)]
            if len(sub_m) == 0:
                continue
            ur = sub_m.iloc[0]
            dk_u = float(ur["dKs_nom"])
            dg_u = float(ur["dG_nom"])
            fk_u = 10.0 ** (-0.4 * dk_u)
            for sep in SEPS_AS:
                # Interpolate K-band pull efficiency linearly in dK from inj_df at each PA!
                for pa in PAS_DEG:
                    s_sp = inj_df[(inj_df["sep_as"] == sep) & (inj_df["pa_deg"] == pa)].sort_values("dK_mag")
                    eff_xi = np.interp(dk_u, s_sp["dK_mag"].values, s_sp["mu_K_xi_plus_mas"].values / s_sp["phot_ideal_mas"].values)
                    eff_et = np.interp(dk_u, s_sp["dK_mag"].values, s_sp["mu_K_eta_plus_mas"].values / s_sp["phot_ideal_mas"].values)
                    phot_u = (fk_u / (1.0 + fk_u)) * (sep * 1000.0)
                    mu_k = np.array([eff_xi * phot_u, eff_et * phot_u])
                    for reg in ["G_primary", "G_unres_phot", "G_al_ac_window"]:
                        m_g, _ = gaia_absorbed_offset_mas(gaia_op, sep, pa, dg_u, reg)
                        mu_net = mu_k - m_g
                        out = {
                            "age_gyr": age, "M2_msun": m2, "dK_mag": dk_u, "dG_mag": dg_u,
                            "sep_as": sep, "proj_au": sep * 79.426, "pa_deg": pa, "gaia_regime": reg,
                            "mu_net_amp_mas": float(np.linalg.norm(mu_net)),
                        }
                        for mname, m in models_eval.items():
                            nc = float(mu_net @ m["inv_cov"] @ mu_net)
                            diff = m["d_obs"] - mu_net
                            dchi2 = float(diff @ m["inv_cov"] @ diff) - m["d2_null"]
                            out[f"snr_{mname}"] = math.sqrt(max(nc, 0.0))
                            out[f"dchi2_{mname}"] = dchi2
                            out[f"dlogL_{mname}"] = -0.5 * dchi2
                            out[f"pdet2s_{mname}"] = float(1.0 - ncx2.cdf(m["t2_2s"], df=2, nc=nc))
                            out[f"pdet3s_{mname}"] = float(1.0 - ncx2.cdf(m["t2_cons"], df=2, nc=nc))
                        phys_rows.append(out)
    phys_df = pd.DataFrame(phys_rows)
    phys_df.to_csv(RES_DIR / "irpos_physical_cool_blend_power.csv", index=False)

    # Print HONEST SUMMARY TABLE of cool-blend SNR, PA-averaged exclusion & PA-min/max gaps!
    print("\n=== 4. HONEST POWER SUMMARY FOR COOL BLENDS AT 5 GYR (G_al_ac_window vs G_unres_phot vs G_primary) ===")
    p5 = phys_df[(phys_df["age_gyr"] == 5.0) & (phys_df["gaia_regime"] == "G_al_ac_window")]
    print(f"{'M2':>5s} {'dK':>5s} {'dG':>5s} | {'Sep\"':>5s} | {'mu_net':>7s} | {'SNR_Q2':>6s} {'P2s_Q2':>6s} {'P3s_Q2':>6s} {'dX2_Q2(min..max)':>18s} | {'SNR_C3':>6s} {'P2s_C3':>6s} {'P3s_C3':>6s}")
    for m2 in [0.120, 0.100, 0.090, 0.085, 0.080, 0.075]:
        for sep in [0.20, 0.30, 0.50, 0.70, 1.00]:
            s = p5[(np.isclose(p5["M2_msun"], m2)) & (p5["sep_as"] == sep)]
            if len(s) == 0: continue
            print(f"{m2:5.3f} {s['dK_mag'].iloc[0]:5.2f} {s['dG_mag'].iloc[0]:5.2f} | {sep:5.2f} | "
                  f"{s['mu_net_amp_mas'].mean():6.2f}m | {s['snr_pri_q2'].mean():6.2f} {s['pdet2s_pri_q2'].mean()*100:5.1f}% "
                  f"{s['pdet3s_pri_q2'].mean()*100:5.1f}% [{s['dchi2_pri_q2'].min():+6.1f}..{s['dchi2_pri_q2'].max():+6.1f}] | "
                  f"{s['snr_cub_c3'].mean():6.2f} {s['pdet2s_cub_c3'].mean()*100:5.1f}% {s['pdet3s_cub_c3'].mean()*100:5.1f}%")

    # Also summarize generic (dK=2.0..5.0, dG=6.0) across separations 0.15..1.40" to check exact SNR & PA gaps!
    print("\n=== GENERIC COOL BLEND GRID (dG=6.0, G_al_ac_window): EXPECTED SNR & PA MIN/MAX (Primary Q2 / Cubic C3) ===")
    r6 = resp_df[(resp_df["dG_mag"] == 6.0) & (resp_df["gaia_regime"] == "G_al_ac_window")]
    for dk in [2.0, 2.5, 3.0, 3.5, 4.0, 5.0]:
        s_dk = r6[r6["dK_mag"] == dk]
        best_sep = s_dk.groupby("sep_as")["snr_pri_q2"].mean().idxmax()
        sb = s_dk[s_dk["sep_as"] == best_sep]
        print(f"  dK={dk:.1f} (best sep={best_sep:.2f}\"): mu_net={sb['mu_net_amp_mas'].mean():5.2f} mas | "
              f"Q2 SNR={sb['snr_pri_q2'].mean():.2f} [{sb['snr_pri_q2'].min():.2f}..{sb['snr_pri_q2'].max():.2f}], "
              f"P3s={sb['pdet3s_pri_q2'].mean()*100:4.1f}% (P2s={sb['pdet2s_pri_q2'].mean()*100:4.1f}%) | "
              f"C3 SNR={sb['snr_cub_c3'].mean():.2f} [{sb['snr_cub_c3'].min():.2f}..{sb['snr_cub_c3'].max():.2f}], "
              f"P3s={sb['pdet3s_cub_c3'].mean()*100:4.1f}% (P2s={sb['pdet2s_cub_c3'].mean()*100:4.1f}%)")

    # PA-gap audit: check signed dchi2 min vs max across PA due to target's observed offset d_obs!
    pa_gap_summary = {}
    for mname in ["pri_q2", "cub_c3"]:
        s30 = r6[(r6["dK_mag"] == 3.0) & (r6["sep_as"] == 0.50)]
        min_row = s30.loc[s30[f"dchi2_{mname}"].idxmin()]
        max_row = s30.loc[s30[f"dchi2_{mname}"].idxmax()]
        pa_gap_summary[mname] = {
            "at_0p5as_dK3p0_dG6p0_min_dchi2": float(min_row[f"dchi2_{mname}"]),
            "min_dchi2_pa_deg": float(min_row["pa_deg"]),
            "at_0p5as_dK3p0_dG6p0_max_dchi2": float(max_row[f"dchi2_{mname}"]),
            "max_dchi2_pa_deg": float(max_row["pa_deg"]),
            "snr_min_over_pa": float(s30[f"snr_{mname}"].min()),
            "snr_max_over_pa": float(s30[f"snr_{mname}"].max()),
        }

    out_sum = {
        "protocol_sha256": lock["protocol_sha256"],
        "subpixel_phase_bias_audit": subpix_audit,
        "red_mdwarf_psf_pull_ratio_median": float(np.nanmedian(red_psf_ratios)),
        "red_mdwarf_psf_pull_ratio_range": [float(np.nanmin(red_psf_ratios)), float(np.nanmax(red_psf_ratios))],
        "audit_controls_pull_ratio_median": float(np.nanmedian(aud_inj_ratios)),
        "audit_controls_pull_ratio_iqr": [float(np.nanpercentile(aud_inj_ratios, 25)), float(np.nanpercentile(aud_inj_ratios, 75))],
        "gaia_47transit_al_anisotropy": {
            "min_mean_cos2": float(min(al_weights)),
            "min_pa_deg": float(pa_test[int(np.argmin(al_weights))]),
            "max_mean_cos2": float(max(al_weights)),
            "max_pa_deg": float(pa_test[int(np.argmax(al_weights))]),
            "ratio": float(max(al_weights) / min(al_weights)),
        },
        "pa_gap_audit_0p5as_dK3_dG6": pa_gap_summary,
    }
    (RES_DIR / "injection_and_gaia_absorption_summary.json").write_text(json.dumps(out_sum, indent=2) + "\n")
    print("\nSaved Stage D outputs to irpos211/results/{ukirt_k_centroid_response_grid.csv, irpos_pa_response_and_exclusion_grid.csv, irpos_physical_cool_blend_power.csv, injection_and_gaia_absorption_summary.json}")


if __name__ == "__main__":
    main()
