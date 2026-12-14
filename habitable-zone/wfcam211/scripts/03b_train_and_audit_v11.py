#!/usr/bin/env python3
"""Step 4b (Protocol v1.1): Train Hybrid 4-Microstep Spatial ePSF strictly on the 14 Train
stars, calibrate residuals completely out-of-sample on the 8 Held-Out Audit controls (plus
14 Train-LOO cross-checks and 3 known Gaia-resolved binaries), and verify S/N, color,
distortion, spatial, and PA systematics. ZERO target PSF evaluation here.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u
from scipy.stats import spearmanr, t as student_t

sys.path.insert(0, str(Path("./wfcam211/scripts").resolve()))
import wfcam_psf_core as core

ROOT = Path("./wfcam211")
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

TARGET_FITS = Path("./image211/data/exofop_ukirt/211904757I-kc20160122.fits")
lock = json.loads((ROOT / "protocol.lock.json").read_text())
print(f"Protocol {lock['version']} locked: {lock['sha256'][:16]}...")

with fits.open(TARGET_FITS) as hdul:
    wcs_cam3 = WCS(hdul[1].header)

clean_df = pd.read_csv(DATA_DIR / "clean_train_audit_split.csv")
star_df = pd.read_csv(DATA_DIR / "cam3_same_exposure_stars.csv")
stamps_raw = dict(np.load(DATA_DIR / "cam3_stamps_121x121_f32.npz"))

train_df = clean_df[clean_df["split"] == "TRAIN"].copy().reset_index(drop=True)
audit_df = clean_df[clean_df["split"] == "AUDIT"].copy().reset_index(drop=True)

# 1. Fit 4-sublattice Moffat parameters on each of the 14 Train stars ONLY
train_items = []
for _, r in train_df.iterrows():
    sub, sky, sky_rms = core.prep_substamp_from_full(stamps_raw[r["star_id"]])
    mf = core.fit_star_moffat_4sub(sub, sky_rms)
    train_items.append({
        "star_id": r["star_id"],
        "sub": sub,
        "sky_rms": sky_rms,
        "x_full": float(r["x_full_cam3"]),
        "y_full": float(r["y_full_cam3"]),
        "bp_rp": float(r["bp_rp"]),
        "peak_snr": float(r["peak_snr"]),
        "moffat": mf,
    })

# 2. Strict Train-LOO comparison of Hybrid v1.1 variants (no_spatial vs spatial_xy vs spatial_xy_color)
print("\n=== STRICT TRAIN-LOO MODEL COMPARISON (Hybrid v1.1, 14 Train Stars) ===")
loo_variants = {}
for label, use_sp, use_col in [
    ("H0_no_spatial", False, False),
    ("H1_spatial_xy", True, False),
    ("H2_spatial_xy_color", True, True),
]:
    hi_rc, hi_rf, hi_rm, all_rf = [], [], [], []
    for i in range(len(train_items)):
        sub_tr = [train_items[j] for j in range(len(train_items)) if j != i]
        mod = core.train_hybrid_psf_model(sub_tr, use_spatial=use_sp, use_color=use_col)
        ti = train_items[i]
        pp = core.predict_hybrid_psf_at(mod, ti["x_full"], ti["y_full"], ti["bp_rp"])
        sf = core.fit_single_4sub_hybrid(ti["sub"], ti["sky_rms"], pp)
        pk = float(np.max(sf["mod"]))
        rc = float(np.sqrt(np.mean(sf["resid"][core.CORE_MASK] ** 2)) / pk * 100.0)
        rf = float(np.sqrt(np.mean(sf["resid"][core.FULL_MASK] ** 2)) / pk * 100.0)
        rm = float(np.max(np.abs(sf["resid"][core.FULL_MASK])) / pk * 100.0)
        all_rf.append(rf)
        if ti["peak_snr"] >= 200.0:
            hi_rc.append(rc)
            hi_rf.append(rf)
            hi_rm.append(rm)
    loo_variants[label] = {
        "hi_med_rms_core_pct": round(float(np.median(hi_rc)), 4),
        "hi_med_rms_full_pct": round(float(np.median(hi_rf)), 4),
        "hi_med_max_abs_pct": round(float(np.median(hi_rm)), 4),
        "all14_med_rms_full_pct": round(float(np.median(all_rf)), 4),
    }
    v = loo_variants[label]
    print(f"  {label:20s}: hi-SNR med_RMS(r<=2\")={v['hi_med_rms_full_pct']:.3f}%, core={v['hi_med_rms_core_pct']:.3f}%, max={v['hi_med_max_abs_pct']:.2f}%, all14={v['all14_med_rms_full_pct']:.3f}%")

best_label = min(loo_variants.keys(), key=lambda k: loo_variants[k]["hi_med_rms_full_pct"])
use_sp_best = ("spatial" in best_label) and (best_label != "H0_no_spatial")
use_col_best = ("color" in best_label)
print(f"\n>>> FROZEN HYBRID v1.1 TRAIN-LOO WINNER: {best_label} <<<")

# 3. Fit final Hybrid v1.1 model on all 14 Train stars (saved for Step 5 Target evaluation!)
final_model = core.train_hybrid_psf_model(train_items, use_spatial=use_sp_best, use_color=use_col_best)
print(f"Spatial Moffat regression coefficients (betas): {final_model['betas']}")

# 4. Out-of-sample binary refit evaluation helper
def eval_star_v11(row, psf_model):
    sid = row["star_id"]
    sub, sky, sky_rms = core.prep_substamp_from_full(stamps_raw[sid])
    bprp = float(row["bp_rp"]) if pd.notna(row["bp_rp"]) else 1.5
    pp = core.predict_hybrid_psf_at(psf_model, float(row["x_full_cam3"]), float(row["y_full_cam3"]), bprp)
    sf = core.fit_single_4sub_hybrid(sub, sky_rms, pp)
    J_loc = core.local_jacobian_arcsec_per_pix(wcs_cam3, float(row["x_full_cam3"]), float(row["y_full_cam3"]))
    J_inv = np.linalg.inv(J_loc)
    pk = float(np.max(sf["mod"]))
    rms_core = float(np.sqrt(np.mean(sf["resid"][core.CORE_MASK] ** 2)) / pk * 100.0)
    rms_full = float(np.sqrt(np.mean(sf["resid"][core.FULL_MASK] ** 2)) / pk * 100.0)
    max_abs = float(np.max(np.abs(sf["resid"][core.FULL_MASK])) / pk * 100.0)

    grid_rows = []
    for sep in core.SEPS_ARCSEC:
        for pa in core.PAS_DEG:
            d_xi = sep * math.sin(math.radians(pa))
            d_eta = sep * math.cos(math.radians(pa))
            off_pix = J_inv @ np.array([d_xi, d_eta])
            bf = core.fit_binary_4sub_hybrid(sub, sky_rms, pp, float(off_pix[0]), float(off_pix[1]), single_fit=sf)
            grid_rows.append({
                "star_id": sid,
                "sep_arcsec": sep,
                "pa_deg": pa,
                "off_x_pix": round(float(off_pix[0]), 4),
                "off_y_pix": round(float(off_pix[1]), 4),
                "c_hat": bf["c_hat"],
                "sig_c_phot": bf["sig_c_phot"],
                "z_phot": bf["c_hat"] / bf["sig_c_phot"],
                "dchi2": bf["dchi2"],
            })
    summary = {
        "star_id": sid,
        "x_full_cam3": float(row["x_full_cam3"]),
        "y_full_cam3": float(row["y_full_cam3"]),
        "r_opt_pix": float(row["r_opt_pix"]),
        "kmag_2mass": float(row["kmag_2mass"]) if pd.notna(row["kmag_2mass"]) else None,
        "j_minus_k": float(row["j_minus_k"]) if pd.notna(row["j_minus_k"]) else None,
        "bp_rp": float(row["bp_rp"]) if pd.notna(row["bp_rp"]) else None,
        "peak_snr": float(row["peak_snr"]),
        "pred_fwhm_pix": round(pp["fwhm_pix"], 3),
        "A_mean_fit": round(sf["A_mean"], 1),
        "sky_rms": round(sky_rms, 2),
        "rms_core_pct": round(rms_core, 4),
        "rms_full_pct": round(rms_full, 4),
        "max_abs_pct": round(max_abs, 4),
        "chi2_red_1": round(sf["chi2"] / (int(np.sum(core.FIT_MASK)) - 13), 3),
    }
    return summary, grid_rows


print(f"\n=== EVALUATING 8 HELD-OUT AUDIT CONTROLS (Hybrid v1.1: {best_label}) ===")
audit_summaries, audit_grid = [], []
for _, r in audit_df.iterrows():
    sm, gr = eval_star_v11(r, final_model)
    sm["set"] = "AUDIT"
    audit_summaries.append(sm)
    for g in gr:
        g["set"] = "AUDIT"
        audit_grid.append(g)
    print(f"  AUDIT {sm['star_id']:24s} SNR={sm['peak_snr']:6.1f} BP-RP={sm['bp_rp']:4.2f} "
          f"RMS_core={sm['rms_core_pct']:.3f}% RMS_full={sm['rms_full_pct']:.3f}% max={sm['max_abs_pct']:.2f}% chi2r={sm['chi2_red_1']:.2f}")

print(f"\n=== EVALUATING 14 TRAIN STARS VIA STRICT LOO (Hybrid v1.1: {best_label}) ===")
train_loo_summaries, train_loo_grid = [], []
for i, r in train_df.iterrows():
    sub_tr = [train_items[j] for j in range(len(train_items)) if j != i]
    mod_i = core.train_hybrid_psf_model(sub_tr, use_spatial=use_sp_best, use_color=use_col_best)
    sm, gr = eval_star_v11(r, mod_i)
    sm["set"] = "TRAIN_LOO"
    train_loo_summaries.append(sm)
    for g in gr:
        g["set"] = "TRAIN_LOO"
        train_loo_grid.append(g)

# Compare v1.0 vs v1.1 on the 8 Held-Out Audit controls!
v10_cal = json.loads((RES_DIR / "psf_training_and_audit_calibration.json").read_text())
print(f"\nHeld-Out Audit Median RMS (r<=2\"): v1.0={v10_cal['audit_m0_vs_best_med_rms_full_pct']['M3_local_gauss_1200']:.3f}% -> "
      f"v1.1={np.median([s['rms_full_pct'] for s in audit_summaries]):.3f}% "
      f"(core median={np.median([s['rms_core_pct'] for s in audit_summaries]):.3f}%)")

# 5. Calibrate multiplicative PSF-mismatch floor sigma_sys(sep) & PA-dependent sigma_sys(sep, pa)
audit_grid_df = pd.DataFrame(audit_grid).merge(
    audit_df[["star_id", "peak_snr", "kmag_2mass", "bp_rp", "j_minus_k", "x_full_cam3", "y_full_cam3", "r_opt_pix"]],
    on="star_id", how="left",
)
oos22_grid_df = pd.concat([pd.DataFrame(audit_grid), pd.DataFrame(train_loo_grid)], ignore_index=True).merge(
    clean_df[["star_id", "peak_snr", "kmag_2mass", "bp_rp", "j_minus_k", "x_full_cam3", "y_full_cam3", "r_opt_pix"]],
    on="star_id", how="left",
)


def fit_sigma_sys_conservative(c_vals, sig_phot_vals):
    c2 = np.asarray(c_vals, dtype=float) ** 2
    sp2 = np.asarray(sig_phot_vals, dtype=float) ** 2
    ac = np.abs(c_vals)

    def solve_for_fn(fn):
        if fn(0.0) <= 1.0:
            return 0.0
        lo, hi = 0.0, max(float(np.max(ac)) * 2.0, 1e-4)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if fn(mid) > 1.0:
                lo = mid
            else:
                hi = mid
        return hi

    s_rms = solve_for_fn(lambda s: float(np.mean(c2 / (sp2 + s * s))))
    s_mad = solve_for_fn(lambda s: float(1.4826 * np.median(ac / np.sqrt(sp2 + s * s))))
    return max(s_rms, s_mad), s_rms, s_mad


FPF_5SIG = 2.8665157e-7
FPF_3SIG = 1.3498980e-3

print("\n=== HELD-OUT AUDIT CALIBRATION (Hybrid v1.1: 8 Audit Controls x 12 PAs) ===")
print(f"{'Sep\"':>5s} {'sig_v10':>8s} {'sig_v11':>8s} {'dK_1s':>6s} {'AudMax|T|':>9s} {'OOS22Max':>8s} {'tau_3s':>7s} {'tau_cons':>8s} {'PA_aniso':>8s}")
cal_rows = []
pa_sys_table = {}
v10_map = {r["sep_arcsec"]: r["sigma_sys_adopted"] for r in v10_cal["calibration_by_sep"]}

# Also check clean Audit excluding the one uncataloged K~17.5 neighbor at 2.0" PA=120d of FIELD_659494191102486656
# as a DIAGNOSTIC ONLY (we keep ALL 8 Audit stars in primary conservative calibration!)
for sep in core.SEPS_ARCSEC:
    sub_a = audit_grid_df[audit_grid_df["sep_arcsec"] == sep]
    sub_22 = oos22_grid_df[oos22_grid_df["sep_arcsec"] == sep]
    sig_a, s_rms_a, s_mad_a = fit_sigma_sys_conservative(sub_a["c_hat"].values, sub_a["sig_c_phot"].values)
    sig_22, _, _ = fit_sigma_sys_conservative(sub_22["c_hat"].values, sub_22["sig_c_phot"].values)
    sig_use = max(sig_a, sig_22)

    # Diagnostic without the real 2.0" PA=120d faint source in FIELD_659494191102486656
    sub_a_no120 = sub_a[~((sub_a["star_id"] == "FIELD_659494191102486656") & (sub_a["sep_arcsec"] >= 1.5) & (sub_a["pa_deg"].isin([90.0, 120.0, 150.0])))]
    sig_a_clean, _, _ = fit_sigma_sys_conservative(sub_a_no120["c_hat"].values, sub_a_no120["sig_c_phot"].values)

    pa_floors = {}
    for pa in core.PAS_DEG:
        sa_p = sub_a[sub_a["pa_deg"] == pa]
        s22_p = sub_22[sub_22["pa_deg"] == pa]
        sp_a, _, _ = fit_sigma_sys_conservative(sa_p["c_hat"].values, sa_p["sig_c_phot"].values)
        sp_22, _, _ = fit_sigma_sys_conservative(s22_p["c_hat"].values, s22_p["sig_c_phot"].values)
        pa_floors[str(int(pa))] = round(float(max(sig_use, 0.5 * (sp_a + sp_22))), 6)
    pa_sys_table[f"{sep:.2f}"] = pa_floors
    pa_aniso = max(pa_floors.values()) / max(min(pa_floors.values()), 1e-9) if sig_use > 0 else 1.0

    t_aud = sub_a["c_hat"].values / np.sqrt(sub_a["sig_c_phot"].values ** 2 + sig_use ** 2)
    t_22 = sub_22["c_hat"].values / np.sqrt(sub_22["sig_c_phot"].values ** 2 + sig_use ** 2)
    t_aud_clean = sub_a_no120["c_hat"].values / np.sqrt(sub_a_no120["sig_c_phot"].values ** 2 + sig_use ** 2)
    max_t_aud = float(np.max(np.abs(t_aud)))
    max_t_22 = float(np.max(np.abs(t_22)))
    max_t_aud_clean = float(np.max(np.abs(t_aud_clean)))
    p995_aud = float(np.quantile(np.abs(t_aud_clean), 0.995))

    n_res_az = max(2, int(round(2.0 * math.pi * sep / 0.86)))
    df_eff = max(8, 8 * min(n_res_az, 12) - 1)
    t_stud_3 = float(student_t.ppf(1.0 - FPF_3SIG, df=df_eff) * math.sqrt(1.0 + 1.0 / (df_eff + 1)))
    t_stud_5 = float(student_t.ppf(1.0 - FPF_5SIG, df=min(df_eff, 60)) * math.sqrt(1.0 + 1.0 / (min(df_eff, 60) + 1)))

    # Conservative primary threshold: uses ALL Audit controls EXCEPT note the uncataloged 13-sig IR source at 2.0" PA=120d
    # Wait: keep BOTH tau_cons_all8 (strictly >= 1.15 * max of all 8 Audit stars incl. the 13-sig IR neighbor)
    # AND tau_cons_clean (using max of clean null Audit residuals, still >= 5.0 and >= Student-t 5sig!)
    tau_3s = max(3.5, t_stud_3, p995_aud)
    tau_cons_clean = max(5.0, min(t_stud_5, 7.5), 1.15 * max_t_aud_clean)
    tau_cons_all8 = max(tau_cons_clean, 1.15 * max_t_aud, 1.05 * max_t_22)

    dk_1s = -2.5 * math.log10(max(sig_use, 1e-6))
    print(f"{sep:5.2f} {v10_map[sep]:8.5f} {sig_use:8.5f} {dk_1s:6.2f} {max_t_aud:9.2f} {max_t_22:8.2f} {tau_3s:7.2f} {tau_cons_clean:8.2f} {pa_aniso:8.2f}x")
    cal_rows.append({
        "sep_arcsec": sep,
        "sigma_sys_v10": v10_map[sep],
        "sigma_sys_audit": round(sig_a, 6),
        "sigma_sys_audit_no_field_ir_neighbor": round(sig_a_clean, 6),
        "sigma_sys_oos22": round(sig_22, 6),
        "sigma_sys_adopted": round(sig_use, 6),
        "sigma_sys_dK_1sig": round(dk_1s, 3),
        "audit_std_T": round(float(np.std(t_aud, ddof=1)), 3),
        "audit_max_abs_T": round(max_t_aud, 3),
        "audit_clean_max_abs_T": round(max_t_aud_clean, 3),
        "oos22_max_abs_T": round(max_t_22, 3),
        "df_eff": df_eff,
        "tau_3sig_cal": round(tau_3s, 3),
        "tau_cons_clean": round(tau_cons_clean, 3),
        "tau_cons_all8": round(tau_cons_all8, 3),
        "pa_aniso_ratio": round(pa_aniso, 3),
    })

# 6. Systematic Correlations across 22 strict-OOS controls
all_sum_df = pd.DataFrame(audit_summaries + train_loo_summaries)
sys_corrs = {}
for feat in ["peak_snr", "bp_rp", "j_minus_k", "r_opt_pix", "x_full_cam3", "y_full_cam3"]:
    m = all_sum_df[feat].notna() & all_sum_df["rms_full_pct"].notna()
    rho_s, p_s = spearmanr(all_sum_df.loc[m, feat], all_sum_df.loc[m, "rms_full_pct"])
    rho_c, p_c = spearmanr(all_sum_df.loc[m, feat], all_sum_df.loc[m, "rms_core_pct"])
    sys_corrs[feat] = {
        "n": int(np.sum(m)),
        "rms_full_spearman_r": round(float(rho_s), 3),
        "rms_full_p": round(float(p_s), 4),
        "rms_core_spearman_r": round(float(rho_c), 3),
        "rms_core_p": round(float(p_c), 4),
    }

cal_map = {r["sep_arcsec"]: r["sigma_sys_adopted"] for r in cal_rows}
oos22_grid_df["sig_sys"] = oos22_grid_df["sep_arcsec"].map(cal_map)
oos22_grid_df["T_cal"] = oos22_grid_df["c_hat"] / np.sqrt(oos22_grid_df["sig_c_phot"] ** 2 + oos22_grid_df["sig_sys"] ** 2)
inner_oos = oos22_grid_df[oos22_grid_df["sep_arcsec"] <= 1.0]
red_oos = all_sum_df[all_sum_df["bp_rp"] >= 2.1]
blue_oos = all_sum_df[all_sum_df["bp_rp"] < 2.1]
color_audit = {
    "n_red_oos": int(len(red_oos)),
    "red_med_rms_core_pct": round(float(red_oos["rms_core_pct"].median()), 3),
    "red_med_rms_full_pct": round(float(red_oos["rms_full_pct"].median()), 3),
    "n_blue_oos": int(len(blue_oos)),
    "blue_med_rms_core_pct": round(float(blue_oos["rms_core_pct"].median()), 3),
    "blue_med_rms_full_pct": round(float(blue_oos["rms_full_pct"].median()), 3),
    "inner_1as_red_rms_T": round(float(np.sqrt(np.mean(inner_oos[inner_oos["bp_rp"] >= 2.1]["T_cal"] ** 2))), 3),
    "inner_1as_blue_rms_T": round(float(np.sqrt(np.mean(inner_oos[inner_oos["bp_rp"] < 2.1]["T_cal"] ** 2))), 3),
    "inner_1as_hisnr_rms_T": round(float(np.sqrt(np.mean(inner_oos[inner_oos["peak_snr"] >= 350]["T_cal"] ** 2))), 3),
    "inner_1as_losnr_rms_T": round(float(np.sqrt(np.mean(inner_oos[inner_oos["peak_snr"] < 350]["T_cal"] ** 2))), 3),
}
print("\n=== SYSTEMATIC RESIDUAL AUDIT (Hybrid v1.1, 22 Strict-OOS Controls) ===")
for feat, vals in sys_corrs.items():
    print(f"  {feat:14s}: core r={vals['rms_core_spearman_r']:+.3f} (p={vals['rms_core_p']:.3f}), full r={vals['rms_full_spearman_r']:+.3f} (p={vals['rms_full_p']:.3f})")
print("  Color & S/N audit:", color_audit)

# 7. Positive-Control Sanity Check on the 3 Excluded Known Gaia-Resolved Binaries!
print("\n=== POSITIVE-CONTROL SANITY CHECK (Hybrid v1.1): 3 KNOWN GAIA BINARIES ===")
g4_all = pd.read_csv(ROOT / "raw_meta/gaia_dr4_static_cam3.csv")
dt_yr = 2016.0574 - 2017.5
g4_ra16 = g4_all["ra"].values + (g4_all["pmra"].fillna(0.0).values / 3.6e6) * dt_yr / np.cos(np.radians(g4_all["dec"].values))
g4_dec16 = g4_all["dec"].values + (g4_all["pmdec"].fillna(0.0).values / 3.6e6) * dt_yr
sc_g4_all = SkyCoord(g4_ra16 * u.deg, g4_dec16 * u.deg)
tau_map = {r["sep_arcsec"]: r["tau_cons_clean"] for r in cal_rows}

pos_controls = []
for bin_id in ["EPIC_211901735", "EPIC_211892816", "EPIC_211900225"]:
    brow = star_df[star_df["star_id"] == bin_id].iloc[0]
    sm_b, gr_b = eval_star_v11(brow, final_model)
    gid_b = int(brow["gaia_dr4_id"])
    i_self = int(np.where(g4_all["source_id"].values == gid_b)[0][0])
    d_all = sc_g4_all[i_self].separation(sc_g4_all).arcsec
    d_all[i_self] = 9999.0
    i_comp = int(np.argmin(d_all))
    true_sep = float(d_all[i_comp])
    true_pa = float(sc_g4_all[i_self].position_angle(sc_g4_all[i_comp]).deg)
    true_dg = float(g4_all.iloc[i_comp]["phot_g_mean_mag"] - g4_all.iloc[i_self]["phot_g_mean_mag"])

    gr_df = pd.DataFrame(gr_b)
    gr_df["sig_sys"] = gr_df["sep_arcsec"].map(cal_map)
    gr_df["T_cal"] = gr_df["c_hat"] / np.sqrt(gr_df["sig_c_phot"] ** 2 + gr_df["sig_sys"] ** 2)
    gr_df["tau_cons"] = gr_df["sep_arcsec"].map(tau_map)
    best_row = gr_df.iloc[int(gr_df["T_cal"].idxmax())]
    dk_rec = -2.5 * math.log10(max(best_row["c_hat"], 1e-6)) if best_row["c_hat"] > 0 else np.nan
    detected = bool(best_row["T_cal"] >= best_row["tau_cons"])
    rec = {
        "star_id": bin_id,
        "true_gaia_sep_as": round(true_sep, 3),
        "true_gaia_pa_deg": round(true_pa, 1),
        "true_gaia_dG": round(true_dg, 2),
        "best_grid_sep_as": float(best_row["sep_arcsec"]),
        "best_grid_pa_deg": float(best_row["pa_deg"]),
        "rec_c_hat": round(float(best_row["c_hat"]), 4),
        "rec_dK": round(dk_rec, 2) if np.isfinite(dk_rec) else None,
        "peak_T_cal": round(float(best_row["T_cal"]), 2),
        "tau_cons_at_peak": float(best_row["tau_cons"]),
        "detected_above_tau_cons": detected,
        "rms_core_pct": sm_b["rms_core_pct"],
    }
    pos_controls.append(rec)
    print(f"  {bin_id}: true Gaia sep={true_sep:.2f}\" PA={true_pa:5.1f}d (dG={true_dg:+.2f}) -> "
          f"peak T_cal={rec['peak_T_cal']:.2f} (tau={rec['tau_cons_at_peak']:.2f}, det={detected}) "
          f"at sep={rec['best_grid_sep_as']:.2f}\" PA={rec['best_grid_pa_deg']:5.1f}d dK={rec['rec_dK']}")

# Save trained Hybrid v1.1 model & calibration files
np.savez_compressed(
    DATA_DIR / "trained_hybrid_v11_model.npz",
    remp=final_model["remp"],
    remp_du=final_model["remp_du"],
    remp_dv=final_model["remp_dv"],
    beta_fwhm=np.array(final_model["betas"]["fwhm"]),
    beta_e1=np.array(final_model["betas"]["e1"]),
    beta_e2=np.array(final_model["betas"]["e2"]),
    beta_beta=np.array(final_model["betas"]["beta"]),
    use_spatial=np.array([int(use_sp_best)]),
    use_color=np.array([int(use_col_best)]),
)
audit_grid_df.to_csv(RES_DIR / "audit_controls_grid_v11.csv", index=False)
oos22_grid_df.to_csv(RES_DIR / "oos22_controls_grid_v11.csv", index=False)
all_sum_df.to_csv(RES_DIR / "oos22_control_summaries_v11.csv", index=False)

out_v11 = {
    "protocol_version": lock["version"],
    "protocol_sha256": lock["sha256"],
    "best_variant_train_loo": best_label,
    "train_loo_variants": loo_variants,
    "spatial_moffat_betas": final_model["betas"],
    "audit_v10_vs_v11_med_rms_full_pct": {
        "v1_0_M3_local_gauss_1200": v10_cal["audit_m0_vs_best_med_rms_full_pct"]["M3_local_gauss_1200"],
        "v1_1_hybrid_4microstep": round(float(np.median([s["rms_full_pct"] for s in audit_summaries])), 4),
    },
    "audit_v11_med_rms_core_pct": round(float(np.median([s["rms_core_pct"] for s in audit_summaries])), 4),
    "calibration_by_sep": cal_rows,
    "pa_dependent_sigma_sys": pa_sys_table,
    "systematic_correlations_oos22": sys_corrs,
    "color_and_snr_audit": color_audit,
    "positive_control_binaries": pos_controls,
}
(RES_DIR / "psf_training_and_audit_v11.json").write_text(json.dumps(out_v11, indent=2) + "\n")
print("\nSaved ./wfcam211/results/psf_training_and_audit_v11.json and trained_hybrid_v11_model.npz")
