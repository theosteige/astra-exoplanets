#!/usr/bin/env python3
"""Step 6: Reconcile physical positive-companion throughput at sep <= 0.40" (guarding
against non-perturbative negative-core holes at c_inj > 0.15), add clean-Audit sensitivity
column at 1.50"-2.00", export direct-orbital-simulation completeness tables, generate 3
publication-grade diagnostic figures, and write complete SHA-256 MANIFEST.json.
"""
import hashlib
import json
import math
import shutil
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import t as student_t

ROOT = Path("./wfcam211")
DATA_DIR = ROOT / "data"
RAW_DIR = ROOT / "raw_meta"
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

DIST_PC = 79.426
SEPS_ARCSEC = [0.25, 0.30, 0.40, 0.50, 0.60, 0.75, 1.00, 1.25, 1.50, 1.75, 2.00]
PAS_DEG = [float(p) for p in range(0, 360, 30)]

lock = json.loads((ROOT / "protocol.lock.json").read_text())
cal_v11 = json.loads((RES_DIR / "psf_training_and_audit_v11.json").read_text())
cal_v10 = json.loads((RES_DIR / "psf_training_and_audit_calibration.json").read_text())
t_sum = json.loads((RES_DIR / "target_completeness_summary.json").read_text())

grid_df = pd.read_csv(RES_DIR / "target_pa_completeness_grid.csv")
uninj_df = pd.read_csv(RES_DIR / "target_uninjected_binary_scan.csv")
audit_grid_v11 = pd.read_csv(RES_DIR / "audit_controls_grid_v11.csv")
oos22_sum = pd.read_csv(RES_DIR / "oos22_control_summaries_v11.csv")
clean_df = pd.read_csv(DATA_DIR / "clean_train_audit_split.csv")
star_df = pd.read_csv(DATA_DIR / "cam3_same_exposure_stars.csv")

cal_by_sep = {r["sep_arcsec"]: r for r in cal_v11["calibration_by_sep"]}
pa_sys_map = cal_v11["pa_dependent_sigma_sys"]

# 1. Reconcile physical positive-companion throughput at sep <= 0.40" & c_inj > 0.15
#    and compute clean-Audit sensitivity column (excluding ONLY the single 13.4-sigma
#    uncataloged K~17.5 IR neighbor at 2.0" PA=120d of FIELD_659494191102486656)
new_tput_cons = []
new_comp_cons = []
new_comp_all8 = []
new_comp_3sig = []
new_comp_clean_aud = []

# Precompute Audit null T arrays per sep
t_null_by_sep = {}
t_null_clean_by_sep = {}
for sep in SEPS_ARCSEC:
    crow = cal_by_sep[sep]
    sig_iso = crow["sigma_sys_adopted"]
    sig_cln = crow["sigma_sys_audit_no_field_ir_neighbor"]
    aud_s = audit_grid_v11[audit_grid_v11["sep_arcsec"] == sep]
    t_null_by_sep[sep] = aud_s["c_hat"].values / np.sqrt(aud_s["sig_c_phot"].values ** 2 + sig_iso ** 2)
    aud_c = aud_s[~((aud_s["star_id"] == "FIELD_659494191102486656") & (aud_s["sep_arcsec"] >= 1.5) & (aud_s["pa_deg"].isin([90.0, 120.0, 150.0])))]
    t_null_clean_by_sep[sep] = aud_c["c_hat"].values / np.sqrt(aud_c["sig_c_phot"].values ** 2 + max(sig_cln, 1e-6) ** 2)

# Uninjected sig_c_phot lookup
u_phot = {(r["sep_arcsec"], r["pa_deg"]): r["sig_c_phot"] for _, r in uninj_df.iterrows()}

for idx, r in grid_df.iterrows():
    sep = float(r["sep_arcsec"])
    pa = float(r["pa_deg"])
    c_inj = float(r["c_inj"])
    crow = cal_by_sep[sep]
    df_eff = int(crow["df_eff"])
    tau_c = float(crow["tau_cons_clean"])
    tau_all8 = float(crow["tau_cons_all8"])
    tau_3s = float(crow["tau_3sig_cal"])
    t_null = t_null_by_sep[sep]
    t_null_cln = t_null_clean_by_sep[sep]

    if sep <= 0.40 and c_inj > 0.15:
        tp_use = max(0.0, float(r["tput_plus"]))
    else:
        tp_use = max(0.0, min(float(r["tput_plus"]), float(r["tput_minus"]), float(r["tput_diff"])))

    sig_tot_pa = float(r["sig_tot_pa"])
    T0_pa = float(r["T_uninj_pa"])
    snr_sig = (tp_use * c_inj) / sig_tot_pa + min(0.0, T0_pa)

    c_cons = min(float(student_t.cdf(snr_sig - tau_c, df=min(df_eff, 30))), float(np.mean((snr_sig + t_null) >= tau_c)))
    c_all8 = min(float(student_t.cdf(snr_sig - tau_all8, df=min(df_eff, 30))), float(np.mean((snr_sig + t_null) >= tau_all8)))
    c_3s = min(float(student_t.cdf(snr_sig - tau_3s, df=min(df_eff, 30))), float(np.mean((snr_sig + t_null) >= tau_3s)))

    # Sensitivity check: clean Audit noise floor at sep >= 1.50" (without the 13.4-sig IR neighbor in FIELD_659494191102486656)
    sig_cln_use = max(crow["sigma_sys_audit_no_field_ir_neighbor"], crow["sigma_sys_adopted"] if sep < 1.50 else crow["sigma_sys_audit_no_field_ir_neighbor"])
    sig_tot_cln = math.hypot(u_phot[(sep, pa)], sig_cln_use)
    T0_cln = float(r["c_uninj"]) / sig_tot_cln
    snr_cln = (tp_use * c_inj) / sig_tot_cln + min(0.0, T0_cln)
    c_cln = min(float(student_t.cdf(snr_cln - tau_c, df=min(df_eff, 30))), float(np.mean((snr_cln + t_null_cln) >= tau_c)))

    new_tput_cons.append(round(tp_use, 4))
    new_comp_cons.append(round(c_cons, 4))
    new_comp_all8.append(round(c_all8, 4))
    new_comp_3sig.append(round(c_3s, 4))
    new_comp_clean_aud.append(round(c_cln, 4))

grid_df["tput_cons"] = new_tput_cons
grid_df["comp_pa_cons"] = new_comp_cons
grid_df["comp_pa_all8"] = new_comp_all8
grid_df["comp_pa_3sig"] = new_comp_3sig
grid_df["comp_pa_clean_aud"] = new_comp_clean_aud
grid_df.to_csv(RES_DIR / "target_pa_completeness_grid.csv", index=False)


def interp_contrast_limit(dks, comps, thresh):
    order = np.argsort(dks)
    dks = np.asarray(dks)[order]
    comps = np.asarray(comps)[order]
    if comps[0] < thresh:
        return None
    last_ok = float(dks[0])
    for i in range(len(dks)):
        if comps[i] >= thresh:
            last_ok = float(dks[i])
        else:
            if i > 0 and comps[i - 1] > comps[i]:
                return round(float(dks[i - 1] + (thresh - comps[i - 1]) / (comps[i] - comps[i - 1]) * (dks[i] - dks[i - 1])), 3)
            return round(last_ok, 3)
    return round(last_ok, 3)


# Rebuild distance_contrast_summary.csv with reconciled sep <= 0.40" and clean-Audit sensitivity
old_sum = pd.read_csv(RES_DIR / "distance_contrast_summary.csv")
old_prior = {float(r["sep_arcsec"]): r for _, r in old_sum.iterrows()}
sum_rows = []
print("=== RECONCILED FINAL DISTANCE-CONTRAST SUMMARY ===")
print(f"{'Sep\"':>5s} {'AU':>5s} | {'dK50c':>6s} {'dK90c':>6s} {'PA90min':>7s} {'PA90max':>7s} {'dK90_3s':>7s} {'Clean90':>7s} | {'OldM5':>6s} {'OldM3':>6s} {'Gain5s':>6s}")
for sep in SEPS_ARCSEC:
    s_df = grid_df[grid_df["sep_arcsec"] == sep]
    by_dk = s_df.groupby("delta_K").agg(
        comp_cons=("comp_pa_cons", "mean"),
        comp_all8=("comp_pa_all8", "mean"),
        comp_3s=("comp_pa_3sig", "mean"),
        comp_cln=("comp_pa_clean_aud", "mean"),
        rec_p=("rec_target_plus_cons", "mean"),
        rec_b=("rec_target_both_cons", "mean"),
    ).reset_index()
    dk50_c = interp_contrast_limit(by_dk["delta_K"], by_dk["comp_cons"], 0.50)
    dk90_c = interp_contrast_limit(by_dk["delta_K"], by_dk["comp_cons"], 0.90)
    dk90_all8 = interp_contrast_limit(by_dk["delta_K"], by_dk["comp_all8"], 0.90)
    dk90_3s = interp_contrast_limit(by_dk["delta_K"], by_dk["comp_3s"], 0.90)
    dk90_cln = interp_contrast_limit(by_dk["delta_K"], by_dk["comp_cln"], 0.90)
    dk90_dir_p = interp_contrast_limit(by_dk["delta_K"], by_dk["rec_p"], 0.90)

    pa_90s, pa_50s = [], []
    for pa in PAS_DEG:
        p_df = s_df[s_df["pa_deg"] == pa]
        l90 = interp_contrast_limit(p_df["delta_K"], p_df["comp_pa_cons"], 0.90)
        l50 = interp_contrast_limit(p_df["delta_K"], p_df["comp_pa_cons"], 0.50)
        if l90 is not None: pa_90s.append(l90)
        if l50 is not None: pa_50s.append(l50)
    pa90_min = min(pa_90s) if len(pa_90s) == len(PAS_DEG) else None
    pa90_max = max(pa_90s) if pa_90s else None
    pa50_min = min(pa_50s) if len(pa_50s) == len(PAS_DEG) else None
    pa50_max = max(pa_50s) if pa_50s else None

    op = old_prior[sep]
    old_m5 = None if pd.isna(op["prior_azmed_90pct_mawet5s"]) else float(op["prior_azmed_90pct_mawet5s"])
    old_m3 = None if pd.isna(op["prior_azmed_90pct_mawet3s"]) else float(op["prior_azmed_90pct_mawet3s"])
    old_tp = None if pd.isna(op["prior_azmed_tput"]) else float(op["prior_azmed_tput"])
    gain_5s = round(dk90_c - old_m5, 3) if (dk90_c is not None and old_m5 is not None) else None
    gain_3s = round(dk90_3s - old_m3, 3) if (dk90_3s is not None and old_m3 is not None) else None
    gain_cln_5s = round(dk90_cln - old_m5, 3) if (dk90_cln is not None and old_m5 is not None) else None

    print(f"{sep:5.2f} {sep*DIST_PC:5.1f} | {str(dk50_c):>6s} {str(dk90_c):>6s} {str(pa90_min):>7s} {str(pa90_max):>7s} {str(dk90_3s):>7s} {str(dk90_cln):>7s} | "
          f"{str(old_m5):>6s} {str(old_m3):>6s} {str(gain_5s):>6s}")

    dk_comps = {f"comp_cons_dK_{dk:.1f}".replace(".", "p"): round(float(by_dk[by_dk["delta_K"] == dk]["comp_cons"].iloc[0]), 4)
                for dk in [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]}
    row_s = {
        "sep_arcsec": sep,
        "sep_au": round(sep * DIST_PC, 1),
        "r_pix": float(op["r_pix"]),
        "sigma_sys_iso": float(op["sigma_sys_iso"]),
        "sigma_sys_clean_aud": cal_by_sep[sep]["sigma_sys_audit_no_field_ir_neighbor"],
        "tau_cons": float(op["tau_cons"]),
        "tau_cons_all8": float(op["tau_cons_all8"]),
        "tau_3sig": float(op["tau_3sig"]),
        "uninj_max_T_iso": float(op["uninj_max_T_iso"]),
        "uninj_max_abs_T_iso": float(op["uninj_max_abs_T_iso"]),
        "tput_plus_med_dK1p5_5p0": round(float(s_df[(s_df["delta_K"] >= 1.5) & (s_df["delta_K"] <= 5.0)]["tput_plus"].median()), 3),
        "dK_50pct_cons": dk50_c,
        "dK_90pct_cons": dk90_c,
        "dK_90pct_cons_all8": dk90_all8,
        "dK_90pct_clean_aud_sens": dk90_cln,
        "dK_90pct_direct_plus": dk90_dir_p,
        "dK_90pct_pa_min": pa90_min,
        "dK_90pct_pa_max": pa90_max,
        "dK_50pct_pa_min": pa50_min,
        "dK_50pct_pa_max": pa50_max,
        "dK_90pct_3sig": dk90_3s,
        "prior_azmed_tput": old_tp,
        "prior_azmed_90pct_mawet5s": old_m5,
        "prior_azmed_90pct_mawet3s": old_m3,
        "incremental_gain_5s_mag": gain_5s,
        "incremental_gain_clean_5s_mag": gain_cln_5s,
        "incremental_gain_3s_mag": gain_3s,
    }
    row_s.update(dk_comps)
    sum_rows.append(row_s)

sum_df = pd.DataFrame(sum_rows)
sum_df.to_csv(RES_DIR / "distance_contrast_summary.csv", index=False)
t_sum["distance_contrast_summary"] = sum_rows
(RES_DIR / "target_completeness_summary.json").write_text(json.dumps(t_sum, indent=2) + "\n")

# 2. Export clean Direct-Orbital-Simulation Completeness Table (sep in [0.25..2.00], dK in [1.5..5.0], 12 PAs)
orb_cols = [
    "sep_arcsec", "sep_au", "pa_deg", "delta_K", "c_inj",
    "comp_pa_cons", "comp_pa_3sig", "comp_pa_all8", "comp_pa_clean_aud",
    "rec_target_plus_cons", "rec_target_minus_cons", "rec_target_both_cons",
    "tput_plus", "tput_minus", "tput_cons",
    "c_uninj", "sig_tot_pa", "T_uninj_pa", "tau_cons", "tau_3sig",
]
orb_df = grid_df[(grid_df["delta_K"] >= 1.5) & (grid_df["delta_K"] <= 5.0)][orb_cols].copy()
orb_df.to_csv(RES_DIR / "orbital_sim_completeness_table.csv", index=False)

orb_meta = {
    "description": "Measured PA-dependent companion detection completeness for EPIC 211904757 / TIC 175264879 from same-exposure UKIRT WFCAM Cam 3 K-band PSF reconstruction (w20160122_02084_sf_st.fit[3]). Ready for direct interpolation in orbital simulations.",
    "target": {
        "epic": 211904757,
        "tic": 175264879,
        "gaia_dr4_source_id": 660995883467817472,
        "ra_j2017_5_deg": 130.1467108207,
        "dec_j2017_5_deg": 18.7964923020,
        "parallax_mas": 12.59034,
        "distance_pc": DIST_PC,
        "K_mag_2mass": 11.249,
        "K_mag_err_2mass": 0.016,
    },
    "observation": {
        "telescope": "UKIRT",
        "instrument": "WFCAM",
        "camera": 3,
        "detector": "RSC Hawaii 2 (RSC:H2:76)",
        "filter": "K (WFCAM Mauna Kea K, ~2.20 um)",
        "parent_frame": "w20160122_02084_sf_st.fit[3]",
        "obsnum": 2084,
        "mjd_obs_utc": 57409.453403,
        "epoch_jyear_tcb": 2016.057370,
        "exptime_per_frame_s": 5.0,
        "njitter": 2,
        "nustep": 4,
        "local_pixel_scale_arcsec": 0.20158,
        "local_jacobian_arcsec_per_pix": cal_v10["target_local_jacobian_arcsec_pix"],
        "predicted_psf_fwhm_arcsec": t_sum["target"]["pred_fwhm_arcsec"],
    },
    "grid": {
        "sep_arcsec": SEPS_ARCSEC,
        "pa_deg_east_of_north": PAS_DEG,
        "delta_K_mag": [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0],
        "n_rows": int(len(orb_df)),
        "recommended_primary_column": "comp_pa_cons",
        "conservative_all8_column": "comp_pa_all8",
        "moderate_3sig_column": "comp_pa_3sig",
        "clean_audit_sensitivity_column": "comp_pa_clean_aud",
        "interpolation_guidance": "Linearly interpolate comp_pa_cons in (sep_arcsec, delta_K) and periodically in pa_deg (mod 360 deg). Set completeness=0 for sep < 0.25 arcsec or delta_K > 5.0 mag unless combined with wider-field UKIRT/CFHT limits.",
    },
    "protocol_lock_sha256": lock["sha256"],
    "epistemic_caveat": "Target image was previously inspected in ./image211/ and ./long211/; characterization only, no blind discovery claim.",
}
(RES_DIR / "orbital_sim_completeness_meta.json").write_text(json.dumps(orb_meta, indent=2) + "\n")
print(f"\nExported orbital_sim_completeness_table.csv ({len(orb_df)} rows) + orbital_sim_completeness_meta.json")

# 3. Generate 3 crisp diagnostic figures inside ./wfcam211/figures/
plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

# --- FIGURE 1: Cam 3 Detector Layout, Spatial FWHM Gradient, and Audit Calibration ---
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7))

# Panel A: Cam 3 4096x4096 detector map
ax = axes[0]
tr_rows = clean_df[clean_df["split"] == "TRAIN"]
au_rows = clean_df[clean_df["split"] == "AUDIT"]
bins = star_df[star_df["star_id"].isin(["EPIC_211901735", "EPIC_211892816", "EPIC_211900225"])]
targ_r = star_df[star_df["role_source"] == "TARGET"].iloc[0]

sc_tr = ax.scatter(tr_rows["x_full_cam3"], tr_rows["y_full_cam3"], c=tr_rows["fwhm_mom_pix"] * 0.2016,
                   cmap="viridis", s=55, marker="o", edgecolors="k", linewidths=0.6, label="Train (N=14)", vmin=0.84, vmax=0.90)
ax.scatter(au_rows["x_full_cam3"], au_rows["y_full_cam3"], c=au_rows["fwhm_mom_pix"] * 0.2016,
           cmap="viridis", s=75, marker="s", edgecolors="crimson", linewidths=1.3, label="Held-Out Audit (N=8)", vmin=0.84, vmax=0.90)
ax.scatter(bins["x_full_cam3"], bins["y_full_cam3"], c="orange", s=70, marker="^", edgecolors="k", linewidths=0.7, label="Known Gaia Binaries (3)")
ax.scatter([targ_r["x_full_cam3"]], [targ_r["y_full_cam3"]], c="red", s=160, marker="*", edgecolors="k", linewidths=0.8, zorder=10, label="EPIC 211904757")
cb = fig.colorbar(sc_tr, ax=ax, pad=0.02)
cb.set_label("Moment FWHM (arcsec)")
ax.set_xlim(0, 4096)
ax.set_ylim(0, 4096)
ax.set_xlabel("Cam 3 Full-Frame X (pix, +X = South)")
ax.set_ylabel("Cam 3 Full-Frame Y (pix, +Y = East)")
ax.set_title("A. Same-Exposure Cam 3 Layout (w20160122_02084[3])")
ax.legend(loc="upper right", fontsize=7.5, framealpha=0.9)

# Panel B: Out-of-sample residual RMS vs S/N (v1.0 vs v1.1 + Target + Red vs Blue)
ax = axes[1]
red_m = oos22_sum["bp_rp"] >= 2.1
au_m = oos22_sum["set"] == "AUDIT"
ax.scatter(oos22_sum.loc[~red_m & ~au_m, "peak_snr"], oos22_sum.loc[~red_m & ~au_m, "rms_full_pct"],
           c="steelblue", marker="o", s=45, label="Train-LOO Blue/Solar")
ax.scatter(oos22_sum.loc[red_m & ~au_m, "peak_snr"], oos22_sum.loc[red_m & ~au_m, "rms_full_pct"],
           c="darkorange", marker="o", s=45, label="Train-LOO Red M (BP-RP≥2.1)")
ax.scatter(oos22_sum.loc[~red_m & au_m, "peak_snr"], oos22_sum.loc[~red_m & au_m, "rms_full_pct"],
           c="steelblue", marker="s", edgecolors="crimson", linewidths=1.3, s=65, label="Audit Blue/Solar")
ax.scatter(oos22_sum.loc[red_m & au_m, "peak_snr"], oos22_sum.loc[red_m & au_m, "rms_full_pct"],
           c="darkorange", marker="s", edgecolors="crimson", linewidths=1.3, s=65, label="Audit Red M")
ax.scatter([1200.6], [t_sum["target"]["single_star_rms_full_pct"]], c="red", marker="*", edgecolors="k", s=180, zorder=10, label="EPIC 211904757 (0.87%)")
ax.axhline(cal_v11["audit_v10_vs_v11_med_rms_full_pct"]["v1_0_M3_local_gauss_1200"], color="gray", ls="--", lw=1.2, label="v1.0 Audit Med (1.59%)")
ax.axhline(cal_v11["audit_v10_vs_v11_med_rms_full_pct"]["v1_1_hybrid_4microstep"], color="navy", ls="-", lw=1.2, label="v1.1 Audit Med (1.19%)")
ax.set_xscale("log")
ax.set_xlabel("Star Peak S/N")
ax.set_ylabel("PSF Residual RMS inside r ≤ 2.0\" (% of peak)")
ax.set_title("B. Out-of-Sample PSF Fidelity (v1.1 vs v1.0)")
ax.legend(loc="upper right", fontsize=7.0, framealpha=0.9)

# Panel C: Calibrated empirical systematic floor sigma_sys(sep) & Positive-Control Binaries
ax = axes[2]
seps_a = [r["sep_arcsec"] for r in cal_v11["calibration_by_sep"]]
dk1_ad = [r["sigma_sys_dK_1sig"] for r in cal_v11["calibration_by_sep"]]
dk1_cln = [-2.5 * math.log10(max(r["sigma_sys_audit_no_field_ir_neighbor"], 1e-6)) for r in cal_v11["calibration_by_sep"]]
dk_tau = [-2.5 * math.log10(max(r["sigma_sys_adopted"] * r["tau_cons_clean"], 1e-6)) for r in cal_v11["calibration_by_sep"]]
ax.plot(seps_a, dk1_ad, "o-", color="navy", lw=1.8, label="1σ PSF floor σ_sys (all 8 Audit)")
ax.plot(seps_a, dk1_cln, "s--", color="teal", lw=1.4, label="1σ PSF floor (no 2\" IR neighbor)")
ax.plot(seps_a, dk_tau, "^-", color="crimson", lw=1.8, label="Conservative τ_cons × σ_sys")
for pc in cal_v11["positive_control_binaries"]:
    if pc["rec_dK"] is not None:
        mk = "D" if pc["detected_above_tau_cons"] else "X"
        ax.scatter([pc["true_gaia_sep_as"]], [pc["rec_dK"]], s=85, marker=mk, color="darkorange", edgecolors="k", zorder=10)
        ax.annotate(f"{pc['star_id'][-4:]}\nT={pc['peak_T_cal']:.1f}", (pc["true_gaia_sep_as"], pc["rec_dK"]),
                    textcoords="offset points", xytext=(6, -12), fontsize=7.5)
ax.invert_yaxis()
ax.set_xlabel("Separation (arcsec)")
ax.set_ylabel("Contrast ΔK (mag)")
ax.set_title("C. Empirical PSF Noise Floor & Known Binaries")
ax.legend(loc="lower right", fontsize=7.5)

fig.tight_layout()
fig.savefig(FIG_DIR / "fig1_cam3_layout_and_psf_calibration.png", dpi=150)
plt.close(fig)

# --- FIGURE 2: Target PSF Subtraction, Uninjected Scan, and +/- Injection Symmetry ---
maps = np.load(RES_DIR / "target_psf_fit_maps.npz")
t_sub = maps["t_sub"]
t_mod = maps["t_mod"]
t_res = maps["t_resid"]
ext = [-20 * 0.20158, 20 * 0.20158, -20 * 0.20158, 20 * 0.20158]

fig, axes = plt.subplots(1, 4, figsize=(16.5, 4.1))
im0 = axes[0].imshow(np.arcsinh(t_sub / 100.0), origin="lower", extent=ext, cmap="inferno")
axes[0].set_xlim(-2.5, 2.5); axes[0].set_ylim(-2.5, 2.5)
axes[0].set_title("A. EPIC 211904757 Data (arcsinh)")
axes[0].set_xlabel("ΔX_det (arcsec, +S)"); axes[0].set_ylabel("ΔY_det (arcsec, +E)")

im1 = axes[1].imshow(t_res / np.max(t_mod) * 100.0, origin="lower", extent=ext, cmap="RdBu_r", vmin=-4.0, vmax=4.0)
for r_c in [0.5, 1.0, 2.0]:
    circ = plt.Circle((0, 0), r_c, fill=False, ls="--", color="k", lw=0.8, alpha=0.6)
    axes[1].add_patch(circ)
axes[1].set_xlim(-2.5, 2.5); axes[1].set_ylim(-2.5, 2.5)
axes[1].set_title("B. Hybrid v1.1 Residual (% peak)")
axes[1].set_xlabel("ΔX_det (arcsec)")
cb1 = fig.colorbar(im1, ax=axes[1], pad=0.02); cb1.set_label("% of peak")

# Panel C: Uninjected calibrated T_iso across (sep, PA)
piv_T = uninj_df.pivot(index="pa_deg", columns="sep_arcsec", values="T_iso")
im2 = axes[2].imshow(piv_T.values, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-3.5, vmax=3.5)
axes[2].set_xticks(range(len(SEPS_ARCSEC)))
axes[2].set_xticklabels([f"{s:.2f}" for s in SEPS_ARCSEC], rotation=60, fontsize=7.5)
axes[2].set_yticks(range(0, len(PAS_DEG), 2))
axes[2].set_yticklabels([f"{int(p)}°" for p in PAS_DEG[::2]])
axes[2].set_xlabel("Separation (arcsec)")
axes[2].set_ylabel("Celestial PA (deg E of N)")
axes[2].set_title("C. Uninjected Target T_cal (max |T|=0.84)")
cb2 = fig.colorbar(im2, ax=axes[2], pad=0.02); cb2.set_label("Calibrated T_iso")

# Panel D: + vs - Injection Throughput & Asymmetry Diagnostic
ax = axes[3]
tp_p = [grid_df[(grid_df["sep_arcsec"] == s) & (grid_df["delta_K"] == 2.5)]["tput_plus"].median() for s in SEPS_ARCSEC]
tp_m = [grid_df[(grid_df["sep_arcsec"] == s) & (grid_df["delta_K"] == 2.5)]["tput_minus"].median() for s in SEPS_ARCSEC]
tp_p15 = [grid_df[(grid_df["sep_arcsec"] == s) & (grid_df["delta_K"] == 1.5)]["tput_plus"].median() for s in SEPS_ARCSEC]
tp_old = [old_prior[s]["prior_azmed_tput"] for s in SEPS_ARCSEC]
ax.plot(SEPS_ARCSEC, tp_p, "o-", color="navy", lw=1.8, label="+c inj (ΔK=2.5)")
ax.plot(SEPS_ARCSEC, tp_m, "s--", color="crimson", lw=1.6, label="-c inj (ΔK=2.5)")
ax.plot(SEPS_ARCSEC, tp_p15, "^:", color="teal", lw=1.4, label="+c inj (ΔK=1.5)")
valid_old = [(s, v) for s, v in zip(SEPS_ARCSEC, tp_old) if pd.notna(v)]
if valid_old:
    ax.plot([x[0] for x in valid_old], [x[1] for x in valid_old], "x-", color="gray", lw=1.4, label="Prior Az-Med (ΔK=2.5)")
ax.set_ylim(0.0, 1.15)
ax.set_xlabel("Separation (arcsec)")
ax.set_ylabel("Refit Flux Throughput η")
ax.set_title("D. + / - Injection Refit Throughput")
ax.legend(loc="lower right", fontsize=7.5)

fig.tight_layout()
fig.savefig(FIG_DIR / "fig2_target_psf_subtraction_and_pm_inj.png", dpi=150)
plt.close(fig)

# --- FIGURE 3: PA-Dependent Completeness & Incremental Power vs Prior UKIRT ---
fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.8))

# Panel A: 2D Completeness Heatmap (sep x delta_K, PA-averaged conservative)
sub_req = grid_df[(grid_df["delta_K"] >= 1.5) & (grid_df["delta_K"] <= 5.0)]
piv_c = sub_req.pivot_table(index="delta_K", columns="sep_arcsec", values="comp_pa_cons", aggfunc="mean")
im = axes[0].imshow(piv_c.values * 100.0, origin="upper", aspect="auto", cmap="viridis", vmin=0, vmax=100)
axes[0].set_xticks(range(len(SEPS_ARCSEC)))
axes[0].set_xticklabels([f"{s:.2f}" for s in SEPS_ARCSEC], rotation=55, fontsize=7.5)
dks_req = sorted(piv_c.index.tolist())
axes[0].set_yticks(range(len(dks_req)))
axes[0].set_yticklabels([f"{d:.1f}" for d in dks_req])
for iy in range(len(dks_req)):
    for ix in range(len(SEPS_ARCSEC)):
        v = piv_c.values[iy, ix] * 100.0
        axes[0].text(ix, iy, f"{v:.0f}", ha="center", va="center", fontsize=6.8,
                     color="black" if v > 55 else "white", fontweight="bold" if v >= 90 else "normal")
axes[0].set_xlabel("Separation (arcsec)")
axes[0].set_ylabel("Companion Contrast ΔK (mag)")
axes[0].set_title("A. Conservative Completeness (%) (12-PA Mean)")
cb = fig.colorbar(im, ax=axes[0], pad=0.02); cb.set_label("Completeness (%)")

# Panel B: Direct Contrast Curves — New Hybrid v1.1 vs Prior Azimuthal-Median UKIRT
ax = axes[1]
def plot_valid(x, y, *args, **kwargs):
    pts = [(xi, yi) for xi, yi in zip(x, y) if yi is not None and pd.notna(yi)]
    if pts:
        ax.plot([p[0] for p in pts], [p[1] for p in pts], *args, **kwargs)

# Shade PA min-max band for 90% conservative
band_pts = [(r["sep_arcsec"], r["dK_90pct_pa_min"], r["dK_90pct_pa_max"]) for r in sum_rows if r["dK_90pct_pa_min"] is not None]
if band_pts:
    ax.fill_between([p[0] for p in band_pts], [p[1] for p in band_pts], [p[2] for p in band_pts],
                    color="navy", alpha=0.18, label="New 90% Cons. PA min–max")

plot_valid(SEPS_ARCSEC, [r["dK_90pct_cons"] for r in sum_rows], "o-", color="navy", lw=2.2, label="New 90% Cons. (all 8 Audit)")
plot_valid(SEPS_ARCSEC, [r["dK_50pct_cons"] for r in sum_rows], "o--", color="royalblue", lw=1.5, label="New 50% Cons.")
plot_valid(SEPS_ARCSEC, [r["dK_90pct_3sig"] for r in sum_rows], "^:", color="teal", lw=1.6, label="New 90% 3σ-cal.")
plot_valid(SEPS_ARCSEC, [r["dK_90pct_clean_aud_sens"] for r in sum_rows], "d-.", color="forestgreen", lw=1.4, label="New 90% (no 2\" IR field src)")
plot_valid(SEPS_ARCSEC, [r["prior_azmed_90pct_mawet5s"] for r in sum_rows], "s-", color="crimson", lw=2.0, label="Prior UKIRT Az-Med (Mawet 5σ)")
plot_valid(SEPS_ARCSEC, [r["prior_azmed_90pct_mawet3s"] for r in sum_rows], "s--", color="salmon", lw=1.5, label="Prior UKIRT Az-Med (Mawet 3σ)")

ax.set_xlim(0.20, 2.08)
ax.set_ylim(5.6, 1.0)
ax.set_xlabel("Separation (arcsec)")
ax.set_ylabel("Companion Contrast ΔK (mag)")
ax.set_title("B. Incremental Sensitivity vs Prior UKIRT Analysis")
ax.legend(loc="lower right", fontsize=7.0, framealpha=0.92)

# Panel C: PA-Dependent 90% Conservative Contrast at Key Separations (Polar-like Cartesian Profile)
ax = axes[2]
for sep_p, col_p in [(0.50, "crimson"), (0.75, "darkorange"), (1.00, "teal"), (1.50, "navy"), (2.00, "purple")]:
    s_df = grid_df[grid_df["sep_arcsec"] == sep_p]
    lims = []
    for pa in PAS_DEG:
        p_df = s_df[s_df["pa_deg"] == pa]
        l90 = interp_contrast_limit(p_df["delta_K"], p_df["comp_pa_cons"], 0.90)
        lims.append(l90 if l90 is not None else np.nan)
    ax.plot(PAS_DEG, lims, "o-", color=col_p, lw=1.6, label=f"ρ = {sep_p:.2f}\" ({sep_p*DIST_PC:.0f} au)")
ax.invert_yaxis()
ax.set_xlim(-10, 340)
ax.set_xticks(range(0, 360, 60))
ax.set_xlabel("Celestial Position Angle (deg E of N)")
ax.set_ylabel("90% Conservative Contrast Limit ΔK (mag)")
ax.set_title("C. PA-Dependent 90% Completeness Profile")
ax.legend(loc="lower right", fontsize=7.5)

fig.tight_layout()
fig.savefig(FIG_DIR / "fig3_pa_completeness_and_incremental_power.png", dpi=150)
plt.close(fig)
print("Generated 3 diagnostic figures in ./wfcam211/figures/")

# 4. Compute exact total transfer, disk usage, and SHA-256 manifest for ./wfcam211
net1 = json.loads((RAW_DIR / "network_log_step1.json").read_text())
net2 = json.loads((RAW_DIR / "network_log_step2.json").read_text())
ov = json.loads((RAW_DIR / "overlap_identity_check.json").read_text())
total_transfer_bytes = net1["total_transfer_bytes"] + net2["total_transfer_bytes"] + ov["epic_211905604_refetch_bytes"]

files_manifest = []
total_disk_bytes = 0
for p in sorted(ROOT.rglob("*")):
    if p.is_file() and p.name != "MANIFEST.json":
        b = p.stat().st_size
        total_disk_bytes += b
        sha = hashlib.sha256(p.read_bytes()).hexdigest()
        files_manifest.append({
            "path": str(p.relative_to(ROOT)),
            "bytes": b,
            "sha256": sha,
        })

free_gb = shutil.disk_usage(ROOT).free / (1024 ** 3)
manifest = {
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "protocol_version": lock["version"],
    "protocol_lock_sha256": lock["sha256"],
    "target_fits_readonly": {
        "path": "./image211/data/exofop_ukirt/211904757I-kc20160122.fits",
        "sha256": hashlib.sha256(Path("./image211/data/exofop_ukirt/211904757I-kc20160122.fits").read_bytes()).hexdigest(),
    },
    "resource_audit": {
        "wfcam211_disk_bytes": total_disk_bytes,
        "wfcam211_disk_mb": round(total_disk_bytes / 1e6, 3),
        "disk_limit_mb": 60.0,
        "total_network_transfer_bytes": total_transfer_bytes,
        "total_network_transfer_mb": round(total_transfer_bytes / 1e6, 3),
        "transfer_limit_mb": 250.0,
        "free_disk_gib": round(free_gb, 3),
        "free_disk_min_gib": 13.25,
    },
    "files_count": len(files_manifest),
    "files": files_manifest,
}
(ROOT / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(f"\nResource Audit: disk={manifest['resource_audit']['wfcam211_disk_mb']:.3f} MB (<=60 MB), "
      f"transfer={manifest['resource_audit']['total_network_transfer_mb']:.3f} MB (<=250 MB), "
      f"free_disk={manifest['resource_audit']['free_disk_gib']:.3f} GiB (>13.25 GiB)")
