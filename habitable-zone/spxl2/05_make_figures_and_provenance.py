"""Step 5: Generate publication-grade figures (./spxl2/figures/) and complete
machine-readable provenance manifest (./spxl2/provenance.json) with zero
machine-specific paths.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import resource
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spherex_l2_io as io_mod


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def make_fig1(cal_sum: dict, tgt_res: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=160)

    # Panel A: Band-by-band L2 ePSF vs DR1 Cube scatter
    ax = axes[0]
    bs = cal_sum["band_scatter_l2_vs_dr1_cube"]
    bands = [b for b in ["Band_2", "Band_3", "Band_4", "Band_5", "Band_6"] if b in bs]
    x = np.arange(len(bands))
    w = 0.22
    y_dr1 = [bs[b]["dr1_cube_mad_same_twin4_pct"] for b in bands]
    y_l2t = [bs[b]["l2_mad_twin4_pct"] for b in bands]
    y_l2m = [bs[b]["l2_mad_m2m3_10_pct"] for b in bands]
    y_km = [bs[b]["l2_mad_km13_pct"] for b in bands]

    ax.bar(x - 1.5 * w, y_dr1, width=w, color="#b0b8c4", edgecolor="#4a5568", label="DR1 Cube (same 4 twins)")
    ax.bar(x - 0.5 * w, y_l2t, width=w, color="#1f77b4", label="Native L2 ePSF (same 4 twins)")
    ax.bar(x + 0.5 * w, y_l2m, width=w, color="#2ca02c", label="Native L2 ePSF (all 10 M2-M3)")
    ax.bar(x + 1.5 * w, y_km, width=w, color="#ff7f0e", alpha=0.85, label="Native L2 ePSF (13 K-M1 field)")
    ax.set_xticks(x)
    ax.set_xticklabels([b.replace("_", " ") for b in bands], fontsize=9)
    ax.set_ylabel("Per-Channel Incremental MAD (%)")
    ax.set_title("A. Native L2 ePSF vs DR1 Cube Scatter")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.5, frameon=True, loc="upper left")

    # Panel B: 2MASS / AllWISE Broadband Cross-Calibration
    ax = axes[1]
    bb_names = ["J", "H", "Ks", "W1", "W2"]
    xb = np.arange(len(bb_names))
    xc_m = cal_sum["broadband_xcal_2mass_allwise"]["m2m3_10"]
    xc_k = cal_sum["broadband_xcal_2mass_allwise"]["km_cal_13"]
    tb = tgt_res["target_broadband_xcal"]

    ax.axhline(1.0, color="k", ls="--", lw=1.0, alpha=0.6)
    ax.axhspan(0.97, 1.03, color="#d0e8ff", alpha=0.35, label="±3% envelope")
    ax.errorbar(
        xb - 0.12, [xc_m[b]["median_ratio"] for b in bb_names],
        yerr=[xc_m[b]["mad_frac"] * xc_m[b]["median_ratio"] for b in bb_names],
        fmt="o", color="#1f77b4", capsize=3, label="10 M2-M3 controls (med ± MAD)",
    )
    ax.errorbar(
        xb + 0.0, [xc_k[b]["median_ratio"] for b in bb_names],
        yerr=[xc_k[b]["mad_frac"] * xc_k[b]["median_ratio"] for b in bb_names],
        fmt="s", color="#ff7f0e", capsize=3, label="13 K-M1 field controls",
    )
    ax.scatter(
        xb + 0.14, [tb[b]["ratio"] for b in bb_names],
        marker="*", s=120, color="#d62728", zorder=5, label="EPIC 211904757 (unblinded)",
    )
    ax.set_xticks(xb)
    ax.set_xticklabels(bb_names)
    ax.set_ylim(0.88, 1.12)
    ax.set_ylabel("SPHEREx Native L2 / Catalog Flux Ratio")
    ax.set_title("B. Absolute Broadband Cross-Calibration")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="lower right")

    # Panel C: Blinded 15.17" Neighbor Raw-Pixel Deblending Stress Test
    ax = axes[2]
    nb = cal_sum["neighbor_15p17as_raw_pixel_stress_test"]
    m_order = ["uncorrected_1src", "joint_2src_free", "joint_2src_sedprior", "joint_2src_fixedsed"]
    m_labels = ["Uncorr.\n1-src", "Joint 2-src\nFree", "Joint 2-src\nSED Prior", "Joint 2-src\nFixed SED"]
    rms_vals = [nb[m]["rms_inc_residual_pct"] for m in m_order]
    bias_vals = [abs(nb[m]["mean_bias_pct"]) for m in m_order]
    xm = np.arange(len(m_order))
    colors = ["#d62728" if m == "uncorrected_1src" else ("#2ca02c" if m == cal_sum["primary_joint_psf_method"] else "#4c72b0") for m in m_order]
    ax.bar(xm - 0.16, rms_vals, width=0.32, color=colors, label="Incremental Residual RMS (%)")
    ax.bar(xm + 0.16, bias_vals, width=0.32, color="#aaaaaa", edgecolor="#333333", label="|Mean Bias| (%)")
    for i, rv in enumerate(rms_vals):
        ax.text(i - 0.16, rv + max(rms_vals) * 0.03, f"{rv:.3f}%", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(xm)
    ax.set_xticklabels(m_labels, fontsize=8.5)
    ax.set_ylim(0, max(rms_vals) * 1.24)
    ax.set_ylabel("Incremental Residual Error (%)")
    ax.set_title("C. Blinded Raw-Pixel 15.17\" Neighbor Stress Test")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper right")

    fig.tight_layout()
    fig.savefig("spxl2/figures/fig1_l2_vs_dr1_cube_and_psf.png", dpi=160)
    plt.close(fig)


def make_fig2(inj_df: pd.DataFrame, cal_sum: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=160)
    s211_pow = pd.read_csv("spherex211/results/injection_recovery_power.csv")

    # Panel A: Blinded Raw-Pixel LOO-CV SNR vs Mass (1, 5, 8 Gyr) + DR1 Cube baseline
    ax = axes[0]
    for age, col, ls in [(1.0, "#ff7f0e", "--"), (5.0, "#1f77b4", "-"), (8.0, "#2ca02c", ":")]:
        sub = inj_df[np.abs(inj_df["age_gyr"] - age) < 0.01].sort_values("m2_msun")
        ax.plot(sub["m2_msun"], sub["snr_loo_raw_pixel"], marker="o", ms=4.5, lw=1.8, color=col, ls=ls, label=f"Native L2 Raw-Pix LOO ({int(age)} Gyr)")
    s5 = s211_pow[np.abs(s211_pow["age_gyr"] - 5.0) < 0.01].sort_values("m2_msun")
    ax.plot(s5["m2_msun"], s5["snr_dr1_emp_loo"], marker="x", ms=5, lw=1.5, color="#7f7f7f", ls="-.", label="Prior DR1 Cube LOO (5 Gyr)")
    ax.plot(s5["m2_msun"], s5["snr_future_l2_yr1"], marker=".", ms=4, lw=1.1, color="#aaaaaa", ls=":", label="spherex211 uncorr. Yr1 L2 forecast")
    ax.axhline(3.5, color="#d62728", ls="--", lw=1.0, alpha=0.7, label="3.5σ detection criterion")
    ax.set_xlabel(r"Companion Mass $M_2$ ($M_\odot$)")
    ax.set_ylabel("Blinded LOO-CV Incremental SNR (σ)")
    ax.set_title("A. Raw-Pixel Companion SNR: L2 ePSF vs DR1 Cube")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper left")

    # Panel B: Signed +1x (brightening/companion) vs -1x (dimming/anti) vs 0x (null) Z shifts at 5 Gyr
    ax = axes[1]
    sub5 = inj_df[np.abs(inj_df["age_gyr"] - 5.0) < 0.01].sort_values("m2_msun")
    ax.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax.fill_between(
        sub5["m2_msun"],
        sub5["z_null_mean"] - sub5["z_null_sd"],
        sub5["z_null_mean"] + sub5["z_null_sd"],
        color="#cccccc", alpha=0.45, label="Null 0× control (±1σ LOO-CV)",
    )
    ax.plot(sub5["m2_msun"], sub5["z_pos_mean"], marker="^", color="#1f77b4", lw=1.8, label="+1× Companion raw-pixel inj.")
    ax.plot(sub5["m2_msun"], sub5["z_neg_mean"], marker="v", color="#d62728", lw=1.8, label="-1× Opposite-sign (dimming) inj.")
    ax.set_xlabel(r"Companion Mass $M_2$ ($M_\odot$)")
    ax.set_ylabel("Mean LOO-CV Matched-Filter Z (σ)")
    ax.set_ylim(-1.85, 2.15)
    ax.set_title("B. Signed Symmetry: +1× vs -1× Raw-Pixel Injections")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper left")

    # Panel C: Raw-Pixel Empirical TPR at FPR=5% vs Power Criterion (80%)
    ax = axes[2]
    for age, col, ls in [(1.0, "#ff7f0e", "--"), (5.0, "#1f77b4", "-"), (8.0, "#2ca02c", ":")]:
        sub = inj_df[np.abs(inj_df["age_gyr"] - age) < 0.01].sort_values("m2_msun")
        ax.plot(sub["m2_msun"], 100.0 * sub["tpr_raw_pixel_fpr05"], marker="o", ms=4.5, lw=1.8, color=col, ls=ls, label=f"Native L2 ({int(age)} Gyr)")
    ax.plot(s5["m2_msun"], 100.0 * s5["emp_tpr_fpr05_dr1"], marker="x", ms=5, lw=1.5, color="#7f7f7f", ls="-.", label="Prior DR1 Cube (5 Gyr)")
    ax.axhline(80.0, color="#d62728", ls="--", lw=1.1, label="Pre-registered 80% power gate")
    ax.set_xlabel(r"Companion Mass $M_2$ ($M_\odot$)")
    ax.set_ylabel("Empirical TPR at FPR = 5% (%)")
    ax.set_ylim(-5, 108)
    ax.set_title("C. Blinded Raw-Pixel Exclusion Power Gate")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="lower right")

    fig.tight_layout()
    fig.savefig("spxl2/figures/fig2_raw_pixel_injection_recovery.png", dpi=160)
    plt.close(fig)


def make_fig3(spec_df: pd.DataFrame, fm: dict, tgt_res: dict) -> None:
    fig, axes = plt.subplots(3, 1, figsize=(12.5, 9.8), dpi=160, gridspec_kw={"height_ratios": [1.1, 1.3, 0.85]})

    wave = spec_df["wave_um"].values
    act = spec_df["is_active"].values
    good_idx = fm["good_idx"].astype(int)
    w_g = wave[good_idx]
    Y_ctrl_null = fm["Y_m2m3_null_raw"].astype(np.float64)
    mu = fm["mu_m2m3"].astype(np.float64)
    ctrl_diff = 100.0 * (Y_ctrl_null - mu[None, :])
    ctrl_p16 = np.nanpercentile(ctrl_diff, 16, axis=0)
    ctrl_p84 = np.nanpercentile(ctrl_diff, 84, axis=0)
    ctrl_p05 = np.nanpercentile(ctrl_diff, 5, axis=0)
    ctrl_p95 = np.nanpercentile(ctrl_diff, 95, axis=0)

    # Panel A: Full flux spectrum (Native L2 ePSF vs DR1 Cube + 2MASS/WISE)
    ax = axes[0]
    s211_sp = pd.read_csv("spherex211/results/target_spectrum_table.csv")
    ax.plot(s211_sp["wavelength_um"], s211_sp["flux_sub_ap1p50_mjy"], color="#bbbbbb", lw=1.0, alpha=0.8, label="Prior spherex211 DR1 Cube (sub_ap1p50)")
    ax.errorbar(
        wave, spec_df["flux_primary_mjy"], yerr=spec_df["err_cons_mjy"],
        fmt="o-", ms=3.2, lw=1.2, color="#1f77b4", ecolor="#8ab8e6", capsize=1.5,
        label=f"Native L2 ePSF ({tgt_res['primary_joint_psf_method']})",
    )
    ax.plot(wave, spec_df["flux_joint_free_mjy"], color="#ff7f0e", lw=0.9, ls="--", alpha=0.8, label="Native L2 ePSF (joint_2src_free)")
    bb_c = {"J": 1.235, "H": 1.662, "Ks": 2.159, "W1": 3.3526, "W2": 4.6028}
    tb = tgt_res["target_broadband_xcal"]
    ax.scatter([bb_c[b] for b in bb_c], [tb[b]["catalog_mjy"] for b in bb_c], marker="D", s=45, color="#d62728", zorder=5, label="2MASS / AllWISE static catalog")
    ax.set_ylabel("Flux Density (mJy)")
    ax.set_xlim(0.72, 5.05)
    ax.set_title("A. Unblinded EPIC 211904757 Static SPHEREx DR1 Native L2 Spectrum vs DR1 Cube")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2, loc="upper right")

    # Panel B: Strictly Incremental Residual vs Controls & Companion Templates
    ax = axes[1]
    ax.axhline(0.0, color="k", lw=0.9, alpha=0.5)
    ax.fill_between(w_g, ctrl_p05, ctrl_p95, color="#d9e6f2", alpha=0.5, label="10 M2-M3 controls (5th–95th pct)")
    ax.fill_between(w_g, ctrl_p16, ctrl_p84, color="#9fc5e8", alpha=0.55, label="10 M2-M3 controls (16th–84th pct)")
    tgt_diff_pct = 100.0 * spec_df.loc[good_idx, "diff_vs_m2m3_ctrl"].values
    tgt_err_pct = 100.0 * (spec_df.loc[good_idx, "err_cons_mjy"].values / np.maximum(spec_df.loc[good_idx, "flux_primary_mjy"].values, 1e-6))
    ax.errorbar(w_g, tgt_diff_pct, yerr=tgt_err_pct, fmt="o", ms=3.5, color="#111111", ecolor="#666666", lw=0.9, capsize=1.5, label="EPIC 211904757 (Δr_inc vs M2-M3 controls)")

    ages = fm["comp_ages"]
    masses = fm["comp_masses"]
    tmpls = fm["comp_templates_shifted"]
    for m_show, col, ls in [(0.070, "#9467bd", ":"), (0.090, "#2ca02c", "--"), (0.120, "#d62728", "-")]:
        idx_h = int(np.where((np.abs(ages - 5.0) < 0.01) & (np.abs(masses - m_show) < 0.001))[0][0])
        ax.plot(w_g, 100.0 * tmpls[idx_h], color=col, ls=ls, lw=1.6, label=f"Model +{m_show:.3f} Msun (5 Gyr)")

    mol_spans = [("H2O", 1.33, 1.50), ("H2O", 1.80, 2.02), ("CO", 2.28, 2.40), ("H2O", 2.55, 2.95), ("CH4", 3.20, 3.50), ("L/T 4µm", 3.85, 4.25), ("CO", 4.55, 4.95)]
    for lbl, x0, x1 in mol_spans:
        ax.axvspan(x0, x1, color="#ffe8cc", alpha=0.28)
        ax.text(0.5 * (x0 + x1), 7.8, lbl, ha="center", va="top", fontsize=7.5, color="#8c4a00")

    ax.set_xlim(1.05, 5.05)
    ax.set_ylim(-9.0, 9.0)
    ax.set_ylabel("Incremental Residual (%)")
    ax.set_title("B. Strictly Incremental Differential Spectrum (Orthogonal to J, H, Ks, W1, W2 & Optical LAMOST)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, ncol=3, loc="lower left")

    # Panel C: Joint-PSF Method Difference & 16" Neighbor Broadband Check
    ax = axes[2]
    diff_free = 100.0 * (spec_df.loc[good_idx, "flux_joint_free_mjy"].values - spec_df.loc[good_idx, "flux_primary_mjy"].values) / np.maximum(spec_df.loc[good_idx, "flux_primary_mjy"].values, 1e-6)
    diff_fix = 100.0 * (spec_df.loc[good_idx, "flux_joint_fixedsed_mjy"].values - spec_df.loc[good_idx, "flux_primary_mjy"].values) / np.maximum(spec_df.loc[good_idx, "flux_primary_mjy"].values, 1e-6)
    diff_unc = 100.0 * (spec_df.loc[good_idx, "flux_uncorrected_1src_mjy"].values - spec_df.loc[good_idx, "flux_primary_mjy"].values) / np.maximum(spec_df.loc[good_idx, "flux_primary_mjy"].values, 1e-6)
    ax.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax.plot(w_g, diff_unc, color="#d62728", lw=1.2, alpha=0.8, label="Uncorrected 1-src − Primary (%)")
    ax.plot(w_g, diff_free, color="#ff7f0e", lw=1.2, label="Joint 2-src Free − Primary (%)")
    ax.plot(w_g, diff_fix, color="#2ca02c", lw=1.2, ls="--", label="Joint 2-src Fixed-SED − Primary (%)")
    ax.set_xlim(1.05, 5.05)
    ax.set_ylim(-2.5, 4.5)
    ax.set_xlabel("Wavelength (µm)")
    ax.set_ylabel("Flux Difference (%)")
    ax.set_title("C. 15.17\" SE Neighbor Joint-ePSF Deblending Impact Across Methods")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=3, loc="upper right")

    fig.tight_layout()
    fig.savefig("spxl2/figures/fig3_unblinded_target_spectrum.png", dpi=160)
    plt.close(fig)


def make_fig4(grid_df: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.0), dpi=160)
    sub5 = grid_df[np.abs(grid_df["age_gyr"] - 5.0) < 0.01].sort_values("m2_msun")
    m = sub5["m2_msun"].values

    # Panel A: Signed Matched-Filter Z (Target vs Real M2-M3 Controls & Robustness Variants)
    ax = axes[0]
    ax.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax.fill_between(m, sub5["ctrl_null_z_min"], sub5["ctrl_null_z_max"], color="#d9e6f2", alpha=0.65, label="10 M2-M3 controls LOO-CV null range")
    ax.plot(m, sub5["target_z_primary"], marker="o", ms=5.5, lw=2.0, color="#1f77b4", label="Target Primary (joint_2src)")
    ax.plot(m, sub5["target_z_joint_free"], marker="s", ms=4.5, lw=1.3, ls="--", color="#ff7f0e", label="Target joint_2src_free")
    ax.plot(m, sub5["target_z_joint_fixedsed"], marker="^", ms=4.5, lw=1.3, ls=":", color="#2ca02c", label="Target joint_2src_fixedsed")
    ax.plot(m, sub5["target_z_anti_dimming"], marker="v", ms=4.0, lw=1.1, ls="-.", color="#9467bd", alpha=0.85, label="Target opposite-sign (-1× dimming)")
    ax.axhline(3.5, color="#d62728", ls="--", lw=1.0, label="+3.5σ detection gate")
    ax.set_xlabel(r"Companion Mass $M_2$ ($M_\odot$, Age = 5 Gyr)")
    ax.set_ylabel("Signed Matched-Filter Z (σ)")
    ax.set_title("A. Unblinded Signed Matched-Filter Z vs Control Nulls")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper right")

    # Panel B: Out-of-Sample Empirically Calibrated Incremental LR vs Raw LR & Prior DR1 Cube
    ax = axes[1]
    ax.axhline(1.0, color="#7f7f7f", ls=":", lw=1.4, label="Prior DR1 Cube (spherex211: LR = 1.00)")
    ax.axhline(0.10, color="#d62728", ls="--", lw=1.1, label="Exclusion threshold (LR < 0.10 & Power ≥ 80%)")
    for age, col, mk in [(1.0, "#ff7f0e", "s"), (5.0, "#1f77b4", "o"), (8.0, "#2ca02c", "^")]:
        sa = grid_df[np.abs(grid_df["age_gyr"] - age) < 0.01].sort_values("m2_msun")
        ax.plot(sa["m2_msun"], sa["target_lr_emp_bounded"], marker=mk, ms=5, lw=1.8, color=col, label=f"Emp-bounded LR_inc ({int(age)} Gyr)")
    ax.plot(m, sub5["target_lr_raw_t8"], marker="x", ms=5, lw=1.1, ls="--", color="#1f77b4", alpha=0.55, label="Raw Student-t(ν=8) LR (5 Gyr)")
    ax.plot(m, sub5["lr_emp_calibration_floor"], lw=1.2, ls="-.", color="#000000", alpha=0.65, label="Out-of-sample LOO-CV null LR floor (5 Gyr)")
    ax.set_yscale("log")
    ax.set_ylim(0.02, 5.0)
    ax.set_xlabel(r"Companion Mass $M_2$ ($M_\odot$)")
    ax.set_ylabel(r"Incremental Likelihood Ratio $\mathrm{LR}_{\rm inc}$")
    ax.set_title("B. Out-of-Sample Calibrated Incremental Companion LR")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.3, loc="lower left")

    fig.tight_layout()
    fig.savefig("spxl2/figures/fig4_unblinded_z_and_lr_constraints.png", dpi=160)
    plt.close(fig)


def main() -> None:
    io_mod.assert_disk_ok()
    os.makedirs("spxl2/figures", exist_ok=True)

    with open("spxl2/results/control_calibration_summary.json") as f:
        cal_sum = json.load(f)
    with open("spxl2/results/target_unblinded_results.json") as f:
        tgt_res = json.load(f)
    inj_df = pd.read_csv("spxl2/results/raw_pixel_injection_recovery.csv")
    grid_df = pd.read_csv("spxl2/results/target_lr_and_z_grid.csv")
    spec_df = pd.read_csv("spxl2/results/target_spectrum_table.csv")
    fm = np.load("spxl2/results/frozen_l2_model.npz", allow_pickle=True)

    make_fig1(cal_sum, tgt_res)
    make_fig2(inj_df, cal_sum)
    make_fig3(spec_df, fm, tgt_res)
    make_fig4(grid_df)
    print("Generated all 4 publication figures in ./spxl2/figures/")

    # Build complete relative-path-only provenance manifest
    inventory = {}
    total_bytes = 0
    for root, _, files in sorted(os.walk("spxl2")):
        for fn in sorted(files):
            rel = os.path.join(root, fn).replace("\\", "/")
            if rel == "spxl2/provenance.json":
                continue
            sz = int(os.path.getsize(rel))
            total_bytes += sz
            inventory[rel] = {"bytes": sz, "sha256": sha256_file(rel)}

    # Sum exact network transfer across Phase A + Phase B + Target
    net_summary = {}
    tot_net_bytes = 0
    tot_reqs = 0
    for name, mp in [
        ("phase_a_calibrations_and_cohort_a", "spxl2/data/phase_a_manifest.json"),
        ("phase_b_cohort_b", "spxl2/data/phase_b_manifest.json"),
        ("target_unblinded", "spxl2/data/target_fetch_manifest.json"),
    ]:
        if os.path.isfile(mp):
            with open(mp) as f:
                m = json.load(f)
            if name == "phase_a_calibrations_and_cohort_a":
                b = int(m["network_stats"]["total_bytes"])
                rq = int(m["network_stats"]["total_requests"])
                rate = float(m["network_stats"]["mean_req_per_sec"])
            elif name == "phase_b_cohort_b":
                # phase_b_manifest limiter initialized with phase_a bytes
                with open("spxl2/data/phase_a_manifest.json") as fa:
                    pa_b = int(json.load(fa)["network_stats"]["total_bytes"])
                b = max(0, int(m["network_stats"]["total_bytes"]) - pa_b)
                rq = int(m["network_stats"]["total_requests"])
                rate = float(m["network_stats"]["mean_req_per_sec"])
            else:
                b = int(m["target_only_bytes"])
                rq = int(m["network_stats"]["total_requests"])
                rate = float(m["network_stats"]["mean_req_per_sec"])
            tot_net_bytes += b
            tot_reqs += rq
            net_summary[name] = {"bytes": b, "mb": round(b / 1e6, 3), "requests": rq, "mean_req_per_sec": rate}

    free_gib, used_mib = io_mod.assert_disk_ok()
    prov = {
        "schema_version": "spxl2-provenance-1.0",
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "workspace_relative_root": "./spxl2",
        "machine_specific_paths_included": False,
        "design_lock_sha256": sha256_file("spxl2/DESIGN_LOCK.json"),
        "freeze_manifest_sha256": sha256_file("spxl2/FREEZE_MANIFEST.json"),
        "offline_replay_command": "source env.sh && python3 spxl2/04_unblind_target_and_test.py --offline-replay",
        "resource_accounting": {
            "total_network_bytes": tot_net_bytes,
            "total_network_gb": round(tot_net_bytes / 1e9, 4),
            "network_cap_gb": 2.2,
            "total_archive_requests": tot_reqs,
            "max_stream_concurrency": 2,
            "max_observed_req_per_sec": max((v["mean_req_per_sec"] for v in net_summary.values()), default=0.0),
            "archive_rate_cap_req_per_sec": 1.4,
            "retained_disk_mib": round(used_mib, 3),
            "disk_cap_mib": 100.0,
            "free_disk_gib": round(free_gib, 3),
            "min_free_disk_gib": 12.4,
            "peak_rss_mb_step5": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 ** 2), 1),
            "rss_cap_gib": 0.85,
            "network_breakdown": net_summary,
        },
        "file_inventory": inventory,
    }
    with open("spxl2/provenance.json", "w") as f:
        json.dump(prov, f, indent=2, sort_keys=True)
    print(f"Wrote spxl2/provenance.json ({len(inventory)} files, retained={used_mib:.2f} MiB, total_net={tot_net_bytes/1e9:.4f} GB)")


if __name__ == "__main__":
    main()
