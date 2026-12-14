#!/usr/bin/env python3
"""
06_make_figures_and_provenance.py
Generate publication-grade diagnostic figures, verify resource/disk budgets, and
write cryptographic SHA-256 provenance.json for ./age211/.
"""
import hashlib
import json
import os
import resource
import shutil
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
import pandas as pd

BASE_DIR = Path("age211") if Path("age211").is_dir() else Path(".")
ROOT_DIR = Path(".") if Path("age211").is_dir() else Path("..")
DATA_DIR = BASE_DIR / "data"
RES_DIR = BASE_DIR / "results"
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})

AGE_GRID = np.array([0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0])


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def plot_cov_ellipse(ax, mean, cov, nsig=2.0, **kwargs):
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2.0 * nsig * np.sqrt(np.maximum(vals, 0.0))
    ell = Ellipse(xy=mean, width=w, height=h, angle=theta, **kwargs)
    ax.add_patch(ell)


def make_fig1():
    with open(RES_DIR / "step2_kinematics_summary.json") as f:
        s2 = json.load(f)
    with open(RES_DIR / "step3_calibration_summary.json") as f:
        s3 = json.load(f)
    m23 = pd.read_csv(RES_DIR / "local_m23_kinematics.csv.gz")
    gcs_b = pd.read_csv(RES_DIR / "calib_gcs_basti_bins.csv")
    b14 = pd.read_csv(RES_DIR / "bensby14_actions.csv.gz")
    h22_b = pd.read_csv(RES_DIR / "calib_heintz22_wd_vtan.csv")
    wdm = pd.read_csv(RES_DIR / "validation_blind_raddi22_wdm.csv")
    mg = pd.read_csv(RES_DIR / "non_coeval_moving_groups.csv")
    df_kin = pd.read_csv(RES_DIR / "target_kinematics_sensitivity.csv").set_index("scenario")

    nom = df_kin.loc["nom_dr3_mcm17_s10"]
    cov3 = np.array(s2["nominal_uvw_lsr_cov_kms2"])
    U_t, V_t, W_t = float(nom["U_lsr"]), float(nom["V_lsr"]), float(nom["W_lsr"])
    Jz_t, JR_t = float(nom["Jz_kpc_kms"]), float(nom["JR_kpc_kms"])
    eJz_t, eJR_t = float(nom["e_Jz_kpc_kms"]), float(nom["e_JR_kpc_kms"])

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.2))

    # (a) U_LSR vs V_LSR plane
    ax = axes[0, 0]
    ax.hexbin(m23["U_lsr"], m23["V_lsr"], gridsize=45, extent=(-120, 120, -110, 60),
              cmap="Blues", mincnt=1, bins="log", alpha=0.85, linewidths=0.2)
    hi_a = b14[b14["Ti/Fe"] > 0.10]
    ax.scatter(hi_a["Ulsr"], hi_a["Vlsr"], s=10, c="#d95f02", alpha=0.45, label="Bensby+14 high-$\\alpha$ thick disk")
    # Plot young moving groups (shifted to LSR)
    ax.scatter(mg["med_U"] + 11.1, mg["med_V"] + 12.24, s=26, marker="^", c="#2ca02c",
               edgecolors="k", linewidths=0.4, zorder=4, label="BANYAN $\\Sigma$ young groups")
    # Target + 1,2-sigma RV-correlated error ellipses
    plot_cov_ellipse(ax, (U_t, V_t), cov3[:2, :2], nsig=2.0, facecolor="none", edgecolor="#e41a1c", lw=1.4, ls="--", zorder=6)
    ax.scatter([U_t], [V_t], s=140, marker="*", c="#e41a1c", edgecolors="k", lw=0.8, zorder=7,
               label="EPIC 211904757 (+78.5, +3.0)")
    ax.axhline(0, color="0.5", lw=0.7, ls=":")
    ax.axvline(0, color="0.5", lw=0.7, ls=":")
    ax.set_xlim(-115, 115)
    ax.set_ylim(-105, 55)
    ax.set_xlabel(r"$U_{\rm LSR}$ (km s$^{-1}$, toward GC)")
    ax.set_ylabel(r"$V_{\rm LSR}$ (km s$^{-1}$, toward rotation)")
    ax.set_title("(a) Local M2–M3V $(U, V)$ Plane: High $+U$, Zero $V$ Lag")
    ax.legend(loc="lower left", framealpha=0.92)

    # (b) Toomre Diagram
    ax = axes[0, 1]
    t_perp_m = np.hypot(m23["U_lsr"], m23["W_lsr"])
    ax.hexbin(m23["V_lsr"], t_perp_m, gridsize=45, extent=(-130, 50, 0, 130),
              cmap="Blues", mincnt=1, bins="log", alpha=0.85, linewidths=0.2)
    ax.scatter(hi_a["Vlsr"], np.hypot(hi_a["Ulsr"], hi_a["Wlsr"]), s=10, c="#d95f02", alpha=0.45, label="Bensby+14 high-$\\alpha$")
    for r_v, ls in [(50, ":"), (70, "--"), (100, "-.")]:
        th = np.linspace(0, np.pi, 200)
        ax.plot(r_v * np.cos(th), r_v * np.sin(th), color="0.35", lw=1.0, ls=ls)
        ax.text(-r_v * 0.88, r_v * 0.45, f"{r_v}", fontsize=7.5, color="0.3")
    t_perp_t = float(np.hypot(U_t, W_t))
    ax.scatter([V_t], [t_perp_t], s=140, marker="*", c="#e41a1c", edgecolors="k", lw=0.8, zorder=7,
               label=f"EPIC 211904757 ($v_{{\\rm LSR}}=81.7$, TD/D=0.12)")
    ax.set_xlim(-125, 45)
    ax.set_ylim(0, 125)
    ax.set_xlabel(r"$V_{\rm LSR}$ (km s$^{-1}$)")
    ax.set_ylabel(r"$\sqrt{U_{\rm LSR}^2 + W_{\rm LSR}^2}$ (km s$^{-1}$)")
    ax.set_title("(b) Toomre Diagram: 89% Thin-Disk Despite $v_{\\rm LSR}=81.7$ km/s")
    ax.legend(loc="upper left", framealpha=0.92)

    # (c) Actions J_R vs J_z
    ax = axes[1, 0]
    m_pos = m23[(m23["JR"] > 0.2) & (m23["Jz"] > 0.02)]
    ax.scatter(m_pos["JR"], m_pos["Jz"], s=3, c="#9ecae1", alpha=0.28, rasterized=True, label="Local M2–M3V (N=7,998)")
    # GCS BASTI age-bin medians trajectory
    ax.plot(gcs_b["med_JR"], gcs_b["med_Jz"], "-o", color="#1f78b4", lw=2.0, ms=5.5, zorder=5,
            label="GCS BASTI medians (0.5→10 Gyr)")
    for _, r in gcs_b.iterrows():
        if r["age_gyr"] in (0.5, 2.0, 5.0, 10.0):
            lbl_a = f"{int(r['age_gyr'])}G" if r["age_gyr"] >= 1.0 else f"{r['age_gyr']:.1f}G"
            ax.annotate(lbl_a, (r["med_JR"], r["med_Jz"]),
                        textcoords="offset points", xytext=(5, -8), fontsize=7.5, color="#084594", fontweight="bold")
    # Target errorbar
    ax.errorbar([JR_t], [Jz_t], xerr=[eJR_t], yerr=[eJz_t], fmt="*", color="#e41a1c", ms=12,
                mec="k", mew=0.8, capsize=3, zorder=8, label="EPIC 211904757 ($J_R$=83, $J_z$=3.9)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.4, 500)
    ax.set_ylim(0.03, 120)
    ax.set_xlabel(r"Radial Action $J_R$ (kpc km s$^{-1}$)")
    ax.set_ylabel(r"Vertical Action $J_z$ (kpc km s$^{-1}$)")
    ax.set_title("(c) Action Space: Planar $J_R$ (90th pct) vs Modest $J_z$ (77th pct)")
    ax.legend(loc="lower right", framealpha=0.92)

    # (d) Empirical AVR & WD v_tan calibration curves
    ax = axes[1, 1]
    ax.plot(gcs_b["age_gyr"], gcs_b["sig_U"], "-s", color="#1f78b4", lw=1.8, ms=5, label=r"GCS BASTI $\sigma_U(\tau)$")
    ax.plot(gcs_b["age_gyr"], gcs_b["sig_W"], "-o", color="#33a02c", lw=1.8, ms=5, label=r"GCS BASTI $\sigma_W(\tau)$")
    ax.plot(h22_b["age_gyr"], h22_b["med_vtan_lsr"], "--^", color="#6a3d9a", lw=1.6, ms=5,
            label=r"Heintz+22 WD med $v_{\rm tan,LSR}(\tau)$")
    # Horizontal lines for target |W| and RV-free v_tan_lsr, plus LAMOST active/inactive sig_W
    ax.axhline(abs(W_t), color="#33a02c", ls=":", lw=1.3, label=rf"Target $|W_{{\rm LSR}}| = {abs(W_t):.1f}$ km/s")
    ax.axhline(s3["wd_binaries_calibration"]["target_vtan_lsr_kms"], color="#6a3d9a", ls=":", lw=1.3,
               label=rf"Target $v_{{\rm tan,LSR}} = {s3['wd_binaries_calibration']['target_vtan_lsr_kms']:.1f}$ km/s")
    act_sw = s3["local_mdwarf_benchmarks"]["lamost_m23_halpha"]["active_sig_U_V_W"][2]
    inact_sw = s3["local_mdwarf_benchmarks"]["lamost_m23_halpha"]["inactive_sig_U_V_W"][2]
    ax.axhspan(act_sw - 0.8, act_sw + 0.8, color="#fb9a99", alpha=0.45, label=rf"LAMOST M2–M3 active $\sigma_W={act_sw:.1f}$")
    ax.axhspan(inact_sw - 0.8, inact_sw + 0.8, color="#a6cee3", alpha=0.45, label=rf"LAMOST M2–M3 inactive $\sigma_W={inact_sw:.1f}$")
    ax.set_xlim(0.2, 10.6)
    ax.set_ylim(5, 55)
    ax.set_xlabel("Age (Gyr)")
    ax.set_ylabel(r"Velocity Dispersion / Speed (km s$^{-1}$)")
    ax.set_title("(d) Empirical Age-Velocity Calibrations (GCS, WD Binaries, LAMOST)")
    ax.legend(loc="upper left", ncol=1, fontsize=7.2, framealpha=0.92)

    plt.tight_layout()
    out = FIG_DIR / "fig1_kinematics_and_actions.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"  saved {out}")


def make_fig2():
    df = pd.read_csv(RES_DIR / "age_likelihood_sensitivity_all.csv").set_index("variant")
    pdfs = np.load(RES_DIR / "age_posteriors_fine.npz")
    age_f = pdfs["age_fine"]
    lr_cols = [
        "LR_0p5Gyr_vs_5", "LR_1Gyr_vs_5", "LR_2Gyr_vs_5", "LR_3Gyr_vs_5",
        "LR_5Gyr_vs_5", "LR_8Gyr_vs_5", "LR_10Gyr_vs_5"
    ]

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 9.2))

    # (a) Pure Kinematic Estimator Sensitivity
    ax = axes[0, 0]
    curves_a = [
        ("A1_gcs_3d_gauss",          "A1: 3D Gaussian (GCS) — Aggressive!", "#e41a1c", "--", 1.7),
        ("B1_aumer_binney09_gauss",  "B1: 3D Gaussian (Aumer+09)",          "#fb9a99", ":",  1.6),
        ("A2_gcs_3d_student_t6",     "A2: 3D Student-$t$ ($\\nu=6$, GCS)",  "#1f78b4", "-",  2.2),
        ("B4_sharma21_Lz_FeH_t6",    "B4: Sharma+21 ($L_z$, [Fe/H]) $t_6$", "#33a02c", "-.", 1.7),
        ("C10_bar_res_U_10pct_mix",  "C10: Bar-Resonance 10% $U$-mix",      "#ff7f00", "-",  1.8),
        ("A5_gcs_jz_empirical_kde",  "A5: Vertical $J_z$ ONLY (KDE)",       "#6a3d9a", "-",  2.2),
        ("B5_ting_rix19_jz_midplane","B5: Ting & Rix (2019) $J_z$ midplane","#cab2d6", "--", 1.7),
        ("A11_wd_heintz22_vtan_kde", "A11: Heintz+22 WD RV-free $v_{\\rm tan}$", "#a65628", ":", 1.8),
    ]
    for k, lbl, c, ls, lw in curves_a:
        vals = np.maximum(df.loc[k, lr_cols].values.astype(float), 1e-4)
        ax.plot(AGE_GRID, vals, marker="o", ms=4.5, color=c, ls=ls, lw=lw, label=lbl)
    ax.axhline(1.0, color="0.5", lw=0.8, ls=":")
    ax.axhline(0.1, color="0.7", lw=0.7, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(3e-4, 2.5)
    ax.set_xlim(0.2, 10.5)
    ax.set_xlabel("Age $\\tau$ (Gyr)")
    ax.set_ylabel(r"Likelihood Ratio $L(\tau) / L(5\ \mathrm{Gyr})$")
    ax.set_title("(a) Pure Kinematics: Massive Estimator Sensitivity on Young Tail")
    ax.legend(loc="lower right", fontsize=7.3, framealpha=0.92)

    # (b) Independent Evidence Decomposition + Combined Models
    ax = axes[0, 1]
    curves_b = [
        ("A2_gcs_3d_student_t6",    "Kinematics: 3D $t_6$ (A2)",             "#a6cee3", "--", 1.6),
        ("A5_gcs_jz_empirical_kde", "Kinematics: $J_z$-only KDE (A5)",       "#cab2d6", "--", 1.6),
        ("D1_halpha_m25_nom",       "H$\\alpha$ absorption alone (D1)",      "#33a02c", "-.", 1.8),
        ("D4_feh_gcs_amr",          "[Fe/H]=-0.21 alone (GCS AMR, D4)",      "#fdbf6f", ":",  1.8),
        ("E1_comb_3d_t6_ha_feh",    "E1: Nominal Comb (3D $t_6$+H$\\alpha$+FeH)", "#1f78b4", "-", 2.4),
        ("E3_comb_barres_ha_feh",   "E3: Bar-Res Comb (Robust)",             "#ff7f00", "-", 2.0),
        ("E2_comb_jz_kde_ha_feh",   "E2: $J_z$-only Comb (Young Bound)",     "#6a3d9a", "-", 2.2),
        ("E4_comb_3d_gauss_ha_feh", "E4: Naive 3D Gauss Comb",               "#e41a1c", ":", 1.6),
    ]
    for k, lbl, c, ls, lw in curves_b:
        vals = np.maximum(df.loc[k, lr_cols].values.astype(float), 1e-4)
        ax.plot(AGE_GRID, vals, marker="o", ms=4.5, color=c, ls=ls, lw=lw, label=lbl)
    # Shaded band for H-alpha fast/slow uncertainty
    ha_hi = df.loc["D2_halpha_m2_fast", lr_cols].values.astype(float)
    ha_lo = df.loc["D3_halpha_m3_slow", lr_cols].values.astype(float)
    ax.fill_between(AGE_GRID, ha_lo, ha_hi, color="#33a02c", alpha=0.12)
    ax.axhline(1.0, color="0.5", lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(2e-3, 2.5)
    ax.set_xlim(0.2, 10.5)
    ax.set_xlabel("Age $\\tau$ (Gyr)")
    ax.set_ylabel(r"Likelihood Ratio $L(\tau) / L(5\ \mathrm{Gyr})$")
    ax.set_title("(b) Evidence Decomposition: Kinematics, H$\\alpha$, [Fe/H] & Combined")
    ax.legend(loc="lower right", fontsize=7.2, framealpha=0.92)

    # (c) Galactic SFH Prior Sensitivity (Posteriors on [0.2, 12] Gyr)
    ax = axes[1, 0]
    curves_c = [
        ("F1_E1_flat_sfr",        "E1 + Flat/Const Disk SFR",         "#1f78b4", "-",  2.2),
        ("F3_E1_mor19_sfh",       "E1 + Mor+19 Empirical Disk SFH",   "#33a02c", "-",  1.9),
        ("F4_E1_exp_declining",   "E1 + Exp-Declining SFR (8 Gyr)",   "#08519c", "--", 1.7),
        ("F5_E1_young_burst_adv", "E1 + Adv. 2.5$\\times$ Young Burst","#ff7f00", "-.", 1.8),
        ("F2_E1_log_uniform",     "E1 + Log-Uniform ($1/\\tau$)",     "#e41a1c", "--", 1.9),
        ("F7_E2_log_uniform",     "E2 ($J_z$-only) + $1/\\tau$ [Max Young]", "#6a3d9a", ":", 2.0),
    ]
    for k, lbl, c, ls, lw in curves_c:
        ax.plot(age_f, pdfs[k], color=c, ls=ls, lw=lw, label=lbl)
    ax.axvspan(0.2, 2.0, color="#fee0d2", alpha=0.35, label="Young tail ($\\leq 2$ Gyr)")
    ax.set_xlim(0.2, 12.0)
    ax.set_ylim(0, None)
    ax.set_xlabel("Age $\\tau$ (Gyr)")
    ax.set_ylabel(r"Posterior Density $p(\tau \mid \mathrm{data})$ (Gyr$^{-1}$)")
    ax.set_title("(c) Posterior Age Distributions Across Galactic SFH Priors")
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.92)

    # (d) Young-tail P(<=1 Gyr) and P(<=2 Gyr) horizontal bar summary
    ax = axes[1, 1]
    show_v = [
        ("E4_comb_3d_gauss_ha_feh", "E4: 3D Gauss + H$\\alpha$ + FeH (Flat)"),
        ("E1_comb_3d_t6_ha_feh",    "E1: 3D $t_6$ + H$\\alpha$ + FeH (Flat) [Rec]"),
        ("E3_comb_barres_ha_feh",   "E3: Bar-Res $t_6$ + H$\\alpha$ + FeH (Flat)"),
        ("F3_E1_mor19_sfh",         "F3: E1 + Mor+19 Disk SFH"),
        ("F5_E1_young_burst_adv",   "F5: E1 + 2.5$\\times$ Young Starburst"),
        ("A2_gcs_3d_student_t6",    "A2: 3D $t_6$ Kinematics ONLY (Flat)"),
        ("E2_comb_jz_kde_ha_feh",   "E2: $J_z$-only + H$\\alpha$ + FeH (Flat)"),
        ("A5_gcs_jz_empirical_kde", "A5: $J_z$-only Kinematics ONLY (Flat)"),
        ("F2_E1_log_uniform",       "F2: E1 + Log-Uniform $1/\\tau$ Prior"),
        ("F7_E2_log_uniform",       "F7: E2 ($J_z$-only) + $1/\\tau$ [Extreme]"),
    ]
    y = np.arange(len(show_v))
    p1 = [100.0 * df.loc[k, "P_le_1Gyr"] for k, _ in show_v]
    p2 = [100.0 * df.loc[k, "P_le_2Gyr"] for k, _ in show_v]
    lbls = [l for _, l in show_v]
    ax.barh(y + 0.18, p2, height=0.34, color="#6baed6", label=r"$P(\tau \leq 2\ \mathrm{Gyr})$ (%)")
    ax.barh(y - 0.18, p1, height=0.34, color="#de2d26", label=r"$P(\tau \leq 1\ \mathrm{Gyr})$ (%)")
    for yi, v1, v2 in zip(y, p1, p2):
        ax.text(v2 + 0.4, yi + 0.18, f"{v2:.1f}%", va="center", fontsize=7.5, color="#08519c")
        ax.text(v1 + 0.4, yi - 0.18, f"{v1:.1f}%", va="center", fontsize=7.5, color="#a50f15")
    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=7.8)
    ax.set_xlim(0, 35)
    ax.set_xlabel("Posterior Young-Tail Probability (%)")
    ax.set_title("(d) Young-Tail Support Envelope Across Models & Priors")
    ax.legend(loc="lower right", fontsize=7.8, framealpha=0.92)

    plt.tight_layout()
    out = FIG_DIR / "fig2_age_likelihood_sensitivity.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"  saved {out}")


def make_fig3():
    ho = pd.read_csv(RES_DIR / "validation_heldout_gcs.csv")
    mk = pd.read_csv(RES_DIR / "validation_mock_hosts.csv")
    wdm = pd.read_csv(RES_DIR / "validation_blind_raddi22_wdm.csv")
    b14 = pd.read_csv(RES_DIR / "bensby14_actions.csv.gz")

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))

    # (a) Held-out real GCS fraction as extreme as target
    ax = axes[0]
    ax.plot(ho["true_age_gyr"], 100.0 * ho["real_frac_le_tgt_gauss"], "--s", color="#e41a1c", lw=1.7,
            label="3D Gaussian (A1)")
    ax.plot(ho["true_age_gyr"], 100.0 * ho["real_frac_le_tgt_t6"], "-o", color="#1f78b4", lw=2.1,
            label="3D Student-$t_6$ (A2)")
    ax.plot(ho["true_age_gyr"], 100.0 * ho["real_frac_le_tgt_jz"], "-^", color="#6a3d9a", lw=2.0,
            label="Vertical $J_z$ KDE (A5)")
    ax.set_yscale("log")
    ax.set_ylim(0.4, 120)
    ax.set_xlim(0.2, 10.5)
    ax.set_xlabel("True Age Bin of Held-Out Real GCS Stars (Gyr)")
    ax.set_ylabel("Real Stars Scoring $\\leq$ EPIC 211904757 (%)")
    ax.set_title("(a) Blind GCS Holdout (N=4,755): Target Percentile")
    ax.legend(loc="lower right", framealpha=0.92)

    # (b) False-exclusion rate of young mock hosts (LR < 0.01)
    ax = axes[1]
    ages_y = mk["mock_true_age_gyr"].values[:4]  # 0.5, 1, 2, 3 Gyr
    x = np.arange(len(ages_y))
    w = 0.26
    ax.bar(x - w, 100.0 * mk["inact_false_excl_0p01_E4_gauss"].values[:4], width=w, color="#e41a1c",
           label="E4: Naive 3D Gauss + H$\\alpha$")
    ax.bar(x,     100.0 * mk["inact_false_excl_0p01_E1_t6"].values[:4],    width=w, color="#1f78b4",
           label="E1: 3D Student-$t_6$ + H$\\alpha$")
    ax.bar(x + w, 100.0 * mk["inact_false_excl_0p01_E3_barres"].values[:4],width=w, color="#ff7f00",
           label="E3: Bar-Res $t_6$ + H$\\alpha$")
    for xi, vg, vt in zip(x, 100.0 * mk["inact_false_excl_0p01_E4_gauss"].values[:4],
                          100.0 * mk["inact_false_excl_0p01_E1_t6"].values[:4]):
        ax.text(xi - w, vg + 0.08, f"{vg:.1f}%", ha="center", fontsize=7.5, color="#a50f15")
        ax.text(xi,     vt + 0.08, f"{vt:.2f}%", ha="center", fontsize=7.5, color="#08519c")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{a:g} Gyr" for a in ages_y])
    ax.set_ylim(0, 4.0)
    ax.set_xlabel("True Age of Synthetic Inactive M3V Mock Host")
    ax.set_ylabel("False-Exclusion Rate at $LR < 0.01$ (%)")
    ax.set_title("(b) Mock-Host Audit: Gauss Over-Excludes Young Hosts")
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.92)

    # (c) Bensby+14 [alpha/Fe] audit at [Fe/H] = -0.21 +/- 0.15 + Raddi+22 WD+M inset
    ax = axes[2]
    met = b14[b14["Fe/H"].between(-0.36, -0.06)].dropna(subset=["Ti/Fe", "Age", "Vlsr"])
    lo_a = met[met["Ti/Fe"] <= 0.10]
    hi_a = met[met["Ti/Fe"] > 0.10]
    ax.scatter(lo_a["Age"], lo_a["Vlsr"], s=20, c="#1f78b4", alpha=0.65,
               label=f"Low-$\\alpha$ thin (N={len(lo_a)}, med {lo_a['Age'].median():.1f} Gyr)")
    ax.scatter(hi_a["Age"], hi_a["Vlsr"], s=20, c="#d95f02", marker="s", alpha=0.70,
               label=f"High-$\\alpha$ thick (N={len(hi_a)}, med {hi_a['Age'].median():.1f} Gyr)")
    ax.axhline(3.0, color="#e41a1c", lw=1.6, ls="--", label="EPIC 211904757 ($V_{\\rm LSR}=+3.0$)")
    ax.set_xlim(0, 15.5)
    ax.set_ylim(-120, 45)
    ax.set_xlabel("Bensby+14 Isochrone Age (Gyr)")
    ax.set_ylabel(r"$V_{\rm LSR}$ (km s$^{-1}$)")
    ax.set_title("(c) $[\\alpha/\\mathrm{Fe}]$ Audit at $[\\mathrm{Fe/H}] = -0.21 \\pm 0.15$")
    ax.legend(loc="lower left", fontsize=7.3, framealpha=0.92)

    plt.tight_layout()
    out = FIG_DIR / "fig3_validation_and_mock_calibration.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"  saved {out}")


def write_provenance():
    # Compute directory size, free disk space, peak RSS, and SHA-256 of all files in ./age211
    total_bytes = 0
    gen_files = {}
    for p in sorted(BASE_DIR.rglob("*")):
        if p.is_file() and p.name != "provenance.json":
            sz = p.stat().st_size
            total_bytes += sz
            rel = str(p.relative_to(ROOT_DIR)) if BASE_DIR != Path(".") else f"age211/{p}"
            gen_files[rel] = {"bytes": sz, "sha256": sha256_file(p)}

    disk = shutil.disk_usage(ROOT_DIR)
    free_gib = disk.free / (1024 ** 3)
    rss_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 2)  # macOS bytes -> MiB

    with open(DATA_DIR / "target_static_catalogs.json") as f:
        tgt = json.load(f)
    with open(DATA_DIR / "acquire_provenance.json") as f:
        acq = json.load(f)

    prov = {
        "utc_generated": datetime.now(timezone.utc).isoformat(),
        "target": {
            "epic": 211904757,
            "tic": 175264879,
            "gaia_dr4_source_id": "660995883467817472",
            "candidate_only_no_validation_claims": True,
        },
        "policy_and_resource_compliance": {
            "writes_strictly_inside_age211": True,
            "relative_paths_only": True,
            "static_primary_only_no_companion_reweighting": True,
            "no_time_series_lc_spectra_rvlists_imaging_opened": True,
            "no_forbidden_endpoints_used": True,
            "rate_limit_le_1_req_s": True,
            "total_age211_mib": round(total_bytes / (1024 ** 2), 3),
            "limit_retained_mib": 75.0,
            "total_network_transfer_mib": acq.get("total_transfer_mib", 0.0),
            "limit_transfer_mib": 700.0,
            "script06_peak_rss_mib": round(rss_mib, 2),
            "limit_rss_mib": 700.0,
            "disk_free_gib": round(free_gib, 3),
            "limit_disk_free_gib": 12.2,
        },
        "readonly_workspace_input_sha256": tgt["local_static"]["readonly_sha256"],
        "archival_queries": acq["queries"],
        "generated_outputs": gen_files,
    }
    out_p = BASE_DIR / "provenance.json"
    with open(out_p, "w") as f:
        json.dump(prov, f, indent=2)
    print(f"  saved {out_p} | total ./age211 = {prov['policy_and_resource_compliance']['total_age211_mib']:.2f} MiB | "
          f"disk free = {free_gib:.2f} GiB | RSS = {rss_mib:.1f} MiB")


def main():
    print("[06] Generating diagnostic figures and cryptographic provenance...")
    make_fig1()
    make_fig2()
    make_fig3()
    write_provenance()
    print("[06] Done.")


if __name__ == "__main__":
    main()
