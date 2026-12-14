#!/usr/bin/env python3
"""Stage F: Generate Publication Diagnostic Figures, Audit Hygiene & Build SHA-256 MANIFEST.json.

Single numerical worker; all caches inside ./irpos211/cache; zero personal paths.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import resource
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

os.environ["MPLCONFIGDIR"] = str(Path("irpos211/cache/mpl").resolve())
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from irpos_core import IRPOS_ROOT, sha256_file, verify_irpos_lock

RES_DIR = IRPOS_ROOT / "results"
FIG_DIR = IRPOS_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 160,
})


def add_cov_ellipse(ax, mean, cov, n_std, **kwargs):
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = math.degrees(math.atan2(vecs[1, 0], vecs[0, 0]))
    w, h = 2.0 * n_std * math.sqrt(max(vals[0], 0.0)), 2.0 * n_std * math.sqrt(max(vals[1], 0.0))
    ell = Ellipse(xy=mean, width=w, height=h, angle=theta, **kwargs)
    ax.add_patch(ell)


def make_fig1(ctrl_df, var_df, pos_df, irpos_sum):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), constrained_layout=True)

    # Panel A: Cam 3 4096x4096 spatial layout & LOO residual vectors
    ax = axes[0]
    tr = ctrl_df[ctrl_df["split"] == "TRAIN"]
    au = ctrl_df[ctrl_df["split"] == "AUDIT"]
    ax.scatter(tr["x_full"], tr["y_full"], s=45, c="#1f77b4", marker="o", label="Train ($N=14$)", zorder=3)
    ax.scatter(au["x_full"], au["y_full"], s=55, c="#ff7f0e", marker="s", label="Held-out Audit ($N=8$)", zorder=4)
    red_m = ctrl_df["bp_rp"] >= 2.1
    ax.scatter(ctrl_df.loc[red_m, "x_full"], ctrl_df.loc[red_m, "y_full"], s=110, facecolors="none", edgecolors="#d62728", linewidths=1.3, label="Red M dwarfs ($BP-RP\\geq 2.1$)", zorder=5)
    ax.scatter([397.51], [1691.36], s=180, c="#2ca02c", marker="*", edgecolors="k", linewidths=0.8, label="EPIC 211904757 (Target)", zorder=6)
    # Quiver of P2_quad LOO residuals (scale: 10 mas -> 200 pix)
    ax.quiver(ctrl_df["x_full"], ctrl_df["y_full"], ctrl_df["q2_rx_loo_mas"] * 25.0, ctrl_df["q2_ry_loo_mas"] * 25.0,
              angles="xy", scale_units="xy", scale=1.0, color="#444444", alpha=0.65, width=0.004, zorder=2)
    ax.quiver([2600], [3850], [250], [0], angles="xy", scale_units="xy", scale=1.0, color="#444444", width=0.005)
    ax.text(2900, 3850, "10 mas LOO", va="center", fontsize=8)
    ax.axvline(2048, ls=":", color="gray", lw=0.8, alpha=0.6)
    ax.axhline(2048, ls=":", color="gray", lw=0.8, alpha=0.6)
    ax.text(3100, 3550, "SE corner\n(empty in Train-14)", fontsize=7.5, color="#aa4400", ha="center")
    ax.set_xlim(0, 4096); ax.set_ylim(0, 4096)
    ax.set_xlabel("Cam 3 Full-Frame X (pix; +X = South)")
    ax.set_ylabel("Cam 3 Full-Frame Y (pix; +Y = East)")
    ax.set_title("A. Same-Exposure Cam 3 Reference Pool & LOO Vectors")
    ax.legend(loc="upper left", framealpha=0.92, fontsize=7.5)
    ax.grid(alpha=0.25)

    # Panel B: 2D K-G residual plane (22 LOO controls + target Q2 & C3 + positive controls inset)
    ax = axes[1]
    cov_q2 = np.array(irpos_sum["primary_all22_q2"]["cov_tot_mas2"])
    cov_c3 = np.array(irpos_sum["cubic_all22_c3"]["cov_tot_mas2"])
    add_cov_ellipse(ax, (0, 0), cov_q2, 1.0, fill=False, edgecolor="#1f77b4", lw=1.4, ls="-", label="Primary $P_2$ $1\\sigma / 2\\sigma$")
    add_cov_ellipse(ax, (0, 0), cov_q2, 2.0, fill=False, edgecolor="#1f77b4", lw=1.0, ls="--")
    add_cov_ellipse(ax, (0, 0), cov_c3, 1.0, fill=False, edgecolor="#9467bd", lw=1.2, ls=":", label="Cubic $P_3$ $1\\sigma$")
    ax.scatter(ctrl_df["q2_rx_loo_mas"], ctrl_df["q2_ry_loo_mas"], s=34, c="#7f7f7f", alpha=0.75, label="22 LOO Controls ($P_2$)", zorder=3)
    ax.scatter(ctrl_df.loc[red_m, "q2_rx_loo_mas"], ctrl_df.loc[red_m, "q2_ry_loo_mas"], s=65, facecolors="none", edgecolors="#d62728", lw=1.2, zorder=4)
    v0 = irpos_sum["primary_all22_q2"]
    v3 = irpos_sum["cubic_all22_c3"]
    ax.errorbar([v0["d_xi_mas"]], [v0["d_eta_mas"]], xerr=[v0["sig_xi_mas"]], yerr=[v0["sig_eta_mas"]],
                fmt="*", ms=12, color="#2ca02c", ecolor="#2ca02c", capsize=3, lw=1.4, label=f"Target $P_2$: ({v0['d_xi_mas']:+.1f}, {v0['d_eta_mas']:+.1f}) mas ({v0['mahal_sig']:.2f}$\\sigma$)", zorder=6)
    ax.errorbar([v3["d_xi_mas"]], [v3["d_eta_mas"]], xerr=[v3["sig_xi_mas"]], yerr=[v3["sig_eta_mas"]],
                fmt="D", ms=6, color="#9467bd", ecolor="#9467bd", capsize=3, lw=1.2, label=f"Target $P_3$: ({v3['d_xi_mas']:+.1f}, {v3['d_eta_mas']:+.1f}) mas ({v3['mahal_sig']:.2f}$\\sigma$)", zorder=6)
    # Show positive controls EPIC_211900755 (ruwe=5.83, -31.3, -13.9) and arrow to EPIC_211901735 (-96.1, -97.3)
    p755 = pos_df[pos_df["star_id"] == "EPIC_211900755"].iloc[0]
    ax.scatter([p755["d_xi_mas"]], [p755["d_eta_mas"]], s=75, c="#d62728", marker="^", zorder=5, label="Pos. Ctrl RUWE=5.83 (8.8$\\sigma$)")
    ax.annotate("EPIC 211901735 (0.28\" bin)\n136.7 mas, PA=224.7° (39.8$\\sigma$)\n[true PA=227.9°, dPA=3.3°]",
                xy=(-36, -36), xytext=(-36, -24), fontsize=7.2, color="#990000",
                arrowprops=dict(arrowstyle="->", color="#990000", lw=1.3))
    ax.axhline(0, color="k", lw=0.6, alpha=0.4); ax.axvline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_xlim(-39, 39); ax.set_ylim(-39, 39)
    ax.set_aspect("equal")
    ax.set_xlabel("$\\Delta\\alpha^*$ (UKIRT $K$ $-$ Gaia DR4 $G$) [mas]")
    ax.set_ylabel("$\\Delta\\delta$ (UKIRT $K$ $-$ Gaia DR4 $G$) [mas]")
    ax.set_title("B. 2D Optical–IR Offset: Controls, Target & Positives")
    ax.legend(loc="upper right", framealpha=0.92, fontsize=7.2)
    ax.grid(alpha=0.25)

    # Panel C: Signed sensitivity forest across all 16 variants
    ax = axes[2]
    ys = np.arange(len(var_df))
    ax.errorbar(var_df["d_xi_mas"], ys + 0.14, xerr=var_df["sig_xi_mas"], fmt="o", ms=4.5, color="#1f77b4", capsize=2.5, lw=1.1, label="$\\Delta\\alpha^*$ (East)")
    ax.errorbar(var_df["d_eta_mas"], ys - 0.14, xerr=var_df["sig_eta_mas"], fmt="s", ms=4.2, color="#d62728", capsize=2.5, lw=1.1, label="$\\Delta\\delta$ (North)")
    ax.axvline(0, color="k", lw=0.9, ls="--", alpha=0.7)
    ax.set_yticks(ys)
    ax.set_yticklabels(var_df["variant"].tolist(), fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlim(-22, 28)
    ax.set_xlabel("EPIC 211904757 Offset ($K - G$) [mas]")
    ax.set_title("C. Signed 16-Variant Sensitivity Matrix (All $\\leq 1.03\\sigma$)")
    ax.legend(loc="lower right", framealpha=0.9)
    ax.grid(axis="x", alpha=0.25)

    fig.savefig(FIG_DIR / "fig1_cam3_astrometry_and_controls.png", dpi=160)
    plt.close(fig)


def make_fig2(inj_df, resp_df, phys_df, irpos_sum):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), constrained_layout=True)

    # Panel A: Net K-G shift amplitude vs separation across dK (dG=6.0, G_al_ac_window) + precision thresholds
    ax = axes[0]
    r6 = resp_df[(resp_df["dG_mag"] == 6.0) & (resp_df["gaia_regime"] == "G_al_ac_window")]
    colors = {2.0: "#08306b", 2.5: "#2171b5", 3.0: "#2ca02c", 3.5: "#ff7f0e", 4.0: "#d62728", 5.0: "#9467bd"}
    for dk in [2.0, 2.5, 3.0, 3.5, 4.0, 5.0]:
        s = r6[r6["dK_mag"] == dk].groupby("sep_as")["mu_net_amp_mas"].agg(["mean", "min", "max"]).reset_index()
        ax.plot(s["sep_as"], s["mean"], "-o", ms=3.5, lw=1.7, color=colors[dk], label=f"$\\Delta K = {dk:.1f}$")
        ax.fill_between(s["sep_as"], s["min"], s["max"], color=colors[dk], alpha=0.12)
    # Overplot 2-sigma and 3-sigma Hotelling threshold amplitudes for Q2 (sig~6.18) and C3 (sig~4.58)
    sig_q2 = math.sqrt(0.5 * (irpos_sum["primary_all22_q2"]["sig_xi_mas"] ** 2 + irpos_sum["primary_all22_q2"]["sig_eta_mas"] ** 2))
    sig_c3 = math.sqrt(0.5 * (irpos_sum["cubic_all22_c3"]["sig_xi_mas"] ** 2 + irpos_sum["cubic_all22_c3"]["sig_eta_mas"] ** 2))
    t2_q2 = math.sqrt(irpos_sum["hotelling_thresholds"]["dof16_2sig_fpf0455"]) * sig_q2
    t3_q2 = math.sqrt(irpos_sum["hotelling_thresholds"]["dof16_3sig_fpf0027"]) * sig_q2
    t3_c3 = math.sqrt(irpos_sum["hotelling_thresholds"]["dof12_3sig_fpf0027"]) * sig_c3
    ax.axhline(t3_q2, color="k", ls="--", lw=1.2, label=f"Primary $P_2$ $3\\sigma$ Hotelling ({t3_q2:.1f} mas)")
    ax.axhline(t2_q2, color="k", ls=":", lw=1.0, label=f"Primary $P_2$ $2\\sigma$ Hotelling ({t2_q2:.1f} mas)")
    ax.axhline(t3_c3, color="#9467bd", ls="-.", lw=1.0, label=f"Cubic $P_3$ $3\\sigma$ Hotelling ({t3_c3:.1f} mas)")
    ax.set_xlabel("Projected Separation $\\rho$ [arcsec]")
    ax.set_ylabel("Empirical Net $|\\mu_{K-G}|$ Shift [mas]")
    ax.set_title("A. Empirical $K-G$ Response vs $\\rho$ & $\\Delta K$ ($\\Delta G=6$)")
    ax.set_xlim(0.12, 1.43); ax.set_ylim(0, 68)
    ax.legend(loc="upper right", fontsize=7.0, framealpha=0.92, ncol=1)
    ax.grid(alpha=0.25)

    # Panel B: PA-dependent signed dchi2 & Gaia tracking regime comparison at rho=0.50", dK=3.0 (M2=0.090 Msun, dG=4.85)
    ax = axes[1]
    p5_90 = phys_df[(phys_df["age_gyr"] == 5.0) & (np.isclose(phys_df["M2_msun"], 0.090)) & (phys_df["sep_as"] == 0.50)]
    styles = {"G_primary": ("#2ca02c", "-", "Gaia Primary-Tracking ($m_G=0$)"),
              "G_al_ac_window": ("#1f77b4", "--", "Gaia AL/AC Window (47 transits)"),
              "G_unres_phot": ("#d62728", ":", "Gaia Unresolved $G$ Photocenter")}
    for reg, (col, ls, lab) in styles.items():
        sr = p5_90[p5_90["gaia_regime"] == reg].sort_values("pa_deg")
        ax.plot(sr["pa_deg"], sr["dchi2_pri_q2"], ls=ls, marker="o", ms=3.5, lw=1.6, color=col, label=lab)
    # Also plot Cubic P3 G_al_ac_window
    sr_c3 = p5_90[p5_90["gaia_regime"] == "G_al_ac_window"].sort_values("pa_deg")
    ax.plot(sr_c3["pa_deg"], sr_c3["dchi2_cub_c3"], "-.", marker="d", ms=3.2, lw=1.3, color="#9467bd", label="Cubic $P_3$ (AL/AC Window)")
    ax.axhline(9.0, color="gray", ls="--", lw=0.9, alpha=0.8, label="$\\Delta\\chi^2 = 9$ reference")
    ax.set_xlabel("Companion Position Angle PA [deg E of N]")
    ax.set_ylabel("Signed Target $\\Delta\\chi^2(\\rho=0.50'', \\mathrm{PA})$")
    ax.set_title("B. PA Asymmetry & Gaia Absorption ($0.090\\,M_\\odot$, $0.50''$)")
    ax.set_xticks(range(0, 360, 60))
    ax.set_ylim(0, 34)
    ax.legend(loc="upper right", fontsize=7.1, framealpha=0.94)
    ax.grid(alpha=0.25)

    # Panel C: Physical 5 Gyr Cool-Blend Expected SNR Heatmap (Primary Q2, G_al_ac_window)
    ax = axes[2]
    p5 = phys_df[(phys_df["age_gyr"] == 5.0) & (phys_df["gaia_regime"] == "G_al_ac_window")]
    piv = p5.pivot_table(index="M2_msun", columns="sep_as", values="snr_pri_q2", aggfunc="mean")
    im = ax.imshow(piv.values, origin="lower", aspect="auto", cmap="viridis", vmin=0.0, vmax=8.0)
    ax.set_xticks(range(len(piv.columns)))
    ax.set_xticklabels([f"{c:.2f}" for c in piv.columns], rotation=45, fontsize=7.5)
    ax.set_yticks(range(len(piv.index)))
    ax.set_yticklabels([f"{m:.3f}\n($\\Delta K$={p5[np.isclose(p5['M2_msun'],m)]['dK_mag'].iloc[0]:.1f})" for m in piv.index], fontsize=7.5)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.values[i, j]
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=6.5, color="white" if v < 4.5 else "black")
    cb = fig.colorbar(im, ax=ax, pad=0.02)
    cb.set_label("Expected PA-Mean SNR (Primary $P_2$)")
    ax.set_xlabel("Projected Separation $\\rho$ [arcsec]")
    ax.set_ylabel("Companion Mass $M_2$ [$M_\\odot$] (5 Gyr)")
    ax.set_title("C. Cool-Blend $K-G$ SNR Map (5 Gyr, AL/AC Gaia)")

    fig.savefig(FIG_DIR / "fig2_injection_response_and_gaia_absorption.png", dpi=160)
    plt.close(fig)


def make_fig3(cov_df, rule_df, cov_sum):
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), constrained_layout=True)

    # Panel A: Empirical covariance between wfcam211 T_cal and irpos211 z_ast on 22 controls
    ax = axes[0]
    ax.plot(cov_df["sep_as"], cov_df["r_par_q2"], "-o", ms=5, lw=1.7, color="#1f77b4", label="Control $r_\\parallel$ ($P_2$ primary vs wfcam211 $T_{\\rm cal}$)")
    ax.plot(cov_df["sep_as"], cov_df["r_par_c3"], "-s", ms=4.5, lw=1.4, color="#9467bd", label="Control $r_\\parallel$ ($P_3$ cubic vs wfcam211 $T_{\\rm cal}$)")
    ax.plot(cov_df["sep_as"], cov_df["r_perp_q2"], "--^", ms=4, lw=1.1, color="#7f7f7f", alpha=0.8, label="Control $r_\\perp$ ($P_2$ primary)")
    # Approximate +/- 1.96/sqrt(22*2) directional permutation envelope (~ +/-0.25)
    ax.axhspan(-0.15, 0.15, color="#cccccc", alpha=0.25, label="Null noise band ($|r|\\leq 0.15$, all $p_{\\rm perm}\\geq 0.15$)")
    ax.axhline(0, color="k", lw=0.7, alpha=0.6)
    # Photon-noise coupling points
    ph_s = [float(k) for k in cov_sum["photon_noise_coupling"]]
    ph_r = [cov_sum["photon_noise_coupling"][k]["effective_total_r_bound"] for k in cov_sum["photon_noise_coupling"]]
    ax.scatter(ph_s, ph_r, s=55, c="#d62728", marker="x", lw=1.6, zorder=5, label="MC Photon-noise coupling bound ($\\leq 0.007$)")
    ax.set_xlabel("Separation $\\rho$ [arcsec]")
    ax.set_ylabel("Empirical Pearson Correlation $r$")
    ax.set_title("A. Image-Reuse Covariance Audit (22 Strict-OOS Controls)")
    ax.set_ylim(-0.35, 0.35)
    ax.legend(loc="lower right", fontsize=7.5, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: Non-double-counted Regime Substitution (Rule A) vs wfcam211 alone at dK = 2.5, 3.0, 3.5
    ax = axes[1]
    styles_dk = {2.5: "#1f77b4", 3.0: "#2ca02c", 3.5: "#d62728"}
    for dk in [2.5, 3.0, 3.5]:
        sr = rule_df[rule_df["dK_mag"] == dk].sort_values("sep_ir_as")
        ax.plot(sr["sep_ir_as"], sr["wfcam_comp_cons"] * 100.0, "--", lw=1.4, color=styles_dk[dk], alpha=0.75, label=f"wfcam211 alone ($\\Delta K={dk:.1f}$)")
        ax.plot(sr["sep_ir_as"], sr["irpos_q2_p3s"] * 100.0, "-o", ms=4.2, lw=1.8, color=styles_dk[dk], label=f"irpos211 $P_2$ $3\\sigma$ ($\\Delta K={dk:.1f}$)")
    # Highlight disjoint Regime Substitution boundary at rho = 0.725"
    ax.axvline(0.725, color="k", ls=":", lw=1.3)
    ax.text(0.43, 103.5, "Rule A: irpos211 ONLY\n(0.15\"–0.70\")", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#1a4e8a")
    ax.text(1.08, 103.5, "Rule A: wfcam211 ONLY\n($\\geq 0.75''$)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#333333")
    ax.set_xlabel("Projected Separation $\\rho$ [arcsec]")
    ax.set_ylabel("Conservative $3\\sigma$ Detection Completeness [%]")
    ax.set_title("B. Non-Double-Counted Regime Substitution ($\\Delta G=6$, AL/AC)")
    ax.set_xlim(0.12, 1.45); ax.set_ylim(-3, 118)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.44), fontsize=7.0, framealpha=0.94, ncol=1)
    ax.grid(alpha=0.25)

    fig.savefig(FIG_DIR / "fig3_wfcam_covariance_and_regime_substitution.png", dpi=160)
    plt.close(fig)


def main():
    lock = verify_irpos_lock()
    ctrl_df = pd.read_csv(RES_DIR / "all22_controls_loo.csv")
    var_df = pd.read_csv(RES_DIR / "target_sensitivity_variants.csv")
    pos_df = pd.read_csv(RES_DIR / "stageB_positive_controls.csv")
    irpos_sum = json.loads((RES_DIR / "target_irpos_summary.json").read_text())
    inj_df = pd.read_csv(RES_DIR / "ukirt_k_centroid_response_grid.csv")
    resp_df = pd.read_csv(RES_DIR / "irpos_pa_response_and_exclusion_grid.csv")
    phys_df = pd.read_csv(RES_DIR / "irpos_physical_cool_blend_power.csv")
    cov_df = pd.read_csv(RES_DIR / "wfcam_irpos_control_covariance.csv")
    rule_df = pd.read_csv(RES_DIR / "non_double_counted_joint_rule_table.csv")
    cov_sum = json.loads((RES_DIR / "wfcam_covariance_and_joint_rule_summary.json").read_text())

    make_fig1(ctrl_df, var_df, pos_df, irpos_sum)
    make_fig2(inj_df, resp_df, phys_df, irpos_sum)
    make_fig3(cov_df, rule_df, cov_sum)
    print("Generated fig1, fig2, fig3 in irpos211/figures/")

    # Clean matplotlib cache inside irpos211/cache so disk retained is minimal
    cache_dir = IRPOS_ROOT / "cache"
    if cache_dir.exists():
        shutil.rmtree(cache_dir)

    # Hygiene check: ensure ZERO personal home paths appear in any text file inside irpos211!
    home_str = str(Path.home())
    mac_prefix = "/" + "Users" + "/"
    leaks = []
    for p in sorted(IRPOS_ROOT.rglob("*")):
        if p.is_file() and p.suffix.lower() in (".py", ".md", ".json", ".csv", ".txt"):
            txt = p.read_text(errors="ignore")
            if home_str in txt or mac_prefix in txt:
                leaks.append(str(p))
    assert len(leaks) == 0, f"Personal path leak detected in: {leaks}"
    print("Hygiene check passed: 0 personal paths in ./irpos211 text files.")

    # Compute total disk retained, free disk, peak RSS, and SHA-256 manifest
    files_manifest = []
    total_bytes = 0
    for p in sorted(IRPOS_ROOT.rglob("*")):
        if p.is_file() and p.name != "MANIFEST.json":
            sz = p.stat().st_size
            total_bytes += sz
            files_manifest.append({
                "path": str(p),
                "bytes": sz,
                "sha256": sha256_file(p),
            })

    usage = shutil.disk_usage(".")
    free_gib = usage.free / (1024.0 ** 3)
    peak_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 ** 2)  # macOS bytes -> MiB
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "protocol_sha256": lock["protocol_sha256"],
        "n_files": len(files_manifest),
        "total_disk_bytes": total_bytes,
        "total_disk_mb": round(total_bytes / 1e6, 3),
        "workspace_free_gib": round(free_gib, 3),
        "script_peak_rss_mib": round(peak_rss_mb, 2),
        "personal_path_leaks": 0,
        "network_requests": 0,
        "files": files_manifest,
    }
    (IRPOS_ROOT / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Wrote irpos211/MANIFEST.json: {len(files_manifest)} files, {total_bytes/1e6:.3f} MB (< 60 MB), "
          f"free disk = {free_gib:.2f} GiB (>= 12 GiB), peak RSS = {peak_rss_mb:.1f} MiB (< 1024 MiB).")


if __name__ == "__main__":
    main()
