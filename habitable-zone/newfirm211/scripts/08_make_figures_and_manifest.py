"""
Step 8: Generate publication-grade diagnostic figures (fig1 and fig2) for newfirm211.
Zero network, zero private paths.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Rectangle

DATA_DIR = Path("newfirm211/data")
RAW_META = Path("newfirm211/raw_meta")
RESULTS_DIR = Path("newfirm211/results")
FIG_DIR = Path("newfirm211/figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)


def make_fig1():
    audit = pd.read_csv(RAW_META / "02_header_footprint_audit.csv")
    c1 = pd.read_csv(RESULTS_DIR / "tier1a_zpx_c1_moffat.csv")
    v0 = pd.read_csv(RESULTS_DIR / "stage2_controls_primary_v0.csv")
    tsat = pd.read_csv(RESULTS_DIR / "target_saturation_verification.csv")
    cal = json.loads((RESULTS_DIR / "stage2_control_calibration_summary.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=160)

    # Panel A: Footprint & dither locations on im4 & im3 (KXs 26 candidate exposures on 2015-03-09)
    ax = axes[0]
    k08 = audit[(audit["caldat"] == "2015-03-08") & (audit["filter"] == "KXs")].copy()
    ax.add_patch(Rectangle((0, 0), 2046, 2046, fill=False, edgecolor="black", lw=1.5, ls="-", label="2046x2046 Orion InSb chip"))
    ax.add_patch(Rectangle((30, 30), 1986, 1986, fill=False, edgecolor="gray", lw=0.8, ls="--", label="30-pix interior gate"))
    for chip, col, mk in [("im4", "#1f77b4", "o"), ("im3", "#d62728", "s"), ("im1", "#ff7f0e", "^")]:
        sub_on = k08[(k08["best_chip"] == chip) & (k08["on_chip"])]
        sub_off = k08[(k08["best_chip"] == chip) & (~k08["on_chip"])]
        if len(sub_on):
            ax.scatter(sub_on["x_approx"], sub_on["y_approx"], c=col, marker=mk, s=55, zorder=4,
                       label=f"{chip} on-chip ({len(sub_on)})")
        if len(sub_off):
            ax.scatter(sub_off["x_approx"], sub_off["y_approx"], facecolors="none", edgecolors=col, marker=mk, s=45, alpha=0.65,
                       label=f"{chip} off-chip ({len(sub_off)})")
    ax.set_xlim(-500, 2250)
    ax.set_ylim(-150, 2200)
    ax.set_xlabel("Chip X [pix] (0.40\"/pix)")
    ax.set_ylabel("Chip Y [pix] (+Dec)")
    ax.set_title("A. 2015-03-09 KXs 4-Chip Footprint\n(8 im4 + 4 im3 interior; 1 im1 edge; 13 miss)")
    ax.legend(fontsize=7.5, loc="upper left", framealpha=0.9)
    ax.grid(alpha=0.25)

    # Panel B: Empirical Orion InSb Saturation Curve (im4 JX, HX, KXs controls + Target)
    ax = axes[1]
    colors = {"JX": "#1f77b4", "HX": "#2ca02c", "KXs": "#d62728"}
    for band in ("JX", "HX", "KXs"):
        sub = c1[(c1["filter"] == band) & (c1["chip"] == "im4") & c1["role"].isin(["TRAIN", "AUDIT"]) & c1["ok"]]
        ax.scatter(sub["mag_pred"], sub["peak_raw"], c=colors[band], s=22, alpha=0.7, label=f"{band} im4 controls")
        tr = tsat[(tsat["filter"] == band) & (tsat["chip"] == "im4")].iloc[0]
        ax.scatter([tr["mag_2mass"]], [tr["peak_raw_cps"]], c=colors[band], marker="*", s=220, edgecolors="black", lw=1.0, zorder=6,
                   label=f"Target {band}={tr['mag_2mass']:.2f} ({tr['peak_raw_cps']:.0f} cps)")
    ax.axhline(1000.0, color="black", ls="--", lw=1.2, label="Header SATURATE = 1000 cps")
    ax.axhline(650.0, color="purple", ls=":", lw=1.3, label="Frozen linear wing cut (650 cps)")
    ax.invert_xaxis()
    ax.set_xlim(15.5, 9.5)
    ax.set_ylim(0, 1650)
    ax.set_xlabel("Band Magnitude (predicted controls / 2MASS target)")
    ax.set_ylabel("Measured Peak Pixel Rate [counts/s]")
    ax.set_title("B. Empirical Orion InSb Saturation Knee (im4)\n(All 3 bands hit ~1220–1335 cps; DQ_nz = 0!)")
    ax.legend(fontsize=7.2, loc="lower right", framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel C: Bright-Star Coma-Clipping Bias (Naive Moffat vs E2_RIDGE4_650_P3)
    ax = axes[2]
    # Load naive C1 residuals from target_sensitivity_matrix / compute bright mean from stage2 vs naive
    sens = pd.read_csv(RESULTS_DIR / "target_sensitivity_matrix.csv")
    labels = ["KXs im4", "HX im4", "JX im4", "KXs im3", "HX im3", "JX im3"]
    # Naive bright-star d_eta means from Step 5c (flipped to NEWFIRM - Gaia = -d_eta_zpx):
    naive_bias_eta = [+18.9, +40.6, +43.9, +32.0, +84.5, +43.9]
    rescued_bias_eta = []
    rescued_std_eta = []
    for lb in labels:
        b, ch = lb.split()
        fn = [k for k, v in cal["per_exposure"].items() if v["band"] == b and v["chip"] == ch][0]
        rescued_bias_eta.append(cal["per_exposure"][fn]["bright_mean_mas"][1])
        rescued_std_eta.append(cal["per_exposure"][fn]["bright_std_mas"][1] / math.sqrt(cal["per_exposure"][fn]["n_bright_matched"]))

    x = np.arange(len(labels))
    w = 0.36
    ax.bar(x - w / 2, naive_bias_eta, width=w, color="#d62728", alpha=0.8, label="Naive Moffat (C1): +Y coma-clipping bias")
    ax.bar(x + w / 2, rescued_bias_eta, width=w, yerr=rescued_std_eta, capsize=3, color="#1f77b4", alpha=0.85,
           label="Frozen Asymmetric ePSF Wing (E2_RIDGE4_650_P3)")
    ax.axhline(0.0, color="black", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=20, ha="right", fontsize=8.5)
    ax.set_ylabel("Bright-Control Mean Δδ (NEWFIRM − Gaia) [mas]")
    ax.set_title("C. Elimination of +19..+85 mas +Y Coma Bias\n(Strictly Non-Target Matched-Flux Controls)")
    ax.legend(fontsize=7.5, loc="upper left", framealpha=0.92)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    out = FIG_DIR / "fig1_footprint_saturation_and_coma_rescue.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def make_fig2():
    v0 = pd.read_csv(RESULTS_DIR / "stage2_controls_primary_v0.csv")
    sens = pd.read_csv(RESULTS_DIR / "target_sensitivity_matrix.csv")
    cal = json.loads((RESULTS_DIR / "stage2_control_calibration_summary.json").read_text())
    pwr = pd.read_csv(RESULTS_DIR / "target_companion_power_grid.csv")
    t_inj = pd.read_csv(RESULTS_DIR / "target_signed_injections_KXs_im4.csv")

    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=160)

    # Panel A: 2D Astrometric Plane (KXs im4 controls, positive binary, target V0 vs naive V9)
    ax = axes[0]
    f_k4 = cal["per_band_combined"]["KXs"]["im4_file"]
    df_k4 = v0[v0["archive_name"] == f_k4]
    au_lin = df_k4[(df_k4["role"] == "AUDIT") & (df_k4["peak_raw"] <= 750) & (df_k4["peak_snr"] >= 35)]
    br_ctrl = df_k4[df_k4["role"].isin(["TRAIN", "AUDIT"]) & df_k4["mag_pred"].between(10.45, 12.05)]
    pos_bin = df_k4[df_k4["source_id"] == 661185514867704448].iloc[0]

    ax.scatter(au_lin["off_xi_mas"], au_lin["off_eta_mas"], c="gray", alpha=0.65, s=35, label=f"Blind AUDIT linear (N={len(au_lin)})")
    ax.scatter(br_ctrl["off_xi_mas"], br_ctrl["off_eta_mas"], c="#1f77b4", s=55, marker="s", label=f"Bright matched-flux (N={len(br_ctrl)})")
    ax.scatter([pos_bin["off_xi_mas"]], [pos_bin["off_eta_mas"]], c="#ff7f0e", marker="D", s=85, edgecolors="black",
               label=f"0.348\" sat. binary ({math.hypot(pos_bin['off_xi_mas'], pos_bin['off_eta_mas']):.1f} mas)")

    # Target V0 (KXs, HX, JX combined) and naive V9 KXs
    for band, col in [("KXs", "#d62728"), ("HX", "#2ca02c"), ("JX", "#9467bd")]:
        r0 = sens[(sens["variant"] == "V0_primary_E2_650_P3") & (sens["band"] == band)].iloc[0]
        ax.errorbar([r0["off_xi_mas"]], [r0["off_eta_mas"]], xerr=[r0["sig_xi_mas"]], yerr=[r0["sig_eta_mas"]],
                    fmt="*", ms=12, color=col, capsize=3, lw=1.6, zorder=6,
                    label=f"Target {band} V0 ({r0['mahal_sig']:.2f}σ)")
    r9 = sens[(sens["variant"] == "V9_naive_C1_moffat_P3") & (sens["band"] == "KXs")].iloc[0]
    ax.scatter([r9["off_xi_mas"]], [r9["off_eta_mas"]], c="#d62728", marker="x", s=85, lw=2.0,
               label=f"Naive Moffat KXs (+{r9['off_eta_mas']:.1f} mas bias)")

    # 1-sigma & 2-sigma KXs V0 ellipse
    rk = sens[(sens["variant"] == "V0_primary_E2_650_P3") & (sens["band"] == "KXs")].iloc[0]
    for ns, ls in [(1.0, "-"), (2.0, "--")]:
        ax.add_patch(Ellipse((0, 0), 2 * ns * rk["sig_xi_mas"], 2 * ns * rk["sig_eta_mas"],
                             fill=False, edgecolor="#d62728", ls=ls, lw=1.0, alpha=0.6))
    ax.axhline(0, color="black", lw=0.7, alpha=0.5)
    ax.axvline(0, color="black", lw=0.7, alpha=0.5)
    ax.set_xlim(-55, 55)
    ax.set_ylim(-55, 90)
    ax.set_xlabel("Δα* (NEWFIRM − Gaia DR4) [mas]")
    ax.set_ylabel("Δδ (NEWFIRM − Gaia DR4) [mas]")
    ax.set_title("A. 2D Astrometric Plane & Blind Positive Recovery\n(EPIC 211904757 Null in KXs/HX/JX: 0.50–1.31σ)")
    ax.legend(fontsize=7.0, loc="upper left", framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: Anti-Inverse-Crime Signed (+/-) Companion Pull Efficiency on Target KXs im4
    ax = axes[1]
    for dk, col in [(3.0, "#d62728"), (4.0, "#1f77b4"), (5.0, "#2ca02c")]:
        gp = t_inj[(t_inj["delta_K"] == dk) & (t_inj["sign"] == +1)].groupby("rho_as")["eta"].median()
        gm = t_inj[(t_inj["delta_K"] == dk) & (t_inj["sign"] == -1)].groupby("rho_as")["eta"].median()
        ax.plot(gp.index, gp.values, "-o", color=col, ms=4.5, lw=1.6, label=f"ΔK={dk:.0f} (+c)")
        ax.plot(gm.index, gm.values, "--s", color=col, ms=4.0, lw=1.2, alpha=0.75, label=f"ΔK={dk:.0f} (−c)")
    ax.axhline(1.0, color="black", ls=":", lw=1.0)
    ax.axvspan(0.20, 0.60, color="gold", alpha=0.14, label="Target 0.2–0.6\" window")
    ax.set_xlim(0.08, 1.04)
    ax.set_ylim(0.75, 1.28)
    ax.set_xlabel("Companion Separation ρ [arcsec]")
    ax.set_ylabel("Empirical Wing-Fit Pull Efficiency η = pull / pull_linear")
    ax.set_title("B. Signed (+/−) Real-PSF Injection Response (KXs im4)\n(Core-masked wing fit maintains η ≈ 1.02–1.21)")
    ax.legend(fontsize=7.2, ncol=2, loc="lower left", framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel C: 3-Sigma Hotelling Companion Detection Power (Achieved vs 12-exp Correlated vs Uncorrelated)
    ax = axes[2]
    for dk, col in [(3.0, "#d62728"), (4.0, "#1f77b4"), (5.0, "#2ca02c")]:
        sub = pwr[pwr["delta_K"] == dk].sort_values("rho_as")
        ax.plot(sub["rho_as"], sub["P3s_achieved_2exp"], "-o", color=col, ms=4.5, lw=2.0,
                label=f"ΔK={dk:.0f} Achieved 2-exp (14.3/12.8 mas)")
        ax.plot(sub["rho_as"], sub["P3s_proj12_corr7p7"], "--", color=col, lw=1.4, alpha=0.85,
                label=f"ΔK={dk:.0f} Proj. 12-exp corr (7.7 mas)")
        ax.plot(sub["rho_as"], sub["P3s_proj12_uncorr3p5"], ":", color=col, lw=1.3, alpha=0.75)
    ax.plot([], [], ":", color="gray", lw=1.5, label="Dotted: Unverified r=0 12-exp limit (3.5 mas)")
    ax.axvspan(0.20, 0.60, color="gold", alpha=0.14)
    ax.set_xlim(0.08, 1.04)
    ax.set_ylim(-2, 104)
    ax.set_xlabel("Companion Separation ρ [arcsec]")
    ax.set_ylabel("3σ Hotelling T² Detection Probability [%]")
    ax.set_title("C. KXs − Gaia Companion Power (ΔK = 3, 4, 5)\n(Achieved & Correlated 12-exp Trail Earlier UKIRT)")
    ax.legend(fontsize=6.7, loc="upper left", framealpha=0.92)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    out = FIG_DIR / "fig2_target_astrometry_and_signed_injections.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
