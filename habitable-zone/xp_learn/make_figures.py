"""Generate compact diagnostic figures strictly from saved calibration & holdout outputs."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import xp_detector as xd

OUT_DIR = HERE / "outputs"
FIG_DIR = HERE / "figures"


def make_fig1() -> None:
    """Dispersion curves and RP cool-companion spectral profiles vs pseudo-wavelength u."""
    models, _, meta = xd.load_frozen_model(OUT_DIR / "frozen_xp_model.npz")
    libs = xd.load_static_template_libraries()
    p_rp = models["rp"]["disp_params"]
    p_bp = models["bp"]["disp_params"]

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0), dpi=130)

    # Panel A: RP & BP physical wavelength vs pseudo-wavelength u
    ax = axes[0]
    lam_rp = np.linspace(6300, 10600, 200)
    x_rp = (lam_rp - 8000.0) / 1000.0
    u_rp = p_rp[0] + (p_rp[1] * x_rp + p_rp[2] * x_rp**2 + p_rp[3] * x_rp**3)
    lam_bp = np.linspace(3400, 6900, 200)
    x_bp = (lam_bp - 5200.0) / 1000.0
    u_bp = p_bp[0] - (p_bp[1] * x_bp + p_bp[2] * x_bp**2 + p_bp[3] * x_bp**3)
    ax.plot(u_rp, lam_rp / 10.0, color="#c0392b", lw=2.2, label="RP (increasing $\\lambda$ with $u$)")
    ax.plot(u_bp, lam_bp / 10.0, color="#2980b9", lw=2.2, label="BP (decreasing $\\lambda$ with $u$)")
    ax.set_xlabel("Gaia pseudo-wavelength $u$ (samples)")
    ax.set_ylabel("Physical wavelength $\\lambda$ (nm)")
    ax.set_title("Calibrated BP/RP Prism Dispersion (cal_dev)")
    ax.set_xlim(8, 54)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=8.5)

    # Panel B: RP primary vs cool companion profiles S(u) showing red-wing leverage
    ax = axes[1]
    u_g = np.arange(8.0, 56.0, 0.5)
    for teff, col, lbl in [
        (3400.0, "#34495e", "Primary M3.5 (3400 K)"),
        (2900.0, "#e67e22", "Companion $\\Delta G\\approx 3.5$ (2900 K)"),
        (2500.0, "#c0392b", "Canonical search template (2500 K)"),
        (2100.0, "#7d3c98", "UCD $\\Delta G\\approx 7.3$ (2100 K)"),
    ]:
        lut = xd.build_btsettl_lut(teff, p_rp, libs, "rp")
        s = xd.eval_lut(lut, u_g)
        ax.plot(u_g, s, lw=2.0, color=col, label=lbl)
    # Also show shifted 2500 K companion at +400 mas (+6.8 samples)
    lut25 = xd.build_btsettl_lut(2500.0, p_rp, libs, "rp")
    ax.plot(u_g, xd.eval_lut(lut25, u_g - 6.8), lw=1.6, ls="--", color="#c0392b", alpha=0.75, label="2500 K shifted $+400$ mas ($+6.8$ px)")
    ax.axvspan(42, 54, color="#f9e79f", alpha=0.35, label="Red-wing leverage zone")
    ax.set_xlabel("RP pseudo-wavelength $u$ (samples)")
    ax.set_ylabel("Normalized RP flux density $S(u)$")
    ax.set_title("Cool Companion Red-Wing Displacement in RP")
    ax.set_xlim(8, 56)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_dispersion_and_templates.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2() -> None:
    """Negative-control null tails: cal_dev LSO (93) vs untouched holdout_learn (63)."""
    cal_sh = pd.read_csv(OUT_DIR / "cal_lso_null_2d_rp_shape.csv")
    hol_sh = pd.read_csv(OUT_DIR / "holdout_null_2d_rp_shape.csv")
    hol_an = pd.read_csv(OUT_DIR / "holdout_null_2d_rp_anchored.csv")
    hol_bp = pd.read_csv(OUT_DIR / "holdout_null_2d_bp_shape.csv")

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.7), dpi=130)
    bins = np.linspace(-6.5, 6.5, 27)

    # Panel A: RP_shape 2D extreme Z_emp (cal_dev vs holdout_learn)
    ax = axes[0]
    ax.hist(cal_sh["max_z_emp"], bins=bins, density=True, alpha=0.45, color="#c0392b", label="cal_dev max $Z_{\\rm emp}$ (93)")
    ax.hist(cal_sh["min_z_emp"], bins=bins, density=True, alpha=0.45, color="#2980b9", label="cal_dev min $Z_{\\rm emp}$ (93)")
    ax.hist(hol_sh["max_z_emp"], bins=bins, density=True, histtype="step", lw=2.0, color="#922b21", label="holdout max $Z_{\\rm emp}$ (63)")
    ax.hist(hol_sh["min_z_emp"], bins=bins, density=True, histtype="step", lw=2.0, color="#1b4f72", label="holdout min $Z_{\\rm emp}$ (63)")
    ax.axvline(4.5, color="k", ls="--", lw=1.1, label="2D threshold ($\\pm 4.5$)")
    ax.axvline(-4.5, color="k", ls="--", lw=1.1)
    ax.set_xlabel("2D Map Extreme $Z_{\\rm emp}$ (rp_shape)")
    ax.set_ylabel("Density")
    ax.set_title("2D Null Extremes (cal_dev vs Holdout)")
    ax.set_ylim(0, 0.98)
    ax.legend(frameon=False, fontsize=7.0, loc="upper right")
    ax.grid(alpha=0.25)

    # Panel B: Stellar-noise (Z_emp) vs Between-star (Z_model) tail control on Holdout
    ax = axes[1]
    bins_m = np.linspace(-8.0, 8.0, 33)
    ax.hist(hol_sh["max_z_model"], bins=bins_m, density=True, alpha=0.35, color="#7f8c8d", label="Between-star $Z_{\\rm model}$ max")
    ax.hist(hol_sh["min_z_model"], bins=bins_m, density=True, alpha=0.35, color="#95a5a6", label="Between-star $Z_{\\rm model}$ min")
    ax.hist(hol_sh["max_z_emp"], bins=bins_m, density=True, histtype="step", lw=2.0, color="#c0392b", label="Stellar-noise $Z_{\\rm emp}$ max")
    ax.hist(hol_sh["min_z_emp"], bins=bins_m, density=True, histtype="step", lw=2.0, color="#2980b9", label="Stellar-noise $Z_{\\rm emp}$ min")
    ax.axvline(4.5, color="k", ls="--", lw=1.1)
    ax.axvline(-4.5, color="k", ls="--", lw=1.1)
    ax.set_xlabel("2D Map Extreme Score (Holdout, $N=63$)")
    ax.set_title("Stellar-Noise Sandwich vs Model Variance")
    ax.set_ylim(0, 0.98)
    ax.legend(frameon=False, fontsize=7.2, loc="upper right")
    ax.grid(alpha=0.25)

    # Panel C: Holdout 2D Two-Half Consistent Peaks (pos vs neg) across models
    ax = axes[2]
    labels = ["RP_shape", "RP_anchored", "BP_shape"]
    dfs = [hol_sh, hol_an, hol_bp]
    x = np.arange(len(labels))
    for i, df in enumerate(dfs):
        pos = df["pos_cons_emp"].to_numpy()
        neg = df["neg_cons_emp"].to_numpy()
        jitter = np.linspace(-0.18, 0.18, len(pos))
        ax.scatter(np.full_like(pos, i) + jitter, pos, s=14, alpha=0.65, color="#c0392b", label="Pos consistent peak" if i == 0 else None)
        ax.scatter(np.full_like(neg, i) + jitter, neg, s=14, alpha=0.65, color="#2980b9", label="Neg consistent peak" if i == 0 else None)
    ax.axhline(4.5, color="k", ls="--", lw=1.1, label="Threshold ($\\pm 4.5$)")
    ax.axhline(-4.5, color="k", ls="--", lw=1.1)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Two-Half Consistent Peak $Z_{\\rm emp}$")
    ax.set_title("Holdout Two-Half Negative Controls ($N=63$)")
    ax.set_ylim(-5.8, 5.8)
    ax.legend(frameon=False, fontsize=7.2, loc="lower right")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_null_calibration.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3() -> None:
    """Out-of-sample completeness heatmaps + projection/processing attenuation stress."""
    raw_h = pd.read_csv(OUT_DIR / "holdout_inject_grid.csv.gz")
    raw_h["hit1d"] = (raw_h["sign"] * raw_h["sh_ze"] >= 3.5) & (raw_h["sign"] * raw_h["sh_e0"] >= 1.0) & (raw_h["sign"] * raw_h["sh_e1"] >= 1.0)
    cal_st = pd.read_csv(OUT_DIR / "cal_lso_attenuation_stress.csv")

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1), dpi=130, constrained_layout=True)

    # Panel A: Holdout all-star completeness (+1 sign, 1D orbital path threshold)
    p_all = raw_h[raw_h["sign"] == 1].pivot_table(index="dG", columns="rho", values="hit1d", aggfunc="mean")
    im0 = axes[0].imshow(p_all.values, origin="lower", aspect="auto", vmin=0, vmax=1, cmap="viridis")
    axes[0].set_xticks(range(len(p_all.columns)))
    axes[0].set_xticklabels([int(c) for c in p_all.columns], fontsize=7.5, rotation=45)
    axes[0].set_yticks(range(len(p_all.index)))
    axes[0].set_yticklabels([f"{r:.1f}" for r in p_all.index], fontsize=8)
    axes[0].set_xlabel("Separation $\\rho$ (mas)")
    axes[0].set_ylabel("Contrast $\\Delta G$ (mag)")
    axes[0].set_title("Holdout Completeness: All $G\\in[13.8,15.95]$")
    for iy in range(p_all.shape[0]):
        for ix in range(p_all.shape[1]):
            v = p_all.values[iy, ix]
            axes[0].text(ix, iy, f"{int(round(100*v))}", ha="center", va="center",
                         color="k" if v > 0.6 else "w", fontsize=6.5)

    # Panel B: Holdout bright stars (G < 15.0) completeness
    p_br = raw_h[(raw_h["sign"] == 1) & (raw_h["gmag"] < 15.0)].pivot_table(index="dG", columns="rho", values="hit1d", aggfunc="mean")
    im1 = axes[1].imshow(p_br.values, origin="lower", aspect="auto", vmin=0, vmax=1, cmap="viridis")
    axes[1].set_xticks(range(len(p_br.columns)))
    axes[1].set_xticklabels([int(c) for c in p_br.columns], fontsize=7.5, rotation=45)
    axes[1].set_yticks(range(len(p_br.index)))
    axes[1].set_yticklabels([f"{r:.1f}" for r in p_br.index], fontsize=8)
    axes[1].set_xlabel("Separation $\\rho$ (mas)")
    axes[1].set_title("Holdout Completeness: Bright $G < 15.0$")
    for iy in range(p_br.shape[0]):
        for ix in range(p_br.shape[1]):
            v = p_br.values[iy, ix]
            axes[1].text(ix, iy, f"{int(round(100*v))}", ha="center", va="center",
                         color="k" if v > 0.6 else "w", fontsize=6.5)
    cbar = fig.colorbar(im1, ax=axes[:2], shrink=0.88, pad=0.02)
    cbar.set_label("1D Recovery Fraction ($Z_{\\rm emp}\\geq 3.5$, halves $\\geq 1$)", fontsize=8)

    # Panel C: Attenuation stress at dG = 4.5 (RP_shape vs RP_anchored astrom pull)
    ax = axes[2]
    s45 = cal_st[cal_st["dG"] == 4.5]
    rhos = sorted(s45["rho"].unique())
    style = [
        ("base", "sh_hit_1d", "k", "-", "o", "RP_shape: base"),
        ("astrom_pull_full", "sh_hit_1d", "#27ae60", "--", "s", "RP_shape: full G-astrom pull"),
        ("astrom_pull_full", "an_hit_1d", "#c0392b", ":", "^", "RP_anchored: full G-astrom pull"),
        ("template_pyhammer", "sh_hit_1d", "#2980b9", "-.", "d", "RP_shape: PyHammer template"),
        ("faint_8gyr_adv", "sh_hit_1d", "#8e44ad", "--", "v", "RP_shape: 8 Gyr adv_faint"),
        ("orbital_arc_45deg", "sh_hit_1d", "#d35400", "-", "x", "RP_shape: 45° orbital arc"),
    ]
    for cname, col_v, color, ls, mk, lbl in style:
        sub = s45[s45["case"] == cname].set_index("rho").loc[rhos]
        ax.plot(rhos, sub[col_v].values, color=color, ls=ls, marker=mk, ms=4.5, lw=1.6, label=lbl)
    ax.set_xlabel("Separation $\\rho$ (mas)")
    ax.set_ylabel("1D Recovery Fraction ($\\Delta G = 4.5$)")
    ax.set_title("Projection & Processing Attenuation Stress")
    ax.set_ylim(-0.04, 1.06)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, fontsize=7.0, loc="lower right")

    fig.savefig(FIG_DIR / "fig3_completeness_and_attenuation.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1()
    make_fig2()
    make_fig3()
    for p in sorted(FIG_DIR.glob("*.png")):
        print(f"Wrote {p.name}: {p.stat().st_size/1024:.1f} KB")


if __name__ == "__main__":
    main()
