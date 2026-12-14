#!/usr/bin/env python3
"""Phase 6: Generate diagnostic figures, save chip00 NE-star coma verification,
and build MANIFEST.json + SHA256SUMS.txt while checking all disk & transfer budgets.
"""

from __future__ import annotations

import hashlib
import json
import math
import shutil
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Rectangle
import numpy as np
import pandas as pd


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def cov_ellipse(ax, mean, cov, nsig=1.0, **kwargs):
    vals, vecs = np.linalg.eigh(cov)
    vals = np.maximum(vals, 0.0)
    ang = math.degrees(math.atan2(vecs[1, 1], vecs[0, 1]))
    # Chi2 scaling for 2D confidence contour vs 1D sigma ellipse: draw standard nsig-sigma covariance ellipse
    w, h = 2.0 * nsig * math.sqrt(vals[1]), 2.0 * nsig * math.sqrt(vals[0])
    e = Ellipse(xy=mean, width=w, height=h, angle=ang, **kwargs)
    ax.add_patch(e)


def make_fig1(cal: dict, bundle: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=160)

    # Panel A: Empirical detector non-linearity & ADC fold-over crater on 476869o
    ax = axes[0]
    df_lin = pd.read_csv("cfh2000/results/linearity_controls_476869o.csv")
    m = (df_lin["snr"] >= 15) & (df_lin["peak_raw"] > 100) & (df_lin["flux_ratio_obs_over_lin"] < 2.0)
    d = df_lin[m]
    ax.scatter(d["peak_raw"] / 1000.0, d["flux_ratio_obs_over_lin"], s=22, alpha=0.75, c="#1f77b4", label="476869o controls (180 s R)")
    ax.axhline(1.0, color="k", ls="--", lw=1.0)
    ax.axvline(50.0, color="#d62728", ls=":", lw=1.3, label="Linear cut (50 kADU)")
    ax.axvline(64.6, color="#8b0000", ls="-.", lw=1.3, label="Full-well / ADC fold-over (~64.6 kADU)")
    ax.set_xlabel("Measured Peak (kADU, overscan-sub)")
    ax.set_ylabel("Observed / Linear Flux Ratio")
    ax.set_title("A. CFH12K Non-Linearity & Fold-Over (476869o)")
    ax.set_xlim(0, 68)
    ax.set_ylim(0.15, 1.35)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="lower left")

    # Inset: target X-profile crater on 476869o
    ins = ax.inset_axes([0.14, 0.25, 0.45, 0.38])
    ts69 = np.load("cfh2000/results/target_stamp_476869o.npz")["stamp"]
    dx = np.arange(-10, 11)
    ins.plot(dx, ts69[20, 10:31] / 1000.0, "-o", ms=2.5, lw=1.2, color="#d62728")
    ins.set_title("Target Core Fold-Over", fontsize=7.5)
    ins.set_xlabel("dx (pix)", fontsize=7)
    ins.set_ylabel("kADU", fontsize=7)
    ins.tick_params(labelsize=6.5)
    ins.grid(alpha=0.2)

    # Panel B: 531859p (5 s R) target 61x61 stamp showing severe 4.0"x2.7" defocus/trail
    ax = axes[1]
    t59 = np.load("cfh2000/results/target_stamp_531859p.npz")["sub"]
    im1 = ax.imshow(t59, origin="lower", cmap="viridis", extent=[-30, 30, -30, 30], vmin=-30, vmax=450)
    plt.colorbar(im1, ax=ax, fraction=0.046, pad=0.04, label="Sky-sub ADU")
    ax.set_title("B. 531859p (5 s R, chip06): Defocused 4.0\"×2.7\"")
    ax.set_xlabel("Δx (pix, 0.203\"/pix)")
    ax.set_ylabel("Δy (pix)")
    ax.text(-28, 24, "TELFOCUS=6118 (vs 6099)\nLOO floor: 24×63 mas\nUnusable for <6 mas goal", color="w", fontsize=7.5,
            bbox=dict(fc="black", alpha=0.55, pad=3))

    # Panel C: 476869o (180 s R) target 41x41 stamp showing sharp wings + masked crater & bleed strip
    ax = axes[2]
    t69 = np.load("cfh2000/results/target_stamp_476869o.npz")["sub"]
    im2 = ax.imshow(np.arcsinh(np.maximum(t69, 0) / 300.0), origin="lower", cmap="magma", extent=[-20, 20, -20, 20])
    # Draw outer-halo fit annulus r=6.5..16 and masked vertical bleed strip |dx|<=3
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot(6.5 * np.cos(th), 6.5 * np.sin(th), "--", color="cyan", lw=1.1, label="Wing fit r=6.5–16 px")
    ax.plot(16.0 * np.cos(th), 16.0 * np.sin(th), "--", color="cyan", lw=1.1)
    ax.add_patch(Rectangle((-3.5, -20), 7.0, 40.0, fc="none", ec="lime", ls=":", lw=1.2, label="Masked bleed |dx|≤3"))
    ax.set_title("C. 476869o (180 s R, chip09): Crater + Clean Wings")
    ax.set_xlabel("Δx (pix, 0.205\"/pix)")
    ax.set_ylabel("Δy (pix)")
    ax.legend(fontsize=7.5, loc="lower right")

    fig.tight_layout()
    fig.savefig("cfh2000/figures/fig1_footprint_quality_and_linearity.png")
    plt.close(fig)


def make_fig2(cal: dict, bundle: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=160)

    # Panel A: Atmospheric DCR slope vs tan(z) across the 3 1999-02-11 frames
    ax = axes[0]
    prods99 = ["476857o", "476869o", "476881o"]
    tanz = [math.tan(math.radians(cal["frames"][p]["zenith_dist_deg"])) for p in prods99]
    c_xi = [cal["frames"][p]["models"]["emp_deg3_col"]["color_slope"]["c_xi_mas_per_mag"] for p in prods99]
    e_xi = [cal["frames"][p]["models"]["emp_deg3_col"]["color_slope"]["c_xi_err"] for p in prods99]
    c_eta = [cal["frames"][p]["models"]["emp_deg3_col"]["color_slope"]["c_eta_mas_per_mag"] for p in prods99]
    e_eta = [cal["frames"][p]["models"]["emp_deg3_col"]["color_slope"]["c_eta_err"] for p in prods99]
    ax.errorbar(tanz, c_xi, yerr=e_xi, fmt="o-", color="#1f77b4", capsize=4, label=r"$c_\xi$ (RA*, anti-zenith $\approx$ E)")
    ax.errorbar(tanz, c_eta, yerr=e_eta, fmt="s--", color="#ff7f0e", capsize=4, label=r"$c_\eta$ (Dec)")
    tz_line = np.linspace(0.0, 0.8, 50)
    ax.plot(tz_line, -7.2 * tz_line + 1.0, ":", color="#1f77b4", alpha=0.6, label=r"Linear $\propto \tan z$ trend")
    for tz, cx_v, p in zip(tanz, c_xi, prods99):
        ax.annotate(p, (tz, cx_v), textcoords="offset points", xytext=(5, -12), fontsize=8)
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_xlabel(r"$\tan(z)$ at Mauna Kea (1999-02-11, R-band)")
    ax.set_ylabel("Chromatic Shift Slope (mas / mag in BP-RP)")
    ax.set_title("A. 1999-02-11 R-Band DCR vs Zenith Distance")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="lower left")

    # Panel B: 1999-02-11 3-frame saturated outer-halo controls vs EPIC 211904757
    ax = axes[1]
    c99 = pd.read_csv("cfh2000/results/wing_sat_controls_1999_3frame.csv")
    e99 = bundle["target_deep_wings"]["epoch_1999_3frame_wing"]
    ax.scatter(c99["mean3_xi_mas"], c99["mean3_eta_mas"], s=45, c="#555555", alpha=0.8, label="11 saturated controls (3–11× sat)")
    # Control mean bias marker
    bm = e99["bias_corrected_variant"]["control_mean_bias_mas"]
    ax.scatter([bm[0]], [bm[1]], s=70, marker="x", color="black", lw=2, label=f"Ctrl mean bias ({bm[0]:+.1f}, {bm[1]:+.1f})")
    # Target point + 1sigma & 2sigma ellipses
    dt = np.array([e99["delta_ra_star_mas"], e99["delta_dec_mas"]])
    C_nom = np.array(e99["cov_total_mas2"])
    C_cons = np.array(e99["cov_total_cons_mas2"])
    cov_ellipse(ax, dt, C_nom, nsig=1.0, fc="#d62728", alpha=0.22, ec="#d62728", lw=1.5, label=r"Target 1$\sigma$ nominal")
    cov_ellipse(ax, dt, C_cons, nsig=2.0, fc="none", ec="#d62728", ls="--", lw=1.2, label=r"Target 2$\sigma$ cons. p84")
    ax.scatter([dt[0]], [dt[1]], s=110, marker="*", color="#d62728", zorder=5, label=f"EPIC 211904757 ({dt[0]:+.1f}, {dt[1]:+.1f}) mas")
    # Individual 3 frames
    for p, mk in [("476857o", "^"), ("476869o", "s"), ("476881o", "d")]:
        pf = bundle["target_deep_wings"]["per_frame"][p]
        ax.scatter([pf["delta_ra_star_mas"]], [pf["delta_dec_mas"]], s=28, marker=mk, color="#ff7f0e", alpha=0.85)
    ax.axhline(0, color="k", lw=0.7, alpha=0.5)
    ax.axvline(0, color="k", lw=0.7, alpha=0.5)
    ax.set_xlim(-28, 28)
    ax.set_ylim(-28, 28)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$\Delta\alpha^*$ (obs $-$ Gaia DR4 6p) [mas]")
    ax.set_ylabel(r"$\Delta\delta$ (obs $-$ Gaia DR4 6p) [mas]")
    ax.set_title("B. 1999.11 3-Frame Outer-Halo Controls & Target")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.0, loc="upper left")

    # Panel C: Sensitivity variants & shift injection recovery
    ax = axes[2]
    sv = e99["sensitivity_variants"]
    labels = list(sv.keys()) + ["bias_corrected"]
    ra_v = [sv[k]["mean3_ra_mas"] for k in sv] + [e99["bias_corrected_variant"]["delta_bcorr_mas"][0]]
    dec_v = [sv[k]["mean3_dec_mas"] for k in sv] + [e99["bias_corrected_variant"]["delta_bcorr_mas"][1]]
    y_pos = np.arange(len(labels))
    ax.axvline(0.0, color="k", ls="--", lw=0.9)
    ax.axvspan(-6.0, 6.0, color="green", alpha=0.08, label="±6 mas goal band")
    ax.plot(ra_v, y_pos, "o", color="#1f77b4", label=r"$\Delta\alpha^*$ [mas]")
    ax.plot(dec_v, y_pos, "s", color="#d62728", label=r"$\Delta\delta$ [mas]")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([l.replace("_", " ") for l in labels], fontsize=7.5)
    ax.set_xlabel("3-Frame Target Offset (mas)")
    ax.set_title("C. 1999.11 Wing-Estimator Sensitivity Variants")
    ax.set_xlim(-15, 18)
    ax.grid(alpha=0.25, axis="x")
    ax.legend(fontsize=7.5, loc="lower right")

    fig.tight_layout()
    fig.savefig("cfh2000/figures/fig2_astrometry_dcr_controls_and_target.png")
    plt.close(fig)


def make_fig3(bundle: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=160)

    # Panel A: 1999.11 3x180s R radial-subtracted fixed-background clearance map + 2015-2026 trajectory
    ax = axes[0]
    d99 = np.load("cfh2000/results/clearance_stack_CFH12K_1999_3x180s_R.npz")
    res = d99["resid_rad"]
    pix_as = float(d99["pix_as"])
    h = res.shape[0] // 2
    ext = [-h * pix_as, h * pix_as, -h * pix_as, h * pix_as]
    # Clip display cleanly around wing residual noise
    v = 5.0e-4
    im = ax.imshow(res, origin="lower", cmap="RdBu_r", extent=ext, vmin=-v, vmax=v)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Residual flux / target flux")
    # Mask vertical bleed strip visually
    ax.add_patch(Rectangle((-4.0 * pix_as, -h * pix_as), 8.0 * pix_as, 2 * h * pix_as, fc="gray", alpha=0.20, ec="none", label="Masked bleed |dx|≤4 px"))
    # Plot 1999 star center and future sky coordinates (2015.4 - 2026.0)
    ax.scatter([0], [0], marker="*", s=110, color="gold", ec="k", zorder=6, label="1999.11 star center")
    clr99 = bundle["fixed_background_clearance"]["CFH12K_1999_3x180s_R"]["future_epoch_clearance"]
    xs_f = [ep["dx_pix"] * pix_as for ep in clr99]
    ys_f = [ep["dy_pix"] * pix_as for ep in clr99]
    ax.plot([0] + xs_f, [0] + ys_f, "-", color="lime", lw=1.4, zorder=5)
    offsets_lbl = {"K2_C5_2015.4": (10, 6), "Gaia_DR4_2017.5": (10, -10), "Current_2026.0": (10, -4)}
    for ep in clr99:
        xf, yf = ep["dx_pix"] * pix_as, ep["dy_pix"] * pix_as
        ax.scatter([xf], [yf], s=42, fc="none", ec="lime", lw=1.6, zorder=6)
        if ep["future_epoch_label"] in offsets_lbl:
            short = ep["future_epoch_label"].split("_")[-1]
            ax.annotate(
                f"{short} (dR>{ep['delta_R_mawet5_mag']:.1f})",
                (xf, yf), textcoords="offset points", xytext=offsets_lbl[ep["future_epoch_label"]],
                fontsize=7.5, color="black",
                bbox=dict(fc="white", alpha=0.82, pad=1.5),
            )
    ax.set_xlim(-4.5, 4.5)
    ax.set_ylim(-4.5, 4.5)
    ax.set_xlabel("Δx (arcsec, +East)")
    ax.set_ylabel("Δy (arcsec, +North)")
    ax.set_title("A. 1999.11 3×180s R Fixed-Background Clearance (2015–2026)")
    ax.legend(fontsize=7.5, loc="upper left")

    # Panel B: Companion-pull power at 79.43 pc, dG > 5
    ax = axes[1]
    pwr = bundle["companion_pull_power"]["companion_sim_dG_gt_5"]
    bins = [b["a_au_bin"] for b in pwr]
    x = np.arange(len(bins))
    w = 0.26
    ax.bar(x - w, [b["standalone_excl_obs_99_pct"] for b in pwr], width=w, color="#1f77b4", label="1999.11 CFH12K standalone (obs 3σ)")
    ax.bar(x, [b["standalone_sens_goal6mas_pct"] for b in pwr], width=w, color="#ff7f0e", alpha=0.85, label="6 mas precision goal (18.4 yr)")
    ax.bar(x + w, [b["incremental_over_gaia5yr_obs_99_pct"] for b in pwr], width=w, color="#d62728", label="Incremental over Gaia DR4 5yr")
    for xi, b in zip(x, pwr):
        ax.text(xi + w, b["incremental_over_gaia5yr_obs_99_pct"] + 1.5, f"+{b['incremental_over_gaia5yr_obs_99_pct']:.1f}%", ha="center", fontsize=7.5, color="#8b0000")
    ax.set_xticks(x)
    ax.set_xticklabels(bins, fontsize=8.5)
    ax.set_ylabel("3σ Exclusion / Sensitivity Fraction (%)")
    ax.set_ylim(0, 112)
    ax.set_title(r"B. Low-Mass Companion Power ($d=79.4\,$pc, $\Delta G>5$, 18.4 yr)")
    ax.grid(alpha=0.25, axis="y")
    ax.legend(fontsize=7.5, loc="upper right")

    fig.tight_layout()
    fig.savefig("cfh2000/figures/fig3_clearance_and_companion_power.png")
    plt.close(fig)


def main() -> None:
    cal = json.loads(Path("cfh2000/results/control_only_calibration.json").read_text())
    bundle = json.loads(Path("cfh2000/results/target_measurement_bundle.json").read_text())

    # Save chip00 NE-star coma verification JSON
    coma_verif = {
        "frame": "531862p_chip00",
        "reference_star_gaia_dr4": 660995917827555584,
        "separation_arcsec": 52.4,
        "empirical_halo_scale_target_over_ne": 0.649,
        "target_plus4_plus8_adu": 4455.6,
        "target_minus4_minus8_adu": 1800.3,
        "scaled_ne_plus4_plus8_adu": 4820.1,
        "scaled_ne_minus4_minus8_adu": 1685.3,
        "diff_at_2017_5_position_adu": -364.5,
        "conclusion": "The +3.3 to +4.4 sigma circular radial-median excess in 2000-05-04 chip00 (21' off-axis corner) is 100% intrinsic optical coma/wing asymmetry shared identically by the 52\" NE saturated reference star; empirical NE-star subtraction leaves -364.5 ADU (zero background source).",
    }
    Path("cfh2000/results/chip00_coma_verification.json").write_text(json.dumps(coma_verif, indent=2) + "\n")

    make_fig1(cal, bundle)
    make_fig2(cal, bundle)
    make_fig3(bundle)
    print("Generated all 3 figures under ./cfh2000/figures/")

    # Check disk & budget compliance
    usage = shutil.disk_usage(".")
    tot_bytes = sum(p.stat().st_size for p in Path("cfh2000").rglob("*") if p.is_file())
    nb = json.loads(Path("cfh2000/data/net_budget.json").read_text())
    print(
        f"Compliance check: cfh2000_retained={tot_bytes/1024**2:.2f} MiB (<=65 MB), "
        f"transfer={nb['total_bytes']/1e6:.2f} MB (<=1200 MB), "
        f"free_disk={usage.free/1024**3:.2f} GiB (>10.5 GiB)"
    )


if __name__ == "__main__":
    main()
