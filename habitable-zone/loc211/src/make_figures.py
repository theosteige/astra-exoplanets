"""Generate publication-quality diagnostic figures for ./loc211."""

from __future__ import annotations

import csv
import gzip
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from k2_data import LOC_DIR, REF_EPOCHS, target_pm_offset_arcsec


def load_gz_grid(path: Path):
    with gzip.open(path, "rt") as f:
        data = np.loadtxt(f, delimiter=",", skiprows=1)
    e = np.unique(data[:, 0])
    n = np.unique(data[:, 1])
    nx, ny = len(e), len(n)
    # data ordered by meshgrid(e, n) -> row=n, col=e
    logL_t = data[:, 5].reshape(ny, nx)
    dchi2_g = data[:, 4].reshape(ny, nx)
    return e, n, logL_t, dchi2_g


def main() -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "figure.dpi": 160,
    })

    bench = json.loads((LOC_DIR / "outputs/blind_benchmark.json").read_text())
    cv = json.loads((LOC_DIR / "outputs/cv_calibration_summary.json").read_text())
    insp = json.loads((LOC_DIR / "outputs/blinded_inspection.json").read_text())
    unb = json.loads((LOC_DIR / "outputs/target_unblind_summary.json").read_text())

    # ------------------------------------------------------------------
    # FIGURE 1: Blinded Audit Benchmark, CRLB, Power, and OOS Coverage
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))

    # Panel A: r68 & r95 vs CRLB
    ax = axes[0]
    m_order = [
        ("M5_JOINT_ST_HYBRID", "M5 Joint-ST\n+Cal-PRF"),
        ("M4_JOINT_ST_PRF", "M4 Joint-ST\n+Raw-PRF"),
        ("M3_HYBRID_WHITE", "M3 White\n+Cal-PRF"),
        ("M0_PRF_WHITE_BASE", "M0 Baseline\n(METHODS)"),
        ("M6_JOINT_ST_ROLLGUARD", "M6 Roll-Guard\n(3x)"),
        ("M1_DIAG_COV_FAIL", "M1 Diag-Cov\n(FAIL)"),
    ]
    y_pos = np.arange(len(m_order))
    r68_vals, r95_vals = [], []
    for k, _ in m_order:
        if k in cv:
            r68_vals.append(cv[k]["disjoint45_r68"])
            r95_vals.append(cv[k]["disjoint45_r95"])
        else:
            r68_vals.append(bench["audit_suite_a_r0"][k]["r68_all"])
            r95_vals.append(bench["audit_suite_a_r0"][k]["r95_dim"])

    colors95 = ["#1b7837", "#4393c3", "#74add1", "#878787", "#bababa", "#d6604d"]
    ax.barh(y_pos + 0.18, r95_vals, height=0.34, color=colors95, alpha=0.9, label="Disjoint r95")
    ax.barh(y_pos - 0.18, r68_vals, height=0.34, color=colors95, alpha=0.45, hatch="//", edgecolor="k", linewidth=0.4, label="Disjoint r68")
    ax.axvline(insp["crlb"]["pure_photon_read_sky_8ev"]["r95_arcsec"], color="#2166ac", ls=":", lw=1.4, label="CRLB-0 Photon r95 (0.40\")")
    ax.axvline(insp["crlb"]["photon_plus_free_1d_roll_8ev"]["r95_arcsec"], color="#762a83", ls="--", lw=1.4, label="CRLB-1 Roll-free r95 (0.70\")")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl in m_order], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Empirical Radial Error (arcsec, +1000 ppm)")
    ax.set_title("A. Blinded Disjoint Precision vs CRLB")
    ax.set_xlim(0, 2.95)
    ax.legend(loc="upper right", frameon=True, fontsize=7.5)
    ax.grid(axis="x", alpha=0.25)

    # Panel B: Offset Rejection Power (Audit Suite B)
    ax = axes[1]
    radii = [0.25, 0.50, 0.75, 1.00, 1.50, 2.00]
    plot_m = [
        ("M5_JOINT_ST_HYBRID", "M5 Joint-ST + Cal-PRF (Winner)", "#1b7837", "-o", 2.2),
        ("M4_JOINT_ST_PRF", "M4 Joint-ST + Raw-PRF", "#4393c3", "--s", 1.5),
        ("M0_PRF_WHITE_BASE", "M0 Baseline (METHODS)", "#525252", "-.^", 1.7),
        ("M2_EMP2D_GRAD_FAIL", "M2 Emp2D Grad (FAIL)", "#e08214", ":D", 1.5),
        ("M1_DIAG_COV_FAIL", "M1 Diag Cov (FAIL)", "#b2182b", ":x", 1.5),
    ]
    for k, lbl, col, sty, lw in plot_m:
        pw = [bench["audit_suite_b_offsets"][k]["by_radius"][f"{r:.2f}"]["power_rej0_95_cal"] * 100 for r in radii]
        ax.plot(radii, pw, sty, color=col, lw=lw, ms=5, label=lbl)
    ax.axvspan(0.0, 0.60, color="#fddbc7", alpha=0.35, label="Untested by CFHT/UKIRT (<0.60\")")
    ax.set_xlabel("Injected Offset Radius (arcsec)")
    ax.set_ylabel("95% Target-Rejection Power (%)")
    ax.set_title("B. Disjoint Audit Offset Discrimination")
    ax.set_xlim(0.2, 2.08)
    ax.set_ylim(-2, 102)
    ax.legend(loc="lower right", frameon=True, fontsize=7.2)
    ax.grid(alpha=0.25)

    # Panel C: Out-of-Sample Coverage Calibration
    ax = axes[2]
    cov_m = [
        ("M5_JOINT_ST_HYBRID", "M5"),
        ("M4_JOINT_ST_PRF", "M4"),
        ("M3_HYBRID_WHITE", "M3"),
        ("M0_PRF_WHITE_BASE", "M0"),
        ("M1_DIAG_COV_FAIL", "M1\n(FAIL)"),
    ]
    x = np.arange(len(cov_m))
    raw95 = [bench["audit_suite_a_r0"][k]["cov95_raw"] * 100 for k, _ in cov_m]
    cv95 = [cv[k]["cv_mean_cov95"] * 100 if k in cv else bench["audit_suite_a_r0"][k]["cov95_cal"] * 100 for k, _ in cov_m]
    cv68 = [cv[k]["cv_mean_cov68"] * 100 if k in cv else bench["audit_suite_a_r0"][k]["cov68_cal"] * 100 for k, _ in cov_m]
    w = 0.25
    ax.bar(x - w, raw95, width=w, color="#d6604d", alpha=0.85, label="Raw uncal 95%")
    ax.bar(x, cv95, width=w, color="#1b7837", alpha=0.85, label="OOS Student-t 95%")
    ax.bar(x + w, cv68, width=w, color="#4393c3", alpha=0.85, label="OOS Student-t 68%")
    ax.axhline(95.0, color="#1b7837", ls="--", lw=1.1)
    ax.axhline(68.3, color="#4393c3", ls=":", lw=1.1)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in cov_m])
    ax.set_ylabel("Empirical Out-of-Sample Coverage (%)")
    ax.set_title("C. Out-of-Sample Coverage Calibration")
    ax.set_ylim(0, 108)
    ax.legend(loc="lower left", frameon=True, fontsize=7.5)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    fig.savefig(LOC_DIR / "figures/fig1_blind_audit_benchmark.png", dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------------
    # FIGURE 2: Calibrated 2D Geometry-Only Likelihood Maps (Comoving & Fixed-BG @ CFHT 2007.86)
    # ------------------------------------------------------------------
    e_c, n_c, logLt_c, dchi2g_c = load_gz_grid(LOC_DIR / "outputs/k2_geom_likelihood_comoving_grid.csv.gz")
    e_b, n_b, logLt_b, dchi2g_b = load_gz_grid(LOC_DIR / "outputs/k2_geom_likelihood_fixed_bg_2007p86_grid.csv.gz")

    cal_p = unb["calibration"][unb["primary_method"]]
    kt, nut = cal_p["student_t_kappa"], cal_p["student_t_nu"]
    # Student-t logL drop from peak for 68%, 90%, 95% contours
    def _dlogL_level(alpha):
        thr = nut * kt * (alpha ** (-2.0 / nut) - 1.0)
        return -0.5 * (nut + 2.0) * math.log1p(thr / (nut * kt))

    lvls_drop = [_dlogL_level(0.05), _dlogL_level(0.10), _dlogL_level(1.0 - 0.6827)]

    fig, axes = plt.subplots(1, 2, figsize=(11.6, 5.1))

    # Panel A: Comoving offset
    ax = axes[0]
    im = ax.pcolormesh(e_c, n_c, np.maximum(logLt_c, -8.0), cmap="viridis", shading="auto", vmin=-7.5, vmax=0.3)
    peak_c = float(np.max(logLt_c))
    cs = ax.contour(e_c, n_c, logLt_c - peak_c, levels=lvls_drop, colors=["white", "#fdae61", "#d7191c"], linewidths=[1.8, 1.3, 1.5], linestyles=["-", "--", "-"])
    ax.clabel(cs, fmt={lvls_drop[0]: "95%", lvls_drop[1]: "90%", lvls_drop[2]: "68%"}, fontsize=8, inline=True)

    # Mark target, M5 MLE, M0 MLE, and CFHT/UKIRT circles
    m5_all = next(s for s in unb["subsets"] if s["method"] == unb["primary_method"] and s["label"] == "All-8 (common flux)")
    m0_all = next(s for s in unb["subsets"] if s["method"] == unb["companion_baseline"] and s["label"] == "All-8 (common flux)")
    ax.plot(0, 0, "*", color="cyan", ms=11, mec="k", mew=0.6, label="EPIC 211904757 (0, 0)")
    ax.plot(m5_all["east_arcsec"], m5_all["north_arcsec"], "o", color="#ff3333", ms=6.5, mec="w", mew=0.8, label=f"M5 MLE ({m5_all['east_arcsec']:+.2f}\", {m5_all['north_arcsec']:+.2f}\")")
    ax.plot(m0_all["east_arcsec"], m0_all["north_arcsec"], "s", color="#fee08b", ms=5.5, mec="k", mew=0.6, label=f"M0 MLE ({m0_all['east_arcsec']:+.2f}\", {m0_all['north_arcsec']:+.2f}\")")

    th = np.linspace(0, 2 * math.pi, 200)
    ax.plot(0.60 * np.cos(th), 0.60 * np.sin(th), "--", color="cyan", lw=1.1, alpha=0.85, label="CFHT inner limit (0.60\")")
    ax.plot(1.00 * np.cos(th), 1.00 * np.sin(th), ":", color="white", lw=1.1, alpha=0.85, label="UKIRT inner limit (1.00\")")

    # Show C5/C18 and C16 roll axes in corner
    ax.annotate("", xy=(-1.55, -2.05), xytext=(-2.25, -2.10), arrowprops=dict(arrowstyle="<->", color="#a6dba0", lw=1.8))
    ax.text(-1.90, -2.35, "C5/C18 roll", color="#a6dba0", ha="center", fontsize=8, fontweight="bold")
    ax.annotate("", xy=(-2.05, -1.35), xytext=(-2.22, -2.02), arrowprops=dict(arrowstyle="<->", color="#f4a582", lw=1.8))
    ax.text(-1.55, -1.55, "C16 roll", color="#f4a582", ha="center", fontsize=8, fontweight="bold")

    ax.set_xlim(2.5, -2.5)  # Astronomy convention: East left!
    ax.set_ylim(-2.5, 2.5)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$\Delta$ East (arcsec; East left)")
    ax.set_ylabel(r"$\Delta$ North (arcsec)")
    ax.set_title(r"A. Comoving Bound Companion $\ln \mathcal{L}_{\rm geom}^{(t)}(\theta; \theta_0)$")
    ax.legend(loc="upper right", frameon=True, facecolor="black", framealpha=0.55, labelcolor="white", fontsize=7.4)
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(r"$\ln [\mathcal{L}_{\rm geom}(\theta)/\mathcal{L}_{\rm geom}(0)]$")

    # Panel B: Fixed-ICRS Background Star in CFHT 2007.86 reference frame
    ax = axes[1]
    im2 = ax.pcolormesh(e_b, n_b, np.maximum(logLt_b, -8.0), cmap="viridis", shading="auto", vmin=-7.5, vmax=0.3)
    peak_b = float(np.max(logLt_b))
    cs2 = ax.contour(e_b, n_b, logLt_b - peak_b, levels=lvls_drop, colors=["white", "#fdae61", "#d7191c"], linewidths=[1.8, 1.3, 1.5], linestyles=["-", "--", "-"])
    ax.clabel(cs2, fmt={lvls_drop[0]: "95%", lvls_drop[1]: "90%", lvls_drop[2]: "68%"}, fontsize=8, inline=True)

    # Proper motion track of EPIC 211904757 relative to its 2007.86 CFHT sky position
    pm_epochs = [
        ("CFHT\n2007.9", REF_EPOCHS["cfht_megaprime"]),
        ("K2 C5\n2015.4", REF_EPOCHS["k2_c5_mid"]),
        ("UKIRT\n2016.1", REF_EPOCHS["ukirt_wfcam"]),
        ("Gaia\n2017.5", REF_EPOCHS["gaia_dr4"]),
        ("K2 C18\n2018.4", REF_EPOCHS["k2_c18_mid"]),
    ]
    pm_xy = []
    for lbl, ep in pm_epochs:
        dt = ep - REF_EPOCHS["cfht_megaprime"]
        pm_xy.append([0.04827844 * dt, -0.09223222 * dt])
    pm_xy = np.array(pm_xy)
    ax.plot(pm_xy[:, 0], pm_xy[:, 1], "-o", color="cyan", lw=1.6, ms=4.5, mec="k", mew=0.5, label="Target PM track (2007.9→2018.4)")
    ax.plot(0, 0, "X", color="#ff3333", ms=9, mec="w", mew=0.8, label="CFHT 2007.86 target pos (LR=0.085)")
    ax.plot(0.60 * np.cos(th), 0.60 * np.sin(th), "--", color="#ff9999", lw=1.3, label="CFHT 2007.86 blind spot (<0.60\")")
    ax.text(pm_xy[0, 0] - 0.12, pm_xy[0, 1] + 0.18, "2007.9\n(CFHT)", color="white", fontsize=7.5, ha="left")
    ax.text(pm_xy[-1, 0] + 0.12, pm_xy[-1, 1] - 0.28, "2015–18\n(K2/Gaia)", color="cyan", fontsize=7.5, ha="right", fontweight="bold")

    ax.set_xlim(2.5, -2.5)
    ax.set_ylim(-2.5, 2.5)
    ax.set_aspect("equal")
    ax.set_xlabel(r"Fixed-BG $\Delta$ East rel. to 2007.86 target (arcsec)")
    ax.set_ylabel(r"Fixed-BG $\Delta$ North rel. to 2007.86 target (arcsec)")
    ax.set_title(r"B. Fixed-ICRS Background Star (CFHT 2007.86 Frame)")
    ax.legend(loc="upper right", frameon=True, facecolor="black", framealpha=0.55, labelcolor="white", fontsize=7.3)
    cb2 = plt.colorbar(im2, ax=ax, fraction=0.046, pad=0.03)
    cb2.set_label(r"$\ln [\mathcal{L}_{\rm geom}(\theta_{\rm bg})/\mathcal{L}_{\rm geom}(\mathrm{target})]$")

    plt.tight_layout()
    fig.savefig(LOC_DIR / "figures/fig2_sky_likelihood_maps.png", dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------------
    # FIGURE 3: Radial Geometry-Only Likelihood Ratio & Jackknife / Per-Campaign
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.4))

    # Panel A: Radial LR profile
    ax = axes[0]
    rad_rows = unb["radial_summary"]
    for m_tag, lbl, col, ls in [
        ("comoving", "Comoving bound companion", "#1b7837", "-"),
        ("fixed_bg_2017.5000", "Fixed-BG rel. to Gaia 2017.5", "#2166ac", "--"),
        ("fixed_bg_2007.8576", "Fixed-BG rel. to CFHT 2007.86", "#d95f02", "-."),
    ]:
        sub = [r for r in rad_rows if r["model"] == m_tag]
        rs = [r["r_arcsec"] for r in sub]
        lr_az = [r["azmean_LR_t"] for r in sub]
        lr_cons = [math.exp(r["max_logL_t_conservative"]) for r in sub]
        ax.semilogy(rs, lr_az, ls, color=col, lw=2.0, marker="o", ms=4, label=f"{lbl} (az-mean)")
        if m_tag == "comoving":
            ax.semilogy(rs, lr_cons, ":", color=col, lw=1.3, alpha=0.8, label="Comoving (worst-PA upper env.)")
    ax.axvline(0.60, color="#762a83", ls="--", lw=1.1, alpha=0.8)
    ax.text(0.63, 2.5e-4, "CFHT i\n(0.60\")", color="#762a83", fontsize=7.8)
    ax.axvline(1.00, color="#525252", ls=":", lw=1.1, alpha=0.8)
    ax.text(1.03, 2.5e-4, "UKIRT K\n(1.00\")", color="#525252", fontsize=7.8)
    ax.axhline(0.05, color="gray", ls="-.", lw=0.8, alpha=0.6)
    ax.text(2.45, 0.058, "LR = 0.05", color="gray", fontsize=7.5)
    ax.set_xlabel("Separation Radius r (arcsec)")
    ax.set_ylabel(r"Calibrated Geometry-Only $\mathcal{L}_{\rm geom}(r) / \mathcal{L}_{\rm geom}(\mathrm{target})$")
    ax.set_title("A. Reusable Radial Geometry-Only Likelihood Ratio (Student-t)")
    ax.set_xlim(-0.05, 3.08)
    ax.set_ylim(1.5e-4, 2.0)
    ax.legend(loc="upper right", frameon=True, fontsize=7.4)
    ax.grid(alpha=0.25, which="both")

    # Panel B: Per-campaign & Leave-One-Event-Out Jackknife (M5 vs M0)
    ax = axes[1]
    jk = unb["jackknife"]
    # Plot LOO positions
    loo5_E = [x["m5_loo_E"] for x in jk]
    loo5_N = [x["m5_loo_N"] for x in jk]
    loo0_E = [x["m0_loo_E"] for x in jk]
    loo0_N = [x["m0_loo_N"] for x in jk]
    ax.scatter(loo5_E, loo5_N, c="#1b7837", s=38, alpha=0.85, zorder=5, label="M5 Leave-1-Out (all 8)")
    ax.scatter(loo0_E, loo0_N, c="#969696", s=30, marker="s", alpha=0.75, zorder=4, label="M0 Leave-1-Out (all 8)")

    # Plot per-campaign positions (C5, C16, C18) for M5 and M0
    camp_styles = [("Campaign 5 only (3 ev)", "C5", "#2166ac"), ("Campaign 16 only (3 ev)", "C16", "#b2182b"), ("Campaign 18 only (2 ev)", "C18", "#762a83")]
    for lbl, short, col in camp_styles:
        r5 = next(s for s in unb["subsets"] if s["method"] == unb["primary_method"] and s["label"] == lbl)
        r0 = next(s for s in unb["subsets"] if s["method"] == unb["companion_baseline"] and s["label"] == lbl)
        ax.plot([r0["east_arcsec"], r5["east_arcsec"]], [r0["north_arcsec"], r5["north_arcsec"]], "-", color=col, lw=1.3, alpha=0.7)
        ax.scatter(r0["east_arcsec"], r0["north_arcsec"], marker="^", s=55, facecolor="none", edgecolor=col, lw=1.4)
        ax.scatter(r5["east_arcsec"], r5["north_arcsec"], marker="^", s=65, color=col, zorder=6, label=f"{short}: M0→M5 ({r5['east_arcsec']:+.2f}\", {r5['north_arcsec']:+.2f}\")")

    ax.plot(0, 0, "*", color="gold", ms=12, mec="k", mew=0.7, zorder=7, label="Target (0, 0)")
    ax.plot(m5_all["east_arcsec"], m5_all["north_arcsec"], "P", color="#1b7837", ms=9, mec="k", mew=0.7, zorder=8, label="M5 All-8 MLE")
    ax.plot(1.31 * np.cos(th), 1.31 * np.sin(th), "--", color="#1b7837", lw=1.1, alpha=0.7, label="M5 Calibrated 95% r=1.31\"")
    ax.set_xlim(1.85, -1.55)
    ax.set_ylim(-1.15, 1.95)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$\Delta$ East (arcsec; East left)")
    ax.set_ylabel(r"$\Delta$ North (arcsec)")
    ax.set_title("B. Per-Campaign (M0→M5) & Leave-One-Out Stability")
    ax.legend(loc="upper right", frameon=True, fontsize=6.9, ncol=1)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(LOC_DIR / "figures/fig3_radial_lr_and_jackknife.png", dpi=160)
    plt.close(fig)
    print("Generated all 3 diagnostic figures in loc211/figures/")


if __name__ == "__main__":
    main()
