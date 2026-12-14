#!/usr/bin/env python3
"""Generate publication-grade diagnostic and exclusion figures inside ./astrom211/figures/."""

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from run_diagnostics import DAYS_PER_YR, P_K2_DAYS, T_REF, build_design_matrix, extract_ccd_and_transits, wls_fit
from validate_positive_controls import campbell_to_thiele_innes, orbital_al_signal

DATA_DIR = Path("data")
RES_DIR = Path("results")
FIG_DIR = Path("figures")
FIG_DIR.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 160,
})


def make_fig1():
    diag_sum = json.loads((RES_DIR / "diagnostics_summary.json").read_text())
    cal_df = pd.read_csv(RES_DIR / "unblinded_calibrated_diagnostics.csv")
    tr_df = pd.read_csv(RES_DIR / "target_transits.csv")
    per = np.load(RES_DIR / "target_periodogram.npz")
    val = json.loads((RES_DIR / "positive_controls_validation.json").read_text())
    ctrl_cat = json.loads((DATA_DIR / "control_catalog.json").read_text())
    ctrl_ea = pq.read_table(DATA_DIR / "controls_epoch_astrometry.parquet").to_pandas()
    ctrl_gs = pq.read_table(DATA_DIR / "controls_gaia_source.parquet").to_pandas().set_index("source_id")

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.0))
    fig.suptitle("EPIC 211904757 (Gaia DR4 660995883467817472): Epoch Astrometry Diagnostics & Controls", fontsize=12.5, fontweight="bold")

    # Panel A: Target transit residuals vs epoch
    ax = axes[0, 0]
    t_yr = tr_df["t_yr"].to_numpy() + T_REF
    res = tr_df["res_6p_mas"].to_numpy()
    err = tr_df["err_cal_mas"].to_numpy()
    psi_deg = np.rad2deg(np.arctan2(tr_df["sin_psi"].to_numpy(), tr_df["cos_psi"].to_numpy())) % 180.0
    sc = ax.scatter(t_yr, res, c=psi_deg, cmap="twilight", s=28, zorder=4, vmin=0, vmax=180)
    ax.errorbar(t_yr, res, yerr=err, fmt="none", ecolor="0.55", elinewidth=0.9, capsize=2, zorder=3)
    ax.axhline(0.0, color="k", lw=0.8, ls="--")
    # Overlay best-fit 7p acceleration envelope (+/- 0.5 * a_tot * dt^2)
    t_grid = np.linspace(t_yr.min(), t_yr.max(), 200)
    a_tot = diag_sum["target_primary"]["a_tot_mas_yr2"]
    env = 0.5 * a_tot * (t_grid - T_REF) ** 2
    ax.plot(t_grid, env, color="tab:red", lw=1.1, ls=":", label=rf"7p accel envelope ($\pm\frac{{1}}{{2}}a_{{\rm tot}}\Delta t^2$, $1.58\sigma$)")
    ax.plot(t_grid, -env, color="tab:red", lw=1.1, ls=":")
    cb = fig.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label(r"Scan angle $\psi$ mod $180^\circ$ (deg)")
    ax.set_xlabel("Epoch (Julian Year TCB)")
    ax.set_ylabel("AL Residual (mas)")
    ax.set_title(f"(a) Target 6p Residuals (N={len(tr_df)} transits, RMS={diag_sum['target_primary']['rms_res_mas']*1000:.1f} $\\mu$as, $\\chi^2_{{\\rm red}}$={diag_sum['target_primary']['red_chi2_base']:.2f})")
    ax.legend(loc="upper right", frameon=True)
    ax.set_ylim(-0.30, 0.30)

    # Panel B: Target vs blinded local controls
    ax = axes[0, 1]
    clean = cal_df[cal_df["is_clean_single"]]
    nonclean = cal_df[(cal_df["role"] == "field20_nonclean")]
    tgt = cal_df[cal_df["role"] == "TARGET"]
    ax.scatter(clean["tr_red_chi2_cal"], clean["per_max_dchi2_cal"], color="tab:blue", s=45, alpha=0.85, label=f"Clean local controls (N={len(clean)})")
    ax.scatter(nonclean["tr_red_chi2_cal"], nonclean["per_max_dchi2_cal"], color="tab:orange", marker="s", s=40, alpha=0.75, label=f"Unfiltered field non-clean (N={len(nonclean)})")
    ax.scatter(tgt["tr_red_chi2_cal"], tgt["per_max_dchi2_cal"], color="tab:red", marker="*", s=220, edgecolor="k", lw=0.8, zorder=6, label="EPIC 211904757 (target)")
    ax.axhline(diag_sum["calibration"]["clean_per_max_dchi2_p95"], color="tab:blue", ls="--", lw=1.0, label=f"Clean controls p95 ({diag_sum['calibration']['clean_per_max_dchi2_p95']:.1f})")
    ax.axvline(1.0, color="0.5", ls=":", lw=0.9)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Calibrated Transit Reduced $\chi^2_{\rm red}$")
    ax.set_ylabel(r"Blind Periodogram $\max_P \Delta\chi^2$")
    ax.set_title("(b) Target vs Matched Local M-Dwarf Controls (region=1021)")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(True, which="both", alpha=0.2)

    # Panel C: Target blind Keplerian periodogram
    ax = axes[1, 0]
    ax.plot(per["periods_days"], per["dchi2_cal"], color="0.2", lw=0.7, label="Target calibrated 6p+TI")
    ax.axhline(diag_sum["calibration"]["clean_per_max_dchi2_median"], color="tab:blue", ls=":", lw=1.1, label=f"Clean control median max ({diag_sum['calibration']['clean_per_max_dchi2_median']:.1f})")
    ax.axhline(diag_sum["calibration"]["clean_per_max_dchi2_p95"], color="tab:blue", ls="--", lw=1.2, label=f"Clean control 95th pct ({diag_sum['calibration']['clean_per_max_dchi2_p95']:.1f})")
    ax.axvline(P_K2_DAYS, color="tab:red", ls="-.", lw=1.3, label=f"$P_{{\\rm K2}}$ = {P_K2_DAYS:.2f} d ($\\Delta\\chi^2$={diag_sum['target_primary']['k2_dchi2']:.2f})")
    ax.set_xscale("log")
    ax.set_xlim(1.0, 3000.0)
    ax.set_ylim(0, 32)
    ax.set_xlabel("Trial Orbital Period (days)")
    ax.set_ylabel(r"Circular Keplerian $\Delta\chi^2$")
    ax.set_title("(c) Blind Along-Scan Orbital Periodogram (P = 1 - 3000 d)")
    ax.legend(loc="upper right", frameon=True)
    ax.grid(True, alpha=0.2)

    # Panel D: Positive NSS control validation (shortest-period sub-mas binary 665829302223896320)
    ax = axes[1, 1]
    pos_rec = ctrl_cat["positive_orbital_controls"][0]
    sid = int(pos_rec["source_id"])
    ea_sub = ctrl_ea[ctrl_ea["source_id"] == sid]
    gs_row = ctrl_gs.loc[sid].to_dict()
    _, ptr = extract_ccd_and_transits(ea_sub, "agis")
    base_npar = 6 if int(gs_row["astrometric_params"]) == 95 else 5
    jit = diag_sum["calibration"]["sigma_floor_cal_mas"]
    perr = np.sqrt(ptr["err_al"].to_numpy()**2 + jit**2)
    t_d = ptr["t_yr"].to_numpy() * DAYS_PER_YR
    s_p, c_p = ptr["sin_psi"].to_numpy(), ptr["cos_psi"].to_numpy()
    w_p = ptr["w_al"].to_numpy()
    A, B, F, G = campbell_to_thiele_innes(
        pos_rec["semi_major_axis"], math.radians(pos_rec["inclination"]),
        math.radians(pos_rec["arg_periastron"]), math.radians(pos_rec["pos_ascending_node"])
    )
    w_orb = orbital_al_signal(t_d, s_p, c_p, pos_rec["period"], pos_rec["eccentricity"], pos_rec["t_periastron"], A, B, F, G)
    X0 = build_design_matrix(ptr, base_npar)
    b_only, _, r_null, c2_null, _ = wls_fit(X0, w_p, perr)
    b_corr, _, r_post, c2_post, _ = wls_fit(X0, w_p - w_orb, perr)
    # Plot observed orbital AL signal (w - X0 b_corr) vs predicted w_orb!
    w_obs_orb = w_p - X0 @ b_corr
    ax.errorbar(w_orb, w_obs_orb, yerr=perr, fmt="o", ms=4, color="tab:green", ecolor="0.6", elinewidth=0.8, capsize=2, label=f"Transits (N={len(ptr)})")
    lim = 0.42
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=1.0, label="1:1 exact recovery")
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_xlabel("Predicted AL Orbit from Gaia DR4 NSS (mas)")
    ax.set_ylabel("Observed AL Displacement (mas)")
    ax.set_title(f"(d) Positive Control {sid} (P={pos_rec['period']:.1f} d, a={pos_rec['semi_major_axis']:.3f} mas)\n$\\chi^2$: {c2_null:.0f} $\\rightarrow$ {c2_post:.1f} ($\\chi^2_{{\\rm red}}$={val[0]['red_chi2_after_pub_orbit']:.2f})")
    ax.legend(loc="upper left", frameon=True)
    ax.grid(True, alpha=0.2)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(FIG_DIR / "fig1_diagnostics_and_controls.png")
    plt.close(fig)
    print("Saved figures/fig1_diagnostics_and_controls.png")


def make_fig2():
    grid_df = pd.read_parquet(RES_DIR / "exclusion_grid_aqe.parquet")
    # Average over Kipping-like eccentricity weights across e=[0, 0.2, 0.4, 0.6, 0.8]
    # Weights proportional to Beta(0.867, 3.03) at grid centers [0.05, 0.2, 0.4, 0.6, 0.8]
    e_wts = {0.0: 0.45, 0.2: 0.28, 0.4: 0.16, 0.6: 0.08, 0.8: 0.03}
    grid_df["ew"] = grid_df["e"].map(e_wts)
    agg = grid_df.groupby(["a_au", "m2_msun"], as_index=False).apply(
        lambda g: pd.Series({
            "excl_3sig": np.sum(g["ew"] * g["frac_excl_3sig_cal"]) / np.sum(g["ew"]),
            "excl_3sig_psf": np.sum(g["ew"] * g["frac_excl_3sig_psf"]) / np.sum(g["ew"]),
            "log10_bf": math.log10(max(1e-6, np.sum(g["ew"] * g["bf_cal_unres"]) / np.sum(g["ew"]))),
        }), include_groups=False
    )

    a_vals = np.sort(agg["a_au"].unique())
    m2_vals = np.sort(agg["m2_msun"].unique())
    Z_ex = agg.pivot(index="m2_msun", columns="a_au", values="excl_3sig").loc[m2_vals, a_vals].to_numpy()
    Z_bf = agg.pivot(index="m2_msun", columns="a_au", values="log10_bf").loc[m2_vals, a_vals].to_numpy()

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.4), sharey=True)
    fig.suptitle(r"EPIC 211904757: Empirical Gaia DR4 Epoch-Astrometry Companion Exclusion ($M_1 = 0.323\,M_\odot$, Calibrated 6p)", fontsize=12, fontweight="bold")

    # Panel A: 3-sigma exclusion probability
    ax = axes[0]
    pcm = ax.pcolormesh(a_vals, m2_vals, 100.0 * Z_ex, shading="nearest", cmap="viridis", vmin=0, vmax=100)
    cs = ax.contour(a_vals, m2_vals, 100.0 * Z_ex, levels=[50, 90, 99], colors=["white", "yellow", "cyan"], linewidths=[1.3, 1.8, 1.3], linestyles=["--", "-", ":"])
    ax.clabel(cs, fmt="%d%%", fontsize=8.5, inline=True)
    # K2 transit period semi-major axis (~0.123-0.145 au)
    ax.axvline(0.130, color="tab:red", ls="-.", lw=1.2, label=r"$P_{\rm K2} = 26.67$ d (~0.13 au)")
    # Gaia AF window edge (~354 mas -> ~28 au) & resolved (~700 mas -> ~55 au)
    ax.axvline(28.1, color="orange", ls=":", lw=1.3, label=r"AF window half-width ($0.35'' \approx 28$ au)")
    ax.set_xscale("log")
    ax.set_xlim(0.015, 300.0)
    ax.set_ylim(0.10, 0.323)
    ax.set_xlabel("Semi-major axis $a$ (au)")
    ax.set_ylabel(r"Companion mass $M_2$ ($M_\odot$)")
    ax.set_title(r"(a) $3\sigma$ ($\Delta\chi^2 > 9$) Exclusion Probability (%) [Unresolved MLR]")
    ax.legend(loc="lower right", frameon=True, framealpha=0.88)
    cb = fig.colorbar(pcm, ax=ax, pad=0.02)
    cb.set_label("3$\\sigma$ Exclusion Fraction (%)")
    ax.annotate("Photocenter blindness\n($q \\to 1$, $f_{\\rm phot} \\to 0$)", xy=(1.5, 0.319), xytext=(8.0, 0.285),
                color="white", fontsize=8.5, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="white", lw=1.1))

    # Panel B: log10 Bayes Factor
    ax = axes[1]
    pcm2 = ax.pcolormesh(a_vals, m2_vals, Z_bf, shading="nearest", cmap="magma", vmin=-4.0, vmax=0.2)
    cs2 = ax.contour(a_vals, m2_vals, Z_bf, levels=[-2.0, -1.0], colors=["cyan", "white"], linewidths=[1.5, 1.2], linestyles=["-", "--"])
    ax.clabel(cs2, fmt={-2.0: "BF=0.01", -1.0: "BF=0.1"}, fontsize=8.5, inline=True)
    ax.axvline(0.130, color="tab:red", ls="-.", lw=1.2)
    ax.axvline(28.1, color="orange", ls=":", lw=1.3)
    ax.set_xscale("log")
    ax.set_xlim(0.015, 300.0)
    ax.set_xlabel("Semi-major axis $a$ (au)")
    ax.set_title(r"(b) Marginalized $\log_{10}$ Bayes Factor $\log_{10}\langle \exp(-\Delta\chi^2/2)\rangle$")
    sec_y = ax.secondary_yaxis("right", functions=(lambda m: m / 0.323, lambda q: q * 0.323))
    sec_y.set_ylabel(r"Mass ratio $q = M_2 / M_1$")

    cb2 = fig.colorbar(pcm2, ax=ax, pad=0.15)
    cb2.set_label(r"$\log_{10}\mathrm{BF}$ (Companion / Null)")

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig2_exclusion_heatmap_aq.png")
    plt.close(fig)
    print("Saved figures/fig2_exclusion_heatmap_aq.png")


def make_fig3():
    grid_df = pd.read_parquet(RES_DIR / "exclusion_grid_aqe.parquet")
    mc_df = pq.read_table(RES_DIR / "per_draw_exclusion_100k.parquet").to_pandas()

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.2))
    fig.suptitle("EPIC 211904757: Mass, Eccentricity, Photocenter, and Noise-Model Sensitivity", fontsize=12, fontweight="bold")

    # Panel A: 1D exclusion vs a for different M2 slices at e=0.2, plus e=0.0 vs e=0.8 for M2=0.16
    ax = axes[0]
    sub = grid_df[np.isclose(grid_df["e"], 0.2)]
    for m2_v, col in [(0.100, "tab:blue"), (0.200, "tab:green"), (0.280, "tab:orange"), (0.300, "tab:red"), (0.315, "tab:purple")]:
        sm = sub[np.isclose(sub["m2_msun"], m2_v)].sort_values("a_au")
        ax.plot(sm["a_au"], 100.0 * sm["frac_excl_3sig_cal"], lw=1.8, color=col,
                label=f"$M_2={m2_v:.3f}\\,M_\\odot$ ($q={m2_v/0.323:.2f}, f_{{\\rm phot}}={sm['f_phot_unres'].iloc[0]:.3f}$)")
    # Eccentricity envelope at M2=0.16
    s_e0 = grid_df[np.isclose(grid_df["e"], 0.0) & np.isclose(grid_df["m2_msun"], 0.160)].sort_values("a_au")
    s_e8 = grid_df[np.isclose(grid_df["e"], 0.8) & np.isclose(grid_df["m2_msun"], 0.160)].sort_values("a_au")
    y_e0 = s_e0["frac_excl_3sig_cal"].to_numpy()
    y_e8 = s_e8["frac_excl_3sig_cal"].to_numpy()
    ax.fill_between(s_e0["a_au"].to_numpy(), 100.0 * np.minimum(y_e0, y_e8),
                    100.0 * np.maximum(y_e0, y_e8),
                    color="tab:blue", alpha=0.12, label="$M_2=0.16\\,M_\\odot$ spread across $e\\in[0, 0.8]$")
    ax.axhline(90, color="0.5", ls="--", lw=0.8)
    ax.axhline(50, color="0.7", ls=":", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlim(0.015, 300.0)
    ax.set_ylim(-2, 104)
    ax.set_xlabel("Semi-major axis $a$ (au)")
    ax.set_ylabel("3$\\sigma$ Exclusion Fraction (%)")
    ax.set_title("(a) Companion Mass & Photocenter Blindness ($e=0.2$)")
    ax.legend(loc="lower left", frameon=True, fontsize=8.0)
    ax.grid(True, alpha=0.2)

    # Panel B: Marginalized over M2 in [0.10, 0.323], e in [0, 0.9] -> sensitivity variants vs a
    ax = axes[1]
    bins = np.geomspace(0.015, 300.0, 29)
    centers = np.sqrt(bins[:-1] * bins[1:])
    curves = {
        "Primary (cal 6p, unresolved MLR)": ("dchi2_cal_unres", "k", "-", 2.2),
        "AF-window transition (>250 mas)": ("dchi2_cal_psf", "tab:blue", "--", 1.8),
        "Conservative jitter (p90 controls)": ("dchi2_p90_unres", "tab:orange", "-.", 1.6),
        "Raw formal errors (no floor)": ("dchi2_raw_unres", "tab:green", ":", 1.5),
        "5-parameter baseline (cal)": ("dchi2_5p_unres", "tab:cyan", ":", 1.5),
        "Dark companion limit ($\\ell_G=0$)": ("dchi2_cal_dark", "tab:red", "--", 1.6),
    }
    for label, (col_name, color, ls, lw) in curves.items():
        vals = []
        for i in range(len(centers)):
            m = (mc_df["a_au"] >= bins[i]) & (mc_df["a_au"] < bins[i+1])
            vals.append(100.0 * np.mean(mc_df.loc[m, col_name] > 9.0))
        ax.plot(centers, vals, color=color, ls=ls, lw=lw, label=label)
    ax.axhline(90, color="0.5", ls="--", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlim(0.015, 300.0)
    ax.set_ylim(-2, 104)
    ax.set_xlabel("Semi-major axis $a$ (au)")
    ax.set_ylabel("Marginalized 3$\\sigma$ Exclusion Fraction (%)")
    ax.set_title(r"(b) Model & Noise Sensitivity (Marginalized over $M_2 \in [0.10, 0.323]\,M_\odot$)")
    ax.legend(loc="lower left", frameon=True, fontsize=8.0)
    ax.grid(True, alpha=0.2)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig3_sensitivity_curves.png")
    plt.close(fig)
    print("Saved figures/fig3_sensitivity_curves.png")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
