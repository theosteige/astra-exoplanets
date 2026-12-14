#!/usr/bin/env python3
"""Step 7: Generate diagnostic figures, SHA-256 checksums, provenance ledger,
and strict resource/integrity verification inside ./rvsgrid211/.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RVSGRID_DIR = Path(__file__).resolve().parent
ROOT = RVSGRID_DIR.parent
RES_DIR = RVSGRID_DIR / "results"
FIG_DIR = RVSGRID_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 150,
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def fig1_static_vs_dyn() -> None:
    s_df = pd.read_csv(RES_DIR / "static_phoenix_single_fits.csv")
    a_df = pd.read_csv(RES_DIR / "twop_circular_atmosphere_grid.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))

    # Left: PHOENIX static single-star fit & feature evolution vs Teff
    ax = axes[0]
    ax2 = ax.twinx()
    for feh, col, mk in [(-0.5, "#1f77b4", "o"), (0.0, "#d62728", "s")]:
        sub = s_df[(s_df["logg"] == 5.0) & (s_df["flatten"]) & (np.isclose(s_df["feh"], feh))].sort_values("teff")
        ax.plot(sub["teff"], sub["lnL_marg_p1_vs_3500m021"], marker=mk, lw=1.8, color=col,
                label=f"Static $\\Delta\\ln\\mathcal{{L}}$ ([Fe/H]={feh:+.1f})")
        ax2.plot(sub["teff"], sub["non_caii_rms"], ls="--", marker=mk, ms=4, lw=1.2, alpha=0.75, color=col,
                 label=f"Non-Ca II TiO/metal RMS ([Fe/H]={feh:+.1f})")
    ax.axhline(0, color="k", lw=0.8, ls=":")
    ax.axvspan(3200, 3500, color="gold", alpha=0.14, label="Cooler primary range (3200-3500 K)")
    ax.set_xlabel("PHOENIX-ACES $T_{\\rm eff}$ (K) at $\\log g = 5.0$")
    ax.set_ylabel("Static $\\Delta\\ln\\mathcal{L}$ vs 3500 K, [Fe/H]=$-0.21$")
    ax2.set_ylabel("Non-Ca II TiO / Neutral Line RMS (norm. flux)")
    ax.set_ylim(-110, 10)
    ax.set_title("A. Static Gaia RVS Fit & Rising Cool TiO Bands")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower right", frameon=True, fontsize=7.5)

    # Right: 2P circular 0.227+0.227 lnLR_dyn vs lnLR_total across Teff and [Fe/H]
    ax = axes[1]
    colors = {-1.0: "#2ca02c", -0.5: "#1f77b4", -0.41: "#9467bd", -0.21: "#ff7f0e", 0.0: "#d62728"}
    for feh in (-1.0, -0.5, -0.41, -0.21, 0.0):
        sub = a_df[np.isclose(a_df["feh"], feh)].sort_values("teff")
        ax.plot(sub["teff"], sub["lnLR_dyn_nom"], marker="o", lw=1.9, color=colors[feh],
                label=f"Pure Dyn $\\ln\\mathrm{{LR}}_{{\\rm dyn}}$ ([Fe/H]={feh:+.2f})")
    for feh in (-0.41, 0.0):
        sub = a_df[np.isclose(a_df["feh"], feh)].sort_values("teff")
        ax.plot(sub["teff"], sub["lnLR_total_vs_marg0"], ls=":", marker="x", lw=1.3, color=colors[feh],
                label=f"Total $\\ln\\mathrm{{LR}}_{{\\rm tot}}$ ([Fe/H]={feh:+.2f})")
    ax.axhline(0, color="k", lw=0.9, ls="--")
    ax.set_xlabel("Component $T_{\\rm eff}$ (K), 2P Circular $0.227+0.227\\,M_\\odot$")
    ax.set_ylabel("$\\ln\\mathrm{LR}$ (Binary / Null)")
    ax.set_ylim(-18, 3.5)
    ax.set_title("B. 2P Circular: Pure Dynamical vs Static Mismatch Smearing")
    ax.legend(loc="lower right", frameon=True, ncol=1, fontsize=7.3)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_phoenix_grid_static_vs_dyn.png")
    plt.close(fig)


def fig2_26d_comparison() -> None:
    df_all = pd.read_csv(RES_DIR / "summary_26d_all_reductions.csv")
    df_qb = pd.read_csv(RES_DIR / "summary_26d_by_qbin.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.2))

    # Left: Conditional spectral LR across reductions for key models
    ax = axes[0]
    cases = ["primary", "horne", "sff", "omit38", "noise", "pdc"]
    models = [
        ("parent_3500_base_nom", "Parent 3500K base", "#7f7f7f", "s"),
        ("pbase_dyn_nom", "Paired base (dyn)", "#1f77b4", "o"),
        ("pblend_dyn_nom", "Paired blend sedZ (dyn)", "#17becf", "^"),
        ("pcool_dyn_nom", "Paired cool primary (dyn)", "#ff7f0e", "D"),
        ("p3200_dyn_nom", "Cool 3200K primary (dyn)", "#9467bd", "v"),
        ("cons_adv_dyn", "Conservative Adv (dyn)", "#d62728", "P"),
        ("fail_act_dyn", "Fail: Activity+alpha2 (dyn)", "#8c564b", "X"),
        ("fail_dark_dyn", "Fail: Dark secondary qL=0", "#2ca02c", "*"),
        ("fail_metal_dyn", "Fail: Z=0+TiO+rot30 (smear!)", "#e377c2", "<"),
    ]
    x = np.arange(len(cases))
    offsets = np.linspace(-0.34, 0.34, len(models))
    for off, (m, lbl, col, mk) in zip(offsets, models):
        sub = df_all[(df_all["model"] == m) & (df_all["case"].isin(cases))].set_index("case").loc[cases]
        ax.errorbar(x + off, sub["cond_lr"], yerr=sub["cond_se"], fmt=mk, color=col, ms=5.2, capsize=2, lw=1.0, label=lbl)
    ax.axhline(1.0, color="k", lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(cases)
    ax.set_ylabel("Conditional Spectral LR ($Z_{\\rm phot+spec}/Z_{\\rm phot}$)")
    ax.set_title("A. 26.67 d Conditional Spectral LR Across K2 Reductions")
    ax.legend(loc="lower right", frameon=True, fontsize=7.0, ncol=2)

    # Right: Breakdown by mass ratio bin q for primary & pdc
    ax = axes[1]
    q_mids = [0.375, 0.55, 0.75, 0.90, 0.975]
    q_labels = ["0.31-0.45", "0.45-0.65", "0.65-0.85", "0.85-0.95", "0.95-1.00"]
    plot_m = [
        ("parent_3500_blend_nom", "Parent 3500K blend", "#7f7f7f", "--"),
        ("pbase_dyn_nom", "Paired base (dyn)", "#1f77b4", "-"),
        ("pcool_dyn_nom", "Paired cool (dyn)", "#ff7f0e", "-"),
        ("cons_adv_dyn", "Conservative Adv (dyn)", "#d62728", "-"),
        ("fail_act_dyn", "Fail: Activity+alpha2", "#8c564b", "-."),
        ("fail_dark_dyn", "Fail: Dark qL=0", "#2ca02c", ":"),
    ]
    for case, alpha_c, mk in [("primary", 1.0, "o"), ("pdc", 0.55, "s")]:
        for m, lbl, col, ls in plot_m:
            sub = df_qb[(df_qb["model"] == m) & (df_qb["case"] == case)].sort_values("q_lo")
            lab = f"{lbl} ({case})" if case == "primary" else None
            ax.plot(np.arange(len(sub)), sub["cond_lr_in_qbin"], ls=ls, marker=mk, ms=4.5, lw=1.6 if case == "primary" else 1.0,
                    alpha=alpha_c, color=col, label=lab)
    ax.axhline(1.0, color="k", lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_xticks(np.arange(len(q_labels)))
    ax.set_xticklabels(q_labels)
    ax.set_xlabel("Mass Ratio Bin $q = M_2 / M_1$")
    ax.set_ylabel("Conditional Spectral LR Inside $q$ Bin")
    ax.set_title("B. 26.67 d Spectral LR by Mass Ratio (solid=primary, faded=pdc)")
    ax.legend(loc="lower left", frameon=True, fontsize=7.2)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_26d_conditional_lr_comparison.png")
    plt.close(fig)


def fig3_ablations_and_leaveout() -> None:
    df_abl = pd.read_csv(RES_DIR / "ablation_26d_single_factors.csv")
    df_loo26 = pd.read_csv(RES_DIR / "leaveout_26d_pcool.csv")
    df_loo2p = pd.read_csv(RES_DIR / "twop_circular_leaveout.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 6.2))

    # Left: Key single-factor ablations on primary & pdc
    ax = axes[0]
    keep_vars = [
        "base_paired_phxRVS",
        "cool_paired_phxRVS_REF",
        "cool_paired_empRP",
        "cool_paired_tricF",
        "cool_dark_qL0",
        "cool_poly3",
        "cool_unflat_poly3",
        "cool_cov_hicorr",
        "cool_cov_diag1455",
        "cool_R8500",
        "cool_vsini25",
        "cool_diffrot_0_25",
        "cool_inf2_030",
        "cool_inf2_100",
        "cool_infBoth_060",
        "cool_caii07_cool13",
        "cool_caii10_cool00_TiO_off",
        "cool_alpha2_030_170",
        "cool_feh_m05",
        "cool_feh_000",
        "cool_logg_minus05",
    ]
    sub = df_abl[df_abl["variant"].isin(keep_vars)].set_index("variant").loc[keep_vars].reset_index()
    y = np.arange(len(sub))
    ax.barh(y - 0.18, sub["primary_dyn_lr"], height=0.35, color="#1f77b4", label="primary (dyn LR)")
    ax.barh(y + 0.18, sub["pdc_dyn_lr"], height=0.35, color="#ff7f0e", alpha=0.85, label="pdc (dyn LR)")
    ax.axvline(0.0315, color="#1f77b4", ls="--", lw=0.9, label="Parent 3500K primary (0.032)")
    ax.axvline(0.1796, color="#ff7f0e", ls="--", lw=0.9, label="Parent 3500K pdc (0.180)")
    ax.axvline(1.0, color="k", ls=":", lw=0.9)
    ax.set_xscale("log")
    ax.set_yticks(y)
    ax.set_yticklabels(sub["variant"], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlabel("Conditional Spectral LR (log scale)")
    ax.set_title("A. 26.67 d Single-Factor Adversarial Ablations (R=11500)")
    ax.legend(loc="upper right", frameon=True, fontsize=7.2)

    # Right: 19 Visit-group Leave-Out for 26.67 d and 2P circular
    ax = axes[1]
    v26 = df_loo26[df_loo26["group_type"] == "visit"].sort_values("dropped_group")
    v2p_35 = df_loo2p[(df_loo2p["group_type"] == "visit") & (df_loo2p["teff"] == 3500)].sort_values("dropped_group")
    v2p_33 = df_loo2p[(df_loo2p["group_type"] == "visit") & (df_loo2p["teff"] == 3300)].sort_values("dropped_group")
    v2p_32 = df_loo2p[(df_loo2p["group_type"] == "visit") & (df_loo2p["teff"] == 3200)].sort_values("dropped_group")
    gv = v26["dropped_group"].to_numpy()
    ax.plot(gv, v26["primary_dyn_lr"], "o-", color="#1f77b4", lw=1.6, label="26.67 d primary (pcool)")
    ax.plot(gv, v26["pdc_dyn_lr"], "s-", color="#ff7f0e", lw=1.6, label="26.67 d pdc (pcool)")
    ax.plot(gv, v2p_35["LR_dyn_nom"], "^--", color="#7f7f7f", lw=1.2, label="2P circ 0.227 (3500 K)")
    ax.plot(gv, v2p_33["LR_dyn_nom"], "D-", color="#9467bd", lw=1.4, label="2P circ 0.227 (3300 K)")
    ax.plot(gv, v2p_32["LR_dyn_nom"], "v-", color="#d62728", lw=1.5, label="2P circ 0.227 (3200 K)")
    ax.axhline(1.0, color="k", ls="--", lw=0.9)
    ax.set_yscale("log")
    ax.set_xticks(gv)
    ax.set_xlabel("Dropped Gaia Visit Group Index (0..18)")
    ax.set_ylabel("Conditional / Dynamical Spectral LR")
    ax.set_title("B. 19 Visit-Group Leave-Out Stability (26.67 d & 2P Circular)")
    ax.legend(loc="lower right", frameon=True, fontsize=7.5)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_single_factor_ablations_and_leaveout.png")
    plt.close(fig)


def fig4_correlated_controls() -> None:
    df26 = pd.read_csv(RES_DIR / "mc_26d_conditional_controls.csv")
    df2p = pd.read_csv(RES_DIR / "mc_2p_circular_controls.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.2))

    # Left: 26.67 d correlated-residual null vs injected conditional LRs (median & 10-90% band)
    ax = axes[0]
    recs = ["parent_3500", "paired_cool", "cons_adv_mc"]
    injs = [
        ("null_single_3500", "Null: 3500K single", "#1f77b4"),
        ("null_single_3300_act_warp", "Null: 3300K act+warp", "#17becf"),
        ("inj_prim_post_pcool_quiet", "Inj: prim post (quiet)", "#ff7f0e"),
        ("inj_prim_post_pcool_act_rot15_warp", "Inj: prim post (act+rot15+warp)", "#d62728"),
    ]
    y_pos = []
    y_lbl = []
    idx = 0
    for rec in recs:
        obs_v = df26[(df26["recovery"] == rec) & (df26["case"] == "primary")]["obs_cond_lr"].iloc[0]
        ax.plot([obs_v, obs_v], [idx - 0.4, idx + len(injs) - 0.6], color="k", ls="--", lw=1.4)
        for iname, ilbl, col in injs:
            row = df26[(df26["recovery"] == rec) & (df26["case"] == "primary") & (df26["injected"] == iname)].iloc[0]
            ax.plot([row["mc_lr_q10"], row["mc_lr_q90"]], [idx, idx], color=col, lw=3.0, alpha=0.8)
            ax.plot(row["mc_lr_median"], idx, "o", color=col, ms=6.0)
            y_pos.append(idx)
            y_lbl.append(f"{rec}: {ilbl}")
            idx += 1
        idx += 0.6
    ax.axvline(1.0, color="gray", ls=":", lw=0.9)
    ax.set_xscale("log")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_lbl, fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlabel("26.67 d primary Conditional Spectral LR (10-50-90% MC; black dashed = obs)")
    ax.set_title("A. 26.67 d Correlated-Residual Null vs Injected Calibration")

    # Right: 2P circular correlated-residual null vs injected lnLR_dyn
    ax = axes[1]
    injs_2p = [
        ("null_3500_quiet", "Null: 3500K quiet", "#1f77b4"),
        ("null_3300_act_warp", "Null: 3300K act+warp", "#17becf"),
        ("inj_2P_3300_quiet", "Inj 2P: 3300K quiet", "#2ca02c"),
        ("inj_2P_3200_quiet", "Inj 2P: 3200K quiet", "#9467bd"),
        ("inj_2P_3250_act_rot15_warp", "Inj 2P: 3250K act+rot15+warp", "#ff7f0e"),
        ("inj_2P_3200_severe_Z00_rot25_inf60", "Inj 2P: 3200K Z0+rot25+inf60", "#d62728"),
    ]
    y_pos2, y_lbl2 = [], []
    idx = 0
    for rec in ["rec_3300_nom1", "rec_3250_cons_hc3"]:
        obs_v = df2p[df2p["recovery"] == rec]["obs_lnLR_dyn"].iloc[0]
        ax.plot([obs_v, obs_v], [idx - 0.4, idx + len(injs_2p) - 0.6], color="k", ls="--", lw=1.4)
        for iname, ilbl, col in injs_2p:
            row = df2p[(df2p["recovery"] == rec) & (df2p["injected"] == iname)].iloc[0]
            ax.plot([row["mc_q10"], row["mc_q90"]], [idx, idx], color=col, lw=3.0, alpha=0.8)
            ax.plot(row["mc_q50"], idx, "o", color=col, ms=6.0)
            y_pos2.append(idx)
            y_lbl2.append(f"{rec}: {ilbl}")
            idx += 1
        idx += 0.6
    ax.axvline(0.0, color="gray", ls=":", lw=0.9)
    ax.set_yticks(y_pos2)
    ax.set_yticklabels(y_lbl2, fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlabel("2P Circular $0.227+0.227\\,M_\\odot$ $\\ln\\mathrm{LR}_{\\rm dyn}$ (10-50-90% MC)")
    ax.set_title("B. 2P Circular Correlated-Residual Controls")

    fig.tight_layout(pad=1.5)
    fig.savefig(FIG_DIR / "fig4_correlated_residual_calibration.png")
    plt.close(fig)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    fig1_static_vs_dyn()
    fig2_26d_comparison()
    fig3_ablations_and_leaveout()
    fig4_correlated_controls()
    print("Generated all 4 diagnostic figures in rvsgrid211/figures/.", flush=True)

    # Check disk & retained size budgets
    files = sorted(p for p in RVSGRID_DIR.rglob("*") if p.is_file() and p.name not in ("SHA256SUMS.txt", "provenance.json") and "__pycache__" not in p.parts)
    total_bytes = sum(p.stat().st_size for p in files)
    st = os.statvfs(RVSGRID_DIR)
    free_gib = (st.f_bavail * st.f_frsize) / (1024 ** 3)

    # Record input hashes + all output hashes
    input_files = [
        "src/epic211_sb_physics.py",
        "src/epic211_sb_report.py",
        "src/epic211_sb_sample.py",
        "src/epic211_alternating.py",
        "rvs211/raw/bhumi_dr4_rvs_epoch_spectra.json",
        "rvs211/raw/bhumi_dr4_rvs_mean.json",
        "rvs211/raw/bhumi_dr4_source.json",
        "rvs211/results/epoch_rvs_comparison.csv",
        "rvs211/templates/phoenix_rvs_templates.npz",
        "sed211/results/lr_vs_q.csv",
        "sed211/results/empirical_model.npz",
        "ultra211/results/ucd_contrasts_mass_age.csv",
        "astrom211/data/mamajek_mlr.txt",
        "external_pixels/211904757/eb_joint/values_base.parquet",
        "external_pixels/211904757/eb_joint/values_blend.parquet",
    ]
    input_hashes = {rel: sha256_file(ROOT / rel) for rel in input_files if (ROOT / rel).exists()}

    grid_rec = json.loads((RVSGRID_DIR / "templates/grid_receipts.json").read_text())
    out_hashes = {}
    sum_lines = []
    for p in files:
        rel = str(p.relative_to(RVSGRID_DIR))
        d = sha256_file(p)
        out_hashes[rel] = {"sha256": d, "bytes": p.stat().st_size}
        sum_lines.append(f"{d}  {rel}")

    prov = {
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "scope": "Retrospective adversarial calibration of Gaia DR4 RVS spectra for EPIC 211904757 (candidate only; not a new independent test or validation claim).",
        "resource_compliance": {
            "retained_bytes": total_bytes,
            "retained_mb": round(total_bytes / 1e6, 2),
            "retained_limit_mb": 100.0,
            "retained_ok": total_bytes < 100 * 1024 * 1024,
            "free_disk_gib": round(free_gib, 3),
            "free_disk_limit_gib": 12.0,
            "free_disk_ok": free_gib >= 12.0,
            "total_model_transfer_mb": grid_rec["total_transfer_mb"],
            "transfer_limit_mb": 650.0,
            "transfer_ok": grid_rec["total_transfer_bytes"] < 650 * 1024 * 1024,
            "n_pyc_files": len(list(RVSGRID_DIR.rglob("*.pyc"))),
        },
        "input_sha256": input_hashes,
        "output_files": out_hashes,
    }
    prov_path = RVSGRID_DIR / "provenance.json"
    prov_path.write_text(json.dumps(prov, indent=2) + "\n")

    # Re-hash provenance.json into SHA256SUMS.txt
    sum_lines.append(f"{sha256_file(prov_path)}  provenance.json")
    (RVSGRID_DIR / "SHA256SUMS.txt").write_text("\n".join(sorted(sum_lines)) + "\n")

    print(
        f"Packaged provenance.json & SHA256SUMS.txt: retained={total_bytes/1e6:.2f} MB (<100 MB), "
        f"free disk={free_gib:.2f} GiB (>=12 GiB), transfer={grid_rec['total_transfer_mb']:.2f} MB (<650 MB).",
        flush=True,
    )
    assert prov["resource_compliance"]["retained_ok"]
    assert prov["resource_compliance"]["free_disk_ok"]
    assert prov["resource_compliance"]["transfer_ok"]
    assert prov["resource_compliance"]["n_pyc_files"] == 0


if __name__ == "__main__":
    main()
