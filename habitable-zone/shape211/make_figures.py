#!/usr/bin/env python3
"""
Generate compact publication-quality diagnostic figures under ./shape211/figures/.
"""
from __future__ import annotations

import os
import sys
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
EXPORT_DIR = os.path.join(OUT, "exports")
FIG_DIR = os.path.join(OUT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

sys.path.insert(0, os.path.join(OUT, "src"))
sys.path.insert(0, OUT)
import k2_pixel_engine as eng
import run_shape_distinguishability as sd


def make_fig1():
    df_ver = pd.read_csv(os.path.join(OUT, "blind_ver_results.csv"))
    df_ver = df_ver.sort_values("sigma_8ev_eff_ppm")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=150)
    names = df_ver["name"].values
    y = np.arange(len(names))
    colors = ["#1f77b4" if f != "REFERENCE" else "#666666" for f in df_ver["family"]]
    colors[0] = "#2ca02c" if df_ver.iloc[0]["family"] != "REFERENCE" else colors[0]
    for i, nm in enumerate(names):
        if nm == "HORNE_uPLD_8_k8":
            colors[i] = "#d62728"

    ax1.barh(y - 0.18, df_ver["depth_mad_ppm"], height=0.35, color=colors, alpha=0.85, label="Single-window depth MAD")
    ax1.barh(y + 0.18, df_ver["wing_mad_ppm"], height=0.35, color=colors, alpha=0.38, hatch="//", label="Single-cadence wing MAD")
    ax1.set_yticks(y)
    ax1.set_yticklabels(names, fontsize=8)
    ax1.invert_yaxis()
    ax1.set_xlabel("Empirical Blinded Ver Scatter (ppm)")
    ax1.set_title("Disjoint Verification Control Precision (134 windows)")
    ax1.legend(fontsize=8, loc="lower right")
    ax1.grid(axis="x", alpha=0.3)

    # Panel 2: Transfer factor eta- and eta+ (transit leakage audit) for independent methods
    df_ind = df_ver[df_ver["family"] != "REFERENCE"].copy()
    y2 = np.arange(len(df_ind))
    ax2.axvline(1.0, color="k", ls="--", lw=1.0, label="Zero leakage (eta = 1.0)")
    ax2.axvspan(0.95, 1.05, color="#2ca02c", alpha=0.10, label="+/-5% leakage gate")
    ax2.scatter(df_ind["eta_dim"], y2 - 0.12, color="#1f77b4", s=45, marker="o", label="Dimming (-1000 ppm)")
    ax2.scatter(df_ind["eta_bri"], y2 + 0.12, color="#ff7f0e", s=45, marker="s", label="Brightening (+1000 ppm)")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(df_ind["name"], fontsize=8)
    ax2.invert_yaxis()
    ax2.set_xlim(0.92, 1.08)
    ax2.set_xlabel("Recovered / Injected Depth Ratio (eta)")
    ax2.set_title("Pixel-Level +/-1000 ppm Transit Leakage & Symmetry")
    ax2.legend(fontsize=8, loc="lower right")
    ax2.grid(axis="x", alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_blind_benchmark.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    df_p = pd.read_csv(os.path.join(EXPORT_DIR, "triceratops_primary_horne.csv"))
    sh = json.load(open(os.path.join(EXPORT_DIR, "shape_distinguishability.json")))
    phys = sh["physical_hypotheses"]["primary_all_8"]
    mp = sh["trapezoid_inference"]["primary_all_8"]["mcmc_posteriors"]
    t0_b = mp["t0_bkjd"]["p50"]
    p_b = mp["period_d"]["p50"]

    ret = df_p[df_p["retained"] == 1].copy()
    # Fold using best-fit ephemeris
    ret["dt_h"] = (ret["bkjd"] - (t0_b + ret["cycle"] * p_b)) * 24.0
    ret["res_ppm"] = ret["residual_ppm"]
    ret["err_ppm"] = ret["err_core_prop_ppm"]

    # Build model curves
    dt_d = np.linspace(-0.12, 0.12, 400)
    dt_h = dt_d * 24.0
    u1_m, u2_m, u1_u, u2_u = 0.43, 0.30, 0.50, 0.25

    p1a = phys["H1a_planet_central_ecc"]["params"]
    p1b = phys["H1b_planet_circular"]["params"]
    p2a = phys["H2a_grazing_twin_circ_2P"]["params"]
    p2b = phys["H2b_grazing_twin_diluted"]["params"]
    p3 = phys["H3_diluted_ultracool_host"]["params"]

    curves_k2 = {
        "H1a: Central planet (e>0, dchi2=0.00)": -1e6 * sd.physical_transit_integrated(
            dt_d - p1a["dt0_d"], sd.a_over_r_from_rho(p1a["rho_star_cgs"], eng.P_REF, 0.0),
            p1a["b"], p1a["k_rp_rs"], eng.P_REF, u1_m, u2_m, 1.0, eng.TIMEDEL_K2, p1a["v_scale"]
        ),
        "H1b: Circular planet (b=0.88, dchi2=+0.14)": -1e6 * sd.physical_transit_integrated(
            dt_d - p1b["dt0_d"], sd.a_over_r_from_rho(p1b["rho_star_cgs"], eng.P_REF, 0.0),
            p1b["b"], p1b["k_rp_rs"], eng.P_REF, u1_m, u2_m, 1.0, eng.TIMEDEL_K2, 1.0
        ),
        "H3: Diluted UCD host (k=0.25, dchi2=+0.43)": -1e6 * sd.physical_transit_integrated(
            dt_d - p3["dt0_d"], sd.a_over_r_from_rho(p3["rho_ucd_cgs"], eng.P_REF, 0.05),
            p3["b"], p3["k_ucd"], eng.P_REF, u1_u, u2_u, p3["f_ucd"], eng.TIMEDEL_K2, 1.0
        ),
        "H2b: Grazing twin (dil/ecc, dchi2=+1.81)": -1e6 * sd.physical_transit_integrated(
            dt_d - p2b["dt0_d"], sd.a_over_r_from_rho(8.5, 2.0 * eng.P_REF, 1.0),
            p2b["b"], 1.0, 2.0 * eng.P_REF, u1_m, u2_m, p2b["dilution_factor"], eng.TIMEDEL_K2, p2b["v_scale"]
        ),
        "H2a: Circ. grazing twin 2P (dchi2=+4.46)": -1e6 * sd.physical_transit_integrated(
            dt_d - p2a["dt0_d"], sd.a_over_r_from_rho(p2a["rho_star_cgs"], 2.0 * eng.P_REF, 1.0),
            p2a["b"], 1.0, 2.0 * eng.P_REF, u1_m, u2_m, 0.5, eng.TIMEDEL_K2, 1.0
        ),
    }
    curves_inst = {
        "H1a (instantaneous)": -1e6 * sd.physical_transit_integrated(
            dt_d - p1a["dt0_d"], sd.a_over_r_from_rho(p1a["rho_star_cgs"], eng.P_REF, 0.0),
            p1a["b"], p1a["k_rp_rs"], eng.P_REF, u1_m, u2_m, 1.0, 0.0, p1a["v_scale"]
        ),
        "H2a (instantaneous)": -1e6 * sd.physical_transit_integrated(
            dt_d - p2a["dt0_d"], sd.a_over_r_from_rho(p2a["rho_star_cgs"], 2.0 * eng.P_REF, 1.0),
            p2a["b"], 1.0, 2.0 * eng.P_REF, u1_m, u2_m, 0.5, 0.0, 1.0
        ),
    }

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.5, 6.8), dpi=150, sharex=True, gridspec_kw={"height_ratios": [2.2, 1.0]})

    # Individual cadences (highlight adverse cycles 0 & 1 cleanly!)
    clean = ret[(ret["near_reset"] == 0) & (ret["near_impulse"] == 0)]
    adv0 = ret[ret["near_reset"] == 1]
    adv1 = ret[ret["near_impulse"] == 1]

    ax1.errorbar(clean["dt_h"], clean["res_ppm"], yerr=clean["err_ppm"], fmt="o", ms=3.5, color="#888888", alpha=0.45, lw=0.7, label="Clean 6 events (individual)")
    ax1.errorbar(adv0["dt_h"], adv0["res_ppm"], yerr=adv0["err_ppm"], fmt="^", ms=4.5, color="#e377c2", alpha=0.75, lw=0.7, label="C5 cyc 0 (near reset)")
    ax1.errorbar(adv1["dt_h"], adv1["res_ppm"], yerr=adv1["err_ppm"], fmt="s", ms=4.0, color="#17becf", alpha=0.75, lw=0.7, label="C5 cyc 1 (near impulse)")

    # Weighted 0.35-hour phase bins
    bins = np.arange(-2.8, 2.9, 0.35)
    bx, by, be = [], [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (ret["dt_h"] >= lo) & (ret["dt_h"] < hi)
        if np.sum(m) >= 2:
            w = 1.0 / (ret.loc[m, "err_ppm"].values ** 2)
            y_v = ret.loc[m, "res_ppm"].values
            bx.append(float(np.mean(ret.loc[m, "dt_h"].values)))
            by.append(float(np.sum(w * y_v) / np.sum(w)))
            be.append(float(1.0 / np.sqrt(np.sum(w))))
    ax1.errorbar(bx, by, yerr=be, fmt="ko", ms=5.5, lw=1.4, zorder=10, label="Weighted 21-min phase bins")

    styles = [("#1f77b4", "-", 2.0), ("#2ca02c", "--", 1.8), ("#9467bd", "-.", 1.8), ("#ff7f0e", ":", 2.0), ("#d62728", "-", 1.7)]
    for (lbl, y_m), (col, ls, lw) in zip(curves_k2.items(), styles):
        ax1.plot(dt_h, y_m, color=col, ls=ls, lw=lw, label=lbl, zorder=8)

    ax1.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax1.set_xlim(-2.6, 2.6)
    ax1.set_ylim(-1950, 950)
    ax1.set_ylabel("Normalized Flux Residual (ppm)")
    ax1.set_title("EPIC 211904757 Independent Raw Pixel Photometry (HORNE-uPLD-GP, C5+C16+C18)")
    ax1.legend(fontsize=7.1, ncol=2, loc="lower center", framealpha=0.92)
    ax1.grid(alpha=0.25)

    # Bottom panel: pre-smear instantaneous contrast vs post-29.4-min smear difference from H1a
    h1a_k2 = curves_k2["H1a: Central planet (e>0, dchi2=0.00)"]
    for (lbl, y_m), (col, ls, lw) in zip(list(curves_k2.items())[1:], styles[1:]):
        short_lbl = lbl.split(":")[0] + " - H1a (K2 29.4m smeared)"
        ax2.plot(dt_h, y_m - h1a_k2, color=col, ls=ls, lw=lw, label=short_lbl)
    ax2.plot(dt_h, curves_inst["H2a (instantaneous)"] - curves_inst["H1a (instantaneous)"],
             color="#d62728", ls="--", lw=1.1, alpha=0.45, label="H2a - H1a (un-smeared instantaneous)")
    ax2.axhline(0, color="k", lw=0.6)
    ax2.set_xlabel("Time from Mid-Transit (hours)")
    ax2.set_ylabel("Model - H1a (ppm)")
    ax2.set_ylim(-480, 480)
    ax2.legend(fontsize=7.3, ncol=2, loc="upper right")
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_folded_transit_models.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    sh = json.load(open(os.path.join(EXPORT_DIR, "shape_distinguishability.json")))
    df_ucd = pd.read_csv(os.path.join(EXPORT_DIR, "ucd_depth_profile.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=150)

    # Panel 1: Profile-likelihood Delta-chi2(tau) across subsets & reductions
    for key, lbl, col, ls in [
        ("primary_all_8", "HORNE All-8 (full cov)", "#1f77b4", "-"),
        ("primary_drop_c5_0", "HORNE Drop C5-0 (reset)", "#ff7f0e", "--"),
        ("primary_drop_c5_0_1", "HORNE Drop C5-0&1", "#2ca02c", "-."),
        ("companion_sap_all_8", "Companion SAP All-8", "#9467bd", ":"),
        ("primary_triceratops_scalar_all_8", "TRICERATOPS scalar (400 ppm)", "#555555", "--"),
    ]:
        prof = sh["trapezoid_inference"][key]["profile_tau"]
        taus = [r["tau"] for r in prof]
        dc2 = [r["dchi2"] for r in prof]
        ax1.plot(taus, dc2, color=col, ls=ls, lw=1.9, label=lbl)

    ax1.axhline(1.0, color="k", ls=":", lw=0.8, alpha=0.5)
    ax1.axhline(4.0, color="k", ls=":", lw=0.8, alpha=0.5)
    ax1.text(0.03, 1.15, "1 sigma (dchi2=1)", fontsize=7.5, alpha=0.65)
    ax1.text(0.03, 4.15, "2 sigma (dchi2=4)", fontsize=7.5, alpha=0.65)
    ax1.set_xlabel("Ingress Fraction tau = T12 / T14  (0.05 = U-box, 0.50 = V-shape)")
    ax1.set_ylabel("Profile Likelihood Delta-chi2")
    ax1.set_title("Ingress/Egress Shape Profile Likelihood")
    ax1.set_xlim(0.02, 0.50)
    ax1.set_ylim(0, 6.5)
    ax1.legend(fontsize=7.5, loc="upper left")
    ax1.grid(alpha=0.25)

    # Panel 2: Theoretical distinguishability Delta-chi2 (K2 29.4-min LC vs 2-min counterfactual) + UCD depth profile
    pw = sh["distinguishability_power"]
    pairs = [("H1a", "H1b"), ("H1a", "H3"), ("H1b", "H3"), ("H1a", "H2a"), ("H1b", "H2a"), ("H3", "H2a")]
    labels = ["H1a vs H1b\n(ecc vs circ P)", "H1a vs H3\n(P vs UCD)", "H1b vs H3\n(circ P vs UCD)",
              "H1a vs H2a\n(P vs Twin)", "H1b vs H2a\n(circ P vs Twin)", "H3 vs H2a\n(UCD vs Twin)"]
    dc2_k2 = [pw["noiseless_dchi2_k2_lc_exact_grid"][a][b] for a, b in pairs]
    dc2_2m = [pw["noiseless_dchi2_2min_same_photons"][a][b] for a, b in pairs]
    x = np.arange(len(pairs))
    ax2.bar(x - 0.19, dc2_k2, width=0.36, color="#d62728", alpha=0.85, label="K2 29.4-min LC (exact 8-ev grid)")
    ax2.bar(x + 0.19, dc2_2m, width=0.36, color="#1f77b4", alpha=0.80, label="2-min short cadence (same photons)")
    ax2.axhline(4.0, color="k", ls=":", lw=0.9, label="2-sigma threshold (dchi2 = 4)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=7.5)
    ax2.set_ylabel("Noiseless Expected Pairwise Delta-chi2")
    ax2.set_title("Intrinsic Shape Distinguishability: Effect of 29.4-min Smear")
    ax2.legend(fontsize=7.5, loc="upper left")
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_shape_distinguishability.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated 3 figures under shape211/figures/")
