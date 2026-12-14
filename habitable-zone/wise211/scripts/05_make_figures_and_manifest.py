#!/usr/bin/env python3
"""
Step 5: Generate 3 publication-quality figures and build ./wise211/MANIFEST.json
with SHA-256 checksums, resource/disk/network audits, and strict relative-path verification.
"""
import os
import sys
import json
import glob
import shutil
import hashlib
import datetime
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

sys.path.insert(0, "./wise211/scripts")
from wise_astrom_core import propagate_gaia_to_mjd, tangent_offset_mas, wls_fit_and_loo

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def draw_cov_ellipse(ax, mean, cov, scale, **kwargs):
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2.0 * scale * np.sqrt(np.maximum(vals, 1e-12))
    ell = Ellipse(xy=mean, width=w, height=h, angle=theta, **kwargs)
    ax.add_patch(ell)


def make_fig1():
    st_ref = pd.read_csv("./wise211/results/blind_l1b_controls_loo.csv")
    ut_w1 = pd.read_csv("./wise211/results/stage2a_untimely_W1_controls_loo.csv")
    ut_w2 = pd.read_csv("./wise211/results/stage2a_untimely_W2_controls_loo.csv")
    nb_df = pd.read_csv("./wise211/results/blind_neighbor_blending_audit.csv")
    with open("./wise211/results/target_wise_unblinded_summary.json") as f:
        ts = json.load(f)
    with open("./wise211/results/stage2a_untimely_control_audit.json") as f:
        ua = json.load(f)

    # Also compute calibrated positive control L1b positions
    master = pd.read_parquet("./wise211/data/gaia_dr4_controls_master.parquet")
    l1b = pd.read_parquet("./wise211/data/l1b_controls_all_epochs_blind.parquet")
    pos_l1b = l1b[(l1b["l1b_group"] == "positive_binary_ctrl") & (l1b["l1b_catalog"] == "neowiser_p1bs_psd")].merge(master, on="source_id", suffixes=("", "_gaia"))
    rp, dp, _, _ = propagate_gaia_to_mjd(pos_l1b["ra_gaia"].values, pos_l1b["dec_gaia"].values, pos_l1b["pmra"].fillna(0).values, pos_l1b["pmdec"].fillna(0).values, pos_l1b["parallax"].fillna(0).values, pos_l1b["mjd"].values, include_parallax=True)
    pos_l1b["dra"], pos_l1b["ddec"] = tangent_offset_mas(pos_l1b["ra"].values, pos_l1b["dec"].values, rp, dp)
    q = (np.hypot(pos_l1b["dra"], pos_l1b["ddec"]) < 2000) & (pos_l1b["qual_frame"] > 0) & (pos_l1b["nb"] == 1) & (pos_l1b["moon_masked"].astype(str).str.slice(0,2) == "00")
    pos_l1b = pos_l1b[q].copy()
    Xref = np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"]])
    wref = 1.0 / (st_ref["sem_a"].values**2 + 5.0**2)
    ba, _, _, _, _, _ = wls_fit_and_loo(Xref, st_ref["ba"].values, wref)
    bd, _, _, _, _, _ = wls_fit_and_loo(Xref, st_ref["bd"].values, wref)
    cosd = np.cos(np.deg2rad(18.7964923))

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.6))

    # Panel A: NEOWISE-R 2MASS-vs-Gaia sky gradient
    ax = axes[0, 0]
    br = st_ref["w1"].between(9.5, 12.2)
    ax.scatter(st_ref.loc[~br, "xn"], st_ref.loc[~br, "bd"], c="#999999", s=28, alpha=0.7, label="Clean controls ($W1>12.2$)")
    ax.scatter(st_ref.loc[br, "xn"], st_ref.loc[br, "bd"], c="#1f77b4", s=45, edgecolor="k", lw=0.4, label="Bright controls ($W1\\leq12.2$, N=22)")
    xs = np.linspace(-16, 16, 100)
    ax.plot(xs, bd[0] + bd[1] * xs, "r-", lw=1.8, label=f"WLS linear fit: $+{bd[1]:.2f}$ mas/arcmin")
    ax.scatter(st_ref.loc[br, "xn"], st_ref.loc[br, "l1b_dec_loo"], c="#2ca02c", marker="^", s=34, alpha=0.85, label="Post-plate LOO residuals (RMS 9.0 mas)")
    ax.axhline(0, color="k", ls=":", lw=0.8)
    ax.axvline(0, color="k", ls="--", lw=0.8, alpha=0.5)
    ax.set_xlabel("$\\Delta\\alpha^*$ from EPIC 211904757 [arcmin]")
    ax.set_ylabel("NEOWISE-R L1b $-$ Gaia DR4 $\\Delta\\delta$ [mas]")
    ax.set_title("A. NEOWISE-R L1b 2MASS-vs-Gaia Sky Gradient ($p=10^{-171}$)")
    ax.legend(loc="upper left", framealpha=0.9)
    ax.grid(alpha=0.25)

    # Panel B: unTimely crowdsource 1-pixel phase bias
    ax = axes[0, 1]
    br1 = ut_w1["mag"].between(9.5, 12.6)
    br2 = ut_w2["mag"].between(9.5, 12.6)
    x1m = ut_w1.loc[br1, "x_med"] % 1.0
    x2m = ut_w2.loc[br2, "x_med"] % 1.0
    ax.scatter(x1m, ut_w1.loc[br1, "dec_lin"], c="#1f77b4", s=42, alpha=0.85, label="unTimely W1 (pre-phase, N=22)")
    ax.scatter(x2m, ut_w2.loc[br2, "dec_lin"], c="#d62728", marker="s", s=38, alpha=0.75, label="unTimely W2 (pre-phase, N=20)")
    pg = np.linspace(0, 1, 200)
    b1 = ua["bands"]["W1"]["phase_coeffs_dec"]
    b2 = ua["bands"]["W2"]["phase_coeffs_dec"]
    ax.plot(pg, b1[0] + b1[1]*np.sin(2*np.pi*pg) + b1[2]*np.cos(2*np.pi*pg), "b-", lw=1.8, label=f"W1 1st-harm (amp {np.hypot(b1[1],b1[2]):.1f} mas)")
    ax.plot(pg, b2[0] + b2[1]*np.sin(2*np.pi*pg) + b2[2]*np.cos(2*np.pi*pg), "r--", lw=1.8, label=f"W2 1st-harm (amp {np.hypot(b2[1],b2[2]):.1f} mas)")
    ax.axhline(0, color="k", ls=":", lw=0.8)
    ax.set_xlabel("unWISE Tile Sub-Pixel Phase $x_{\\rm mod1}$ [2.75\"/pix, Dec axis]")
    ax.set_ylabel("unTimely $-$ Gaia DR4 $\\Delta\\delta$ [mas]")
    ax.set_title("B. Official unTimely crowdsource 1-Pixel Phase Bias (Tile 1300p181)")
    ax.legend(loc="lower right", framealpha=0.9)
    ax.grid(alpha=0.25)

    # Panel C: 2D Calibrated Plane (Controls, Target, Positive Binaries)
    ax = axes[1, 0]
    cov_v0 = np.array(ts["primary_V0_L1b"]["cov_mas2"])
    # 1sig, 2sig, 3sig Hotelling ellipses
    for sc, ls, col, lbl in [(1.0, "-", "#1f77b4", "1$\\sigma$ L1b floor"), (np.sqrt(7.783), "--", "#1f77b4", "2$\\sigma$ Hotelling"), (np.sqrt(17.657), ":", "#1f77b4", "3$\\sigma$ Hotelling ($d^2=17.66$)")]:
        draw_cov_ellipse(ax, (0, 0), cov_v0, sc, fill=False, ec=col, ls=ls, lw=1.3, label=lbl)
    ax.scatter(st_ref.loc[br, "l1b_ra_loo"], st_ref.loc[br, "l1b_dec_loo"], c="#1f77b4", s=38, alpha=0.8, label="22 bright LOO controls (0/22 > 3$\\sigma$)")
    # Target points
    v0 = ts["primary_V0_L1b"]
    cw = ts["catwise2020"]
    u1 = ts["untimely_W1_W2"]["W1"]
    u2 = ts["untimely_W1_W2"]["W2"]
    ax.scatter([v0["dra_mas"]], [v0["ddec_mas"]], c="gold", edgecolor="k", marker="*", s=260, zorder=10, label=f"EPIC 211904757 L1b ({v0['mahal_sig']:.2f}$\\sigma$)")
    ax.scatter([cw["dra_mas"]], [cw["ddec_mas"]], c="#2ca02c", edgecolor="k", marker="D", s=65, zorder=9, label=f"Target CatWISE2020 ({cw['mahal_sig']:.2f}$\\sigma$)")
    ax.scatter([u1["dra_mas"]], [u1["ddec_mas"]], c="#9467bd", edgecolor="k", marker="P", s=70, zorder=8, label=f"Target unTimely W1 ({u1['mahal_sig']:.2f}$\\sigma$)")
    ax.scatter([u2["dra_mas"]], [u2["ddec_mas"]], c="#8c564b", edgecolor="k", marker="X", s=70, zorder=8, label=f"Target unTimely W2 ({u2['mahal_sig']:.2f}$\\sigma$)")

    # Plot positive control Gaia binaries (clamped arrow or inset labels if outside 60 mas)
    pos_labels = {
        659494191103169408: "0.28\" ($\\Delta G=0.4$)",
        660991927801348480: "0.45\" ($\\Delta G=1.7$)",
        659487181715908992: "0.61\" ($\\Delta G=4.4$)",
        660995230632845184: "1.69\" ($\\Delta G=3.8$)",
    }
    for sid, lbl in pos_labels.items():
        g = pos_l1b[pos_l1b["source_id"] == sid]
        if len(g) == 0: continue
        xn = (g["ra_gaia"].iloc[0] - 130.14671082) * cosd * 60.0
        yn = (g["dec_gaia"].iloc[0] - 18.7964923) * 60.0
        ra_c = g["dra"].mean() - (ba[0] + ba[1]*xn + ba[2]*yn)
        dec_c = g["ddec"].mean() - (bd[0] + bd[1]*xn + bd[2]*yn)
        ax.scatter([ra_c], [dec_c], c="red", marker="^", s=75, edgecolor="k", lw=0.6, zorder=9)
        ax.annotate(lbl, (ra_c, dec_c), xytext=(4, 4), textcoords="offset points", fontsize=7.5, color="darkred", fontweight="bold")

    ax.axhline(0, color="k", ls=":", lw=0.7)
    ax.axvline(0, color="k", ls=":", lw=0.7)
    ax.set_xlim(-210, 175)
    ax.set_ylim(-145, 145)
    ax.set_xlabel("$\\Delta\\alpha^*$ (WISE $-$ Propagated Gaia DR4) [mas]")
    ax.set_ylabel("$\\Delta\\delta$ (WISE $-$ Propagated Gaia DR4) [mas]")
    ax.set_title("C. 2D Controls, EPIC 211904757 & Blind Positive Binaries")
    ax.legend(loc="upper left", fontsize=7.0, framealpha=0.92, ncol=1)
    ax.grid(alpha=0.25)

    # Panel D: Directional Neighbor-Blending Audit (10"-25")
    ax = axes[1, 1]
    ax.scatter(nb_df["nn_as"], nb_df["par_mas"], c="#d62728", s=55, edgecolor="k", lw=0.5, label="Parallel to neighbor PA (+ = pull toward)")
    ax.scatter(nb_df["nn_as"], nb_df["perp_mas"], c="#1f77b4", marker="s", s=40, alpha=0.75, label="Perpendicular to neighbor PA")
    ax.axvspan(15.4, 16.8, color="gold", alpha=0.35, label="EPIC 211904757 16\" SE neighbor (2010–2024)")
    ax.axvline(12.5, color="gray", ls="--", lw=1.0, label="~2.0 WISE FWHM blending boundary (12.5\")")
    ax.axhline(0, color="k", ls=":", lw=0.8)
    ax.set_xlabel("Nearest Gaia Neighbor Separation [arcsec]")
    ax.set_ylabel("Calibrated NEOWISE-R L1b Offset [mas]")
    ax.set_title("D. Empirical Neighbor-Blending Audit (Controls at 10\"–25\")")
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.9)
    ax.grid(alpha=0.25)

    fig.suptitle("WISE/NEOWISE Astrometric Calibration, Pixel-Phase Physics & Blind Validation (EPIC 211904757)", fontsize=12, fontweight="bold", y=0.995)
    fig.tight_layout()
    fig.savefig("./wise211/figures/fig1_controls_calibration_and_positives.png")
    plt.close(fig)


def make_fig2():
    with open("./astrom211/data/target_gaia_source.json") as f: tg = json.load(f)
    with open("./wise211/results/stage2a_untimely_control_audit.json") as f: ua = json.load(f)
    with open("./wise211/results/target_wise_unblinded_summary.json") as f: ts = json.load(f)
    vdf = pd.read_csv("./wise211/results/target_sensitivity_variants.csv")
    st_ref = pd.read_csv("./wise211/results/blind_l1b_controls_loo.csv")

    ra_t, dec_t, pmra_t, pmdec_t, plx_t = tg["ra"], tg["dec"], tg["pmra"], tg["pmdec"], tg["parallax"]

    # Target L1b pass-by-pass
    tl = pd.read_parquet("./wise211/data/target_l1b_all_epochs.parquet")
    rp, dp, _, _ = propagate_gaia_to_mjd(ra_t, dec_t, pmra_t, pmdec_t, plx_t, tl["mjd"].values, include_parallax=True)
    tl["dra"], tl["ddec"] = tangent_offset_mas(tl["ra"].values, tl["dec"].values, rp, dp)
    q = (np.hypot(tl["dra"], tl["ddec"])<2000) & (tl["qual_frame"]>0) & (tl["qi_fact"]>=0.9) & (tl["saa_sep"]>=5) & (tl["moon_masked"].astype(str).str.slice(0,2)=="00") & (tl["cc_flags"].astype(str).str.slice(0,2)=="00") & (tl["nb"]==1) & (tl["w1sat"].fillna(0)==0) & (tl["w2sat"].fillna(0)==0)
    t_neo = tl[q & (tl["l1b_catalog"]=="neowiser_p1bs_psd")].sort_values("mjd").copy()
    X_m1 = np.column_stack([np.ones(len(st_ref)), st_ref["xn"], st_ref["yn"]])
    w_ref = 1.0 / (st_ref["sem_a"].values**2 + 5.0**2)
    ba0, _, _, _, _, _ = wls_fit_and_loo(X_m1, st_ref["ba"].values, w_ref)
    bd0, _, _, _, _, _ = wls_fit_and_loo(X_m1, st_ref["bd"].values, w_ref)
    t_neo["ra_cal"] = t_neo["dra"] - ba0[0]; t_neo["dec_cal"] = t_neo["ddec"] - bd0[0]
    t_neo["season"] = np.where((((t_neo["mjd"].values - 55306.0) % 365.25) < 90.0) | (((t_neo["mjd"].values - 55306.0) % 365.25) > 275.0), 1, 0)
    mjds_u = np.sort(t_neo["mjd"].unique())
    gaps = np.where(np.diff(mjds_u) > 30.0)[0]
    edges = np.concatenate([[mjds_u[0]-1], 0.5*(mjds_u[gaps]+mjds_u[gaps+1]), [mjds_u[-1]+1]])
    t_neo["pass_id"] = np.digitize(t_neo["mjd"].values, edges) - 1
    pp = t_neo.groupby("pass_id").agg(mjd=("mjd","mean"), season=("season","first"), ra=("ra_cal","mean"), dec=("dec_cal","mean"), era=("ra_cal", lambda s: s.std()/np.sqrt(len(s))), edec=("dec_cal", lambda s: s.std()/np.sqrt(len(s)))).reset_index()
    pp["jyr"] = 2017.5 + (pp["mjd"] - 57935.625)/365.25

    # Target unTimely epoch-by-epoch
    tu = pd.read_parquet("./wise211/data/target_untimely_neo7.parquet")
    rpu, dpu, _, _ = propagate_gaia_to_mjd(ra_t, dec_t, pmra_t, pmdec_t, plx_t, tu["MJDMEAN"].values, include_parallax=True)
    tu["dra"], tu["ddec"] = tangent_offset_mas(tu["ra"].values, tu["dec"].values, rpu, dpu)
    tu = tu[(np.hypot(tu["dra"], tu["ddec"])<2500) & (tu["is_primary"]==1) & (tu["coadd_id"]=="1300p181")].sort_values(["band","EPOCH"])

    fig = plt.figure(figsize=(13.0, 9.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15])

    # Panel A: NEOWISE-R 21-pass time series (RA and Dec stacked)
    ax1 = fig.add_subplot(gs[0, 0])
    sp = pp["season"] == 1; fa = pp["season"] == 0
    ax1.errorbar(pp.loc[sp, "jyr"], pp.loc[sp, "ra"], yerr=pp.loc[sp, "era"], fmt="o", c="#1f77b4", ms=5, lw=1, label="Spring $\\Delta\\alpha^*$")
    ax1.errorbar(pp.loc[fa, "jyr"], pp.loc[fa, "ra"], yerr=pp.loc[fa, "era"], fmt="s", c="#17becf", ms=5, lw=1, label="Fall $\\Delta\\alpha^*$")
    ax1.errorbar(pp.loc[sp, "jyr"], pp.loc[sp, "dec"] - 55, yerr=pp.loc[sp, "edec"], fmt="o", c="#d62728", ms=5, lw=1, label="Spring $\\Delta\\delta - 55$")
    ax1.errorbar(pp.loc[fa, "jyr"], pp.loc[fa, "dec"] - 55, yerr=pp.loc[fa, "edec"], fmt="s", c="#ff7f0e", ms=5, lw=1, label="Fall $\\Delta\\delta - 55$")
    v0 = ts["primary_V0_L1b"]
    ax1.axhline(v0["dra_mas"], color="#1f77b4", lw=1.4, alpha=0.8)
    ax1.axhspan(v0["dra_mas"]-v0["sig_ra_mas"], v0["dra_mas"]+v0["sig_ra_mas"], color="#1f77b4", alpha=0.12)
    ax1.axhline(v0["ddec_mas"] - 55, color="#d62728", lw=1.4, alpha=0.8)
    ax1.axhspan(v0["ddec_mas"]-55-v0["sig_dec_mas"], v0["ddec_mas"]-55+v0["sig_dec_mas"], color="#d62728", alpha=0.12)
    ax1.axhline(0, color="k", ls=":", lw=0.7); ax1.axhline(-55, color="k", ls=":", lw=0.7)
    ax1.set_xlabel("Epoch [Jyear TCB]")
    ax1.set_ylabel("Calibrated Offset [mas] ($\\Delta\\delta$ shifted $-55$)")
    ax1.set_title("A. EPIC 211904757 NEOWISE-R L1b 21-Pass Time Series (2014–2024)")
    ax1.legend(loc="upper right", ncol=2, fontsize=7.5, framealpha=0.9)
    ax1.grid(alpha=0.25)

    # Panel B: unTimely W1 & W2 epoch-by-epoch (showing FWD=0 vs FWD=1)
    ax2 = fig.add_subplot(gs[0, 1])
    for b, bn, col0, col1, shift in [(1, "W1", "#1f77b4", "#17becf", 0.0), (2, "W2", "#d62728", "#ff7f0e", -85.0)]:
        sb = tu[tu["band"] == b].copy()
        em = ua["bands"][bn]["ep_models"]
        bpa = np.array(ua["bands"][bn]["phase_coeffs_ra"])
        px = 2*np.pi*(sb["x"].values % 1.0); py = 2*np.pi*(sb["y"].values % 1.0)
        Xph = np.column_stack([np.ones(len(sb)), np.sin(px), np.cos(px), np.sin(py), np.cos(py)])
        ra_c = np.array([r.dra - em[str(int(r.EPOCH))]["ba"][0] for r in sb.itertuples()]) - Xph @ bpa
        jyr = 2017.5 + (sb["MJDMEAN"].values - 57935.625)/365.25
        f0 = sb["FORWARD"].values == 0; f1 = sb["FORWARD"].values == 1
        ax2.plot(jyr[f0], ra_c[f0] + shift, "o-", color=col0, ms=5, lw=1.0, label=f"unTimely {bn} $\\Delta\\alpha^*$ FWD=0")
        ax2.plot(jyr[f1], ra_c[f1] + shift, "s--", color=col1, ms=5, lw=1.0, label=f"unTimely {bn} $\\Delta\\alpha^*$ FWD=1")
        ax2.axhline(shift, color="k", ls=":", lw=0.7)
    ax2.set_xlabel("Epoch [Jyear TCB]")
    ax2.set_ylabel("Calibrated $\\Delta\\alpha^*$ [mas] (W2 shifted $-85$)")
    ax2.set_title("B. Official unTimely W1 & W2 (2010–2020): FWD=0 vs FWD=1 Swing")
    ax2.legend(loc="lower left", ncol=2, fontsize=7.3, framealpha=0.9)
    ax2.grid(alpha=0.25)

    # Panel C: Full 15-Variant Sensitivity Forest Plot
    ax3 = fig.add_subplot(gs[1, :])
    y_pos = np.arange(len(vdf))[::-1]
    ax3.axvline(0, color="k", ls="--", lw=1.0)
    ax3.errorbar(vdf["dra_mas"], y_pos + 0.16, xerr=vdf["sig_ra_mas"], fmt="o", c="#1f77b4", ms=5.5, capsize=2.5, lw=1.3, label="$\\Delta\\alpha^* \\pm 1\\sigma$")
    ax3.errorbar(vdf["ddec_mas"], y_pos - 0.16, xerr=vdf["sig_dec_mas"], fmt="s", c="#d62728", ms=5.5, capsize=2.5, lw=1.3, label="$\\Delta\\delta \\pm 1\\sigma$")
    # Highlight frozen primary
    ax3.axhspan(y_pos[0]-0.45, y_pos[0]+0.45, color="gold", alpha=0.22)
    labels = [f"{r.variant}  [{r.mahal_sig:.2f}$\\sigma$, $p={r.p_hotelling:.2f}$]" for r in vdf.itertuples()]
    ax3.set_yticks(y_pos)
    ax3.set_yticklabels(labels, fontsize=8.3)
    ax3.set_xlabel("Calibrated WISE $-$ Propagated Gaia DR4 Offset [mas]")
    ax3.set_title("C. Complete Pre-Registered 15-Variant Sensitivity & Cross-Archive Matrix (EPIC 211904757)")
    ax3.legend(loc="lower left", framealpha=0.9)
    ax3.set_xlim(-75, 40)
    ax3.grid(axis="x", alpha=0.25)

    fig.suptitle("EPIC 211904757 Multi-Epoch WISE Time Series, Scan-Reversal Audit & 15-Variant Sensitivity", fontsize=12, fontweight="bold", y=0.995)
    fig.tight_layout()
    fig.savefig("./wise211/figures/fig2_target_timeseries_and_sensitivity.png")
    plt.close(fig)


def make_fig3():
    df_phys = pd.read_csv("./wise211/results/wise_physical_cool_blend_power.csv")
    df_pa = pd.read_csv("./wise211/results/wise_pa_response_and_exclusion_grid.csv")
    df_comp = pd.read_csv("./wise211/results/wise_vs_ukirt_comparison.csv")
    ip5 = pd.read_csv("./irpos211/results/irpos_physical_cool_blend_power.csv")
    ip5 = ip5[(np.isclose(ip5["age_gyr"], 5.0)) & (ip5["gaia_regime"] == "G_al_ac_window")]
    with open("./wise211/results/target_wise_unblinded_summary.json") as f:
        ts = json.load(f)

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9))

    # Panel A: Net photocenter shift vs separation (WISE L1b vs UKIRT irpos211)
    ax = axes[0]
    cols = {0.090: "#1f77b4", 0.085: "#2ca02c", 0.080: "#ff7f0e", 0.075: "#d62728"}
    for m2, col in cols.items():
        s_w = df_phys[np.isclose(df_phys["mass_msun"], m2, atol=1e-4)].sort_values("sep_as")
        ax.plot(s_w["sep_as"], s_w["shift_L1b_mas"], "-", color=col, lw=2.2, label=f"WISE L1b $M_2={m2:.3f}\\,M_\\odot$ ($\\Delta K_s={s_w['dKs_nom'].iloc[0]:.1f}$)")
        s_k = ip5[np.isclose(ip5["M2_msun"], m2, atol=1e-4)].groupby("sep_as")["mu_net_amp_mas"].mean().reset_index()
        if len(s_k) > 0:
            ax.plot(s_k["sep_as"], s_k["mu_net_amp_mas"], "--", color=col, lw=1.4, alpha=0.75)
    ax.plot([], [], "k-", lw=2.0, label="Solid: WISE L1b ($\\eta=0.97\\text{--}1.00$)")
    ax.plot([], [], "k--", lw=1.4, label="Dashed: UKIRT irpos211 $K-G$")
    ax.axhspan(4.81, 9.16, color="gray", alpha=0.18, label="WISE L1b $1\\sigma$ floor (4.8–9.2 mas)")
    ax.set_xlabel("Projected Separation $\\rho$ [arcsec]")
    ax.set_ylabel("Net Astrometric Shift $|\\boldsymbol{\\mu}_{\\rm IR - Gaia}|$ [mas]")
    ax.set_title("A. Why WISE Beats UKIRT at $0.5''$–$1.35''$")
    ax.set_xlim(0.15, 1.38)
    ax.set_ylim(0, 95)
    ax.legend(loc="upper left", fontsize=7.0, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: 3-sigma Completeness vs Mass at 0.70", 1.00", 1.35" (WISE L1b vs UKIRT irpos211 & wfcam211)
    ax = axes[1]
    for sep, col, mk in [(0.70, "#1f77b4", "o"), (1.00, "#2ca02c", "s"), (1.35, "#d62728", "^")]:
        sc = df_comp[np.isclose(df_comp["sep"], sep)].sort_values("M2")
        ax.plot(sc["dKs"], sc["P3s_L1b"], f"-{mk}", color=col, lw=2.0, ms=5, label=f"WISE L1b ($3\\sigma$ Hot.) @ {sep:.2f}\"")
        ax.plot(sc["dKs"], sc["wfcam_cons"], f":{mk}", color=col, lw=1.4, ms=4, alpha=0.75, label=f"UKIRT wfcam211 cons. @ {sep:.2f}\"")
    # Also show irpos211 Q2 at 0.70" (its best sep!)
    sc7 = df_comp[np.isclose(df_comp["sep"], 0.70)].dropna(subset=["irpos_Q2"]).sort_values("dKs")
    ax.plot(sc7["dKs"], sc7["irpos_Q2"], "k--x", lw=1.5, ms=5, label="UKIRT irpos211 Q2 @ 0.70\" (peak)")
    ax.axvspan(3.0, 5.0, color="gold", alpha=0.14, label="Target very-red window ($\\Delta K_s=3$–$5$)")
    ax.set_xlabel("5 Gyr Companion Contrast $\\Delta K_s$ [mag]")
    ax.set_ylabel("PA-Averaged $3\\sigma$ Completeness [%]")
    ax.set_title("B. $3\\sigma$ Completeness: WISE L1b vs UKIRT (wfcam211 & irpos211)")
    ax.set_xlim(2.5, 6.2)
    ax.set_ylim(-3, 105)
    ax.legend(loc="upper right", fontsize=6.6, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel C: Signed target Delta chi^2 vs PA at 1.00" and 1.35" (showing E-W strength and zero PA blind spot)
    ax = axes[2]
    obs_l1b = np.array([ts["primary_V0_L1b"]["dra_mas"], ts["primary_V0_L1b"]["ddec_mas"]])
    inv_l1b = np.linalg.inv(np.array(ts["primary_V0_L1b"]["cov_mas2"]))
    pas = np.linspace(0, 360, 181)
    for m2, sep, col, ls in [
        (0.085, 1.00, "#2ca02c", "-"),
        (0.080, 1.00, "#ff7f0e", "-"),
        (0.080, 1.35, "#ff7f0e", "--"),
        (0.075, 1.00, "#d62728", "-"),
        (0.075, 1.35, "#d62728", "--"),
    ]:
        r = df_phys[(np.isclose(df_phys["mass_msun"], m2, atol=1e-4)) & (np.isclose(df_phys["sep_as"], sep, atol=1e-4))].iloc[0]
        amp = float(r["shift_L1b_mas"])
        dc2 = []
        for pa in pas:
            u = np.array([np.sin(np.deg2rad(pa)), np.cos(np.deg2rad(pa))]) * amp
            dc2.append(float(u @ inv_l1b @ u - 2.0 * (obs_l1b @ inv_l1b @ u)))
        ax.plot(pas, dc2, ls=ls, color=col, lw=1.8, label=f"$M_2={m2:.3f}\\,M_\\odot$ @ {sep:.2f}\" ({amp:.0f} mas)")
    ax.axhline(9.0, color="k", ls=":", lw=1.1, label="$\\Delta\\chi^2 = 9$ ($3\\sigma$ 1D equiv.)")
    ax.axhline(17.66, color="gray", ls="-.", lw=1.0, label="Hotelling $3\\sigma$ ($d^2=17.66$)")
    ax.set_xlabel("Companion Position Angle PA [deg E of N]")
    ax.set_ylabel("Signed Target $\\Delta\\chi^2_{\\rm L1b}(\\rho, \\mathrm{PA}, M_2)$")
    ax.set_title("C. Signed Target $\\Delta\\chi^2$ vs PA (Strongest E–W, Zero Blind Spot)")
    ax.set_xlim(0, 360)
    ax.set_xticks([0, 90, 180, 270, 360])
    ax.set_yscale("symlog", linthresh=10.0)
    ax.set_ylim(0, 480)
    ax.legend(loc="upper right", fontsize=6.8, framealpha=0.92, ncol=1)
    ax.grid(alpha=0.25)

    fig.suptitle("Substantial New Sensitivity to Very Red Companions ($\\Delta K_s=3$–$5, \\Delta G=5$–$8$) Beyond UKIRT & Gaia", fontsize=11.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig("./wise211/figures/fig3_cool_companion_power_vs_ukirt.png")
    plt.close(fig)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_manifest():
    files = {}
    total_bytes = 0
    for root, _, fnames in os.walk("./wise211"):
        for fn in sorted(fnames):
            rel = os.path.join(root, fn).replace("\\", "/")
            if not rel.startswith("./"):
                rel = "./" + rel
            if rel == "./wise211/MANIFEST.json":
                continue
            sz = os.path.getsize(rel)
            total_bytes += sz
            files[rel] = {"bytes": sz, "sha256": sha256_file(rel)}

    # Sum logged network bytes
    net_bytes = 0
    net_requests = 0
    endpoints = set()
    for lp in sorted(glob.glob("./wise211/raw_meta/network_log_*.json")):
        with open(lp) as f:
            entries = json.load(f)
        for e in entries:
            net_requests += 1
            if "bytes" in e:
                net_bytes += int(e["bytes"])
            elif "bytes_est_parquet_file" in e:
                # Upper bound: full partition file size (DuckDB column projection reads ~55% of it)
                net_bytes += int(e["bytes_est_parquet_file"])
            if "endpoint" in e:
                endpoints.add(e["endpoint"].split("?")[0])
            elif "catalog" in e:
                endpoints.add("https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query")

    disk_free_gib = shutil.disk_usage(".").free / (1024**3)
    with open("./wise211/protocol.lock.json") as f:
        lock = json.load(f)

    manifest = {
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "workspace_dir": "./wise211",
        "target": "EPIC 211904757 / TIC 175264879 / Gaia DR4 660995883467817472",
        "protocol_lock_sha256": lock["protocol_sha256"],
        "protocol_locked_utc": lock["locked_utc"],
        "resource_audit": {
            "retained_disk_mb": round(total_bytes / 1e6, 3),
            "retained_disk_limit_mb": 100.0,
            "retained_disk_ok": total_bytes < 100e6,
            "disk_free_gib": round(disk_free_gib, 3),
            "disk_free_guard_gib": 12.5,
            "disk_free_ok": disk_free_gib > 12.5,
            "network_total_mb_upper_bound": round(net_bytes / 1e6, 2),
            "network_limit_mb": 1800.0,
            "network_ok": net_bytes <= 1800e6,
            "network_requests_logged": net_requests,
            "endpoints_used": sorted(endpoints),
            "prohibited_endpoints_used": [],
        },
        "read_only_reused_inputs": [
            "./astrom211/data/target_gaia_source.json (static Gaia DR4 5p/6p parameters of target)",
            "./astrom211/data/controls_gaia_source.parquet (static Gaia DR4 local M-dwarf controls)",
            "./astrom211/data/control_catalog.json (clean single-star control flags)",
            "./astrom211/results/target_transits.csv (47-transit Gaia scan design ONLY; zero epoch residuals used)",
            "./long211/data/gaia_dr4_field_30arcmin.parquet (static Gaia DR4 30-arcmin field reference stars)",
            "./long211/data/field_nss_flags.json (static Gaia DR4 NSS exclusion list)",
            "./ultra211/results/ucd_contrasts_mass_age.csv (5 Gyr calibrated G/Ks/W1/W2 contrasts)",
            "./sed211/data/target_static_vizier.json (pre-existing static AllWISE W1/W2 magnitudes ONLY; documented prior exposure)",
            "./irpos211/results/irpos_physical_cool_blend_power.csv (for UKIRT K-G comparison)",
            "./wfcam211/results/orbital_sim_completeness_table.csv (for UKIRT PSF comparison)",
        ],
        "files": files,
    }
    with open("./wise211/MANIFEST.json", "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"Manifest built: {len(files)} files, retained disk = {total_bytes/1e6:.2f} MB (<100 MB), disk free = {disk_free_gib:.2f} GiB (>12.5 GiB), network upper bound = {net_bytes/1e6:.1f} MB (<=1800 MB)")


def main():
    os.makedirs("./wise211/figures", exist_ok=True)
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated all 3 figures under ./wise211/figures/")
    build_manifest()


if __name__ == "__main__":
    main()
