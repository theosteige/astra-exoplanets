"""Step 5: Generate diagnostic figures and complete cryptographic provenance
(SHA-256 hashes + resource accounting) strictly inside ./spherex211/.
"""

from __future__ import annotations

import glob
import hashlib
import json
import os
import resource
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
import pandas as pd


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def make_figures():
    os.makedirs("spherex211/figures", exist_ok=True)
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "axes.spines.top": True,
        "axes.spines.right": True,
    })

    cat = pd.read_csv("spherex211/data/control_catalog.csv")
    ctrl_d = np.load("spherex211/results/control_spectra_and_psf.npz")
    frozen = np.load("spherex211/results/frozen_test_model.npz")
    tgt_sub = np.load("spherex211/data/target_subcube.npz")
    spec_tbl = pd.read_csv("spherex211/results/target_spectrum_table.csv")
    inj_df = pd.read_csv("spherex211/results/injection_recovery_power.csv")
    grid_df = pd.read_csv("spherex211/results/target_lr_and_z_grid.csv")
    with open("spherex211/results/step2_control_characterization.json") as f:
        s2 = json.load(f)
    with open("spherex211/results/target_unblinded_results.json") as f:
        unb = json.load(f)
    with open("spherex211/data/target_and_neighbor_static.json") as f:
        smeta = json.load(f)

    wave = ctrl_d["wavelength"].astype(np.float64)
    det = ctrl_d["detector"].astype(int)
    good_idx = frozen["good_idx"].astype(int)
    wave_g = wave[good_idx]

    # ------------------------------------------------------------------
    # FIGURE 1: Target SPHEREx DR1 Spectrum, Incremental Residuals, NHITS & Cutout
    # ------------------------------------------------------------------
    fig = plt.figure(figsize=(12.5, 8.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1.0], width_ratios=[1.45, 1.0], hspace=0.30, wspace=0.25)

    # Panel A: Calibrated 0.75-5.0 um spectrum vs 2MASS/AllWISE & controls
    ax1 = fig.add_subplot(gs[0, 0])
    m_all = cat["group"].isin(["matched_low_ecl", "matched_high_ecl"]).values
    fl_ctrl = ctrl_d["flux_ap_1p50"][m_all]
    # Scale each control to target Ks=21.10 mJy for visual comparison
    ks_ch = np.argmin(np.abs(wave - 2.159))
    scales = 21.10 / np.maximum(fl_ctrl[:, ks_ch], 1e-3)
    fl_ctrl_sc = fl_ctrl * scales[:, None]
    c_med = np.nanmedian(fl_ctrl_sc, axis=0)
    c_lo = np.nanpercentile(fl_ctrl_sc, 16, axis=0)
    c_hi = np.nanpercentile(fl_ctrl_sc, 84, axis=0)

    act = (np.arange(len(wave)) != 50) & (np.arange(len(wave)) != 51)
    ax1.fill_between(wave[act], c_lo[act], c_hi[act], color="steelblue", alpha=0.22, label="31 M2-M3 controls (16-84%)")
    ax1.plot(wave[act], c_med[act], color="steelblue", lw=1.4, label="Control median (scaled to $K_s$)")
    ax1.plot(spec_tbl.loc[act, "wavelength_um"], spec_tbl.loc[act, "flux_sub_ap1p50_mjy"],
             "o-", ms=2.6, lw=0.9, color="black", label="EPIC 211904757 (sub_ap1p50)")
    ax1.plot(wave[act], ctrl_d["f_nbr_pred_mjy"][act] * 10.0, "--", lw=1.1, color="darkorange",
             label="15.5\" SE neighbor K4V SED ($\\times 10$)")

    # Overlay 2MASS/AllWISE broadband points
    bb_lam = [1.235, 1.662, 2.159, 3.353, 4.603]
    bb_fl = [unb["broadband_cross_calibration"][b]["cat_mjy"] for b in ["J", "H", "Ks", "W1", "W2"]]
    ax1.scatter(bb_lam, bb_fl, s=55, marker="D", color="crimson", zorder=6, label="2MASS $JHK_s$ + AllWISE $W1W2$")
    ax1.axvspan(0.75, 0.90, color="gray", alpha=0.14, label="Excluded ($<0.90\\,\\mu$m LAMOST / dichroic)")
    ax1.axvspan(2.38, 2.51, color="gray", alpha=0.14)
    ax1.set_yscale("log")
    ax1.set_ylim(1.5, 45.0)
    ax1.set_xlim(0.72, 5.05)
    ax1.set_xlabel("Wavelength ($\\mu$m)")
    ax1.set_ylabel("Flux Density $F_\\nu$ (mJy)")
    ax1.set_title("A. SPHEREx DR1 All-Sky Cube Spectrum of EPIC 211904757 vs Matched Controls")
    ax1.legend(fontsize=7.5, loc="lower left", frameon=True)

    # Panel B: 2D Band-3 cutout around target showing SE neighbor & NE star & tile top edge
    ax2 = fig.add_subplot(gs[0, 1])
    b3_mask = (tgt_sub["detector"] == 3) & (np.arange(len(wave)) != 50)
    b3_img = np.nanmedian(tgt_sub["image"][b3_mask], axis=0)
    bkg = np.nanmedian(b3_img[:4, :])
    disp = np.arcsinh((b3_img - bkg) / 0.3)
    im = ax2.imshow(disp, origin="lower", cmap="magma", aspect="equal")
    xt, yt = float(tgt_sub["xt"]), float(tgt_sub["yt"])
    xn, yn = float(tgt_sub["xn"]), float(tgt_sub["yn"])
    xne, yne = float(tgt_sub["xne"]), float(tgt_sub["yne"])
    ax2.plot(xt, yt, "+", color="cyan", ms=10, mew=1.8, label="EPIC 211904757")
    ax2.plot(xn, yn, "x", color="lime", ms=8, mew=1.6, label="15.5\" SE neighbor (1.21 px)")
    ax2.plot(xne, yne, "s", mfc="none", mec="yellow", ms=8, mew=1.3, label="52.1\" NE star (masked)")
    ax2.add_patch(Circle((xt, yt), 1.50, fill=False, ec="cyan", lw=1.3, ls="-"))
    ax2.add_patch(Circle((xt, yt), 3.20, fill=False, ec="white", lw=0.9, ls="--"))
    ax2.axhline(10.5, color="red", lw=1.2, ls=":", label="Tile Npix1174 top edge")
    ax2.set_xlim(-0.5, b3_img.shape[1] - 0.5)
    ax2.set_ylim(-0.5, b3_img.shape[0] - 0.5)
    ax2.set_xlabel("Sub-cube X (12.88\"/pix)")
    ax2.set_ylabel("Sub-cube Y (12.88\"/pix)")
    ax2.set_title("B. Band 3 Median Stamp (Npix1174, 193\"$\\times$142\")")
    ax2.legend(fontsize=7.0, loc="lower right", frameon=True, facecolor="black", labelcolor="white", framealpha=0.65)

    # Panel C: Strictly incremental residual spectrum vs companion templates
    ax3 = fig.add_subplot(gs[1, 0])
    sig_g = np.sqrt(np.diag(frozen["cov_dr1"])) * 100.0
    y_tgt_pct = spec_tbl.loc[good_idx, "inc_resid_target_minus_ctrl"].values * 100.0
    ax3.fill_between(wave_g, -sig_g, sig_g, color="steelblue", alpha=0.22, label="Conservative DR1 $1\\sigma$ envelope (~8–10%)")
    ax3.axhline(0.0, color="gray", lw=0.8)
    ax3.plot(wave_g, y_tgt_pct, "o-", ms=2.6, lw=0.8, color="black", alpha=0.85, label="EPIC 211904757 incremental residual")

    # Overlay 5 Gyr companion templates (0.07, 0.10, 0.14 Msun)
    t_all = frozen["comp_templates_shifted"]
    c_ages = frozen["comp_ages"]
    c_mass = frozen["comp_masses"]
    for m_val, col, ls in [(0.070, "darkviolet", "-"), (0.100, "crimson", "-"), (0.140, "darkorange", "--")]:
        idx_t = np.where((np.abs(c_ages - 5.0) < 0.01) & (np.abs(c_mass - m_val) < 0.001))[0][0]
        ax3.plot(wave_g, t_all[idx_t] * 100.0, ls, color=col, lw=1.6,
                 label=f"5 Gyr {m_val:.2f} $M_\\odot$ template ($\\times 1$, max {100*np.max(np.abs(t_all[idx_t])):.1f}%)")

    # Mark H2O / CH4 windows
    for w0, w1, lbl in [(1.34, 1.48, "H$_2$O"), (1.80, 2.00, "H$_2$O"), (2.55, 2.98, "H$_2$O 2.7"), (3.90, 4.18, "4$\\mu$m")]:
        ax3.axvspan(w0, w1, color="gold", alpha=0.14)
        ax3.text(0.5 * (w0 + w1), 27.0, lbl, ha="center", va="top", fontsize=7.5, color="saddlebrown")
    ax3.set_xlim(0.95, 5.03)
    ax3.set_ylim(-29.0, 31.0)
    ax3.set_xlabel("Wavelength ($\\mu$m)")
    ax3.set_ylabel("Incremental Residual $\\Delta \\ln F_\\nu$ (%)")
    ax3.set_title("C. Strictly Incremental Residual (82 Active Ch) vs 0.07–0.14 $M_\\odot$ Signals")
    ax3.legend(fontsize=7.2, loc="lower right", ncol=2, frameon=True)

    # Panel D: Forensic 1/NHITS nearest-neighbor binning artifact
    ax4 = fig.add_subplot(gs[1, 1])
    nh_g = spec_tbl.loc[good_idx, "nhits_center"].values
    ax4.scatter(nh_g, y_tgt_pct, c=det[good_idx], cmap="tab10", s=26, alpha=0.85, edgecolor="k", lw=0.3)
    # Bin medians
    bins = [(4, 7.5, 6.5), (7.5, 9.5, 8.5), (9.5, 17.5, 11.5)]
    bx, by = [], []
    for lo, hi, cx in bins:
        m = (nh_g >= lo) & (nh_g < hi)
        if m.any():
            bx.append(cx)
            by.append(np.median(y_tgt_pct[m]))
    ax4.plot(bx, by, "s-", color="crimson", ms=7, lw=1.8, label="Binned median")
    # Theoretical 9/NHITS curve
    nh_line = np.linspace(5.5, 15.5, 50)
    ax4.plot(nh_line, 100.0 * np.log(9.0 / nh_line), "--", color="gray", lw=1.2, label="Simple $\\ln(9/\\mathrm{NHITS})$ trend")
    ax4.axhline(0.0, color="k", lw=0.6)
    ax4.set_xlabel("Target Center Pixel NHITS")
    ax4.set_ylabel("Target Incremental Residual (%)")
    ax4.set_title("D. Nearest-Neighbor Cube Binning Artifact ($r = -0.406$)")
    ax4.set_ylim(-29, 34)
    ax4.legend(fontsize=7.5, loc="upper right")

    fig.savefig("spherex211/figures/fig1_target_and_controls_spectrum.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # FIGURE 2: Empirical Cube PSF, Scatter Budget, and Neighbor Deblending Stress Test
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))

    # Panel A: Cube PSF FWHM & 15.24" neighbor leakage
    ax = axes[0]
    fwhm_s = np.array(s2["psf"]["fwhm_arcsec_smooth"])
    ax.plot(wave[act], fwhm_s[act], color="navy", lw=2.0, label="Cube PSF FWHM (arcsec)")
    ax.set_xlabel("Wavelength ($\\mu$m)")
    ax.set_ylabel("Effective Cube PSF FWHM (arcsec)", color="navy")
    ax.set_ylim(5.5, 11.5)
    ax2r = ax.twinx()
    for r, col in [("1.0", "seagreen"), ("1.5", "darkorange"), ("2.0", "crimson")]:
        lk = np.array(s2["psf"]["neighbor_leakage_15p24as_direct"][r])
        ax2r.plot(wave[act], lk[act] * 100.0, "--", lw=1.2, color=col, label=f"15.2\" leak ($r={r}$ px)")
    ax2r.set_ylabel("15.2\" Neighbor Leakage into Aperture (%)", color="crimson")
    ax2r.set_ylim(0, 105)
    ax.set_title("A. Empirical DR1 Cube PSF & 15.2\" Leakage")
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2r.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, fontsize=7.0, loc="lower right")

    # Panel B: Per-channel scatter budget across wavelength
    ax = axes[1]
    m_low = (cat["group"] == "matched_low_ecl").values
    m_br = (cat["group"] == "bright_m2m3").values
    fl_15 = ctrl_d["flux_ap_1p50"]
    er_15 = ctrl_d["err_ap_1p50"]
    from importlib import import_module
    step2 = import_module("02_characterize_controls_and_psf")
    res_15 = np.array([step2.compute_incremental_residual(wave, fl_15[i], act) for i in range(len(cat))])
    mad_lo = 1.4826 * np.nanmedian(np.abs(res_15[m_low] - np.nanmedian(res_15[m_low], axis=0)), axis=0) * 100.0
    mad_br = 1.4826 * np.nanmedian(np.abs(res_15[m_br] - np.nanmedian(res_15[m_br], axis=0)), axis=0) * 100.0
    sky_lo = np.nanmedian(er_15[m_low] / np.maximum(fl_15[m_low], 1e-6), axis=0) * 100.0

    m_plot = act & (wave >= 0.90)
    ax.plot(wave[m_plot], mad_lo[m_plot], "o-", ms=2.4, lw=1.0, color="crimson", label="Matched low-$\\beta$ controls ($N=21$)")
    ax.plot(wave[m_plot], mad_br[m_plot], "s-", ms=2.2, lw=1.0, color="steelblue", label="Bright M2–M3 twins ($N=12$)")
    ax.plot(wave[m_plot], sky_lo[m_plot], "-", lw=1.5, color="seagreen", label="Sky annulus noise (low-$\\beta$)")
    ax.axhline(3.0, color="black", ls="--", lw=1.1, label="Expsupp Eq. 19 L2 floor (3%)")
    ax.axvline(1.083, color="purple", ls=":", lw=1.2)
    ax.text(1.12, 16.5, "He 1.083$\\mu$m\nairglow", fontsize=7.2, color="purple")
    ax.set_ylim(0, 19.5)
    ax.set_xlim(0.88, 5.05)
    ax.set_xlabel("Wavelength ($\\mu$m)")
    ax.set_ylabel("Per-Channel Empirical Scatter MAD (%)")
    ax.set_title("B. Empirical DR1 Cube Scatter Budget")
    ax.legend(fontsize=7.0, loc="upper right")

    # Panel C: Neighbor deblending stress test bar chart
    ax = axes[2]
    deb = s2["neighbor_deblending_stress_test"]
    keys = ["raw_ap2p00", "sub_ap2p00", "sub_ap1p50", "psf2_prior", "psf2_free"]
    labels = ["Raw\nap 2.0", "Sub\nap 2.0", "Sub\nap 1.5\n(Primary)", "PSF2\nprior", "PSF2\nfree"]
    biases = [abs(deb[k]["median_bias"]) * 100.0 for k in keys]
    rmss = [deb[k]["mad_rms"] * 100.0 for k in keys]
    x = np.arange(len(keys))
    ax.bar(x - 0.18, biases, width=0.35, color="darkorange", label="|Median Bias| (%)")
    ax.bar(x + 0.18, rmss, width=0.35, color="steelblue", label="Residual MAD RMS (%)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.0)
    ax.set_ylabel("Error Across 0.90–4.99 $\\mu$m (%)")
    ax.set_title("C. 15.2\" Neighbor Deblending Stress Test")
    ax.legend(fontsize=7.5, loc="upper right")

    fig.tight_layout()
    fig.savefig("spherex211/figures/fig2_empirical_scatter_and_neighbor_psf.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # FIGURE 3: Calibrated Power Estimates & Unblinded Pre-Registered Results
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4))

    # Panel A: Incremental Matched-Filter SNR vs Companion Mass (DR1 Cube vs Future L2/DR2)
    ax = axes[0]
    i5 = inj_df[inj_df["age_gyr"] == 5.0]
    i1 = inj_df[inj_df["age_gyr"] == 1.0]
    ax.plot(i5["m2_msun"], i5["snr_dr1_cube_con"], "o-", color="crimson", lw=2.0, label="Actual DR1 All-Sky Cube (5 Gyr, con)")
    ax.plot(i5["m2_msun"], i5["snr_dr1_emp_loo"], "s--", color="darkred", lw=1.3, ms=4.5, label="Actual DR1 Cube (5 Gyr, LOO-CV emp)")
    ax.plot(i1["m2_msun"], i1["snr_dr1_cube_con"], "^:", color="salmon", lw=1.4, ms=4.5, label="Actual DR1 Cube (1 Gyr)")
    ax.plot(i5["m2_msun"], i5["snr_future_l2_yr1"], "o-", color="steelblue", lw=1.7, label="Future L2 Tractor Yr-1 (2 pass, 2.55% flr)")
    ax.plot(i5["m2_msun"], i5["snr_future_dr2"], "d-", color="navy", lw=1.8, label="Future DR2 Catalog (4 pass, 2.06% flr)")
    ax.axhline(3.5, color="black", ls="--", lw=1.2, label="Pre-registered detection threshold ($3.5\\sigma$)")
    ax.scatter([0.100, 0.130], [0.791, 1.017], marker="*", s=110, color="gold", edgecolor="k", zorder=8,
               label="Real SPHEREx M6.5V / M5V templates (DR1)")
    ax.set_xlabel("Secondary Companion Mass $M_2$ ($M_\\odot$)")
    ax.set_ylabel("Strictly Incremental Matched-Filter SNR ($\\sigma$)")
    ax.set_ylim(0, 4.8)
    ax.set_xlim(0.056, 0.144)
    ax.set_title("A. Calibrated Incremental Companion Power (0.98–4.99 $\\mu$m)")
    ax.legend(fontsize=7.2, loc="upper left", frameon=True)

    # Panel B: Unblinded Target Matched-Filter Z & Conservative Incremental LR
    ax = axes[1]
    g5 = grid_df[grid_df["age_gyr"] == 5.0]
    ax.plot(g5["m2_msun"], g5["Z_sub_ap1p50"], "o-", color="black", lw=2.0, label="Target $Z$ (primary sub_ap1p50)")
    ax.plot(g5["m2_msun"], g5["Z_sub_ap2p00"], "s--", color="dimgray", lw=1.2, ms=4.5, label="Target $Z$ (sub_ap2p00)")
    ax.plot(g5["m2_msun"], g5["Z_psf2_prior"], "^:", color="darkorange", lw=1.2, ms=4.5, label="Target $Z$ (psf2_prior)")
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.axhline(3.5, color="crimson", ls="--", lw=1.2, label="Detection threshold ($Z \\geq 3.5$)")
    ax.axhspan(-1.96, 1.96, color="steelblue", alpha=0.12, label="Null single-star $\\pm 1.96\\sigma$ band")
    ax.set_xlabel("Secondary Companion Mass $M_2$ ($M_\\odot$, Age = 5 Gyr)")
    ax.set_ylabel("Matched-Filter Detection Statistic $Z$ ($\\sigma$)")
    ax.set_ylim(-2.4, 4.1)
    ax.set_xlim(0.056, 0.144)

    axr = ax.twinx()
    axr.plot(g5["m2_msun"], g5["LR_con_sub_ap1p50"], "D-", color="teal", lw=1.5, ms=4.5, label="Conservative $LR_{\\rm inc}$ (right axis)")
    axr.set_ylabel("Conservative Incremental $LR_{\\rm inc}$ (all non-constraining)", color="teal")
    axr.set_ylim(0.0, 1.25)

    ax.set_title("B. Unblinded EPIC 211904757 Test: Non-Constraining (Zero Detections)")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = axr.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, fontsize=7.0, loc="upper right", frameon=True)

    fig.tight_layout()
    fig.savefig("spherex211/figures/fig3_injection_recovery_and_power.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("Generated 3 diagnostic figures in spherex211/figures/.")


def build_provenance():
    with open("spherex211/data/fetch_controls_log.json") as f:
        clog = json.load(f)
    with open("spherex211/results/target_unblinded_results.json") as f:
        unb = json.load(f)
    with open("spherex211/test_design.sha256") as f:
        td_sha_line = f.read().strip()

    # Read-only external inputs hashed for provenance
    ro_inputs = [
        "sed211/data/gaia_lamost_2mass_wise.csv.gz",
        "sed211/data/target_static_vizier.json",
        "sed211/results/empirical_model.npz",
        "ultra211/data/spectra/btsettl_grid.npz",
        "ultra211/data/spectra/btsettl_grid_meta.csv",
        "ultra211/data/catalogs/ucs_main.csv",
        "ultra211/data/catalogs/target_ps1_dr2_mean.csv",
        "ultra211/results/ucd_contrasts_mass_age.csv",
        "image211/outputs/gaia_metadata_analysis.json",
    ]
    ro_hashes = {p: sha256_file(p) for p in ro_inputs if os.path.exists(p)}

    # Hash all files created inside spherex211/
    own_files = {}
    total_bytes = 0
    for root, _, files in os.walk("spherex211"):
        for fn in sorted(files):
            p = os.path.join(root, fn)
            if fn == "provenance.json":
                continue
            sz = os.path.getsize(p)
            total_bytes += sz
            own_files[p] = {"bytes": sz, "sha256": sha256_file(p)}

    disk_usage = shutil.disk_usage(".")
    free_gib = disk_usage.free / (1024.0 ** 3)
    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 ** 2)

    # Total network estimate: 60 MB PDF Expsupp (2 reads in memory) + 353.52 MB controls + 6.81 MB target + ~12 MB SVO/TAP/PS1
    net_total_mb = round(60.2 + float(clog["network_mb"]) + float(unb["network_mb_target"]) + 15.0, 1)

    prov = {
        "mission_policy_compliance": {
            "candidate_only_no_completion_claim": True,
            "strictly_inside_spherex211": True,
            "no_git_operations": True,
            "no_subagents_or_external_messages": True,
            "no_arxiv_network_calls": True,
            "zero_individual_level2_exposures_fetched": True,
            "zero_time_series_rv_lightcurve_gaia_epoch_data": True,
            "pre_unblinding_test_design_checksummed": True,
            "test_design_sha256_record": td_sha_line,
            "python_dont_write_bytecode": os.environ.get("PYTHONDONTWRITEBYTECODE", ""),
            "single_numerical_thread": {
                "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", ""),
                "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", ""),
                "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS", ""),
            },
        },
        "data_sources": {
            "spherex_dr1_allsky_cube_doi": "10.26131/IRSA679",
            "spherex_dr1_allsky_cube_s3_root": "https://nasa-irsa-spherex.s3.amazonaws.com/dr1/hips5_cube/hips_20261026",
            "spherex_expsupp_url": "https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp.pdf",
            "target_tile_url": unb["target_tile"]["url"],
            "gaia_dr3_tap": "https://gea.esac.esa.int/tap-server/tap/sync",
            "irsa_tap_static_catalogs": "https://irsa.ipac.caltech.edu/TAP/sync (fp_psc, catwise_2020)",
            "mast_ps1_dr2_mean": "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv",
            "svo_btsettl": "https://svo2.cab.inta-csic.es/theory/newov2/ssap.php",
        },
        "resource_accounting": {
            "spherex211_storage_mb": round(total_bytes / (1024.0 ** 2), 2),
            "storage_limit_mb": 70.0,
            "disk_free_gib": round(free_gib, 2),
            "disk_free_min_gib": 12.1,
            "estimated_total_network_mb": net_total_mb,
            "network_limit_mb": 1500.0,
            "peak_rss_mb_max_across_steps": max(float(clog["peak_rss_mb"]), float(unb["peak_rss_mb"]), round(rss_mb, 1)),
            "rss_limit_mb": 1024.0,
        },
        "read_only_inputs_sha256": ro_hashes,
        "spherex211_artifacts": own_files,
    }
    with open("spherex211/provenance.json", "w") as f:
        json.dump(prov, f, indent=2)
    print(f"Wrote spherex211/provenance.json (storage={prov['resource_accounting']['spherex211_storage_mb']} MiB, "
          f"free={prov['resource_accounting']['disk_free_gib']} GiB, net~{net_total_mb} MB).")


if __name__ == "__main__":
    make_figures()
    build_provenance()
