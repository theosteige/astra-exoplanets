#!/usr/bin/env python3
"""Step 6: Generate figures, portable relative-path provenance & SHA-256 receipts,
and verify disk/network/RSS resource compliance.
"""

from __future__ import annotations

import json
import os
import shutil
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from spbin_loader import sha256_file

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
DATA_DIR = OUT / "data"
RES_DIR = OUT / "results"
FIG_DIR = OUT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def make_fig1():
    dom = pd.read_csv(RES_DIR / "model_q_feh_support_grid.csv")
    sing = pd.read_csv(RES_DIR / "field_single_free_fits.csv")
    res_npz = np.load(RES_DIR / "field_single_residuals.npz", allow_pickle=False)
    tgt_spec = pd.read_csv(RES_DIR / "target_spbin_spectrum_residuals.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=160)

    # Panel A: (q, [M/H]) domain support heatmap
    ax = axes[0]
    fehs = sorted(dom["feh"].unique())
    qs = sorted(dom["q"].unique())
    code_map = {
        "BELOW_PARSEC_MMIN": 0,
        "DOMAIN_GAP_UNSUPPORTED": 1,
        "BOX1_SPARSE_UNVALIDATED": 2,
        "BOX0_VALIDATED": 3,
    }
    grid = np.zeros((len(fehs), len(qs)), dtype=int)
    for _, r in dom.iterrows():
        i = fehs.index(r["feh"])
        j = qs.index(r["q"])
        grid[i, j] = code_map[r["status"]]
    cmap = matplotlib.colors.ListedColormap(["#2b2b2b", "#d62728", "#ffae42", "#2ca02c"])
    ax.imshow(grid, origin="lower", aspect="auto", cmap=cmap, vmin=0, vmax=3)
    ax.set_xticks(range(0, len(qs), 2))
    ax.set_xticklabels([f"{qs[j]:.2f}" for j in range(0, len(qs), 2)], rotation=45, fontsize=8)
    ax.set_yticks(range(len(fehs)))
    ax.set_yticklabels([f"{f:+.1f}" for f in fehs], fontsize=8)
    ax.axhline(fehs.index(-0.2), color="white", ls="--", lw=1.2)
    ax.set_xlabel("Mass ratio q = M2 / M1 (at M_Ks = 6.76, 5 Gyr)")
    ax.set_ylabel("PARSEC [M/H] (dex)")
    ax.set_title("A. spbin J-CAPS v2.1 Domain Support & Gap")
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor="#2b2b2b", label="< PARSEC M_min (0.09)"),
        Patch(facecolor="#d62728", label="Domain GAP (unsupported)"),
        Patch(facecolor="#ffae42", label="Box 1 (sparse, unvalidated)"),
        Patch(facecolor="#2ca02c", label="Box 0 (validated network)"),
    ]
    ax.legend(handles=handles, fontsize=7, loc="lower right", framealpha=0.92)

    # Panel B: Mass & Metallicity calibration on field singles vs Gaia NSS binaries
    ax = axes[1]
    ho = sing[(sing["split"] == "heldout_test") & (sing["single_ok"] == True)]
    cal = sing[(sing["split"] == "calibration") & (sing["single_ok"] == True)]
    nss = sing[(sing["split"] == "nss_binary_test") & (sing["single_ok"] == True)]
    ax.scatter(cal["M_mann19"], cal["single_m1"] - cal["M_mann19"], s=18, alpha=0.6, color="#1f77b4", label=f"Cal singles (N={len(cal)})")
    ax.scatter(ho["M_mann19"], ho["single_m1"] - ho["M_mann19"], s=20, alpha=0.75, color="#17becf", marker="^", label=f"Held-out singles (N={len(ho)})")
    ax.scatter(nss["M_mann19"], nss["single_m1"] - nss["M_mann19"], s=24, alpha=0.75, color="#d62728", marker="s", label=f"Gaia NSS binaries (N={len(nss)})")
    # Mark target
    t_sum = json.loads((RES_DIR / "target_unblinded_summary.json").read_text())
    t_m1 = t_sum["primary_single_fit"]["m1_msun"]
    ax.scatter([0.323], [t_m1 - 0.323], s=110, color="gold", edgecolor="black", marker="*", zorder=6, label="EPIC 211904757")
    ax.axhline(0.0, color="k", lw=0.8, ls=":")
    ax.axhline(np.median(ho["single_m1"] - ho["M_mann19"]), color="#1f77b4", lw=1.1, ls="--",
               label=f"PARSEC offset +{np.median(ho['single_m1']-ho['M_mann19']):.3f} Msun")
    ax.set_xlabel("Mann+19 Empirical Mass M(M_Ks, [Fe/H]) [Msun]")
    ax.set_ylabel("spbin PARSEC M1 - Mann+19 Mass [Msun]")
    ax.set_title("B. Systematic PARSEC M-Dwarf Mass Offset")
    ax.legend(fontsize=7.2, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel C: Per-channel fractional residuals (held-out singles IQR vs target)
    ax = axes[2]
    w66 = res_npz["wavelength_um_66"]
    rt = res_npz["res_test"]
    med_r = 100.0 * np.nanmedian(rt, axis=0)
    p16_r = 100.0 * np.nanpercentile(rt, 16, axis=0)
    p84_r = 100.0 * np.nanpercentile(rt, 84, axis=0)
    ax.fill_between(w66[:61], p16_r[:61], p84_r[:61], color="#1f77b4", alpha=0.25, label="Held-out singles 16-84%")
    ax.plot(w66[:61], med_r[:61], color="#1f77b4", lw=1.2, label="Held-out singles median")
    ax.plot(tgt_spec["wave_um"].values[:61], 100.0 * tgt_spec["single_rel_resid"].values[:61],
            color="#d62728", lw=1.3, label="EPIC 211904757 (XP61)")
    ax.scatter(w66[61:64], 100.0 * tgt_spec["single_rel_resid"].values[61:64],
               color="#d62728", s=38, marker="D", zorder=5, label="EPIC 211904757 (J/H/Ks)")
    ax.axhline(0, color="k", lw=0.8, ls=":")
    ax.set_xlim(0.38, 2.30)
    ax.set_ylim(-25, 25)
    ax.set_xlabel("Wavelength [um]")
    ax.set_ylabel("Single-star residual (Obs - Model) / Model [%]")
    ax.set_title("C. XP61 + J/H/Ks Residual Calibration")
    ax.legend(fontsize=7.2, loc="upper right")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_model_domain_and_field_calibration.png")
    plt.close(fig)


def make_fig2():
    cal = pd.read_csv(RES_DIR / "out_of_sample_calibration_table.csv")
    prof_f = pd.read_csv(RES_DIR / "field_profile_q_fits.csv")
    coadd = pd.read_csv(RES_DIR / "empirical_coadd_injections.csv")
    tprof = pd.read_csv(RES_DIR / "target_spbin_profile_q.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=160)

    # Panel A: delta_prof(q) distributions on held-out singles vs real co-added binaries vs target
    ax = axes[0]
    qs_plot = [0.28, 0.31, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.85, 1.00]
    s_med, s_16, s_84 = [], [], []
    b_med, b_16, b_84 = [], [], []
    for q in qs_plot:
        if np.isclose(q, 0.85):
            s1 = prof_f[(prof_f["split"] == "heldout_test") & (np.isclose(prof_f["q"], 0.80))].set_index("source_id")["delta_prof"]
            s2 = prof_f[(prof_f["split"] == "heldout_test") & (np.isclose(prof_f["q"], 0.90))].set_index("source_id")["delta_prof"]
            sv = (0.5 * (s1 + s2)).dropna().values
        else:
            sv = prof_f[(prof_f["split"] == "heldout_test") & (np.isclose(prof_f["q"], q)) & (prof_f["ok"] == True)]["delta_prof"].values
        bv = coadd[(coadd["split"] == "heldout_test") & (np.isclose(coadd["q_target"], q)) & (coadd["qfix_ok"] == True)]["delta_prof"].values
        s_med.append(np.median(sv)); s_16.append(np.percentile(sv, 16)); s_84.append(np.percentile(sv, 84))
        b_med.append(np.median(bv) if len(bv) else np.nan)
        b_16.append(np.percentile(bv, 16) if len(bv) else np.nan)
        b_84.append(np.percentile(bv, 84) if len(bv) else np.nan)

    ax.axvspan(0.20, 0.275, color="#2b2b2b", alpha=0.14, label="< PARSEC M_min")
    ax.axvspan(0.275, 0.385, color="#ffae42", alpha=0.18, label="Box1 / Gap (unvalidated)")
    ax.fill_between(qs_plot, s_16, s_84, color="#1f77b4", alpha=0.25)
    ax.plot(qs_plot, s_med, "o-", color="#1f77b4", lw=1.8, label="Held-out singles (med, 16-84%)")
    ax.fill_between(qs_plot, b_16, b_84, color="#d62728", alpha=0.20)
    ax.plot(qs_plot, b_med, "s-", color="#d62728", lw=1.8, label="Real co-added binaries (med, 16-84%)")
    tp_sub = tprof[tprof["q"] >= 0.28]
    ax.plot(tp_sub["q"], tp_sub["delta_prof"], "*-", color="black", ms=8, lw=1.5, label="EPIC 211904757")
    ax.axhline(0, color="k", lw=0.8, ls=":")
    ax.set_xlim(0.24, 1.03)
    ax.set_ylim(-45, 25)
    ax.set_xlabel("Mass ratio q")
    ax.set_ylabel("spbin Delta_prof(q) = obj(0) - obj(q)")
    ax.set_title("A. Profile Statistic: Singles vs Co-Added Binaries")
    ax.legend(fontsize=6.8, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel B: Out-of-sample ROC AUC & TPR@FPR=5%
    ax = axes[1]
    csub = cal[cal["q"] >= 0.28]
    ax.axvspan(0.275, 0.385, color="#ffae42", alpha=0.18)
    ax.plot(csub["q"], csub["coadd_roc_auc"], "o-", color="#1f77b4", lw=1.8, label="Real co-added ROC AUC")
    ax.plot(csub["q"], csub["coadd_tpr_fpr05"], "s-", color="#d62728", lw=1.8, label="Real co-added TPR @ FPR=5%")
    ax.plot(csub["q"], csub["synth_jcaps_tpr_fpr05"], "^--", color="#2ca02c", lw=1.4, label="Internal J-CAPS inj TPR @ FPR=5%")
    ax.axhline(0.80, color="k", ls="--", lw=1.0, label="80% exclusion power gate")
    ax.axhline(0.50, color="gray", ls=":", lw=0.8)
    ax.set_xlim(0.26, 1.03)
    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel("Mass ratio q")
    ax.set_ylabel("Out-of-Sample Discrimination Metric")
    ax.set_title("B. Empirical Injection-Recovery Power (Held-Out)")
    ax.legend(fontsize=7.2, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel C: Raw exp(0.5*dprof) miscalibration vs Empirical KDE E_H0[LR]
    ax = axes[2]
    ax.axvspan(0.275, 0.385, color="#ffae42", alpha=0.18)
    ax.semilogy(csub["q"], np.maximum(csub["raw_E_H0_LR"], 1e-4), "s--", color="#d62728", lw=1.8,
                label="Raw exp(0.5*dprof) E_H0[LR] (MISCALIBRATED)")
    ax.semilogy(csub["q"], np.maximum(csub["emp_kde_E_H0_LR"], 1e-4), "o-", color="#2ca02c", lw=2.0,
                label="Empirical KDE E_H0[LR] (calibrated ~1)")
    ax.axhline(1.0, color="k", ls=":", lw=1.0, label="Ideal Bayes-factor E_H0[LR] = 1")
    ax.set_xlim(0.26, 1.03)
    ax.set_ylim(2e-3, 5.0)
    ax.set_xlabel("Mass ratio q")
    ax.set_ylabel("Mean LR on Held-Out Single Stars E_H0[LR]")
    ax.set_title("C. Raw Likelihood Miscalibration vs Empirical KDE")
    ax.legend(fontsize=7.0, loc="lower right")
    ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_injection_recovery_and_miscalibration.png")
    plt.close(fig)


def make_fig3():
    tgt_spec = pd.read_csv(RES_DIR / "target_spbin_spectrum_residuals.csv")
    comp = pd.read_csv(RES_DIR / "comparison_vs_prior_static_studies.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8), dpi=160)

    # Panel A: EPIC 211904757 full static SED (XP61 + 2MASS + WISE + coadded spxl2 SPHEREx) vs spbin single fit
    ax = axes[0]
    w = tgt_spec["wave_um"].values
    obs = tgt_spec["obs_flux"].values
    err = tgt_spec["obs_err"].values
    mod = tgt_spec["single_model_flux"].values
    m_all = tgt_spec["mask_all168"].values.astype(bool)

    ax.errorbar(w[:61], obs[:61], yerr=err[:61], fmt=".", ms=3.5, color="#1f77b4", alpha=0.85, label="Gaia DR3 XP61 (I/355/xpsample)")
    ax.errorbar(w[61:64], obs[61:64], yerr=err[61:64], fmt="D", ms=5.5, color="#d62728", label="2MASS J/H/Ks (fitted)")
    ax.errorbar(w[64:66], obs[64:66], yerr=err[64:66], fmt="s", ms=5.0, color="#9467bd", label="AllWISE W1/W2 (held out default)")
    s_ok = m_all[66:]
    ax.errorbar(w[66:][s_ok], obs[66:][s_ok], yerr=err[66:][s_ok], fmt="o", ms=2.8, color="#2ca02c", alpha=0.75, label="spxl2 coadded SPHEREx (81 ch)")
    ax.plot(w[:61], mod[:61], "-", color="black", lw=1.2, label="spbin single fit (M1, [M/H] free)")
    ax.plot(w[66:][s_ok], mod[66:][s_ok], "--", color="black", lw=1.0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Wavelength [um]")
    ax.set_ylabel("Observed Flux [1e-18 W m^-2 nm^-1]")
    ax.set_title("A. EPIC 211904757 Static SED vs spbin Single Model")
    ax.legend(fontsize=7.3, loc="lower left")
    ax.grid(alpha=0.25, which="both")

    # Panel B: Non-multiplied cross-method LR(q) comparison (highlighting overlap & systematic risks)
    ax = axes[1]
    ax.axvspan(0.18, 0.275, color="#2b2b2b", alpha=0.14, label="spbin unsupported (< PARSEC M_min)")
    ax.axvspan(0.275, 0.385, color="#ffae42", alpha=0.18, label="spbin Box1 / domain gap (unvalidated)")

    c_v = comp[comp["spbin_domain_gate"] == "VALIDATED_BOX0"]
    c_v_kde = c_v.dropna(subset=["spbin_emp_kde_lr"])
    c_u = comp[comp["spbin_domain_gate"] == "UNVALIDATED_BOX1_OR_GAP"].dropna(subset=["spbin_emp_kde_lr"])
    ax.semilogy(c_v["q"], np.maximum(c_v["spbin_raw_exp_lr"], 1e-4), "x:", color="#d62728", alpha=0.75, lw=1.3,
                label="spbin RAW exp(0.5*dprof) [DO NOT USE: miscalibrated]")
    ax.semilogy(c_v_kde["q"], c_v_kde["spbin_emp_kde_lr"], "o-", color="#1f77b4", lw=2.2, ms=6,
                label="spbin Empirical KDE LR (Box 0 validated, non-multiplied)")
    if len(c_u):
        ax.semilogy(c_u["q"], c_u["spbin_emp_kde_lr"], "o--", color="#1f77b4", alpha=0.45, mfc="none", lw=1.2,
                    label="spbin Empirical KDE LR (Box1/gap, unvalidated)")

    s2 = comp.dropna(subset=["sed211_conservative_lr"])
    ax.semilogy(s2["q"], s2["sed211_conservative_lr"], "s-", color="#2ca02c", lw=1.8, label="sed211 Conservative LR (overlapping)")
    u2 = comp.dropna(subset=["ultra211_weakest_lr"])
    ax.semilogy(u2["q"], u2["ultra211_weakest_lr"], "^-", color="#9467bd", lw=1.8, label="ultra211 Weakest Low-q Extension (overlapping)")
    ax.axhline(1.0, color="k", ls=":", lw=0.9)
    ax.set_xlim(0.18, 1.03)
    ax.set_ylim(5e-3, 2.5)
    ax.set_xlabel("Mass ratio q = M2 / M1")
    ax.set_ylabel("Static Companion Likelihood Ratio LR(q)")
    ax.set_title("B. Cross-Method Static Comparison (NEVER MULTIPLY)")
    ax.legend(fontsize=6.8, loc="lower left")
    ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_target_sed_and_cross_method_comparison.png")
    plt.close(fig)


def dir_size_bytes(path: Path) -> int:
    tot = 0
    for root, _, files in os.walk(path):
        for fn in files:
            p = Path(root) / fn
            if p.is_file():
                tot += p.stat().st_size
    return tot


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated 3 figures in spbin211/figures/")

    # Build portable relative-path provenance manifest with SHA-256 receipts
    read_only_inputs = [
        "refs/records/spbin_meta.json",
        "sed211/data/gaia_lamost_2mass_wise.csv.gz",
        "sed211/results/lr_vs_q.csv",
        "ultra211/data/catalogs/gcns_30pc_vlm.tsv",
        "ultra211/results/ucd_contrasts_mass_age.csv",
        "ultra211/results/lr_low_q_weakest_extension.csv",
        "spxl2/data/permitted_controls_static.csv",
        "spxl2/results/control_spectra_l2.npz",
        "spxl2/results/target_spectrum_table.csv",
        "spxl2/results/target_lr_and_z_grid.csv",
        "spxl2/results/target_unblinded_results.json",
    ]
    input_hashes = {p: sha256_file(ROOT / p) for p in read_only_inputs if (ROOT / p).exists()}

    # Hash all key files inside spbin211 (portable relative paths)
    output_hashes = {}
    for sub in sorted(OUT.rglob("*")):
        if not sub.is_file():
            continue
        rel = sub.relative_to(ROOT).as_posix()
        # Skip per-star xp_cache individual files from verbose listing (summarize separately)
        if "/xp_cache/" in rel or "/upstream_review/" in rel:
            continue
        output_hashes[rel] = sha256_file(sub)

    # Summarize xp_cache and vendor
    xp_files = sorted((DATA_DIR / "xp_cache").glob("*.tsv"))
    xp_cache_manifest_hash = json.dumps({f.name: sha256_file(f) for f in xp_files}, sort_keys=True)
    import hashlib
    xp_cache_sha = hashlib.sha256(xp_cache_manifest_hash.encode()).hexdigest()

    # Resource budget audit
    spbin211_mb = dir_size_bytes(OUT) / (1024 * 1024)
    free_gib = shutil.disk_usage(OUT).free / (1024**3)
    fetch_man = json.loads((DATA_DIR / "field_fetch_manifest.json").read_text())
    tgt_sum = json.loads((RES_DIR / "target_unblinded_summary.json").read_text())
    s3_sum = json.loads((RES_DIR / "step3_field_calibration_summary.json").read_text())
    frozen = json.loads((OUT / "FROZEN_PROTOCOL.json").read_text())

    prov = {
        "utc_generated": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "workspace_scope": "spbin211/ only (zero writes outside spbin211/)",
        "upstream_spbin": {
            "repo": "https://github.com/jiadonglee/spbin",
            "pinned_commit_sha": "ce08f605d1de841789b3d954049132b3f380cf87",
            "license": "MIT AND BSD-2-Clause",
            "zenodo_record_24319325_status": "restricted (not accessed; confirmed via refs/records/spbin_meta.json)",
            "installer_used": False,
        },
        "data_hygiene_compliance": {
            "git_commands_used": False,
            "subagents_used": False,
            "arxiv_requests_made": False,
            "esa_datalink_contacted": False,
            "xp_archive_source": "VizieR CfA I/355/xpsample (public anonymous static mean Gaia DR3 XP)",
            "spherex_source": "Local coadded static fits from ./spxl2 only (zero raw exposures or timing)",
            "time_series_or_epoch_astrometry_accessed": False,
        },
        "resource_audit": {
            "retained_spbin211_mib": round(spbin211_mb, 2),
            "retained_limit_mib": 120.0,
            "free_disk_gib": round(free_gib, 2),
            "free_disk_min_gib": 12.3,
            "peak_rss_mib_max_across_steps": max(s3_sum["peak_rss_mb"], frozen["peak_rss_mb"], tgt_sum["peak_rss_mb"]),
            "peak_rss_limit_mib": 1024.0,
            "numerical_workers": 1,
            "total_network_mb_approx": round((fetch_man["total_bytes_downloaded"] + tgt_sum["target_bytes_downloaded"] + 3_900_000) / 1e6, 2),
            "network_limit_gb": 1.25,
            "max_avg_req_per_s": fetch_man["avg_req_per_s"],
            "req_rate_limit": 1.5,
        },
        "frozen_protocol_sha256": tgt_sum["frozen_protocol_sha256"],
        "xp_cache_n_files": len(xp_files),
        "xp_cache_combined_sha256": xp_cache_sha,
        "read_only_input_sha256": input_hashes,
        "spbin211_output_sha256": output_hashes,
    }
    (OUT / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")
    print("Resource audit:", json.dumps(prov["resource_audit"], indent=2))
    print("Saved spbin211/provenance.json")


if __name__ == "__main__":
    main()
