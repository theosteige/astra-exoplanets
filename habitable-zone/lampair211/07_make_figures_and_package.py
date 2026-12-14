"""Step 7: Generate diagnostic figures, provenance.json (zero machine paths), and SHA256SUMS.txt.

All files written exclusively inside ./lampair211/.
"""
import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path("lampair211")
RES = ROOT / "results"
FIG = ROOT / "figures"
CACHE = ROOT / "cache"
FIG.mkdir(parents=True, exist_ok=True)


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def make_fig1():
    cp = pd.read_csv(RES / "control_calibrated_pairs.csv")
    inj = pd.read_csv(RES / "control_binary_injection_summary.csv")
    tp = pd.read_csv(RES / "target_pairwise_rvs.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=150)

    # Panel A: Empirical control repeat RV distributions vs target pairs
    ax = axes[0]
    groups = [("P1P2_sp6", "P1->P2\n(SPID=6)"), ("P3P4_sp2_dM", "P3->P4\n(SPID=2 dM)"),
              ("P3P4_sp2_K", "P3->P4\n(SPID=2 K)"), ("P2P3_cross", "P2->P3\n(Cross)")]
    xs = np.arange(len(groups))
    for idx, (gkey, glabel) in enumerate(groups):
        sub = cp[cp["group"] == gkey].dropna(subset=["dv_red"])
        y = sub["dv_red"].to_numpy()
        med = np.median(y)
        mad = np.median(np.abs(y - med)) * 1.4826
        jitter = np.linspace(-0.18, 0.18, len(y))
        ax.scatter(idx + jitter, y, s=22, alpha=0.65, color="#3b6e8c", zorder=2)
        ax.errorbar(idx, med, yerr=mad, fmt="s", color="#111111", ms=6, capsize=4, lw=1.8, zorder=4)
    # Overlay EPIC 211904757 red_full and blue_arm on P1->P2, P3->P4, P2->P3
    t_map = {"P1->P2": 0, "P3->P4": 1, "P2->P3": 3}
    for pname, x0 in t_map.items():
        r = tp[tp["pair"] == pname].iloc[0]
        ax.scatter(x0 + 0.28, r["dv_red_full"], marker="*", s=160, color="#c0392b", edgecolor="k", lw=0.6, zorder=5,
                   label="Target red_full" if pname == "P1->P2" else None)
        ax.scatter(x0 + 0.28, r["dv_blue_arm"], marker="D", s=48, color="#2980b9", edgecolor="k", lw=0.6, zorder=5,
                   label="Target blue_arm" if pname == "P1->P2" else None)
    ax.axhline(0, color="gray", ls="--", lw=0.8)
    ax.set_xticks(xs)
    ax.set_xticklabels([g[1] for g in groups], fontsize=9)
    ax.set_ylabel("Pairwise Unitary-FFT $\\Delta v$ (km/s)")
    ax.set_ylim(-15, 15)
    ax.set_title("A. Same-Plate Control Repeat RVs vs Target")
    ax.legend(loc="lower right", fontsize=8, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: SB1 & Unequal-Mass Binary RV Injection Recovery (TiO-contrast cancellation)
    ax = axes[1]
    sb1 = inj[inj["case"].isin(["null_sb1", "sb1_dv10", "sb1_dv20", "sb1_dv30"])]
    ax.errorbar(sb1["v1_inj"], sb1["dv_rec_med"], yerr=sb1["dv_rec_mad"], fmt="o-", color="#2c3e50",
                capsize=4, lw=1.6, label="Pure SB1 ($q_L=0$, slope=0.99)")
    ax.plot([0, 32], [0, 32], "k--", lw=0.9, alpha=0.5, label="1:1 unbiased recovery")
    uneq = inj[inj["case"].str.startswith("uneq_")]
    q_labels = ["q=0.40", "q=0.60", "q=0.80", "q=0.95"]
    ax.errorbar(uneq["v1_inj"] + np.array([-0.8, -0.25, 0.25, 0.8]), uneq["dv_rec_med"], yerr=uneq["dv_rec_mad"],
                fmt="s", color="#d35400", capsize=3, ms=6, label="Real dM1/2+dM3/4 ($\\Delta v_1=20$)")
    for (_, r), ql, dx, oxy in zip(
        uneq.iterrows(), q_labels, [-0.8, -0.25, 0.25, 0.8],
        [(8, -4), (8, -4), (-52, 8), (10, -10)]
    ):
        ax.annotate(f"{ql}\n($\\eta$={r['eta_rv']:.2f})", (r["v1_inj"] + dx, r["dv_rec_med"]),
                    xytext=oxy, textcoords="offset points", fontsize=7.5, color="#a04000")
    ax.set_xlabel("Injected Primary Shift $\\Delta v_1$ (km/s)")
    ax.set_ylabel("Recovered Anchored $\\Delta v_{\\rm red}$ (km/s)")
    ax.set_title("B. Real-Control SB1 & Unequal-EB Injections")
    ax.legend(loc="upper left", fontsize=8, frameon=True)
    ax.grid(alpha=0.25)

    # Panel C: Symmetric Twin Differential Ca II IRT Broadening Recovery vs Instrumental Floor
    ax = axes[2]
    tw = inj[inj["case"].isin(["null_sb1", "twin_sep34", "twin_sep60", "twin_sep90", "twin_sep120"])]
    ax.errorbar(tw["sig_sb2_pred2"], tw["dsig2_rec_med"], yerr=tw["dsig2_rec_mad"],
                fmt="o-", color="#8e44ad", capsize=4, lw=1.6, label="Injected twin recovery (N=8 dM)")
    ax.plot([0, 4200], [0, 4200], "k--", lw=0.9, alpha=0.6, label="1:1 quadrature theory $(\\Delta v/2)^2$")
    ax.axhspan(-841, 841, color="#f39c12", alpha=0.18, label="Control LSF floor ($\\pm 841\\ \\mathrm{km^2/s^2}$)")
    ax.axvline(289, color="#c0392b", ls=":", lw=1.3, label="53.34 d twin max ($\\Delta v=34\\ \\mathrm{km/s}$)")
    ax.set_xlabel("Predicted SB2 Broadening $(\\Delta v/2)^2\\ (\\mathrm{km^2/s^2})$")
    ax.set_ylabel("Recovered $\\Delta\\sigma_{\\rm IRT}^2\\ (\\mathrm{km^2/s^2})$")
    ax.set_title("C. Symmetric Twin Ca II IRT Smearing Recovery")
    ax.legend(loc="upper left", fontsize=7.5, frameon=True)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG / "fig1_control_calibration_and_injections.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    ep = pd.read_csv(RES / "target_epoch_measurements.csv")
    design = json.loads((ROOT / "design_log.json").read_text())
    xs = np.arange(4)
    labels = [f"{r['plate_tag']}\n{int(r['obsid'])}\nSP{int(r['spid'])}-{int(r['fiberid'])}" for _, r in ep.iterrows()]

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=150)

    # Panel A: Multi-estimator relative RVs across 4 epochs
    ax = axes[0]
    s_ep = [design["rv_covariance_models"]["full4_cons"]["s_ep_12"]] * 2 + [design["rv_covariance_models"]["full4_cons"]["s_ep_34"]] * 2
    ax.errorbar(xs - 0.12, ep["v_red_anch_kms"], yerr=s_ep, fmt="o-", color="#c0392b", lw=1.8, capsize=4, label="Red anchored (primary)")
    ax.plot(xs - 0.04, ep["v_red_raw_kms"], "s--", color="#e67e22", ms=5, alpha=0.85, label="Red raw unitary-FFT")
    ax.plot(xs + 0.04, ep["dv_tmplM2_raw"], "^:", color="#8e44ad", ms=5, alpha=0.85, label="Empirical M2 template")
    ax.plot(xs + 0.12, ep["dv_pipe_raw"], "v:", color="#7f8c8d", ms=5, alpha=0.85, label="LAMOST pipeline Z*c")
    ax.plot(xs + 0.18, ep["v_blu_raw_kms"], "D-", color="#2980b9", ms=6, lw=1.4, label="Blue arm (4400-5540 A)")
    ax.axvspan(-0.4, 0.4, color="#e74c3c", alpha=0.09, label="P1: TEMPCCDR=-111C, SKYCHI2=11.2")
    ax.axhline(0, color="k", ls="--", lw=0.7, alpha=0.5)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Relative RV (km/s)")
    ax.set_title("A. Target Multi-Estimator Relative RVs")
    ax.legend(loc="lower right", fontsize=7.2, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Ca II IRT LSF width & Na I width vs plate control medians
    ax = axes[1]
    ax.errorbar(xs - 0.08, ep["sig_irt35_kms"], yerr=ep["sig_irt35_err_kms"], fmt="o-", color="#2c3e50",
                lw=1.8, capsize=4, label="Target Ca II IRT $\\sigma_{\\rm IRT}$ (3500K)")
    ax.plot(xs + 0.08, ep["plate_sig_med_kms"], "s--", color="#16a085", ms=6, label="Same-plate control median $\\sigma_{\\rm IRT}$")
    ax.plot(xs, ep["sig_na"], "^:", color="#d35400", ms=6, label="Target Na I 8189 $\\sigma_{\\rm Na}$")
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Line Width $\\sigma$ (km/s)")
    ax.set_ylim(54, 86)
    ax.set_title("B. Noise-Unbiased LSF Width vs Plate Controls")
    ax.legend(loc="upper right", fontsize=7.5, frameon=True)
    ax.grid(alpha=0.25)

    # Panel C: Spectral-type & Chromospheric Activity stability
    ax = axes[2]
    ax.errorbar(xs - 0.08, ep["ew_ha"], yerr=ep["err_ha"], fmt="o-", color="#c0392b", capsize=4, label="EW(H$\\alpha$) (A; <0 = absorption)")
    ax.errorbar(xs + 0.08, ep["ew_ca_sum"], yerr=ep["err_ca_sum"], fmt="s-", color="#2980b9", capsize=4, label="EW(Ca II IRT sum) (A)")
    ax.axhline(0, color="k", ls="--", lw=0.7, alpha=0.5)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Equivalent Width (Angstrom)")
    ax.set_title("C. 4-Year Activity Quiescence (H$\\alpha$ & Ca II IRT)")
    ax.legend(loc="center right", fontsize=8, frameon=True)
    ax.grid(alpha=0.25)
    # Add TiO5 annotation box
    tio_txt = "TiO5: " + ", ".join(f"{v:.3f}" for v in ep["tio5"])
    ax.text(0.03, 0.05, tio_txt, transform=ax.transAxes, fontsize=8,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.85, edgecolor="gray"))

    fig.tight_layout()
    fig.savefig(FIG / "fig2_target_epochs_and_diagnostics.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    bench = pd.read_csv(RES / "circular_1p_2p_benchmarks.csv")
    qb = pd.read_csv(RES / "summary_26d_by_qbin.csv")
    pw = pd.read_csv(RES / "control_26d_power_calibration.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.8), dpi=150)

    # Panel A: Circular 1P & 2P dynamical-only LR vs q
    ax = axes[0]
    b1 = bench[bench["period"] == "1P_26.67d"]
    b2 = bench[bench["period"] == "2P_53.34d"]
    ax.plot(b1["q"], b1["lr_rv_emp_corr"], "o-", color="#c0392b", lw=1.8, label="1P (26.67d) RV luminous (4 ep)")
    ax.plot(b2["q"], b2["lr_rv_emp_corr"], "s-", color="#2980b9", lw=1.8, label="2P (53.34d) RV luminous (4 ep)")
    ax.plot(b2["q"], b2["lr_rv_emp_noP1"], "s--", color="#2980b9", alpha=0.65, lw=1.3, label="2P RV luminous (leave-P1-out)")
    ax.plot(b2["q"], b2["lr_rv_dark_corr"], "^:", color="#2c3e50", lw=1.4, label="2P dark secondary ($q_L=0$, 4 ep)")
    ax.plot(b2["q"], b2["lr_broad_corr"], "d-", color="#8e44ad", lw=1.5, label="2P Ca II IRT broadening only")
    ax.axhline(1.0, color="k", ls="--", lw=0.8)
    ax.set_xlabel("Mass Ratio $q = M_2 / M_1$")
    ax.set_ylabel("Dynamical-Only Likelihood Ratio (EB / Single)")
    ax.set_yscale("log")
    ax.set_ylim(0.015, 2.5)
    ax.set_title("A. Circular 1P & 2P Dynamical-Only LR vs $q$")
    ax.legend(loc="lower right", fontsize=7.3, frameon=True)
    ax.grid(alpha=0.25, which="both")

    # Panel B: 26.67 d eccentric posterior conditional LR by q-bin (primary)
    ax = axes[1]
    qbp = qb[qb["reduction"] == "primary"].reset_index(drop=True)
    x = np.arange(len(qbp))
    w = 0.20
    ax.bar(x - 1.5 * w, qbp["rv_cons_t6_emp"], width=w, color="#c0392b", label="RV luminous (4 ep)")
    ax.bar(x - 0.5 * w, qbp["rv_leaveout_P1_t6_emp"], width=w, color="#e67e22", label="RV luminous (no P1)")
    ax.bar(x + 0.5 * w, qbp["rv_dark_leaveout_P1_t6"], width=w, color="#34495e", label="RV dark $q_L=0$ (no P1)")
    ax.bar(x + 1.5 * w, qbp["broad_irt_cons"], width=w, color="#8e44ad", label="IRT broadening (4 ep)")
    ax.axhline(1.0, color="k", ls="--", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r['q_bin']}\n(wt={r['prior_wt']*100:.0f}%)" for _, r in qbp.iterrows()], fontsize=8)
    ax.set_yscale("log")
    ax.set_ylim(0.015, 6.0)
    ax.set_ylabel("Conditional Dynamical-Only LR (`primary`)")
    ax.set_title("B. 26.67 d Eccentric EB Conditional LR by $q$-Bin")
    ax.legend(loc="lower left", fontsize=7.5, frameon=True)
    ax.grid(alpha=0.25, which="both")

    # Panel C: Control-quad null vs injected binary power summary
    ax = axes[2]
    y_pos = np.arange(len(pw))
    labels_p = [f"{r['reduction']}\n{'Luminous' if 'luminous' in r['mode'] else 'Dark (qL=0)'}" for _, r in pw.iterrows()]
    ax.scatter(pw["null_med_lr"], y_pos + 0.12, marker="o", s=70, color="#2980b9", label="Control null median LR")
    ax.scatter(pw["inj_med_lr"], y_pos - 0.12, marker="^", s=80, color="#27ae60", label="Injected 26.67d EB median LR")
    ax.scatter(pw["obs_lr"], y_pos, marker="*", s=160, color="#c0392b", edgecolor="k", lw=0.5, zorder=5, label="EPIC 211904757 observed LR")
    for idx, r in pw.iterrows():
        x_txt = max(r["obs_lr"], r["inj_med_lr"]) * 1.18
        y_off = 0.24 if idx == 0 else 0.0
        ax.annotate(f"inj<=obs: {r['inj_frac_le_obs']*100:.0f}%", (x_txt, idx + y_off),
                    va="center", fontsize=7.5)
    ax.axvline(1.0, color="k", ls="--", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlim(0.01, 550)
    ax.set_ylim(-0.55, 3.65)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_p, fontsize=8.5)
    ax.set_xlabel("Conditional Dynamical-Only LR (log scale)")
    ax.set_title("C. Control Null vs Injected Power (26.67 d)")
    ax.legend(loc="lower right", fontsize=7.1, frameon=True)
    ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(FIG / "fig3_incremental_likelihoods_and_power.png", bbox_inches="tight")
    plt.close(fig)


def write_provenance_and_checksums():
    meta_rec = json.loads((CACHE / "metadata_query_receipts.json").read_text())
    fetch_rec = json.loads((CACHE / "fetch_receipts.json").read_text())
    design = json.loads((ROOT / "design_log.json").read_text())
    tsum = json.loads((RES / "target_measurement_summary.json").read_text())
    s6 = json.loads((RES / "step6_meta.json").read_text())

    cache_bytes = sum(p.stat().st_size for p in CACHE.rglob("*") if p.is_file())
    total_bytes = sum(p.stat().st_size for p in ROOT.rglob("*") if p.is_file())
    free_gib = shutil.disk_usage(".").free / (1024 ** 3)

    prov = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Retrospective diagnostic on 4 already-measured LAMOST DR12 low-resolution spectra of EPIC 211904757; not a new blind test or validation.",
        "target_identifiers": {
            "epic": 211904757,
            "tic": 175264879,
            "gaia_dr4_source_id": "660995883467817472",
            "lamost_uid": "G16333774512303",
            "lamost_obsids_readonly": [627806052, 714406052, 980002189, 995602189],
            "target_fits_sha256": tsum["target_fits_sha256"],
        },
        "external_portal_access": {
            "portal": "LAMOST DR12 v2.0 (https://www.lamost.org/dr12/v2.0/)",
            "target_new_queries": 0,
            "other_archives_or_arxiv_queries": 0,
            "min_calibrator_separation_arcsec": meta_rec["min_sep_cat_arcsec"],
            "tap_queries": [
                {k: r[k] for k in ["label", "endpoint", "http_status", "bytes", "sha256_raw", "rows_returned", "utc_start", "utc_end"]}
                for r in meta_rec["receipts"]
            ],
            "control_fits_count": fetch_rec["n_spectra"],
            "control_unique_stars": fetch_rec["n_unique_stars"],
            "control_fits_transfer_bytes": fetch_rec["total_transfer_bytes"],
            "control_fits_receipts_file": "lampair211/cache/fetch_receipts.json",
            "control_manifest_file": "lampair211/cache/control_manifest.csv",
            "control_manifest_sha256": design["control_manifest_sha256"],
        },
        "frozen_design_seal": {
            "design_log_file": "lampair211/design_log.json",
            "design_log_sha256": tsum["design_sha256"],
            "engine_file": "lampair211/lamost_engine.py",
            "engine_sha256": design["engine_sha256"],
        },
        "resource_compliance": {
            "cache_bytes": int(cache_bytes),
            "cache_mb": round(cache_bytes / (1024 ** 2), 3),
            "cache_limit_mb": 80.0,
            "lampair211_total_mb": round(total_bytes / (1024 ** 2), 3),
            "disk_free_gib": round(free_gib, 3),
            "disk_free_min_gib": 12.3,
        },
        "outputs": {
            "matched_parquet": "lampair211/results/values_lampair211.parquet",
            "parquet_rows": s6["parquet_rows"],
            "parquet_bytes": s6["parquet_bytes"],
        },
    }
    (ROOT / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")

    # Compute SHA256SUMS.txt for all non-cache deliverables + cache manifests (relative paths only!)
    files_to_hash = sorted(
        p for p in ROOT.rglob("*")
        if p.is_file() and p.name != "SHA256SUMS.txt" and "cache/fits" not in p.as_posix()
    )
    lines = [f"{sha256_file(p)}  {p.as_posix()}" for p in files_to_hash]
    (ROOT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
    print(f"Wrote provenance.json and SHA256SUMS.txt ({len(lines)} files). Cache={cache_bytes/1e6:.2f} MB, Disk free={free_gib:.2f} GiB.")


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    write_provenance_and_checksums()


if __name__ == "__main__":
    main()
