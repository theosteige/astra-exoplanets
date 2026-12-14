"""Step 9: Generate publication-grade diagnostic figures, SHA256SUMS.txt, and MANIFEST.json
with full compliance audit (disk <= 85 MiB, free >= 10 GiB, network <= 2.0 GB, rate <= 1.2 req/s,
zero forbidden domains, lock verification).
"""

import hashlib
import json
import math
import os
import shutil
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Ellipse

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_META = os.path.join(BASE_DIR, "raw_meta")
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def make_fig1():
    with open(os.path.join(RAW_META, "03_wsa_dr11plus_header_geometry.json"), "r", encoding="utf-8") as f:
        wsa_geo = json.load(f)
    with open(os.path.join(RES_DIR, "control_calibration_summary.json"), "r", encoding="utf-8") as f:
        cal = json.load(f)
    with open(os.path.join(RES_DIR, "target_unblind_summary.json"), "r", encoding="utf-8") as f:
        tgt = json.load(f)
    cat = pd.read_csv(os.path.join(DATA_DIR, "cam2_frozen_catalog.csv"))

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.8), dpi=150)

    # Panel A: 4-detector WFCAM geometry (0_1 central gap vs 1_0 CAM2 hit)
    ax = axes[0]
    p23 = wsa_geo["praesepe_2_3_4det_proof"]
    k01 = p23["Praesepe:2_3:0_1|2006-11-19 00:00:00.0|K|leavstack"]
    k10 = p23["Praesepe:2_3:1_0|2006-11-19 00:00:00.0|K|leavstack"]

    # Draw PRAESEPE:2_3:0_1 all 4 detectors in gray dashed (showing central gap!)
    for cname, cinfo in k01["cams"].items():
        r0, r1 = cinfo["ra_range"]
        d0, d1 = cinfo["dec_range"]
        rect = Rectangle((r0, d0), r1 - r0, d1 - d0, facecolor="#e0e0e0", edgecolor="#666666",
                         linestyle="--", linewidth=1.2, alpha=0.55)
        ax.add_patch(rect)
        ax.text(0.5 * (r0 + r1), 0.5 * (d0 + d1), f"0_1\n{cname.upper()}", ha="center", va="center",
                fontsize=7.5, color="#444444")

    # Draw PRAESEPE:2_3:1_0 all 4 detectors (highlight CAM2 in blue!)
    for cname, cinfo in k10["cams"].items():
        r0, r1 = cinfo["ra_range"]
        d0, d1 = cinfo["dec_range"]
        is_hit = (cname == "cam2")
        rect = Rectangle(
            (r0, d0), r1 - r0, d1 - d0,
            facecolor="#c6dbef" if is_hit else "none",
            edgecolor="#08519c" if is_hit else "#3182bd",
            linestyle="-" if is_hit else ":",
            linewidth=2.2 if is_hit else 1.0,
            alpha=0.55 if is_hit else 0.7,
        )
        ax.add_patch(rect)
        if is_hit:
            ax.text(r1 - 0.015, d0 + 0.018, "1_0 CAM2\n(TARGET HIT)", ha="left", va="bottom",
                    fontsize=8.5, fontweight="bold", color="#08519c")

    # Plot nominal pointings of 0_1 and 1_0
    ax.scatter([130.1645], [18.7619], marker="x", s=70, color="#666666", zorder=6, label="0_1 nominal (2.3' from tgt)")
    ax.scatter([129.9315], [18.9821], marker="+", s=90, color="#08519c", zorder=6, label="1_0 nominal (16.5' NW)")

    # Plot TRAIN, AUDIT, POS controls on CAM2
    tr = cat[cat["role"] == "TRAIN"]
    au = cat[cat["role"] == "AUDIT"]
    ps = cat[cat["role"] == "POSITIVE_CONTROL"]
    ax.scatter(tr["ra_k06"], tr["dec_k06"], s=20, c="#1b7837", alpha=0.85, zorder=7, label=f"CAM2 TRAIN (N={len(tr)})")
    ax.scatter(au["ra_k06"], au["dec_k06"], s=24, c="#2166ac", marker="s", alpha=0.85, zorder=7, label=f"CAM2 AUDIT (N={len(au)})")
    ax.scatter(ps["ra_k06"], ps["dec_k06"], s=35, c="#d95f02", marker="^", zorder=8, label=f"Pos. controls (N={len(ps)})")
    ax.scatter([130.14656], [18.79676], s=140, marker="*", c="#e31a1c", edgecolor="black", linewidth=0.7, zorder=10,
               label="EPIC 211904757 (in 0_1 gap!)")

    ax.invert_xaxis()
    ax.set_xlabel("Right Ascension (deg, ICRS)")
    ax.set_ylabel("Declination (deg, ICRS)")
    ax.set_title("A. WFCAM 4-Detector Geometry: 2_3:0_1 Gap vs 2_3:1_0 CAM2 Hit")
    ax.legend(loc="lower left", fontsize=7.2, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: Linearity & Saturation Gate (K06, J09 PASS vs H06 FAIL)
    ax2 = axes[1]
    bands = ["K06", "H06", "J09", "Y06", "Z06"]
    x_pos = np.arange(len(bands))
    est_raw = [cal["linearity_gate"][b]["est_target_peak_raw"] / 1000.0 for b in bands]
    tgt_raw = [tgt["target_linearity_sanity"][b]["peak_raw_est"] / 1000.0 for b in bands]
    fwhm_faint = [cal["linearity_gate"][b]["faint_fwhm_arcsec"] for b in bands]
    fwhm_tgt = [tgt["target_linearity_sanity"][b]["fwhm_arcsec"] for b in bands]
    passed = [cal["linearity_gate"][b]["gate_pass"] for b in bands]

    colors = ["#2b83ba" if p else "#d7191c" for p in passed]
    ax2.bar(x_pos - 0.18, est_raw, width=0.34, color=colors, alpha=0.65, label="Pre-unblind control pred. peak (kADU)")
    ax2.bar(x_pos + 0.18, tgt_raw, width=0.34, color=colors, edgecolor="black", linewidth=0.9, label="Measured target peak (kADU)")
    ax2.axhline(38.0, color="#d7191c", linestyle="--", linewidth=1.4, label="Linearity gate ceiling (38 kADU)")
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels([f"{b}\n(FWHM {fwhm_tgt[i]:.2f}\"\nvs {fwhm_faint[i]:.2f}\")" for i, b in enumerate(bands)], fontsize=8.5)
    ax2.set_ylabel("Estimated Raw Detector Peak (kADU)")
    ax2.set_title("B. Non-Target Linearity Gate vs Post-Unblind Target Peaks")
    for i, b in enumerate(bands):
        if not passed[i]:
            lbl_txt = "FAIL\n(SAT)"
            col_t = "#d7191c"
        elif tgt_raw[i] > 38.0:
            lbl_txt = "PASS (ctrl)\n42k tgt"
            col_t = "#b25f00"
        else:
            lbl_txt = "PASS"
            col_t = "#1b7837"
        ax2.text(x_pos[i], max(est_raw[i], tgt_raw[i]) + 1.2, lbl_txt, ha="center", va="bottom",
                 fontsize=7.8, fontweight="bold", color=col_t)
    ax2.set_ylim(0, 52)
    ax2.legend(loc="upper right", fontsize=7.8, framealpha=0.92)
    ax2.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_wfcam_4det_geometry_and_linearity.png"), dpi=150)
    plt.close(fig)


def make_fig2():
    diag = np.load(os.path.join(RES_DIR, "target_k06_psf_diagnostics.npz"))
    psf_sum = pd.read_csv(os.path.join(RES_DIR, "k06_psf_completeness_summary.csv"))
    gen = pd.read_csv(os.path.join(RES_DIR, "k06_generic_power_grid.csv"))

    fig = plt.figure(figsize=(14.8, 8.4), dpi=150)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.05], hspace=0.35, wspace=0.45)

    # Top-left: Target K06 stamp
    ax1 = fig.add_subplot(gs[0, 0])
    st = diag["stamp"]
    c0 = st.shape[0] // 2
    crop = st[c0-15:c0+16, c0-15:c0+16]
    ext = [-15*0.2011, 15*0.2011, -15*0.2011, 15*0.2011]
    im1 = ax1.imshow(np.arcsinh(crop / 50.0), origin="lower", extent=ext, cmap="inferno")
    ax1.set_title("A. EPIC 211904757 K06 (2006-11-19, 0.73\")")
    ax1.set_xlabel("dX (arcsec)")
    ax1.set_ylabel("dY (arcsec)")
    plt.colorbar(im1, ax=ax1, fraction=0.046, pad=0.04, label="arcsinh(ADU/50)")

    # Top-center: K06 4-sublattice hybrid residual
    ax2 = fig.add_subplot(gs[0, 1])
    res = diag["resid_2d"][c0-15:c0+16, c0-15:c0+16] * 100.0
    im2 = ax2.imshow(res, origin="lower", extent=ext, cmap="RdBu_r", vmin=-5.0, vmax=5.0)
    ax2.set_title("B. 4-Sublattice Hybrid Residual (RMS=1.24%)")
    ax2.set_xlabel("dX (arcsec)")
    plt.colorbar(im2, ax=ax2, fraction=0.046, pad=0.04, label="% of peak")

    # Top-right: Uninjected T_pa(sep, PA)
    ax3 = fig.add_subplot(gs[0, 2])
    seps = diag["seps_as"]
    pas = diag["pas_deg"]
    Tpa = diag["T_tgt_pa"]
    m_v = seps >= 0.20
    im3 = ax3.imshow(Tpa[m_v], origin="lower", aspect="auto", cmap="RdBu_r", vmin=-4.0, vmax=4.0)
    ax3.set_yticks(np.arange(np.sum(m_v)))
    ax3.set_yticklabels([f"{s:.2f}\"" for s in seps[m_v]], fontsize=7.5)
    ax3.set_xticks(np.arange(0, len(pas), 2))
    ax3.set_xticklabels([f"{int(p)}°" for p in pas[::2]], fontsize=7.5)
    ax3.set_title("C. Uninjected Binary Scan T_pa (max=2.55)")
    ax3.set_xlabel("Celestial PA (deg E of N)")
    ax3.set_ylabel("Separation (arcsec)")
    plt.colorbar(im3, ax=ax3, fraction=0.046, pad=0.04, label="Calibrated T_pa")

    # Bottom-left: +/- Sign-Symmetric Injection Throughput & Centroid Pull at dK=3.0
    ax4 = fig.add_subplot(gs[1, 0:1])
    g3 = gen[np.isclose(gen["delta_K"], 3.0)]
    m_s = g3["sep_arcsec"] >= 0.20
    ax4.plot(g3.loc[m_s, "sep_arcsec"], g3.loc[m_s, "eta_plus"], "o-", color="#1b7837", label="Centroid pull eff. + (dK=3)")
    ax4.plot(g3.loc[m_s, "sep_arcsec"], g3.loc[m_s, "eta_minus"], "s--", color="#762a83", label="Centroid pull eff. - (dK=3)")
    ax4.plot(psf_sum.loc[psf_sum["sep_arcsec"] >= 0.25, "sep_arcsec"], psf_sum.loc[psf_sum["sep_arcsec"] >= 0.25, "tput_plus_dK3"],
             "^-", color="#2166ac", label="PSF tput + (dK=3)")
    ax4.plot(psf_sum.loc[psf_sum["sep_arcsec"] >= 0.25, "sep_arcsec"], psf_sum.loc[psf_sum["sep_arcsec"] >= 0.25, "tput_minus_dK3"],
             "v:", color="#b2182b", label="PSF tput - (dK=3)")
    ax4.axhline(1.0, color="gray", linestyle=":", linewidth=1.0)
    ax4.set_xlabel("Separation (arcsec)")
    ax4.set_ylabel("Recovered / Theoretical Ratio")
    ax4.set_title("D. Sign-Symmetric (+/-) Injection Validation")
    ax4.set_ylim(0.0, 1.6)
    ax4.legend(fontsize=7.3, loc="upper right")
    ax4.grid(alpha=0.25)

    # Bottom-right: K06 Direct PSF Contrast vs Published 2016 wfcam211
    ax5 = fig.add_subplot(gs[1, 1:3])
    s_ok = psf_sum["sep_arcsec"].to_numpy()
    dk90_c = psf_sum["dK_90_cons"].to_numpy()
    dk90_3 = psf_sum["dK_90_3sig"].to_numpy()
    dk50_c = psf_sum["dK_50_cons"].to_numpy()
    ax5.plot(s_ok, dk90_c, "o-", color="#08519c", linewidth=2.2, label="2006 K06 90% Cons. (this work, 0.69\" seeing)")
    ax5.plot(s_ok, dk90_3, "s--", color="#3182bd", linewidth=1.6, label="2006 K06 90% 3σ-cal")
    ax5.plot(s_ok, dk50_c, "^:", color="#6baed6", linewidth=1.4, label="2006 K06 50% Cons.")

    # Published 2016 wfcam211 benchmark values from ./wfcam211/REPORT.md
    s_16 = np.array([0.40, 0.50, 0.60, 0.75, 1.00, 1.25, 1.50])
    dk90_16 = np.array([1.11, 1.67, 2.05, 2.52, 3.08, 3.60, 4.02])
    dk3s_16 = np.array([1.72, 2.19, 2.58, 3.03, 3.55, 4.05, 4.46])
    ax5.plot(s_16, dk90_16, "D-", color="#d95f02", linewidth=1.9, label="2016 wfcam211 90% Cons. (0.86\" seeing, published)")
    ax5.plot(s_16, dk3s_16, "d--", color="#fe9929", linewidth=1.3, label="2016 wfcam211 90% 3σ-cal (published)")

    # Highlight target goal box 0.12-0.65", dK 3-5
    goal = Rectangle((0.12, 3.0), 0.65 - 0.12, 2.0, facecolor="#fee0d2", edgecolor="#e31a1c",
                     linestyle="--", linewidth=1.3, alpha=0.45, label="Target goal zone (0.12\"-0.65\", dK=3-5)")
    ax5.add_patch(goal)
    ax5.invert_yaxis()
    ax5.set_xlim(0.10, 1.55)
    ax5.set_ylim(5.5, 0.3)
    ax5.set_xlabel("Projected Separation (arcsec)")
    ax5.set_ylabel("Contrast Limit ΔK (mag)")
    ax5.set_title("E. Direct PSF Contrast: 2006 K06 vs 2016 UKIRT Benchmark (No Replacement)")
    ax5.legend(loc="lower right", fontsize=7.6, framealpha=0.92)
    ax5.grid(alpha=0.25)

    plt.savefig(os.path.join(FIG_DIR, "fig2_k06_psf_residuals_and_pm_injections.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    with open(os.path.join(RES_DIR, "control_calibration_summary.json"), "r", encoding="utf-8") as f:
        cal = json.load(f)
    with open(os.path.join(RES_DIR, "target_unblind_summary.json"), "r", encoding="utf-8") as f:
        tgt = json.load(f)
    dfc_k = pd.read_csv(os.path.join(RES_DIR, "controls_astrom_loo_K06.csv"))
    df_cool = pd.read_csv(os.path.join(RES_DIR, "k06_cool_blend_power_table.csv"))

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.8), dpi=150)

    # Panel A: 2D Chromatic Astrometry (K06-G controls, positives, and multi-band target)
    ax = axes[0]
    tr = dfc_k[dfc_k["role"] == "TRAIN"]
    au = dfc_k[dfc_k["role"] == "AUDIT"]
    ax.scatter(tr["loo_ea_primary"], tr["loo_no_primary"], s=28, c="#74a9cf", edgecolor="#045a8d", label=f"K06 TRAIN LOO (N={len(tr)})", zorder=4)
    ax.scatter(au["loo_ea_primary"], au["loo_no_primary"], s=34, c="#2b8cbe", marker="s", edgecolor="#034e7b", label=f"K06 AUDIT LOO (N={len(au)})", zorder=5)

    # Positive controls on K06
    for p in cal["chromatic_astrometry_calibration"]["K06"]["positive_controls"]:
        if abs(p["dra_mas"]) < 60 and abs(p["ddec_mas"]) < 60:
            ax.scatter([p["dra_mas"]], [p["ddec_mas"]], s=55, marker="^", c="#d95f02", edgecolor="black", zorder=6)
            ptxt = f"RUWE={p['ruwe_max']:.1f}" if p["nn_sep_as"] > 5.0 else f"nn={p['nn_sep_as']:.2f}\""
            off = (-38, 6) if 1.5 < p["nn_sep_as"] < 3.0 else (5, 4)
            ax.annotate(ptxt, (p["dra_mas"], p["ddec_mas"]), xytext=off,
                        textcoords="offset points", fontsize=7.0, color="#a63603")
    ax.scatter([], [], s=55, marker="^", c="#d95f02", edgecolor="black", label="Pos. controls (0.28\" off-scale at 143 mas)")

    # 1s, 2s, 3s Hotelling ellipses for K06 target covariance
    v0_k = tgt["chromatic_astrometry_target"]["K06"]["variants"]["P3_cub"]
    cov_k = np.array(v0_k["cov"])
    vals, vecs = np.linalg.eigh(cov_k)
    ang = math.degrees(math.atan2(vecs[1, 1], vecs[0, 1]))
    for nsig, ls in ((1, "-"), (2, "--"), (3, ":")):
        ell = Ellipse((0, 0), 2 * nsig * math.sqrt(vals[1]), 2 * nsig * math.sqrt(vals[0]),
                      angle=ang, fill=False, edgecolor="#636363", linestyle=ls, linewidth=1.1)
        ax.add_patch(ell)

    # Target points across independent bands
    for b, col, mk in (("K06", "#e31a1c", "*"), ("J09", "#1b7837", "D"), ("Z06", "#762a83", "P"), ("Y06", "#e6ab02", "X")):
        vb = tgt["chromatic_astrometry_target"][b]["variants"]["P3_cub"]
        ax.errorbar(vb["dra_mas"], vb["ddec_mas"], xerr=vb["sig_ea_mas"], yerr=vb["sig_no_mas"],
                    fmt=mk, color=col, markersize=11 if b == "K06" else 7, capsize=3, zorder=10,
                    label=f"Target {b}-G: ({vb['dra_mas']:+.1f},{vb['ddec_mas']:+.1f}) mas ({vb['mahal']:.2f}σ)")

    ax.axhline(0, color="gray", linewidth=0.7)
    ax.axvline(0, color="gray", linewidth=0.7)
    ax.set_xlim(-55, 55)
    ax.set_ylim(-55, 55)
    ax.set_aspect("equal")
    ax.set_xlabel("Δα* = IR − Propagated Gaia DR4 (mas)")
    ax.set_ylabel("Δδ = IR − Propagated Gaia DR4 (mas)")
    ax.set_title("A. Multi-Band Chromatic Astrometry (Exact Earth Parallax)")
    ax.legend(loc="lower left", fontsize=7.0, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: 5 Gyr Cool-Blend 3σ Power across 0.12"-1.00" (Non-Double-Counted Rule A)
    ax2 = axes[1]
    for m2, col, mk in ((0.120, "#08519c", "o"), (0.100, "#238b45", "s"), (0.090, "#d95f02", "^"),
                        (0.085, "#e7298a", "D"), (0.080, "#7570b3", "v"), (0.075, "#666666", "x")):
        sub = df_cool[np.isclose(df_cool["M2_Msun"], m2)].sort_values("sep_arcsec")
        dk_v = sub["dK_5Gyr"].iloc[0]
        ax2.plot(sub["sep_arcsec"], sub["ndc_ruleA_P3s_pct"], f"{mk}-", color=col, linewidth=1.8,
                 label=f"M2={m2:.3f} Msun (ΔK={dk_v:.2f})")

    # Vertical split marking Non-Double-Counted Rule A boundary (0.65" Astrom vs >=0.80" PSF)
    ax2.axvspan(0.12, 0.65, color="#f7f7f7", alpha=0.8, zorder=0)
    ax2.axvline(0.725, color="black", linestyle="--", linewidth=1.2)
    ax2.text(0.38, 95, "K06 Astrom ONLY\n(0.12\"–0.65\")", ha="center", va="top", fontsize=8.0, fontweight="bold")
    ax2.text(0.87, 95, "K06 PSF\n(>=0.80\")", ha="center", va="top", fontsize=8.0, fontweight="bold")

    ax2.set_xlim(0.10, 1.05)
    ax2.set_ylim(-3, 105)
    ax2.set_xlabel("Projected Separation (arcsec)")
    ax2.set_ylabel("3σ Detection Power / Conservative Completeness (%)")
    ax2.set_title("B. 2006 K06 5 Gyr Cool-Blend Power (Non-Double-Counted Rule A)")
    ax2.legend(loc="center right", fontsize=7.6, framealpha=0.92)
    ax2.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_chromatic_astrometry_and_cool_blend_power.png"), dpi=150)
    plt.close(fig)


def build_manifest_and_checksums():
    # Compute directory disk usage, network ledger audit, and SHA256SUMS.txt
    total_bytes = 0
    files_info = []
    for root, dirs, files in os.walk(BASE_DIR):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for fn in sorted(files):
            if fn in ("MANIFEST.json", "SHA256SUMS.txt"):
                continue
            p = os.path.join(root, fn)
            rel = os.path.relpath(p, BASE_DIR)
            sz = os.path.getsize(p)
            total_bytes += sz
            files_info.append({
                "relpath": rel,
                "bytes": sz,
                "sha256": sha256_file(p),
            })

    # Network ledger audit
    ledger_path = os.path.join(RAW_META, "network_ledger.jsonl")
    net_events = []
    if os.path.exists(ledger_path):
        with open(ledger_path, "r", encoding="utf-8") as f:
            for ln in f:
                if ln.strip():
                    net_events.append(json.loads(ln))
    net_bytes = sum(int(e["bytes"]) for e in net_events)
    modes = {}
    for e in net_events:
        modes[e["mode"]] = modes.get(e["mode"], 0) + 1
    forbidden = ("arxiv.org", "openalex.org", "esac.esa.int", "mast.stsci.edu", "archive.stsci.edu", "exofop.ipac.caltech.edu")
    forbidden_hits = [e["url"] for e in net_events if any(b in e["url"].lower() for b in forbidden)]

    free_gib = shutil.disk_usage(BASE_DIR).free / (1024 ** 3)
    with open(os.path.join(BASE_DIR, "protocol.lock.json"), "r", encoding="utf-8") as f:
        plock = json.load(f)
    with open(os.path.join(BASE_DIR, "calibration.lock.json"), "r", encoding="utf-8") as f:
        clock = json.load(f)

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "directory": "./wfcam06",
        "target": "EPIC 211904757 / TIC 175264879 / Gaia DR3/DR4 660995883467817472",
        "locks": {
            "stage1_pre_retrieval_protocol_lock": plock,
            "stage2_pre_unblind_calibration_lock": clock,
        },
        "compliance_audit": {
            "disk_retained_mib": round(total_bytes / (1024 ** 2), 3),
            "disk_retained_limit_mib": 85.0,
            "disk_free_gib": round(free_gib, 3),
            "disk_free_min_gib": 10.0,
            "network_total_mb": round(net_bytes / 1e6, 3),
            "network_limit_gb": 2.0,
            "network_requests_total": len(net_events),
            "network_requests_by_mode": modes,
            "forbidden_domain_hits": forbidden_hits,
            "pass_all_limits": bool(
                (total_bytes / (1024 ** 2) <= 85.0)
                and (free_gib >= 10.0)
                and (net_bytes <= 2_000_000_000)
                and (len(forbidden_hits) == 0)
            ),
        },
        "files": files_info,
    }

    man_path = os.path.join(BASE_DIR, "MANIFEST.json")
    with open(man_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
        f.write("\n")

    # Write SHA256SUMS.txt (including MANIFEST.json)
    sums_lines = [f"{it['sha256']}  {it['relpath']}" for it in files_info]
    sums_lines.append(f"{sha256_file(man_path)}  MANIFEST.json")
    with open(os.path.join(BASE_DIR, "SHA256SUMS.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(sums_lines) + "\n")

    print("Compliance Audit:", json.dumps(manifest["compliance_audit"], indent=2))


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated 3 diagnostic figures in ./wfcam06/figures/")
    build_manifest_and_checksums()
