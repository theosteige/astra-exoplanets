#!/usr/bin/env python3
"""Generate compact diagnostic figures and full provenance ledger under ./long211.

Portable, single-worker, zero private paths.
"""

from __future__ import annotations

import datetime
import json
import math
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from astrom_core import (
    TARGET_SID,
    build_plate_design,
    fit_plate_model,
    sha256_file,
    verify_protocol_lock,
)

warnings.filterwarnings("ignore")

ROOT = Path("long211")
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def cov_ellipse(center, cov, n_std=1.0, **kwargs):
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = math.degrees(math.atan2(vecs[1, 0], vecs[0, 0]))
    w, h = 2.0 * n_std * math.sqrt(max(vals[0], 0.0)), 2.0 * n_std * math.sqrt(max(vals[1], 0.0))
    return Ellipse(xy=center, width=w, height=h, angle=theta, **kwargs)


def make_fig1(summary: dict, ctrl: pd.DataFrame):
    """Spatial coverage on CCD03 + 2D chromatic DCR/lateral-color signal."""
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), dpi=150)

    # Panel A: CCD03 detector layout (frame 955441)
    ax = axes[0]
    blue = ctrl[ctrl["bp_rp"] < 1.9]
    red = ctrl[ctrl["bp_rp"] >= 1.9]
    ax.axvline(1056, color="0.65", ls="--", lw=1.0, label="Amp A/B seam (x=1056)")
    ax.axvspan(0, 55, color="0.9", alpha=0.8)
    ax.axvspan(2110 - 55, 2110, color="0.9", alpha=0.8)
    ax.scatter(blue["x_1"], blue["y_1"], c="#2b6cb0", s=34, alpha=0.85, label=f"Clean LOO controls (BP-RP<1.9, N={len(blue)})")
    ax.scatter(red["x_1"], red["y_1"], c="#c53030", marker="s", s=44, alpha=0.92, label=f"Red M-dwarf controls (BP-RP>=1.9, N={len(red)})")
    t1 = summary["primary"]["per_frame"]["955441"]["target"]
    ax.scatter([t1["x_pix"]], [t1["y_pix"]], c="gold", edgecolor="black", marker="*", s=220, zorder=5, label="EPIC 211904757 (BP-RP=2.40)")
    ax.set_xlim(0, 2110)
    ax.set_ylim(0, 2777)
    ax.set_xlabel("CCD03 X pixel (955441, East ~ +X)")
    ax.set_ylabel("CCD03 Y pixel (955441, North ~ -Y)")
    ax.set_title("A. CFHT MegaPrime CCD03 Reference & Control Geometry")
    ax.legend(fontsize=7.5, loc="upper left", framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: Chromatic shift vs BP-RP (reconstruct pre-color residuals from primary color slope!)
    ax = axes[1]
    c1 = summary["primary"]["per_frame"]["955441"]["coef_info"]
    c2 = summary["primary"]["per_frame"]["955442"]["coef_info"]
    # Average slope in (obs_raw - gaia) = -(c_slope) since model is xi_gaia = poly(x,y) + c_slope*(c - 1.5)
    # Wait: pred_no_col_approx = pred_with_col - c_slope*(c-1.5), so raw_obs - gaia_true = res_comb - c_slope*(c-1.5)
    slope_xi_avg = 0.5 * (c1["c_slope_xi"] + c2["c_slope_xi"])
    slope_eta_avg = 0.5 * (c1["c_slope_eta"] + c2["c_slope_eta"])
    dc = ctrl["bp_rp"].to_numpy() - 1.5
    raw_xi = ctrl["res_comb_xi"].to_numpy() - slope_xi_avg * dc
    raw_eta = ctrl["res_comb_eta"].to_numpy() - slope_eta_avg * dc

    ax.errorbar(ctrl["bp_rp"], raw_xi, yerr=ctrl["sig_cal_xi"], fmt="o", ms=4.5, color="#1a365d", alpha=0.8, elinewidth=0.9, label=r"$\Delta\alpha^*$ (East-West, zenith PA $278^\circ$)")
    ax.errorbar(ctrl["bp_rp"], raw_eta, yerr=ctrl["sig_cal_eta"], fmt="^", ms=4.5, color="#2f855a", alpha=0.75, elinewidth=0.9, label=r"$\Delta\delta$ (North-South)")
    cg = np.linspace(0.6, 2.9, 50)
    ax.plot(cg, -slope_xi_avg * (cg - 1.5), color="#1a365d", lw=2.0, label=f"Fitted RA* slope: {-slope_xi_avg:+.2f} mas/mag")
    ax.plot(cg, -slope_eta_avg * (cg - 1.5), color="#2f855a", lw=1.6, ls="--", label=f"Fitted Dec slope: {-slope_eta_avg:+.2f} mas/mag")
    ax.axvline(2.4038, color="#c53030", ls=":", lw=1.5, label="EPIC 211904757 (BP-RP=2.404)")
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xlabel(r"Gaia DR4 Color $G_{\rm BP} - G_{\rm RP}$ (mag)")
    ax.set_ylabel("Apparent Chromatic Shift vs Gaia DR4 (mas)")
    ax.set_title("B. Measured 2D Chromatic Shift (DCR + Optical Lateral Color)")
    ax.legend(fontsize=7.3, loc="upper left", framealpha=0.92)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_cfht_distortion_and_dcr.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2(summary: dict, ctrl: pd.DataFrame, vdf: pd.DataFrame):
    """2D LOO residual plane, Mahalanobis CDF calibration, and sensitivity variants."""
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.7), dpi=150)

    # Panel A: 2D residual plane
    ax = axes[0]
    blue = ctrl[ctrl["bp_rp"] < 1.9]
    red = ctrl[ctrl["bp_rp"] >= 1.9]
    ax.axhline(0, color="0.6", lw=0.8)
    ax.axvline(0, color="0.6", lw=0.8)
    ax.scatter(blue["res_comb_xi"], blue["res_comb_eta"], c="#2b6cb0", s=30, alpha=0.75, label=f"LOO controls (BP-RP<1.9, N={len(blue)})")
    ax.scatter(red["res_comb_xi"], red["res_comb_eta"], c="#c53030", marker="s", s=38, alpha=0.85, label=f"Red controls (BP-RP>=1.9, N={len(red)})")

    tc = summary["primary"]["target_combined"]
    f1t = summary["primary"]["per_frame"]["955441"]["target"]
    f2t = summary["primary"]["per_frame"]["955442"]["target"]
    ax.scatter([f1t["res_mas"][0]], [f1t["res_mas"][1]], marker="D", s=42, color="#dd6b20", alpha=0.85, label="Target: 955441 only")
    ax.scatter([f2t["res_mas"][0]], [f2t["res_mas"][1]], marker="v", s=45, color="#805ad5", alpha=0.85, label="Target: 955442 only")

    t_xy = tc["offset_obs_minus_gaia6p_mas"]
    cov_d = np.array(tc["cov_d_mas2"])
    ax.scatter([t_xy[0]], [t_xy[1]], marker="*", s=220, color="gold", edgecolor="black", zorder=6,
               label=f"Target 2-frame ({t_xy[0]:+.2f}, {t_xy[1]:+.2f}) mas")
    # 1-sigma (d2=2.30 -> 68.3% 2D) and 2-sigma (d2=6.18 -> 95.4% 2D) contours
    ax.add_patch(cov_ellipse(t_xy, cov_d, n_std=math.sqrt(2.2957), fill=False, edgecolor="black", lw=1.6, ls="-", label="68% / 95% 2D cov ellipse"))
    ax.add_patch(cov_ellipse(t_xy, cov_d, n_std=math.sqrt(6.1801), fill=False, edgecolor="black", lw=1.2, ls="--"))
    ax.set_xlim(-16, 16)
    ax.set_ylim(-16, 16)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$\Delta\alpha^*$ (CFHT 2007.86 $-$ Gaia DR4 6p) [mas]")
    ax.set_ylabel(r"$\Delta\delta$ (CFHT 2007.86 $-$ Gaia DR4 6p) [mas]")
    ax.set_title(f"A. Calibrated 2D Residuals ({tc['mahal_sigma']:.2f}$\\sigma$, p={tc['p_value_chi2_2']:.2f})")
    ax.legend(fontsize=6.8, loc="lower left", framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel B: Empirical Mahalanobis d^2 CDF vs chi^2_2
    ax = axes[1]
    d2_sorted = np.sort(ctrl["mahal_d2"].to_numpy())
    ecdf = (np.arange(1, len(d2_sorted) + 1) - 0.5) / len(d2_sorted)
    xg = np.linspace(0, 10, 200)
    ax.step(d2_sorted, ecdf, where="mid", color="#2b6cb0", lw=2.0, label=f"37 LOO controls (mean $d^2$={d2_sorted.mean():.2f})")
    ax.plot(xg, stats.chi2.cdf(xg, df=2), "k--", lw=1.5, label=r"Exact $\chi^2_2$ (median=1.39, mean=2.00)")
    ax.axvline(tc["mahal_d2"], color="#c53030", lw=1.8, ls="-.", label=f"EPIC 211904757 ($d^2$={tc['mahal_d2']:.2f}, {tc['control_percentile_d2']:.0f}th pct)")
    ax.set_xlim(0, 9.0)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel(r"Calibrated 2D Mahalanobis $d^2$")
    ax.set_ylabel("Cumulative Probability")
    ax.set_title("B. Empirical Covariance Calibration Check")
    ax.legend(fontsize=7.5, loc="lower right", framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel C: Sensitivity variants forest plot
    ax = axes[2]
    labels = [
        "Primary (EmpPSF, d3+col)", "Moffat2D (d3+col)", "EllGauss2D (d3+col)", "WinGauss (d3+col)",
        "Quadratic (d2+col)", "Quartic (d4+col)", "Amp A/B step (d3+col)", "No color (DCR bias!)",
        "Pure WLS (no Huber)", "SNR>=25 (N=43)", "Amp B only (d2+col)"
    ]
    y_pos = np.arange(len(vdf))[::-1]
    ax.axvline(0, color="0.5", lw=0.9)
    for idx, (yp, row) in enumerate(zip(y_pos, vdf.itertuples())):
        is_nocol = "nocol" in row.variant
        c_ra = "#c53030" if is_nocol else "#1a365d"
        c_dc = "#e53e3e" if is_nocol else "#2f855a"
        ax.errorbar(row.tgt_dxi_mas, yp + 0.14, xerr=row.tgt_sig_xi_mas, fmt="o", ms=4.5, color=c_ra, lw=1.3,
                    label=r"$\Delta\alpha^*$" if idx == 0 else None)
        ax.errorbar(row.tgt_deta_mas, yp - 0.14, xerr=row.tgt_sig_eta_mas, fmt="s", ms=4.2, color=c_dc, lw=1.3,
                    label=r"$\Delta\delta$" if idx == 0 else None)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_xlim(-10, 20)
    ax.set_xlabel("EPIC 211904757 Offset vs Gaia DR4 6p (mas)")
    ax.set_title("C. Pre-Registered Sensitivity Variants")
    ax.legend(fontsize=7.5, loc="lower right", framealpha=0.92)
    ax.grid(alpha=0.25, axis="x")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_cfht_loo_controls_and_target.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3(ukirt: dict, orbit: dict):
    """UKIRT ExoFOP cutout astrometric deficit + Joint Gaia+CFHT orbit power comparison."""
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.8), dpi=150)

    # Panel A: UKIRT 450x450 cutout showing only 3 non-target Gaia DR4 stars
    ax = axes[0]
    with fits.open("image211/data/exofop_ukirt/211904757I-kc20160122.fits", memmap=False) as hdul:
        img = hdul[1].data.astype(float)
    sky = float(np.median(img))
    sig = float(1.4826 * np.median(np.abs(img - sky)))
    ax.imshow(np.arcsinh((img - sky) / (3.0 * sig)), origin="lower", cmap="gray_r", vmin=-1.0, vmax=4.5)
    for st in ukirt["gaia_dr4_inventory_in_cutout"]["stars"]:
        mf = st["moffat"]
        if st["is_target"]:
            ax.scatter([mf["x"]], [mf["y"]], s=140, facecolors="none", edgecolors="gold", lw=2.0, label="EPIC 211904757 (Target)")
        else:
            col = "#c53030" if mf["dist_to_edge_pix"] < 10 else ("#2b6cb0" if st["phot_g_mean_mag"] < 19 else "#805ad5")
            tag = (f"NE star (G={st['phot_g_mean_mag']:.1f}, 5.8 pix from edge!)" if mf["dist_to_edge_pix"] < 10 else
                   f"SE star (G={st['phot_g_mean_mag']:.1f}, SNR=67)" if st["phot_g_mean_mag"] < 19 else
                   f"Faint star (G={st['phot_g_mean_mag']:.1f}, SNR=10.6, no color)")
            ax.scatter([mf["x"]], [mf["y"]], s=110, facecolors="none", edgecolors=col, lw=1.8, label=tag)
    ax.set_xlabel("UKIRT X pixel (North = -X, FOV = 90.8\")")
    ax.set_ylabel("UKIRT Y pixel (East = +Y, FOV = 90.8\")")
    ax.set_title("A. UKIRT 2016.06 Cutout: 3 Non-Target Gaia Stars (0 dof)")
    ax.legend(fontsize=7.2, loc="lower left", framealpha=0.92)

    # Panel B: Orbit exclusion power comparison (pure dynamical motion)
    ax = axes[1]
    bins = orbit["bins"]
    x = np.arange(len(bins))
    w = 0.25
    b_lbl = [b["a_bin_au"] + " au" for b in bins]
    ax.bar(x - w, [b["dyn_gaia_excl3sig_pct"] for b in bins], width=w, color="#2b6cb0", label="Gaia DR4 5yr epoch only (lum.)")
    ax.bar(x,     [b["dyn_cfht_alone_excl3sig_pct"] for b in bins], width=w, color="#dd6b20", label="CFHT 2007.86 standalone vs Gaia 6p (lum.)")
    ax.bar(x + w, [b["dyn_joint_excl3sig_pct"] for b in bins], width=w, color="#2f855a", label="Joint Gaia DR4 + CFHT (lum., pure dyn.)")
    # Overlay dark companion standalone CFHT points
    ax.plot(x, [b["dark_cfht_alone_excl3sig_pct"] for b in bins], "ko--", lw=1.3, ms=5, label="CFHT standalone (dark companion)")
    ax.set_xticks(x)
    ax.set_xticklabels(b_lbl)
    ax.set_ylim(0, 108)
    ax.set_ylabel(r"Simulated Companions Excluded at $3\sigma$ ($\Delta\chi^2 > 9$) [%]")
    ax.set_xlabel("Companion Semi-Major Axis Bin")
    ax.set_title("B. Astrophysical Power: Standalone vs Incremental Over Gaia DR4")
    ax.legend(fontsize=7.2, loc="upper right", framealpha=0.92)
    ax.grid(alpha=0.25, axis="y")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_ukirt_and_orbit_power.png", bbox_inches="tight")
    plt.close(fig)


def write_provenance(lock: dict):
    """Write complete SHA-256 provenance ledger with strictly relative paths (zero private paths)."""
    inputs = [
        "external_pixels/211904757/cfht/955441_0.083333.fits",
        "external_pixels/211904757/cfht/955441_0.083333.json",
        "external_pixels/211904757/cfht/955442_0.083333.fits",
        "external_pixels/211904757/cfht/955442_0.083333.json",
        "image211/data/exofop_ukirt/211904757I-kc20160122.fits",
        "image211/data/exofop_ukirt/download_meta.json",
        "astrom211/data/target_gaia_source.json",
        "astrom211/results/target_transits.csv",
        "astrom211/results/diagnostics_summary.json",
        "astrom211/data/mamajek_mlr.txt",
    ]
    input_ledger = {}
    for rel in inputs:
        p = Path(rel)
        if p.exists():
            input_ledger[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

    outputs = {}
    for p in sorted(ROOT.rglob("*")):
        if p.is_file() and not any(part in ("cache", "tmp") for part in p.parts) and p.name != "provenance.json":
            rel = str(p.as_posix())
            outputs[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

    nss_meta = json.loads((ROOT / "data/field_nss_flags.json").read_text())
    prov = {
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "target": {
            "epic": 211904757,
            "tic": 175264879,
            "gaia_dr4_source_id": TARGET_SID,
        },
        "protocol_lock": lock,
        "upstream_public_catalogs": {
            "gaia_dr4_source_url": nss_meta.get("gaia_source_url"),
            "gaia_dr4_source_rel": nss_meta.get("gaia_source_rel"),
            "gaia_dr4_source_bytes": nss_meta.get("gaia_source_bytes"),
            "gaia_dr4_source_md5": nss_meta.get("gaia_source_md5"),
            "gaia_dr4_nss_tables_checked": sorted(list(nss_meta.get("nss_by_table", {}).keys())),
            "n_nss_field_stars_flagged_30arcmin": len(nss_meta.get("nss_source_ids", [])),
        },
        "read_only_inputs": input_ledger,
        "local_outputs": outputs,
        "resource_governance": {
            "single_numerical_worker": True,
            "pythondontwritebytecode": True,
            "all_writes_under": "./long211",
            "private_paths_omitted": True,
        },
    }
    (ROOT / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")


def main():
    lock = verify_protocol_lock(ROOT)
    summary = json.loads((RES_DIR / "cfht_summary.json").read_text())
    ukirt = json.loads((RES_DIR / "ukirt_audit.json").read_text())
    orbit = json.loads((RES_DIR / "orbit_power_check.json").read_text())
    ctrl = pd.read_csv(RES_DIR / "cfht_controls_loo.csv")
    vdf = pd.read_csv(RES_DIR / "cfht_sensitivity_variants.csv")

    make_fig1(summary, ctrl)
    make_fig2(summary, ctrl, vdf)
    make_fig3(ukirt, orbit)
    write_provenance(lock)
    print("Generated 3 diagnostic figures and ./long211/provenance.json.")


if __name__ == "__main__":
    main()
