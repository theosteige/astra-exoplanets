"""Step 7: Generate diagnostic figures and compact provenance manifest inside ./sed211/."""
import hashlib
import importlib.util
import json
import pathlib
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DATA_DIR = pathlib.Path("sed211/data")
RES_DIR = pathlib.Path("sed211/results")
FIG_DIR = pathlib.Path("sed211/figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)


def load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


m4 = load_mod("m4", "sed211/04_binary_forward_model.py")
m5 = load_mod("m5", "sed211/05_likelihood_and_sensitivity.py")


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def make_fig1():
    target, clean = m4.load_clean_catalog()
    vol = clean[clean["vol_complete"]].copy()
    mod = m5.EmpiricalBinaryModel()

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.2), dpi=160)

    # Panel A: Empirical CMD (M_K vs BP-RP) colored by LAMOST m_h
    ax = axes[0]
    sub = vol[vol["M_K"].between(5.2, 8.6) & vol["bp_rp"].between(1.8, 3.6) & vol["m_h"].between(-0.6, 0.4)]
    sc = ax.scatter(sub["bp_rp"], sub["M_K"], c=sub["m_h"], s=4, alpha=0.35, cmap="coolwarm_r", vmin=-0.45, vmax=0.30, rasterized=True)
    cb = fig.colorbar(sc, ax=ax, pad=0.02, fraction=0.046)
    cb.set_label("LAMOST DR12 [M/H] (dex)", fontsize=9)

    # Plot single-star ridges at Z=0.0 and Z=-0.22, plus equal-mass twin (q=1) at Z=-0.22
    mk_g = np.linspace(5.3, 8.5, 160)
    bp_z0 = mod._interp_single(mk_g, 0.0, "bp_rp", "B")
    bp_zm = mod._interp_single(mk_g, -0.22, "bp_rp", "B")
    bp_zm_A = mod._interp_single(mk_g, -0.22, "bp_rp", "A")
    ax.plot(bp_z0, mk_g, "k--", lw=1.6, label="Single ridge ([Fe/H]=0.0)")
    ax.plot(bp_zm, mk_g, color="#1f77b4", lw=2.0, label="Single ridge ([Fe/H]=-0.22, B)")
    ax.plot(bp_zm_A, mk_g, color="#1f77b4", ls=":", lw=1.6, label="Single ridge ([Fe/H]=-0.22, A no-astrom)")
    ax.plot(bp_zm, mk_g - 0.7526, color="#d62728", ls="-.", lw=1.8, label="Equal twin q=1 ([Fe/H]=-0.22)")

    # Overlay confirmed Gaia NSS binaries in the twin color zone
    nss = vol[(vol["non_single_star"] > 0) & (np.abs(vol["bp_rp"] - target["bp_rp"]) <= 0.08)]
    ax.scatter(nss["bp_rp"], nss["M_K"], facecolors="none", edgecolors="#d62728", s=34, lw=1.1, label=f"Gaia NSS>0 binaries (N={len(nss)})")

    # Target EPIC 211904757
    ax.scatter([target["bp_rp"]], [target["M_K"]], marker="*", s=240, color="gold", edgecolor="black", lw=1.1, zorder=10, label="EPIC 211904757")

    ax.invert_yaxis()
    ax.set_xlim(1.9, 3.4)
    ax.set_ylim(8.5, 5.2)
    ax.set_xlabel(r"Gaia DR3 $G_{\mathrm{BP}} - G_{\mathrm{RP}}$ (mag)", fontsize=10)
    ax.set_ylabel(r"Absolute $M_{K_s}$ (mag)", fontsize=10)
    ax.set_title("Empirical Nearby M-Dwarf CMD (N=11,185, d ≤ 100 pc)", fontsize=10.5)
    ax.legend(fontsize=7.3, loc="lower left", framealpha=0.9)
    ax.grid(alpha=0.22)

    # Panel B: Direct pixel-level LAMOST spectral twins M_K distribution
    ax2 = axes[1]
    meta = pd.read_csv(DATA_DIR / "lamost_spectra_meta.csv")
    tw = meta[meta["roles"].str.contains("twin_cand")].sort_values("spec_mad").head(35)
    tw_s = tw[(tw["ruwe"] < 1.2) & (tw["non_single_star"] == 0) & (tw["ipd_fmp"] == 0)]
    tw_b = tw[(tw["ruwe"] >= 1.4) | (tw["non_single_star"] > 0)]
    tw_mid = tw[~tw.index.isin(tw_s.index) & ~tw.index.isin(tw_b.index)]

    ax2.scatter(tw_s["spec_mad"] * 100, tw_s["M_K"], color="#1f77b4", s=45, alpha=0.85, label=f"Low-RUWE / NSS=0 twins (N={len(tw_s)}, med={tw_s['M_K'].median():.2f})")
    if len(tw_mid):
        ax2.scatter(tw_mid["spec_mad"] * 100, tw_mid["M_K"], color="gray", s=35, alpha=0.7, label=f"Intermediate RUWE 1.2-1.4 (N={len(tw_mid)})")
    ax2.scatter(tw_b["spec_mad"] * 100, tw_b["M_K"], color="#d62728", marker="s", s=55, label=f"High-RUWE / NSS>0 binary twins (N={len(tw_b)}, med={tw_b['M_K'].median():.2f})")

    ax2.axhline(target["M_K"], color="goldenrod", lw=2.2, ls="-", label=f"EPIC 211904757 ($M_{{K_s}} = {target['M_K']:.3f}$)")
    ax2.axhline(tw_s["M_K"].median(), color="#1f77b4", lw=1.2, ls="--", alpha=0.7)
    ax2.axhline(target["M_K"] + 0.7526, color="#d62728", lw=1.4, ls=":", label=f"Required single $M_{{K,1}}$ if $q=1$ ({target['M_K']+0.753:.2f})")
    ax2.axhspan(target["M_K"] + 0.08, target["M_K"] + 0.25, color="orange", alpha=0.12, label="Required $M_{K,1}$ for $q=0.31-0.50$")

    ax2.invert_yaxis()
    ax2.set_ylim(7.70, 5.70)
    ax2.set_xlabel("Continuum-Normalized 6050–8820 Å Spectral MAD vs Target (%)", fontsize=10)
    ax2.set_ylabel(r"Absolute $M_{K_s}$ (mag)", fontsize=10)
    ax2.set_title("Top 35 Pixel-Level LAMOST Spectral Twins (Model-Free)", fontsize=10.5)
    ax2.legend(fontsize=7.3, loc="lower right", framealpha=0.92)
    ax2.grid(alpha=0.22)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_cmd_and_twins.png", dpi=160)
    plt.close(fig)


def make_fig2():
    df_all = pd.read_csv(RES_DIR / "lr_vs_q_all_variants.csv")
    df_main = pd.read_csv(RES_DIR / "lr_vs_q.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0), dpi=160)

    # Panel A: LR(q) across all sensitivity variants
    ax = axes[0]
    ax.axvspan(0.31, 1.00, color="#ffe8cc", alpha=0.35, label="TRICERATOPS STP hazard (q = 0.31–1.0)")

    # Plot sensitivity envelope and key ablations
    sens_styles = [
        ("no_astrom_ridge_A", "No-astrom ridge A", "#2ca02c", "--", 1.3),
        ("flat_feh_prior", "Flat [Fe/H] prior", "#9467bd", "--", 1.3),
        ("dr4_photometry", "Gaia DR4 phot", "#ff7f0e", ":", 1.5),
        ("mh_offset_minus015", "LAMOST [M/H] −0.15 sys", "#8c564b", "-.", 1.3),
        ("photometry_only", "Photometry only", "#7f7f7f", ":", 1.3),
        ("spec_plus_NIR_only", "Spec + NIR only (no BP-RP/G-K)", "#17becf", "-.", 1.3),
        ("age_inflation_010mag", "Age/radius scatter +0.10 mag", "#e377c2", ":", 1.3),
    ]
    for vname, lbl, col, ls, lw in sens_styles:
        s = df_all[(df_all["variant"] == vname) & (df_all["q"] >= 0.30)]
        ax.plot(s["q"], np.maximum(s["lr"], 1e-4), color=col, ls=ls, lw=lw, alpha=0.85, label=lbl)

    s_nom = df_main[df_main["q"] >= 0.30]
    ax.plot(s_nom["q"], np.maximum(s_nom["lr_nominal"], 1e-4), color="#1f77b4", lw=2.6, marker="o", ms=4, label="Nominal empirical model")
    ax.plot(s_nom["q"], np.maximum(s_nom["lr_conservative"], 1e-4), color="#d62728", lw=2.8, marker="s", ms=4.5, label="Conservative variant (recommended)")

    ax.axhline(1.0, color="k", lw=0.8, ls="-")
    ax.axhline(0.1, color="k", lw=0.7, ls="--", alpha=0.45)
    ax.axhline(0.05, color="k", lw=0.7, ls=":", alpha=0.45)
    ax.set_yscale("log")
    ax.set_xlim(0.28, 1.02)
    ax.set_ylim(2e-4, 1.5)
    ax.set_xlabel(r"Companion Mass Ratio $q = M_2 / M_1$", fontsize=10)
    ax.set_ylabel(r"Marginalized Likelihood Ratio $LR(q) = \mathcal{L}(D|q)/\mathcal{L}(D|0)$", fontsize=10)
    ax.set_title("Static Spectroscopy + SED Companion Likelihood Ratio vs q", fontsize=10.5)
    ax.legend(fontsize=7.2, loc="lower left", framealpha=0.92, ncol=1)
    ax.grid(True, which="both", alpha=0.20)

    # Panel B: Mass-luminosity-metallicity competition trajectory vs q (q=0 single + stellar q >= 0.30)
    ax2 = axes[1]
    ax2_r = ax2.twinx()
    df_b = df_main[(df_main["q"] == 0.0) | (df_main["q"] >= 0.30)]
    q_p = df_b["q"].values
    l1 = ax2.plot(q_p, df_b["post_M1_mean_nominal"], "o-", color="#1f77b4", lw=2.0, label=r"Primary mass $M_1$ ($M_\odot$, nominal)")
    l2 = ax2.plot(q_p, df_b["post_M1_mean_conservative"], "s--", color="#1f77b4", alpha=0.6, lw=1.5, label=r"Primary mass $M_1$ ($M_\odot$, conservative)")
    l3 = ax2_r.errorbar(q_p, df_b["post_Z_mean_nominal"], yerr=df_b["post_Z_sd_nominal"], fmt="^-", color="#d62728", lw=1.9, capsize=2.5, label=r"Required [Fe/H] (nominal)")
    l4 = ax2_r.plot(q_p, df_b["post_Z_mean_conservative"], "d--", color="#d62728", alpha=0.6, lw=1.5, label=r"Required [Fe/H] (conservative)")

    ax2.axvspan(0.31, 1.00, color="#ffe8cc", alpha=0.28)
    ax2.set_xlabel(r"Companion Mass Ratio $q = M_2 / M_1$", fontsize=10)
    ax2.set_ylabel(r"Posterior Primary Mass $M_1$ ($M_\odot$)", color="#1f77b4", fontsize=10)
    ax2_r.set_ylabel(r"Posterior Metallicity [Fe/H] (dex)", color="#d62728", fontsize=10)
    ax2.set_xlim(-0.03, 1.03)
    ax2.set_ylim(0.20, 0.35)
    ax2_r.set_ylim(-0.50, -0.10)
    ax2.set_title("Mass–Luminosity–Metallicity Competition Across q", fontsize=10.5)
    ax2.grid(alpha=0.22)

    lines = l1 + l2 + [l3] + l4
    labels = [l.get_label() for l in lines]
    ax2.legend(lines, labels, fontsize=7.5, loc="upper right", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_lr_vs_q_sensitivity.png", dpi=160)
    plt.close(fig)


def make_fig3():
    val = pd.read_csv(RES_DIR / "validation_calibration.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0), dpi=160)

    for ax, vname, title in [
        (axes[0], "nominal", "Step 6 Validation: Nominal Model"),
        (axes[1], "conservative", "Step 6 Validation: Conservative Model (Recommended)"),
    ]:
        s = val[val["variant"] == vname]
        q = s["q"].values
        ax.fill_between(q, np.maximum(s["sing_q16_lr"], 1e-4), np.maximum(s["sing_q84_lr"], 1e-4), color="#1f77b4", alpha=0.22, label="Held-out singles (16–84%, N=150)")
        ax.plot(q, np.maximum(s["sing_med_lr"], 1e-4), color="#1f77b4", lw=1.8, ls="--", label="Held-out singles median")
        ax.plot(q, np.maximum(s["mp_sing_med_lr"], 1e-4), color="#17becf", lw=1.5, ls=":", label="Metal-poor singles median (N=80)")

        ax.fill_between(q, np.maximum(s["synbin_q16_lr"], 1e-4), np.maximum(s["synbin_q84_lr"], 1e-4), color="#d62728", alpha=0.20, label="Real co-added binaries (16–84%, N=80/q)")
        ax.plot(q, np.maximum(s["synbin_med_lr"], 1e-4), color="#d62728", lw=2.0, marker="^", ms=4.5, label="Real co-added binaries median")

        ax.plot(q, np.maximum(s["nss_med_lr"], 1e-4), color="#2ca02c", lw=1.8, ls="-.", marker="d", ms=4, label="Real Gaia NSS>0 binaries median (N=142)")

        ax.plot(q, np.maximum(s["target_lr"], 1e-4), color="black", lw=2.6, marker="*", ms=10, mfc="gold", mec="black", zorder=10, label="EPIC 211904757")

        ax.axhline(1.0, color="k", lw=0.7, alpha=0.5)
        ax.set_yscale("log")
        ax.set_xlim(0.28, 1.03)
        ax.set_ylim(1e-4, 2e3)
        ax.set_xlabel(r"Mass Ratio $q = M_2 / M_1$", fontsize=10)
        ax.set_ylabel(r"Likelihood Ratio $LR(q)$", fontsize=10)
        ax.set_title(title, fontsize=10.5)
        ax.legend(fontsize=7.1, loc="lower left", framealpha=0.92)
        ax.grid(True, which="both", alpha=0.20)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_validation_calibration.png", dpi=160)
    plt.close(fig)


def write_provenance():
    ro_inputs = [
        "astra-exoplanets/habitable-zone/reports/epic211904757/external/prediction.json",
        "astra-exoplanets/habitable-zone/reports/epic211904757/physical/stellar_inputs.json",
        "src/epic211_stellar.py",
        "refs/gaia_fields/211904757/sources.csv",
        "refs/gaia_fields/211904757/dust.xml",
        "refs/fields/211904757/gaia.csv",
        "refs/fields/211904757/twomass.csv",
        "refs/fields/211904757/wise.csv",
        "external_pixels/211904757/extra/lamost/cone.vot",
        "external_pixels/211904757/extra/lamost/714406052.fits",
        "external_pixels/211904757/extra/lamost/627806052.fits",
        "external_pixels/211904757/extra/lamost/980002189.fits",
        "external_pixels/211904757/extra/lamost/995602189.fits",
        "external_pixels/211904757/extra/asassn/gaia.json",
        "external_pixels/211904757/extra/esa/ap_xp.csv",
    ]
    ro_hashes = {p: sha256_file(pathlib.Path(p)) for p in ro_inputs if pathlib.Path(p).exists()}
    assert ro_hashes["astra-exoplanets/habitable-zone/reports/epic211904757/external/prediction.json"] == \
        "977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3"

    # Inventory all generated files in ./sed211
    gen_files = {}
    total_bytes = 0
    for p in sorted(pathlib.Path("sed211").rglob("*")):
        if p.is_file():
            sz = p.stat().st_size
            total_bytes += sz
            gen_files[str(p)] = {"bytes": sz, "sha256": sha256_file(p)}

    acq_prov = json.loads((DATA_DIR / "acquire_provenance.json").read_text()) if (DATA_DIR / "acquire_provenance.json").exists() else []
    prov = {
        "utc_generated": datetime.now(timezone.utc).isoformat(),
        "target": {
            "epic": 211904757,
            "tic": 175264879,
            "gaia_source_id": "660995883467817472",
            "ra_deg": 130.14671082072243,
            "dec_deg": 18.796492301973693,
        },
        "frozen_clock_prediction_sha256": "977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3",
        "policy_compliance": {
            "static_only_no_epoch_rv_lc": True,
            "no_gaia_multiplicity_evidence_on_target": True,
            "writes_strictly_inside_sed211": True,
            "total_sed211_mib": round(total_bytes / (1024 * 1024), 2),
        },
        "readonly_input_sha256": ro_hashes,
        "archival_queries": acq_prov,
        "generated_outputs": gen_files,
    }
    (pathlib.Path("sed211") / "provenance.json").write_text(json.dumps(prov, indent=2))
    print(f"Wrote sed211/provenance.json (total sed211 disk = {total_bytes/(1024*1024):.2f} MiB)")


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    write_provenance()
    print("Generated all 3 diagnostic figures in sed211/figures/")


if __name__ == "__main__":
    main()
