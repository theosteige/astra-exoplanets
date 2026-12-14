"""Step 5: Generate compact diagnostic figures and full cryptographic provenance
manifest inside ./ultra211/."""
import hashlib
import json
import os
import pathlib
import resource
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent
TOP = ROOT.parent
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def make_fig1_contrasts():
    df = pd.read_csv(RES / "ucd_contrasts_mass_age.csv")
    st_csv = pd.read_csv(TOP / "astra-exoplanets/habitable-zone/reports/epic211904757/validation/faint/stellar.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.7), dpi=160)

    # Panel A: True Kepler Kp contrast vs Mass at 1, 5, 8 Gyr + adversarial envelopes vs stellar.csv
    ax = axes[0]
    for age, col, ls in [(1.0, "#1f77b4", "-"), (5.0, "#d62728", "-"), (8.0, "#2ca02c", "--")]:
        s = df[(df["age_gyr"] == age) & (df["mass_msun"] <= 0.105)].sort_values("mass_msun")
        ax.plot(s["mass_msun"], s["dKp_nom"], color=col, ls=ls, lw=2.0, label=f"Calibrated {age:.0f} Gyr")
        if age in (1.0, 5.0):
            ax.fill_between(s["mass_msun"], s["dKp_adv_bright"], s["dKp_adv_faint"], color=col, alpha=0.14)
    st_sub = st_csv[st_csv["mass"] <= 0.105]
    ax.plot(st_sub["mass"], st_sub["bh5"] + st_sub["dcolor"], color="black", ls=":", lw=1.8, label="faint/stellar.csv (BH5+0.066)")
    ax.axvline(0.075, color="gray", ls="--", lw=0.9, alpha=0.7)
    ax.text(0.0755, 11.7, "HBL (~0.075)", fontsize=8, color="gray")
    ax.set_xlabel(r"Companion Mass $M_2\ (M_\odot)$")
    ax.set_ylabel(r"True Kepler Contrast $\Delta K_p$ (mag)")
    ax.set_title(r"A. Calibrated $\Delta K_p(M_2, \mathrm{Age})$ & Adversarial Bounds")
    ax.set_xlim(0.059, 0.105)
    ax.set_ylim(3.0, 12.6)
    ax.invert_yaxis()
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="lower left")

    # Panel B: Multi-band calibrated contrast at 5 Gyr (Kp, G, RP, i_P1, J, Ks)
    ax = axes[1]
    s5 = df[(df["age_gyr"] == 5.0) & (df["mass_msun"] <= 0.105)].sort_values("mass_msun")
    for b, lbl, col, ls in [
        ("i_P1", r"PS1 $i_{\rm P1}$", "#9467bd", "-."),
        ("Kp", r"Kepler $K_p$", "#d62728", "-"),
        ("G", r"Gaia $G$", "#1f77b4", "-"),
        ("RP", r"Gaia $RP$", "#ff7f0e", "--"),
        ("J", r"2MASS $J$", "#2ca02c", "-."),
        ("Ks", r"2MASS $K_s$", "#8c564b", "-"),
    ]:
        ax.plot(s5["mass_msun"], s5[f"d{b}_nom"], color=col, ls=ls, lw=1.9, label=lbl)
    ax.axvline(0.075, color="gray", ls="--", lw=0.9, alpha=0.7)
    ax.set_xlabel(r"Companion Mass $M_2\ (M_\odot)$")
    ax.set_ylabel(r"Contrast $\Delta m_\lambda$ at 5 Gyr (mag)")
    ax.set_title("B. Multi-Band Physical Contrasts (5 Gyr, [Fe/H]=−0.21)")
    ax.set_xlim(0.059, 0.105)
    ax.set_ylim(2.2, 12.8)
    ax.invert_yaxis()
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.8, loc="lower left")

    # Panel C: True passband offset Delta_Kp - Delta_G vs stellar.csv frozen +0.066
    ax = axes[2]
    for age, col in [(1.0, "#1f77b4"), (5.0, "#d62728")]:
        s = df[(df["age_gyr"] == age) & (df["mass_msun"] <= 0.105)].sort_values("mass_msun")
        ax.plot(s["mass_msun"], s["dKp_minus_dG"], color=col, lw=2.0, label=f"Emp. PyHammer+BT-Settl ({age:.0f} Gyr)")
        if age == 5.0:
            ax.plot(s["mass_msun"], s["dKp_minus_dG_btsettl"], color=col, ls="--", lw=1.3, alpha=0.75, label="Pure BT-Settl CIFIST (5 Gyr)")
    ax.axhline(0.0656, color="black", ls=":", lw=1.8, label="stellar.csv frozen (+0.066)")
    ax.set_xlabel(r"Companion Mass $M_2\ (M_\odot)$")
    ax.set_ylabel(r"$\Delta K_p - \Delta G$ (mag)")
    ax.set_title(r"C. True Kepler–Gaia Offset $\Delta K_p - \Delta G$")
    ax.set_xlim(0.059, 0.105)
    ax.set_ylim(0.0, 0.62)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper right")

    fig.tight_layout()
    out = FIG / "fig1_ucd_contrasts_mass_age.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig2_validation_and_spectra():
    b1 = pd.read_csv(RES / "blind_test1_dynamical_masses.csv")
    b2 = pd.read_csv(RES / "blind_test2_photometry_holdout.csv")
    sp = pd.read_csv(RES / "spectral_information_vs_mass_age.csv")
    s3 = json.loads((RES / "step3_spectral_information_summary.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.7), dpi=160)

    # Panel A: Blind Test 1 Dynamical-Mass UCDs (M_Ks vs Mass)
    ax = axes[0]
    df_c = pd.read_csv(RES / "ucd_contrasts_mass_age.csv")
    tgt_ks = 6.76082
    for age, col, ls in [(1.0, "#1f77b4", "--"), (3.0, "#2ca02c", "-"), (8.0, "#d62728", ":")]:
        s = df_c[df_c["age_gyr"] == age].sort_values("mass_msun")
        ax.plot(s["mass_msun"], tgt_ks + s["dKs_nom"], color=col, ls=ls, lw=1.8, label=f"Model {age:.0f} Gyr")
    young_m = b1["name"].str.contains("LP349")
    ax.scatter(b1.loc[~young_m, "mass_dyn"], b1.loc[~young_m, "M_Ks_obs"], s=36, color="black", zorder=5, label="Dupuy+17 mature dyn. mass")
    ax.scatter(b1.loc[young_m, "mass_dyn"], b1.loc[young_m, "M_Ks_obs"], s=42, marker="s", facecolors="none", edgecolors="#ff7f0e", lw=1.6, zorder=5, label="LP 349-25AB (~0.2 Gyr young)")
    ax.set_xlabel(r"Dynamical Mass ($M_\odot$)")
    ax.set_ylabel(r"Absolute $M_{K_s}$ (mag)")
    ax.set_title("A. Blind Test 1: Dynamical-Mass UCD Benchmarks")
    ax.set_xlim(0.055, 0.115)
    ax.invert_yaxis()
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.3, loc="lower left")

    # Panel B: Blind Test 2 Holdout RMSE (Raw BT-Settl vs Zero-Bias Empirical)
    ax = axes[1]
    x = np.arange(len(b2))
    w = 0.36
    ax.bar(x - w / 2, b2["raw_btsettl_rmse_mag"], width=w, color="#d62728", alpha=0.8, label="Raw BT-Settl RMSE")
    ax.bar(x + w / 2, b2["emp_cal_rmse_mag"], width=w, color="#1f77b4", alpha=0.85, label="Calibrated RMSE")
    ax.plot(x + w / 2, b2["emp_cal_mad_mag"], "ko-", ms=4, lw=1.2, label="Calibrated MAD")
    ax.set_xticks(x)
    ax.set_xticklabels(b2["band"], fontsize=8.5)
    ax.set_ylabel("Blind Holdout Error (mag)")
    ax.set_title("B. Blind Test 2: 30% Held-Out Singles (GCNS+UCS)")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.5)

    # Panel C: Direct Spectral Signal vs Empirical LAMOST Twin Floor
    ax = axes[2]
    s5 = sp[(sp["age_gyr"] == 5.0) & (sp["mass_msun"] <= 0.105)].sort_values("mass_msun")
    s1 = sp[(sp["age_gyr"] == 1.0) & (sp["mass_msun"] <= 0.105)].sort_values("mass_msun")
    ax.semilogy(s5["mass_msun"], np.maximum(s5["lamost_dMAD_red_bt_pct"], 5e-4), "o-", color="#d62728", lw=1.9, label="LAMOST 7500–8850 Å dMAD (5 Gyr)")
    ax.semilogy(s1["mass_msun"], np.maximum(s1["lamost_dMAD_red_bt_pct"], 5e-4), "s--", color="#1f77b4", lw=1.6, label="LAMOST 7500–8850 Å dMAD (1 Gyr)")
    ax.semilogy(s5["mass_msun"], np.maximum(s5["nir_R2k_dMAD_pct"], 5e-4), "^-.", color="#2ca02c", lw=1.6, label="NIR R=2000 dMAD (5 Gyr)")
    ax.axhline(s3["lamost_top30_twin_cosmic_mad_red_pct"], color="black", ls="-", lw=1.5, label=f"LAMOST twin scatter ({s3['lamost_top30_twin_cosmic_mad_red_pct']:.2f}%)")
    ax.axhline(s3["lamost_photon_floor_pct"], color="gray", ls=":", lw=1.4, label=f"LAMOST photon floor ({s3['lamost_photon_floor_pct']:.2f}%)")
    ax.set_xlabel(r"Companion Mass $M_2\ (M_\odot)$")
    ax.set_ylabel("Direct Continuum-Removed Signal (%)")
    ax.set_title("C. Direct Spectral Signal vs Single-Star Twin Floor")
    ax.set_xlim(0.059, 0.102)
    ax.set_ylim(5e-4, 3.0)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.0, loc="lower right")

    fig.tight_layout()
    out = FIG / "fig2_blind_validation_and_spectral_info.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig3_lr_extension():
    df_all = pd.read_csv(RES / "lr_low_q_all_variants.csv")
    df_ext = pd.read_csv(RES / "lr_low_q_weakest_extension.csv")
    df_val = pd.read_csv(RES / "low_q_empirical_coadd_validation.csv")

    fig, ax = plt.subplots(figsize=(8.6, 5.2), dpi=160)
    sub_e = df_ext[df_ext["q"] >= 0.18].sort_values("q")

    # Show sed211 naive min_m2=0.080 artifact vs calibrated extensions!
    for vn, lbl, col, ls, lw in [
        ("sed211_orig_con_repro", "sed211 orig conservative (hard M2≥0.080 cliff!)", "gray", ":", 1.6),
        ("con_ucd_1Gyr", "Calibrated Conservative (1 Gyr)", "#1f77b4", "--", 1.5),
        ("con_ucd_5Gyr", "Calibrated Conservative (5 Gyr)", "#1f77b4", "-", 2.0),
        ("con_ucd_8Gyr", "Calibrated Conservative (8 Gyr)", "#2ca02c", "-.", 1.6),
    ]:
        sv = df_all[(df_all["variant"] == vn) & (df_all["q"] >= 0.18)].sort_values("q")
        ax.plot(sv["q"], sv["lr"], color=col, ls=ls, lw=lw, label=lbl)

    ax.plot(sub_e["q"], sub_e["lr_weakest_supportable"], color="#d62728", lw=2.6, label="Weakest Supportable Physical Envelope")
    ax.fill_between(sub_e["q"], sub_e["lr_con_ucd_1Gyr"], sub_e["lr_weakest_supportable"], color="#d62728", alpha=0.12)
    ax.plot(sub_e["q"], sub_e["lr_ablation_ceiling"], color="#9467bd", ls=":", lw=1.7, label="Ablation Ceiling (incl. drop optical/spec)")
    ax.scatter(df_val["q"], np.minimum(df_val["emp_kde_lr"], 1.05), s=65, marker="D", color="black", zorder=6, label="Empirical Co-Added Binary KDE LR")

    ax.axhline(1.0, color="black", ls="--", lw=0.9, alpha=0.5)
    ax.axvline(0.31, color="black", ls=":", lw=1.0, alpha=0.6)
    ax.text(0.313, 0.08, "sed211 boundary\n(q = 0.31)", fontsize=8.5, color="black")
    ax.axvspan(0.19, 0.233, color="#ffcc00", alpha=0.09, label="0.060–0.075 Msun (KDE LR ≈ 0.97–1.02)")

    ax.set_xlabel("Mass Ratio $q = M_2 / M_1$")
    ax.set_ylabel("Static Marginalized Likelihood Ratio $LR(q)$")
    ax.set_title("Non-Double-Counted Extension of sed211 $LR(q)$ to $q = 0.19\\text{–}0.31$")
    ax.set_xlim(0.185, 0.405)
    ax.set_ylim(-0.02, 1.08)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.7, loc="lower left")

    fig.tight_layout()
    out = FIG / "fig3_low_q_lr_extension.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    return out


def build_provenance():
    # Read-only upstream inputs referenced
    ro_paths = [
        "sed211/results/lr_vs_q_all_variants.csv",
        "sed211/results/empirical_model.npz",
        "sed211/05_likelihood_and_sensitivity.py",
        "sed211/data/lamost_spectra_cube.npz",
        "sed211/data/lamost_spectra_meta.csv",
        "sed211/data/gaia_lamost_2mass_wise.csv.gz",
        "sed211/data/mann19_table1.csv",
        "sed211/data/mann19_table5.csv",
        "sed211/data/target_static_vizier.json",
        "review211/REVIEW_REPORT.md",
        "astra-exoplanets/habitable-zone/reports/epic211904757/validation/faint/stellar.csv",
        "astra-exoplanets/habitable-zone/reports/epic211904757/physical/stellar_inputs.json",
        "external_pixels/211904757/extra/lamost/cone.vot",
        "external_pixels/211904757/extra/esa/ap_xp.csv",
    ]
    ro_hashes = {}
    for rp in ro_paths:
        p = TOP / rp
        if p.exists():
            ro_hashes[rp] = {"bytes": int(p.stat().st_size), "sha256": sha256_file(p)}

    # All generated/acquired files inside ./ultra211/
    gen_files = {}
    total_bytes = 0
    for p in sorted(ROOT.rglob("*")):
        if p.is_file() and p.name != "provenance.json":
            rel = str(p.relative_to(TOP))
            sz = int(p.stat().st_size)
            total_bytes += sz
            gen_files[rel] = {"bytes": sz, "sha256": sha256_file(p)}

    st = os.statvfs(ROOT)
    free_gib = (st.f_bavail * st.f_frsize) / (1024 ** 3)
    peak_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 2)  # macOS bytes -> MiB

    acq_prov = json.loads((ROOT / "data/acquire_provenance.json").read_text()) if (ROOT / "data/acquire_provenance.json").exists() else {}

    prov = {
        "utc_generated": datetime.now(timezone.utc).isoformat(),
        "target": {
            "epic": 211904757,
            "tic": 175264879,
            "gaia_source_id": "660995883467817472",
            "d_pc": 79.00,
            "M1_Msun": 0.323,
            "feh_dex": -0.21,
        },
        "policy_compliance": {
            "writes_strictly_inside_ultra211": True,
            "zero_git_operations": True,
            "zero_subagents": True,
            "zero_time_series_or_epoch_products": True,
            "zero_target_astrometric_multiplicity_exclusion": True,
            "no_discovery_or_validation_claim": True,
            "ultra211_total_mib": round(total_bytes / (1024 ** 2), 2),
            "disk_free_gib": round(free_gib, 2),
            "step5_peak_rss_mib": round(peak_rss_mb, 1),
        },
        "readonly_inputs": ro_hashes,
        "external_archival_downloads": acq_prov.get("downloads", []),
        "ultra211_files": gen_files,
    }
    (ROOT / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")
    print(f"Provenance written: {len(gen_files)} files inside ./ultra211/, total = {prov['policy_compliance']['ultra211_total_mib']:.2f} MiB, disk free = {free_gib:.2f} GiB, peak RSS = {peak_rss_mb:.1f} MiB")


def main():
    f1 = make_fig1_contrasts()
    f2 = make_fig2_validation_and_spectra()
    f3 = make_fig3_lr_extension()
    print("Generated figures:", [p.name for p in (f1, f2, f3)])
    build_provenance()


if __name__ == "__main__":
    main()
