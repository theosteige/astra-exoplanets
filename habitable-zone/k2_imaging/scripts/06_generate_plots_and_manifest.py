#!/usr/bin/env python3
"""
Step 6: Consolidate conservative split-PSF-hardened contrast envelope, generate
4 publication-grade diagnostic plots, and compute full SHA-256 manifest.
"""
import hashlib
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from astropy.io import fits
from astropy.wcs import WCS

BASE_DIR = Path(__file__).resolve().parent.parent
CUT_DIR = BASE_DIR / "raw_data" / "cutouts"
CAT_DIR = BASE_DIR / "raw_data" / "catalogs"
RES_DIR = BASE_DIR / "results"
PLOT_DIR = BASE_DIR / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

RA = 199.67311737220714
DEC = -10.367396820388777
COSD = math.cos(math.radians(DEC))

plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "legend.fontsize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "figure.dpi": 160,
})


def harden_contrast_table():
    """Apply conservative split-PSF stress-test cap to sub-FWHM rows and save final hardened table."""
    df = pd.read_csv(RES_DIR / "contrast_curves_full.csv")
    stress = json.loads((RES_DIR / "subfwhm_split_psf_stress.json").read_text())
    summary = json.loads((RES_DIR / "contrast_curves_summary.json").read_text())
    shifts_map = summary["color_shift_table_vs_M45V"]

    stress_map = {(r["dataset"], round(r["sep_arcsec"], 2)): r for r in stress}
    for idx, row in df.iterrows():
        key = (row["dataset"], round(float(row["sep_arcsec"]), 2))
        if row["regime"] == "sub_fwhm_2psf" and key in stress_map:
            sr = stress_map[key]
            # Take the more conservative (smaller) of full-PSF and split-PSF limits
            if sr["split_psf_dmag_50"] is None:
                df.at[idx, "dmag_50"] = np.nan
            elif pd.notna(row["dmag_50"]):
                df.at[idx, "dmag_50"] = round(min(float(row["dmag_50"]), float(sr["split_psf_dmag_50"])), 3)
            if sr["split_psf_dmag_90"] is None:
                df.at[idx, "dmag_90"] = np.nan
            elif pd.notna(row["dmag_90"]):
                df.at[idx, "dmag_90"] = round(min(float(row["dmag_90"]), float(sr["split_psf_dmag_90"])), 3)
            # Recompute Kp-equivalent columns
            b = row["band"]
            for ctype in ("G2V_blue_bg", "K2V_bg", "M4.5V_same", "M6V_red_bound"):
                sh = shifts_map[b][ctype]
                v50 = df.at[idx, "dmag_50"]
                v90 = df.at[idx, "dmag_90"]
                df.at[idx, f"dKp_50_{ctype}"] = round(v50 - sh, 3) if pd.notna(v50) else np.nan
                df.at[idx, f"dKp_90_{ctype}"] = round(v90 - sh, 3) if pd.notna(v90) else np.nan

    # Also drop negative dKp values (unphysical contrast < 0)
    for ctype in ("G2V_blue_bg", "K2V_bg", "M4.5V_same", "M6V_red_bound"):
        for pref in ("dKp_50_", "dKp_90_"):
            col = pref + ctype
            df.loc[df[col] < 0.0, col] = np.nan

    df.to_csv(RES_DIR / "contrast_curves_hardened.csv", index=False)

    # Rebuild conservative Kp-equivalent best envelope (excluding decals_i < 1.8")
    seps = sorted(df["sep_arcsec"].unique())
    env = []
    for r in seps:
        sub = df[df["sep_arcsec"] == r].copy()
        if r < 1.8:
            sub = sub[sub["dataset"] != "decals_i"]
        rec = {"sep_arcsec": float(r)}
        for ctype in ("G2V_blue_bg", "K2V_bg", "M4.5V_same", "M6V_red_bound"):
            for pct in ("50", "90"):
                col = f"dKp_{pct}_{ctype}"
                val = sub[sub[col].notna()]
                if len(val) > 0:
                    best = val.loc[val[col].idxmax()]
                    rec[f"best{pct}_{ctype}"] = float(best[col])
                    rec[f"best{pct}_{ctype}_src"] = str(best["dataset"])
                    rec[f"best{pct}_{ctype}_regime"] = str(best["regime"])
                else:
                    rec[f"best{pct}_{ctype}"] = None
                    rec[f"best{pct}_{ctype}_src"] = "UNRESOLVED"
                    rec[f"best{pct}_{ctype}_regime"] = "unresolved"
        env.append(rec)
    (RES_DIR / "contrast_envelope_hardened.json").write_text(json.dumps(env, indent=2))
    return df, env


def plot_stamps_and_residuals():
    npz = np.load(RES_DIR / "empirical_psf_products.npz")
    psf_s = {e["key"]: e for e in json.loads((RES_DIR / "empirical_psf_summary.json").read_text())}
    keys = ["vst_atlas_z", "vst_atlas_i", "vst_atlas_r", "vhs_h", "vhs_tile_ks", "decals_g"]
    titles = [
        "VST-ATLAS z\n(0.63\" FWHM)",
        "VST-ATLAS i\n(0.69\" FWHM)",
        "VST-ATLAS r\n(0.81\" FWHM)",
        "VISTA/VHS H\n(0.83\" FWHM)",
        "VISTA/VHS Ks\n(0.94\" FWHM)",
        "DECaLS DR10 g\n(1.26\" FWHM)",
    ]

    fig, axes = plt.subplots(2, 6, figsize=(15.5, 5.4))
    k2_pts = [
        ("Comb", 0.277, 0.742, "cyan", "o"),
        ("C6", 0.412, 1.941, "lime", "^"),
        ("C17", 0.704, -0.088, "yellow", "s"),
    ]
    for col, (k, tit) in enumerate(zip(keys, titles)):
        st = npz[f"{k}__t_stamp"]
        res = npz[f"{k}__t_resid"]
        de = npz[f"{k}__de_arc"]
        dn = npz[f"{k}__dn_arc"]
        sky_rms = psf_s[k]["sky_rms"]
        # Orient nicely using pcolormesh in (dE, dN) with East to the LEFT (standard astronomical N up, E left!)
        ax0, ax1 = axes[0, col], axes[1, col]
        st_sub = st - np.median(st)
        vmin0 = -2.0 * sky_rms
        vmax0 = max(np.percentile(st_sub, 99.7), 10 * sky_rms)
        norm_st = np.arcsinh(st_sub / max(5.0 * sky_rms, 1e-6))
        ax0.pcolormesh(de, dn, norm_st, shading="auto", cmap="inferno")
        ax0.set_title(tit, fontsize=9)
        ax0.set_xlim(3.2, -3.2)  # East left
        ax0.set_ylim(-3.2, 3.2)  # North up
        ax0.set_aspect("equal")
        for r_c in (1.0, 2.0, 3.0):
            ax0.add_patch(Circle((0, 0), r_c, fill=False, ls="--", lw=0.6, ec="white", alpha=0.55))

        # Residual in units of sky_rms (clipped [-8, +8] sigma)
        res_sig = res / max(sky_rms, 1e-9)
        im1 = ax1.pcolormesh(de, dn, res_sig, shading="auto", cmap="RdBu_r", vmin=-6, vmax=6)
        ax1.set_xlim(3.2, -3.2)
        ax1.set_ylim(-3.2, 3.2)
        ax1.set_aspect("equal")
        for r_c in (1.0, 2.0, 3.0):
            ax1.add_patch(Circle((0, 0), r_c, fill=False, ls="--", lw=0.6, ec="black", alpha=0.5))
        for lbl, e0, n0, clr, mk in k2_pts:
            ax1.plot(e0, n0, marker=mk, ms=4.5, mfc="none", mec="black", mew=1.3)
            ax1.plot(e0, n0, marker=mk, ms=3.5, mfc=clr, mec="black", mew=0.6, label=lbl if col == 0 else None)
        ax1.set_xlabel(r"$\Delta\mathrm{E}$ (arcsec)")
        if col == 0:
            ax0.set_ylabel("Raw cutout\n" + r"$\Delta\mathrm{N}$ (arcsec)")
            ax1.set_ylabel("ePSF residual\n" + r"$\Delta\mathrm{N}$ (arcsec)")
            ax1.legend(loc="lower right", frameon=True, framealpha=0.8, fontsize=7, title="K2 PRF")
        else:
            ax0.set_yticklabels([])
            ax1.set_yticklabels([])
        ax0.set_xticklabels([])

    fig.suptitle("EPIC 212609826: Highest-Resolution Static Archive Cutouts & Empirical PSF-Subtracted Residuals (N up, E left; circles 1\", 2\", 3\")", fontsize=11, y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out = PLOT_DIR / "01_multiband_stamps_and_residuals.png"
    fig.savefig(out, dpi=170)
    plt.close(fig)
    print(f"Saved {out.relative_to(BASE_DIR)}")


def plot_contrast_curves(df, env):
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(13.5, 5.4), sharey=True)

    # Left panel: Native-band 50% (solid) and 90% (dashed) empirical contrast curves
    sel = [
        ("vst_atlas_z", "VST-ATLAS z (0.63\")", "#d62728"),
        ("vst_atlas_i", "VST-ATLAS i (0.69\")", "#ff7f0e"),
        ("vst_atlas_r", "VST-ATLAS r (0.81\")", "#2ca02c"),
        ("vhs_h",       "VISTA/VHS H (0.83\")", "#8c564b"),
        ("vhs_tile_ks", "VISTA/VHS Ks (0.94\")", "#e377c2"),
        ("ps1_z",       "PS1 stack z (0.93\")", "#9467bd"),
        ("decals_g",    "DECaLS DR10 g (1.26\")", "#1f77b4"),
        ("decals_r",    "DECaLS DR10 r (1.12\")", "#17becf"),
    ]
    for k, lbl, clr in sel:
        sub = df[(df["dataset"] == k) & (df["sep_arcsec"] <= 4.0)].sort_values("sep_arcsec")
        m50 = sub["dmag_50"].notna()
        m90 = sub["dmag_90"].notna()
        axL.plot(sub.loc[m50, "sep_arcsec"], sub.loc[m50, "dmag_50"], "-o", ms=3.5, lw=1.7, color=clr, label=lbl)
        axL.plot(sub.loc[m90, "sep_arcsec"], sub.loc[m90, "dmag_90"], "--", lw=0.9, color=clr, alpha=0.65)
    axL.axvspan(0.0, 0.20, color="gray", alpha=0.20, label="Unresolved (<0.20\")")
    axL.axvspan(0.20, 0.63, color="gold", alpha=0.10, label="Sub-FWHM 2-PSF regime")
    axL.axhline(5.585, color="black", ls=":", lw=1.3, label=r"Max blend $\Delta K_p = 5.58$ (100% EB)")
    axL.axhline(4.832, color="black", ls="-.", lw=1.1, label=r"50% EB $\Delta K_p = 4.83$")
    axL.set_xlim(0.0, 3.5)
    axL.set_ylim(7.8, 0.0)
    axL.set_xlabel("Angular separation (arcsec)")
    axL.set_ylabel(r"Empirical contrast limit $\Delta m$ (mag; solid=50%, dashed=90%)")
    axL.set_title("Native-Band Empirical PSF Injection-Recovery Limits")
    axL.grid(True, alpha=0.25)
    axL.legend(loc="lower right", ncol=2, fontsize=7.3, framealpha=0.9)

    # Right panel: Kepler Kp-equivalent conservative envelope by companion color
    edf = pd.DataFrame(env)
    edf = edf[edf["sep_arcsec"] <= 4.0]
    specs = [
        ("G2V_blue_bg",   "Blue background G2V", "#1f77b4", "o"),
        ("K2V_bg",        "Intermediate bg K2V", "#2ca02c", "s"),
        ("M4.5V_same",    "Same-color M4.5V",    "#ff7f0e", "^"),
        ("M6V_red_bound", "Red bound M6V",       "#d62728", "D"),
    ]
    for ctype, lbl, clr, mk in specs:
        m50 = edf[f"best50_{ctype}"].notna()
        m90 = edf[f"best90_{ctype}"].notna()
        axR.plot(edf.loc[m50, "sep_arcsec"], edf.loc[m50, f"best50_{ctype}"], f"-{mk}", ms=4.2, lw=2.0, color=clr, label=f"{lbl} (50%)")
        axR.plot(edf.loc[m90, "sep_arcsec"], edf.loc[m90, f"best90_{ctype}"], "--", lw=1.0, color=clr, alpha=0.7)
    axR.axhline(5.585, color="black", ls=":", lw=1.5, label=r"100% EB limit ($\Delta K_p = 5.585$)")
    axR.axhline(4.832, color="black", ls="-.", lw=1.2, label=r"50% EB limit ($\Delta K_p = 4.832$)")
    axR.axvline(1.133, color="purple", ls="--", lw=1.0, alpha=0.75, label="K2 PRF 95% containment (1.13\"–1.64\")")
    axR.axvline(1.641, color="purple", ls="--", lw=1.0, alpha=0.55)
    axR.axvspan(0.0, 0.20, color="gray", alpha=0.22)
    axR.set_xlim(0.0, 3.5)
    axR.set_xlabel("Angular separation (arcsec; 1\" = 67.9 AU at 67.9 pc)")
    axR.set_title(r"Kepler $K_p$-Equivalent Contrast Envelope (Split-PSF Hardened)")
    axR.grid(True, alpha=0.25)
    axR.legend(loc="lower right", fontsize=7.6, framealpha=0.92)

    fig.suptitle("EPIC 212609826: Empirical PSF Injection-Recovery Contrast Limits (0.2\"–3.5\")", fontsize=11.5, y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out = PLOT_DIR / "02_empirical_contrast_curves.png"
    fig.savefig(out, dpi=170)
    plt.close(fig)
    print(f"Saved {out.relative_to(BASE_DIR)}")


def plot_multiepoch_and_cmd():
    fig = plt.figure(figsize=(14.0, 4.8))
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 1.35])

    # Panels 1-3: POSS-I Red (1954.39), POSS-I Blue (1954.39), VST-ATLAS i (2014.2) on exact same sky box
    panels = [
        ("POSS-I Red (1954.39)\nFWHM=4.25\", offset=2.59\" E", CUT_DIR / "dss/dss_poss1_red.fits", 0),
        ("POSS-I Blue (1954.39)\nFWHM=4.38\", offset=2.59\" E", CUT_DIR / "dss/dss_poss1_blue.fits", 0),
        ("VST-ATLAS i (2014.2)\nFWHM=0.69\", offset=0.11\" E", CUT_DIR / "eso/vst_atlas_i_058.fits", 2),
    ]
    for i, (tit, fp, hdu_i) in enumerate(panels):
        ax = fig.add_subplot(gs[0, i])
        with fits.open(fp) as hdul:
            img = hdul[hdu_i].data.astype(np.float64)
            w = WCS(hdul[hdu_i].header, naxis=2)
        cx, cy = w.world_to_pixel_values(RA, DEC)
        pix = float(np.sqrt(np.abs(np.linalg.det(w.pixel_scale_matrix))) * 3600.0)
        half = int(math.ceil(9.5 / pix))
        ix, iy = int(round(float(cx))), int(round(float(cy)))
        st = img[iy - half : iy + half + 1, ix - half : ix + half + 1]
        yy, xx = np.mgrid[: st.shape[0], : st.shape[1]]
        rag, decg = w.pixel_to_world_values(ix - half + xx, iy - half + yy)
        de = (rag - RA) * COSD * 3600.0
        dn = (decg - DEC) * 3600.0
        med = np.median(st)
        mad = max(1.4826 * np.median(np.abs(st - med)), 1e-6)
        ax.pcolormesh(de, dn, np.arcsinh((st - med) / (3.0 * mad)), shading="auto", cmap="magma")
        ax.plot(0.0, 0.0, "+", color="cyan", ms=10, mew=1.5, label="K2/Gaia 2017.5 pos")
        ax.plot(2.61, -0.09, "o", mfc="none", mec="lime", ms=7, mew=1.3, label="1954.4 pred pos")
        ax.set_xlim(8.5, -8.5)
        ax.set_ylim(-8.5, 8.5)
        ax.set_aspect("equal")
        ax.set_title(tit, fontsize=8.8)
        ax.set_xlabel(r"$\Delta\mathrm{E}$ (arcsec)")
        if i == 0:
            ax.set_ylabel(r"$\Delta\mathrm{N}$ (arcsec)")
            ax.legend(loc="lower right", fontsize=7, framealpha=0.85)
        else:
            ax.set_yticklabels([])

    # Panel 4: Gaia DR4 Empirical Nearby M-Dwarf CMD
    axc = fig.add_subplot(gs[0, 3])
    cmd = pd.read_csv(CAT_DIR / "gaia_dr4_nearby_mdwarf_cmd.csv").dropna(subset=["parallax", "phot_g_mean_mag", "bp_rp"])
    cmd["M_G"] = cmd["phot_g_mean_mag"] + 5.0 * np.log10(cmd["parallax"] / 1000.0) + 5.0
    axc.scatter(cmd["bp_rp"], cmd["M_G"], s=6, alpha=0.25, color="#5c7ea6", edgecolors="none", label="Gaia DR4 d<83 pc (RUWE<1.15)")
    # Binned median ridge & equal-mass binary locus (-0.753 mag)
    bins = np.linspace(2.55, 3.55, 16)
    bx, bm = [], []
    for b0, b1 in zip(bins[:-1], bins[1:]):
        sub = cmd[(cmd["bp_rp"] >= b0) & (cmd["bp_rp"] < b1)]
        if len(sub) >= 15:
            bx.append(0.5 * (b0 + b1))
            bm.append(np.median(sub["M_G"]))
    axc.plot(bx, bm, "-", color="navy", lw=1.8, label="Single-star MS median")
    axc.plot(bx, np.array(bm) - 0.753, "--", color="crimson", lw=1.4, label="Equal-mass binary (-0.75 mag)")
    axc.plot(3.060, 11.892, "*", color="gold", mec="black", mew=1.0, ms=13, zorder=10, label="EPIC 212609826")
    axc.invert_yaxis()
    axc.set_xlim(2.55, 3.55)
    axc.set_ylim(13.6, 9.6)
    axc.set_xlabel(r"Gaia DR4 $G_{\rm BP} - G_{\rm RP}$ (mag)")
    axc.set_ylabel(r"Absolute magnitude $M_G$ (mag)")
    axc.set_title("Gaia DR4 Empirical M-Dwarf CMD\n(Target = +0.025 mag vs MS ridge)", fontsize=8.8)
    axc.grid(True, alpha=0.25)
    axc.legend(loc="lower left", fontsize=7.2, framealpha=0.9)

    fig.suptitle("Multi-Epoch Proper-Motion Baseline (1954–2014) & Gaia DR4 Photometric Binary Check", fontsize=11, y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = PLOT_DIR / "03_multiepoch_dss_and_gaia_cmd.png"
    fig.savefig(out, dpi=170)
    plt.close(fig)
    print(f"Saved {out.relative_to(BASE_DIR)}")


def plot_polar_k2_prf():
    grid = np.load(RES_DIR / "injection_recovery_grid.npz")
    seps = grid["seps"]
    pas = grid["pas"]
    m_sep = seps <= 3.05
    r_vals = seps[m_sep]

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4))
    configs = [
        ("vst_atlas_i", "VST-ATLAS i (0.69\" FWHM)\nNative dmag 50% vs (r, PA)"),
        ("vst_atlas_r", "VST-ATLAS r (0.81\" FWHM)\nNative dmag 50% vs (r, PA)"),
        ("vhs_h",       "VISTA/VHS H (0.83\" FWHM)\nNative dmag 50% vs (r, PA)"),
    ]
    # Close azimuth wrap-around
    pa_ext = np.append(pas, 360.0)
    k2_pts = [
        ("Combined", 0.277, 0.742, "cyan", "o"),
        ("C6", 0.412, 1.941, "lime", "^"),
        ("C17", 0.704, -0.088, "yellow", "s"),
    ]
    for ax, (k, tit) in zip(axes, configs):
        mat = grid[f"pa_grid__{k}"][m_sep, :]
        mat_ext = np.hstack([mat, mat[:, :1]])
        RR, PP = np.meshgrid(r_vals, np.radians(pa_ext), indexing="ij")
        dE = RR * np.sin(PP)
        dN = RR * np.cos(PP)
        im = ax.pcolormesh(dE, dN, mat_ext, shading="auto", cmap="viridis", vmin=1.5, vmax=6.0)
        for rc in (0.5, 1.0, 2.0, 3.0):
            ax.add_patch(Circle((0, 0), rc, fill=False, ls="--", lw=0.7, ec="white", alpha=0.6))
        for lbl, e0, n0, clr, mk in k2_pts:
            ax.plot(e0, n0, marker=mk, ms=6.5, mfc=clr, mec="black", mew=1.0, label=lbl)
        ax.set_xlim(3.1, -3.1)
        ax.set_ylim(-3.1, 3.1)
        ax.set_aspect("equal")
        ax.set_title(tit, fontsize=9.2)
        ax.set_xlabel(r"$\Delta\mathrm{E}$ (arcsec)")
        if ax is axes[0]:
            ax.set_ylabel(r"$\Delta\mathrm{N}$ (arcsec)")
            ax.legend(loc="lower right", title="K2 PRF", fontsize=7.5)
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label=r"$\Delta m$ limit (mag)")

    fig.suptitle("Azimuthal Empirical Sensitivity vs K2 PRF Difference-Image Centroid Offsets (N up, E left)", fontsize=11, y=0.98)
    plt.tight_layout(rect=[0, 0.04, 1, 0.93])
    out = PLOT_DIR / "04_polar_sensitivity_k2_prf.png"
    fig.savefig(out, dpi=170, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)
    print(f"Saved {out.relative_to(BASE_DIR)}")


def write_sha256_manifest():
    lines = []
    files = sorted(
        p for p in BASE_DIR.rglob("*")
        if p.is_file() and p.name != "SHA256SUMS.txt" and "__pycache__" not in p.parts
    )
    for p in files:
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        rel = p.relative_to(BASE_DIR).as_posix()
        lines.append(f"{h}  {rel}")
    (BASE_DIR / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
    print(f"Wrote SHA256SUMS.txt with {len(lines)} entries")


def main():
    df, env = harden_contrast_table()
    plot_stamps_and_residuals()
    plot_contrast_curves(df, env)
    plot_multiepoch_and_cmd()
    plot_polar_k2_prf()
    write_sha256_manifest()

    print("\n=== FINAL HARDENED Kp-EQUIVALENT ENVELOPE (50% / 90%) ===")
    for er in env:
        r = er["sep_arcsec"]
        def fmt(ct):
            v50, v90, src = er[f"best50_{ct}"], er[f"best90_{ct}"], er[f"best50_{ct}_src"]
            if v50 is None:
                return "UNRESOLVED"
            s90 = f"{v90:.2f}" if v90 is not None else "n/a"
            return f"{v50:.2f}/{s90} ({src})"
        print(f"r={r:4.2f}\" | G2V: {fmt('G2V_blue_bg'):26s} | M4.5V: {fmt('M4.5V_same'):26s} | M6V: {fmt('M6V_red_bound'):26s}")


if __name__ == "__main__":
    main()
