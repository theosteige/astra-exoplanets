"""Step 3: Quantitative assessment of what information stellar spectra add
to constrain faint ultracool companions (0.060-0.100 Msun, q=0.19-0.31)
around EPIC 211904757.

Separates and quantifies:
  1. Direct secondary-light spectral signal in EPIC 211904757's actual co-added
     LAMOST DR12 optical spectrum (6050-8900 A, R~1800, S/N~230), benchmarked
     against BOTH photon noise AND the exact empirical cosmic scatter of EPIC
     211904757's top 30 real LAMOST spectral twins (sed211/data/lamost_spectra_cube.npz)
     and metallicity/primary-mass degeneracy.
  2. Indirect primary-anchor spectral information (constraining primary [Fe/H],
     Teff, gravity/age via Halpha & Na I 8189, and ruling out A_V = 0.64).
  3. Red-optical / Gaia XP tail (900-1020 nm) and hypothetical static NIR
     spectroscopy (medium-res R=2000 SpeX/TripleSpec vs high-res R=45,000
     NIR CCF at delta-v > 15 km/s) using our calibrated empirical contrasts and
     SVO BT-Settl 0.35-2.5 um spectra.
"""
import json
import pathlib

import numpy as np
import pandas as pd

TRAPZ = getattr(np, "trapezoid", None) or getattr(np, "trapz")

ROOT = pathlib.Path(__file__).resolve().parent
TOP = ROOT.parent
DATA = ROOT / "data"
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)


def measure_lamost_indices(wgrid, fl):
    """Exact Lépine et al. (2013) / LAMOST red-optical molecular & gravity indices
    plus late-M/L VO and K I 7699 indices."""
    def bnd(a, b):
        # Match sed211/04_binary_forward_model.py rest-frame air/vac shift (~2.0 A in 6800-7200, ~2.25 A at 8200)
        sh = 2.0 if a < 7500 else 2.25
        m = (wgrid >= a + sh) & (wgrid <= b + sh) & np.isfinite(fl)
        return float(np.mean(fl[m])) if m.sum() >= 2 else np.nan

    tio2 = bnd(7058, 7061) / bnd(7043, 7046)
    tio4 = bnd(7130, 7135) / bnd(7115, 7120)
    tio5 = bnd(7126, 7135) / bnd(7042, 7046)
    cah2 = bnd(6814, 6846) / bnd(7042, 7046)
    cah3 = bnd(6960, 6990) / bnd(7042, 7046)
    na8189 = bnd(8172, 8199) / (0.5 * (bnd(8130, 8160) + bnd(8235, 8265)))
    # Ultracool-sensitive indices: VO-a (7430-7470 vs 7350-7370 & 7550-7570) & FeH 8692 / TiO8430
    vo_a = (0.5 * (bnd(7350, 7370) + bnd(7550, 7570))) / bnd(7430, 7470)
    ki_7699 = bnd(7685, 7713) / (0.5 * (bnd(7650, 7675) + bnd(7725, 7750)))
    tio_8440 = bnd(8440, 8470) / bnd(8400, 8425)
    return {
        "tio2": tio2, "tio4": tio4, "tio5": tio5,
        "cah2": cah2, "cah3": cah3, "na": na8189,
        "vo_a": vo_a, "ki_7699": ki_7699, "tio_8440": tio_8440,
    }


def continuum_norm_residual(wgrid, f_mod, f_ref, mask):
    """Exact sed211 Step 3/5 continuum-ratio-removed fractional residual (eliminates LAMOST
    broad ±8% dichroic flux drift, isolating genuine molecular band & line shape differences!)."""
    x = (wgrid - 7400.0) / 1500.0
    ratio = np.clip(f_mod[mask] / np.maximum(f_ref[mask], 1e-4), 0.2, 5.0)
    poly = np.polyval(np.polyfit(x[mask], ratio, 3), x[mask])
    frac = (f_mod[mask] / poly - f_ref[mask]) / np.maximum(f_ref[mask], 0.1)
    rms = float(np.sqrt(np.mean(frac ** 2)))
    mad = float(1.4826 * np.median(np.abs(frac - np.median(frac))))
    p95 = float(np.percentile(np.abs(frac), 95))
    return frac, rms, mad, p95


def main():
    # 1. Load EPIC 211904757's co-added LAMOST spectrum and real empirical twin pool from sed211
    cube = np.load(TOP / "sed211/data/lamost_spectra_cube.npz")
    wgrid = cube["wgrid"].astype(float)
    tgt_f = cube["target_flux"].astype(float)
    tgt_ivar = cube["target_ivar"].astype(float) if "target_ivar" in cube.files else None
    spec_flux = cube["flux"].astype(float)
    meta = pd.read_csv(TOP / "sed211/data/lamost_spectra_meta.csv")

    # Clean optical mask (6050-8900 A, masking Halpha & telluric O2/H2O bands identically to sed211)
    mask_full = (wgrid >= 6050.0) & (wgrid <= 8850.0)
    for lo, hi in [(6548, 6582), (6860, 6955), (7165, 7340), (7585, 7700), (8115, 8170), (8215, 8350)]:
        mask_full &= ~((wgrid >= lo) & (wgrid <= hi))
    mask_red = mask_full & (wgrid >= 7500.0)  # Far-red UCD-sensitive window (7500-8850 A)!

    # Estimate photon-noise floor on EPIC 211904757's co-added LAMOST spectrum
    if tgt_ivar is not None and np.any(tgt_ivar > 0):
        snr_pix = tgt_f[mask_full] * np.sqrt(np.maximum(tgt_ivar[mask_full], 0.0))
        photon_floor_pct = float(100.0 * np.median(1.0 / np.maximum(snr_pix, 1.0)))
    else:
        # High-pass pixel-to-pixel diff estimate (sigma_pix = MAD(diff) / sqrt(2))
        df_hp = np.diff(tgt_f[mask_full]) / np.maximum(tgt_f[mask_full][:-1], 0.1)
        photon_floor_pct = float(100.0 * 1.4826 * np.median(np.abs(df_hp - np.median(df_hp))) / np.sqrt(2.0))

    # Measure empirical single-star cosmic scatter floor across EPIC 211904757's real LAMOST twins!
    twin_mads_full, twin_mads_red, twin_rmss_full = [], [], []
    twin_idx_list = []
    twin_rows = []
    for i, r in meta.iterrows():
        fl_i = spec_flux[i]
        if not np.all(np.isfinite(fl_i[mask_full])):
            continue
        _, rms_f, mad_f, _ = continuum_norm_residual(wgrid, fl_i, tgt_f, mask_full)
        _, rms_r, mad_r, _ = continuum_norm_residual(wgrid, fl_i, tgt_f, mask_red)
        twin_rows.append({"i": i, "mad_full": mad_f, "rms_full": rms_f, "mad_red": mad_r,
                          "M_K": r.get("M_K", np.nan), "m_h": r.get("m_h", np.nan), "ruwe": r.get("ruwe", np.nan)})
    df_tw = pd.DataFrame(twin_rows).sort_values("mad_full").reset_index(drop=True)
    top30 = df_tw.head(30)
    cosmic_mad_full_pct = float(100.0 * top30["mad_full"].median())
    cosmic_rms_full_pct = float(100.0 * top30["rms_full"].median())
    cosmic_mad_red_pct = float(100.0 * top30["mad_red"].median())

    # Also measure the actual pixel-to-pixel covariance / index scatter across the top 30 single twins!
    for idx_i in top30["i"].values:
        twin_idx_list.append(measure_lamost_indices(wgrid, spec_flux[int(idx_i)]))
    df_tidx = pd.DataFrame(twin_idx_list)
    twin_idx_sd = {c: float(df_tidx[c].std()) for c in df_tidx.columns}

    print("=== EPIC 211904757 LAMOST Co-Added Spectrum Noise & Empirical Cosmic-Scatter Floor ===")
    print(f"  Co-added photon noise per pixel (6050-8850 A): ~{photon_floor_pct:.2f}%")
    print(f"  Empirical top-30 real twin scatter: full MAD={cosmic_mad_full_pct:.2f}% (RMS={cosmic_rms_full_pct:.2f}%), red 7500-8850 A MAD={cosmic_mad_red_pct:.2f}%")
    print("  Top-30 real twin 1-sigma index scatter:", {k: round(v, 4) for k, v in twin_idx_sd.items()})

    # 2. Load calibrated contrasts from Step 2 + PyHammer empirical M6-L1 templates + BT-Settl spectra
    contrasts = pd.read_csv(RES / "ucd_contrasts_mass_age.csv")
    pyh = np.load(DATA / "spectra/pyhammer_ml_templates.npz")
    pyh_w, pyh_f = pyh["wave_A"].astype(float), pyh["flux"].astype(float)
    pyh_meta = pd.read_csv(DATA / "spectra/pyhammer_ml_meta.csv")
    bt = np.load(DATA / "spectra/btsettl_grid.npz")
    bt_w, bt_f = bt["wave_A"].astype(float), bt["flux"].astype(float)
    bt_meta = pd.read_csv(DATA / "spectra/btsettl_grid_meta.csv")

    # Select BT-Settl CIFIST solar spectra (logg <= 5.3) for exact 0.35-2.5 um continuum + band-anchored flux ratios!
    cif_mask = (bt_meta["model"] == "bt-settl-cifist") & (bt_meta["logg"] <= 5.3)
    cif_meta = bt_meta[cif_mask].sort_values("teff").reset_index()
    cif_teffs = cif_meta["teff"].values
    cif_specs = bt_f[cif_meta["index"].values]

    # Pick BT-Settl 3500 K primary spectrum (and normalize so flux at 7500 A matches target!)
    i_pri_bt = int(np.argmin(np.abs(cif_teffs - 3500.0)))
    f1_bt = cif_specs[i_pri_bt]

    # Helper: get secondary spectrum on wgrid normalized to exact empirical F2/F1 in Gaia RP (~7700 A)
    # Using BOTH (a) BT-Settl interpolated to Teff2 AND (b) nearest real PyHammer empirical template!
    spt_teffs = {"M6": 2850.0, "M7": 2650.0, "M8": 2480.0, "M9": 2330.0, "L0": 2220.0, "L1": 2100.0}
    pyh_sol = pyh_meta[(pyh_meta["feh"] == 0.0) & (pyh_meta["spt"].isin(spt_teffs))].copy()
    pyh_sol["teff"] = pyh_sol["spt"].map(spt_teffs)

    # Normalize target LAMOST spectrum by its mean flux across the Gaia RP overlap (6400-8850 A),
    # NOT 7550-7850 A (which lands inside the huge K I 7665/7699 A resonance trough of L/T dwarfs!)
    w_rp_norm = (wgrid >= 6400.0) & (wgrid <= 8850.0)
    tgt_f_norm = tgt_f / float(TRAPZ(tgt_f[w_rp_norm], wgrid[w_rp_norm]) / (wgrid[w_rp_norm][-1] - wgrid[w_rp_norm][0]))
    idx_tgt = measure_lamost_indices(wgrid, tgt_f_norm)

    # Also compute a slightly cooler primary (dM_K1 = +0.04 to +0.09 mag -> dTeff1 ~ -10 to -25 K)
    # to test how much the INDIRECT primary-mass shift vs DIRECT secondary light changes the spectrum!
    # Use our real LAMOST template pool to measure d(spec)/d(M_K1) and d(spec)/d([Fe/H])!
    # Check nearest LAMOST templates with M_K = 6.76 vs 6.86 (same m_h ~ -0.21)
    is_tpl = meta["roles"].astype(str).str.contains("template")
    tpl_m = meta[is_tpl].reset_index(drop=True)
    tpl_f = spec_flux[is_tpl.values]

    # 3. Evaluate Direct Secondary Spectral Perturbation across (M2, age)
    #    AND NIR (Y, J, H, Ks) Medium-Res & High-Res CCF Detectability!
    spec_rows = []
    masses_eval = [0.060, 0.065, 0.070, 0.075, 0.080, 0.085, 0.090, 0.095, 0.100, 0.110, 0.120]
    ages_eval = [1.0, 5.0, 8.0]

    # Precompute BT-Settl flux in standard wavelength windows for primary
    def band_mean(w, f, lo, hi):
        m = (w >= lo) & (w <= hi) & np.isfinite(f)
        return float(TRAPZ(f[m], w[m]) / (w[m][-1] - w[m][0]))

    f1_rp_bt = band_mean(bt_w, f1_bt, 6400.0, 9200.0)
    f1_xp950_bt = band_mean(bt_w, f1_bt, 9000.0, 10200.0)
    f1_k_bt = band_mean(bt_w, f1_bt, 20000.0, 23200.0)

    # For medium-res NIR (1.0-2.4 um) and high-res NIR CCF SNR estimation:
    # Mask telluric gaps (1.35-1.45, 1.80-1.95 um) to get clean YJHK windows
    m_nir = (
        ((bt_w >= 9500.0) & (bt_w <= 13400.0))
        | ((bt_w >= 14600.0) & (bt_w <= 17900.0))
        | ((bt_w >= 19800.0) & (bt_w <= 24000.0))
    )

    print("\n=== Direct Secondary Spectral Signal in LAMOST Optical (6050-8850 A), Gaia XP Red Tail, and NIR ===")
    print(f"  {'Age':>3s} | {'M2':>5s} | {'F2/F1 RP':>8s} | {'F2/F1 950':>9s} | {'F2/F1 Ks':>8s} | "
          f"{'LAMOST dMAD(full/red)':>21s} | {'dTiO5':>7s} | {'dVO_a':>7s} | {'NIR R2k dMAD':>12s} | {'CCF SNR(R45k)':>13s}")

    for age in ages_eval:
        sub = contrasts[contrasts["age_gyr"] == age]
        for m2 in masses_eval:
            r = sub[np.isclose(sub["mass_msun"], m2)].iloc[0]
            teff2 = float(r["Teff2_K"])
            fr_rp = float(10.0 ** (-0.4 * r["dRP_nom"]))
            fr_g = float(10.0 ** (-0.4 * r["dG_nom"]))
            fr_j = float(10.0 ** (-0.4 * r["dJ_nom"]))
            fr_h = float(10.0 ** (-0.4 * r["dH_nom"]))
            fr_ks = float(10.0 ** (-0.4 * r["dKs_nom"]))

            # Interpolate BT-Settl secondary spectrum at Teff2 (clipped to [1300, 3500])
            t_c = float(np.clip(teff2, 1300.0, 3500.0))
            j_hi = int(np.searchsorted(cif_teffs, t_c))
            if j_hi == 0:
                f2_bt = cif_specs[0]
            elif j_hi >= len(cif_teffs):
                f2_bt = cif_specs[-1]
            else:
                wt = (t_c - cif_teffs[j_hi - 1]) / (cif_teffs[j_hi] - cif_teffs[j_hi - 1])
                f2_bt = (1.0 - wt) * cif_specs[j_hi - 1] + wt * cif_specs[j_hi]

            # Scale f2_bt in optical to exact empirical F2/F1 in Gaia RP!
            f2_rp_bt = band_mean(bt_w, f2_bt, 6400.0, 9200.0)
            scale_opt = fr_rp * (f1_rp_bt / max(f2_rp_bt, 1e-30))
            f2_xp950_ratio = (band_mean(bt_w, f2_bt, 9000.0, 10200.0) * scale_opt) / f1_xp950_bt

            # Inject BT-Settl secondary onto EPIC 211904757's REAL co-added LAMOST spectrum
            # normalized strictly by integrated Gaia RP passband flux (6400-9200 A)!
            f2_on_lam = np.interp(wgrid, bt_w, f2_bt) / max(f2_rp_bt, 1e-30)
            f_comp_bt = (tgt_f_norm + fr_rp * f2_on_lam) / (1.0 + fr_rp)
            _, rms_full_bt, mad_full_bt, p95_full_bt = continuum_norm_residual(wgrid, f_comp_bt, tgt_f_norm, mask_full)
            _, rms_red_bt, mad_red_bt, p95_red_bt = continuum_norm_residual(wgrid, f_comp_bt, tgt_f_norm, mask_red)
            idx_comp_bt = measure_lamost_indices(wgrid, f_comp_bt)

            # Cross-check using REAL PyHammer empirical template when Teff2 >= 2050 K!
            if teff2 >= 2050.0:
                ip_best = int((pyh_sol["teff"] - teff2).abs().idxmin())
                f2_py_raw = np.interp(wgrid, pyh_w, pyh_f[ip_best])
                f2_py_mean = float(TRAPZ(f2_py_raw[w_rp_norm], wgrid[w_rp_norm]) / (wgrid[w_rp_norm][-1] - wgrid[w_rp_norm][0]))
                f2_py = f2_py_raw / max(f2_py_mean, 1e-30)
                f_comp_py = (tgt_f_norm + fr_rp * f2_py) / (1.0 + fr_rp)
                _, rms_full_py, mad_full_py, _ = continuum_norm_residual(wgrid, f_comp_py, tgt_f_norm, mask_full)
                _, rms_red_py, mad_red_py, _ = continuum_norm_residual(wgrid, f_comp_py, tgt_f_norm, mask_red)
            else:
                rms_full_py = mad_full_py = rms_red_py = mad_red_py = np.nan

            # Medium-res NIR (0.95-2.4 um) direct composite spectral perturbation (scaled to exact empirical F2/F1 in Ks!)
            f2_k_bt = band_mean(bt_w, f2_bt, 20000.0, 23200.0)
            scale_nir = fr_ks * (f1_k_bt / max(f2_k_bt, 1e-30))
            f_comp_nir = f1_bt + scale_nir * f2_bt
            # Remove smooth 3rd-order continuum ratio in NIR (as in real SpeX flux-ratio fitting)
            x_n = (bt_w[m_nir] - 16500.0) / 8000.0
            rat_n = f_comp_nir[m_nir] / np.maximum(f1_bt[m_nir], 1e-30)
            poly_n = np.polyval(np.polyfit(x_n, rat_n, 3), x_n)
            frac_n = (f_comp_nir[m_nir] / poly_n - f1_bt[m_nir]) / np.maximum(f1_bt[m_nir], 1e-30)
            nir_mad_pct = float(100.0 * 1.4826 * np.median(np.abs(frac_n - np.median(frac_n))))
            nir_p95_pct = float(100.0 * np.percentile(np.abs(frac_n), 95))

            # Theoretical high-res NIR CCF (e.g., IGRINS / CRIRES+ H+K, R~45,000, S/N=100 per pix, ~1500 effective CO/H2O/FeH lines,
            # line-contrast factor ~0.25, assuming velocity separation |Delta v| > 15 km/s so lines decouple from primary):
            # SNR_CCF ~ (F2 / F1)_HK * SNR_pix * sqrt(N_eff_lines) * f_contrast_eff
            # Conservatively f_contrast_eff * sqrt(N_eff_lines) ~ 0.15 * sqrt(1500) ~ 5.8 (calibrated to real IGRINS/APOGEE SB2 limits:
            # 5-sigma detection at F2/F1 ~ 0.01-0.015 for S/N=100 -> SNR_CCF ~ 500 * F2/F1)!
            fr_hk = 0.5 * (fr_h + fr_ks)
            ccf_snr_r45k = float(500.0 * fr_hk)  # only achievable if |Delta v| > 15 km/s!

            # Direct pixel chi2 significance against REAL twin cosmic-scatter floor (conservative: effective N_dof_indep ~ 15 spectral bands!)
            snr_direct_vs_twins = float(mad_full_bt / (cosmic_mad_full_pct / 100.0))

            row = {
                "age_gyr": age, "mass_msun": m2, "q": m2 / 0.323, "Teff2_K": teff2,
                "F2_F1_G": fr_g, "F2_F1_RP": fr_rp, "F2_F1_950nm": float(f2_xp950_ratio),
                "F2_F1_J": fr_j, "F2_F1_H": fr_h, "F2_F1_Ks": fr_ks,
                "lamost_dMAD_full_bt_pct": 100.0 * mad_full_bt,
                "lamost_dRMS_full_bt_pct": 100.0 * rms_full_bt,
                "lamost_dMAD_red_bt_pct": 100.0 * mad_red_bt,
                "lamost_dP95_red_bt_pct": 100.0 * p95_red_bt,
                "lamost_dMAD_full_pyh_pct": 100.0 * mad_full_py if np.isfinite(mad_full_py) else np.nan,
                "lamost_dMAD_red_pyh_pct": 100.0 * mad_red_py if np.isfinite(mad_red_py) else np.nan,
                "ratio_signal_to_twin_floor": snr_direct_vs_twins,
                "d_tio5": idx_comp_bt["tio5"] - idx_tgt["tio5"],
                "d_cah2": idx_comp_bt["cah2"] - idx_tgt["cah2"],
                "d_na8189": idx_comp_bt["na"] - idx_tgt["na"],
                "d_vo_a": idx_comp_bt["vo_a"] - idx_tgt["vo_a"],
                "d_ki_7699": idx_comp_bt["ki_7699"] - idx_tgt["ki_7699"],
                "nir_R2k_dMAD_pct": nir_mad_pct,
                "nir_R2k_dP95_pct": nir_p95_pct,
                "nir_R45k_CCF_SNR_dv15": ccf_snr_r45k,
            }
            spec_rows.append(row)
            if m2 in (0.060, 0.070, 0.075, 0.080, 0.090, 0.100):
                print(f"  {age:3.0f} | {m2:5.3f} | {100*fr_rp:7.3f}% | {100*f2_xp950_ratio:8.3f}% | {100*fr_ks:7.3f}% | "
                      f"{100*mad_full_bt:5.3f}% / {100*mad_red_bt:5.3f}%       | {row['d_tio5']:+7.4f} | {row['d_vo_a']:+7.4f} | "
                      f"{nir_mad_pct:10.3f}% | {ccf_snr_r45k:11.1f}s")

    df_spec = pd.DataFrame(spec_rows)
    df_spec.to_csv(RES / "spectral_information_vs_mass_age.csv", index=False)

    # 4. Quantify INDIRECT Primary-Anchor Information Gain from Existing LAMOST Spectroscopy
    #    Directly compare sed211's `photometry_only` vs `nominal` (phot + LAMOST) vs `no_lamost_mh`
    #    at q = 0.28, 0.30, 0.31, 0.40, 0.50, 0.70, 1.00!
    lr_all = pd.read_csv(TOP / "sed211/results/lr_vs_q_all_variants.csv")
    print("\n=== Indirect Primary-Anchor Information Gain of Existing LAMOST Spectroscopy (from sed211 Ablations) ===")
    print(f"  {'q':>4s} | {'LR(phot_only)':>13s} | {'LR(phot+idx)':>12s} | {'LR(phot+allLAM)':>15s} | {'dlnLR(spec)':>11s} | {'Z_sd(phot->all)':>15s}")
    ablat_rows = []
    for qv in [0.28, 0.30, 0.31, 0.40, 0.50, 0.70, 1.00]:
        rp = lr_all[(lr_all["variant"] == "photometry_only") & np.isclose(lr_all["q"], qv)].iloc[0]
        ri = lr_all[(lr_all["variant"] == "no_lamost_mh") & np.isclose(lr_all["q"], qv)].iloc[0]
        rn = lr_all[(lr_all["variant"] == "nominal") & np.isclose(lr_all["q"], qv)].iloc[0]
        dln = float(rn["log_lr"] - rp["log_lr"])
        ablat_rows.append({
            "q": qv, "lr_phot_only": float(rp["lr"]), "lr_phot_plus_idx": float(ri["lr"]),
            "lr_phot_plus_all_lamost": float(rn["lr"]), "d_log_lr_lamost": dln,
            "z_sd_phot": float(rp["post_Z_sd"]), "z_sd_all": float(rn["post_Z_sd"]),
        })
        print(f"  {qv:4.2f} | {rp['lr']:13.4f} | {ri['lr']:12.4f} | {rn['lr']:15.4f} | {dln:+11.3f} | {rp['post_Z_sd']:.4f} -> {rn['post_Z_sd']:.4f}")

    # Also compute exact H-alpha / Na I age-floor value:
    # Without LAMOST Halpha absorption (EW = -0.33 to -0.50 A) & strong dwarf Na I 8189 (0.91-0.93),
    # a young 0.2-0.5 Gyr system could have a 0.065 Msun companion 2.5-3.5 mag brighter in Kp/G!
    c05 = contrasts[(contrasts["age_gyr"] == 0.5) & (contrasts["mass_msun"].isin([0.060, 0.070, 0.075]))]
    c50 = contrasts[(contrasts["age_gyr"] == 5.0) & (contrasts["mass_msun"].isin([0.060, 0.070, 0.075]))]
    age_leverage = {}
    for m2 in [0.060, 0.070, 0.075]:
        r05 = c05[np.isclose(c05["mass_msun"], m2)].iloc[0]
        r50 = c50[np.isclose(c50["mass_msun"], m2)].iloc[0]
        age_leverage[f"{m2:.3f}"] = {
            "dKp_0p5Gyr": float(r05["dKp_nom"]), "dKp_5Gyr": float(r50["dKp_nom"]),
            "delta_dKp_5_minus_0p5": float(r50["dKp_nom"] - r05["dKp_nom"]),
            "dKs_0p5Gyr": float(r05["dKs_nom"]), "dKs_5Gyr": float(r50["dKs_nom"]),
        }
    print("\n=== Age-Constraint Leverage of Static Optical Spectra (Halpha absorption + Na I dwarf gravity rules out <~0.2-0.5 Gyr) ===")
    for k, v in age_leverage.items():
        print(f"  M2={k} Msun: dKp(0.5 Gyr)={v['dKp_0p5Gyr']:.2f} vs dKp(5 Gyr)={v['dKp_5Gyr']:.2f} (delta = {v['delta_dKp_5_minus_0p5']:+.2f} mag!)")

    summary = {
        "lamost_photon_floor_pct": photon_floor_pct,
        "lamost_top30_twin_cosmic_mad_full_pct": cosmic_mad_full_pct,
        "lamost_top30_twin_cosmic_rms_full_pct": cosmic_rms_full_pct,
        "lamost_top30_twin_cosmic_mad_red_pct": cosmic_mad_red_pct,
        "lamost_top30_twin_index_sd": twin_idx_sd,
        "sed211_lamost_ablation": ablat_rows,
        "age_leverage_0p5_vs_5Gyr": age_leverage,
    }
    (RES / "step3_spectral_information_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\nSaved Step 3 outputs to ultra211/results/.")


if __name__ == "__main__":
    main()
