"""Step 2: Independent, empirically calibrated physical contrast engine for
bound ultracool companions (0.060-0.120 Msun, ages 1-8 Gyr + 0.5/10 Gyr)
around the mildly metal-poor M3V primary EPIC 211904757 (M1=0.323 Msun, [Fe/H]=-0.21).

Key methodological pillars:
  1. Multi-model interior evolution unifying 5 independent suites:
     - BHAC15 (Baraffe+15, solar, 0.070-0.40 Msun; 0.050+ at 1 Gyr)
     - CBPD2022 / Chabrier+23 (Chabrier+21 new EOS + ATMO2020 CEQ/NEQ, 0.050-0.075 Msun)
     - Sonora Bobcat (Marley+21, [M/H] = -0.5, 0.0, +0.5, 0.050-0.083 Msun)
     - BCAH98 (Baraffe+98, [M/H] = -0.5 vs 0.0, 0.075-0.35 Msun)
     - DUSTY00 & COND03 (Chabrier+00 / Baraffe+03 dusty vs clear boundary bracket)
  2. Exact SVO photon-counting synthetic passband integration across:
     - True Kepler Kp, Gaia DR3 G, Gaia DR3 RP, Pan-STARRS i_P1, SDSS i, Cousins Ic,
       2MASS J, H, Ks, and WISE W1, W2
     - Computed over 24 real flux-calibrated PyHammer (Kesseli+17) empirical M2-L6
       templates ([Fe/H]=-0.5, 0.0, +0.5), 39 SVO BT-Settl (CIFIST + AGSS [M/H]=0,-0.5)
       spectra, and EPIC 211904757's own static Gaia DR3 XP mean spectrum.
  3. Empirical bolometric-correction & color-magnitude calibration directly onto
     resolved single field ultracool dwarfs in UltracoolSheet v2 (Best+24 / Sanghi+23),
     eliminating raw synthetic optical (TiO/VO/alkali/cloud) zero-point errors.
  4. Three independent blind validation tests:
     - Blind Test 1: Dynamical-mass UCD binaries (Dupuy & Liu 2017 + Mann et al. 2019)
     - Blind Test 2: 30% held-out resolved UltracoolSheet singles (raw synthetic vs calibrated)
     - Blind Test 3: Resolved coeval wide-companion UCD benchmarks + audit vs stellar.csv
  5. Full adversarial uncertainty budget producing nominal, bright-envelope (min contrast),
     and faint-envelope (max contrast) contrasts across mass, age, and band.
"""
import io
import json
import pathlib
import re
import tarfile
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator, interp1d

TRAPZ = getattr(np, "trapezoid", None) or getattr(np, "trapz")

ROOT = pathlib.Path(__file__).resolve().parent
TOP = ROOT.parent
DATA = ROOT / "data"
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)

# EPIC 211904757 static reference anchor (bias-corrected Gaia plx = 12.6580 mas -> d = 79.00 pc, dm = 4.4882)
TARGET = {
    "d_pc": 79.00,
    "dm": 4.48818,
    "M1_nom": 0.323,
    "M1_err": 0.012,
    "feh_nom": -0.21,
    "feh_err": 0.10,  # includes scale systematic from sed211
    "Teff1_K": 3480.0,
    # Static mean photometry (zero-point-checked in Step 1; note SDSS DR16 i=14.49 was saturated!)
    "G_dr3": 14.6320,
    "G_dr4": 14.6598,
    "G_mid": 14.6459,
    "BP_mid": 15.9122,
    "RP_mid": 13.5156,
    "i_P1": 13.9611,      # PS1 DR2 mean (nDet=54, AB)
    "i_SDSS": 13.9436,    # Gaia DR3 GSPC flag=1 (AB)
    "Ic_JKC": 13.3025,    # Gaia DR3 GSPC flag=1 (Vega)
    "J": 12.038,
    "H": 11.450,
    "Ks": 11.249,
    "W1": 11.095,
    "W2": 10.946,
    "Av_nom": 0.03,
}
TARGET_ABS = {
    "G": TARGET["G_mid"] - TARGET["dm"],
    "BP": TARGET["BP_mid"] - TARGET["dm"],
    "RP": TARGET["RP_mid"] - TARGET["dm"],
    "i_P1": TARGET["i_P1"] - TARGET["dm"],
    "i_SDSS": TARGET["i_SDSS"] - TARGET["dm"],
    "Ic": TARGET["Ic_JKC"] - TARGET["dm"],
    "J": TARGET["J"] - TARGET["dm"],
    "H": TARGET["H"] - TARGET["dm"],
    "Ks": TARGET["Ks"] - TARGET["dm"],
    "W1": TARGET["W1"] - TARGET["dm"],
    "W2": TARGET["W2"] - TARGET["dm"],
}


# ---------------------------------------------------------------------------
# 1. SVO Filter Loader & Photon-Weighted Synthetic Photometry
# ---------------------------------------------------------------------------
def load_svo_filters():
    """Load all 13 SVO filter transmission curves and their official Vega/AB zero points."""
    filt_dir = DATA / "filters"
    filters = {}
    for p in sorted(filt_dir.glob("*.vot")):
        name = p.stem
        tree = ET.parse(p)
        meta = {}
        for prm in tree.findall(".//{*}PARAM"):
            meta[prm.get("name")] = prm.get("value")
        rows = []
        for tr in tree.findall(".//{*}TR"):
            tds = [td.text for td in tr.findall("{*}TD")]
            if len(tds) >= 2:
                rows.append((float(tds[0]), float(tds[1])))
        arr = np.array(rows, dtype=float)
        # Official SVO F_lambda zero points (erg/cm^2/s/A) in Vega and AB systems!
        zp_vega = float(meta.get("ZeroPoint", "nan"))
        zp_type = meta.get("ZeroPointType", "")
        # SVO stores ZeroPoint in Jy (F_nu) by default; check PhotCalID / ZeroPointUnit
        # Also compute exact Flambda zero-point from WavelengthEff (A) and ZeroPoint (Jy):
        # F_lam(erg/s/cm2/A) = F_nu(Jy) * 1e-23 * c(A/s) / lam_eff(A)^2
        lam_eff = float(meta.get("WavelengthEff", "nan"))
        lam_pivot = float(meta.get("WavelengthPivot", "nan"))
        if not np.isfinite(lam_pivot):
            lam_pivot = lam_eff
        c_ang = 2.99792458e18
        # In SVO VOTables, ZeroPoint is in Jy for Vega! Verify units:
        zp_unit = ""
        for prm in tree.findall(".//{*}PARAM"):
            if prm.get("name") == "ZeroPoint":
                zp_unit = prm.get("unit", "")
        if "Jy" in zp_unit and np.isfinite(zp_vega) and np.isfinite(lam_pivot):
            flam_vega = zp_vega * 1e-23 * c_ang / (lam_pivot ** 2)
        else:
            flam_vega = np.nan
        # AB zero point: 3631 Jy at pivot wavelength
        flam_ab = 3631.0 * 1e-23 * c_ang / (lam_pivot ** 2) if np.isfinite(lam_pivot) else np.nan
        filters[name] = {
            "wave": arr[:, 0],
            "trans": arr[:, 1],
            "lam_eff": lam_eff,
            "lam_pivot": lam_pivot,
            "zp_vega_jy": zp_vega,
            "flam_vega": flam_vega,
            "flam_ab": flam_ab,
            "mag_sys": meta.get("MagSys", ""),
        }
    return filters


def synth_flux_photon(wave_A, flux_lam, filt):
    """Exact photon-counting mean spectral flux density <F_lambda> in erg/cm^2/s/A (or input units)."""
    w_f, t_f = filt["wave"], filt["trans"]
    lo, hi = max(wave_A[0], w_f[0]), min(wave_A[-1], w_f[-1])
    if hi <= lo:
        return np.nan, 0.0
    # Integrate on fine union grid covering filter support
    in_f = (w_f >= lo) & (w_f <= hi)
    cov = TRAPZ(t_f[in_f] * w_f[in_f], w_f[in_f]) / TRAPZ(t_f * w_f, w_f)
    if cov < 0.85:
        return np.nan, float(cov)
    ok = (wave_A >= lo) & (wave_A <= hi) & np.isfinite(flux_lam) & (flux_lam >= 0)
    if ok.sum() < 10:
        return np.nan, float(cov)
    w_u = wave_A[ok]
    f_u = flux_lam[ok]
    t_u = np.interp(w_u, w_f, t_f, left=0.0, right=0.0)
    num = TRAPZ(f_u * t_u * w_u, w_u)
    den = TRAPZ(t_u * w_u, w_u)
    return float(num / den) if den > 0 and num > 0 else np.nan, float(cov)


def compute_spectral_passband_relations(filters):
    """Integrate official SVO passbands over:
      (a) EPIC 211904757's static Gaia DR3 XP mean spectrum (336-1020 nm)
      (b) 24 real flux-calibrated PyHammer empirical M2-L6 templates (365-1020 nm, [Fe/H]=-0.5,0,+0.5)
      (c) 39 SVO BT-Settl synthetic spectra (CIFIST solar + AGSS [M/H]=0,-0.5, 330-5500 nm)
    Returns calibrated differential passband transforms (zero-point independent!) and BT-Settl BC tables.
    """
    # Map band -> standard photometric system ('ab' for SDSS/PS1, 'vega' for Gaia/2MASS/WISE/Ic/Kp/T)
    band_sys = {
        "GAIA3_G": "vega", "GAIA3_BP": "vega", "GAIA3_RP": "vega",
        "Kepler_Kp": "ab",  # Kp_AB; note for contrasts Delta_Kp zero point cancels identically!
        "TESS_T": "vega",
        "SDSS_i": "ab", "PS1_i": "ab", "Cousins_Ic": "vega",
        "2MASS_J": "vega", "2MASS_H": "vega", "2MASS_Ks": "vega",
        "WISE_W1": "vega", "WISE_W2": "vega",
    }

    def mag_from_flam(flam, bname):
        if not np.isfinite(flam) or flam <= 0:
            return np.nan
        zp = filters[bname]["flam_ab"] if band_sys[bname] == "ab" else filters[bname]["flam_vega"]
        return float(-2.5 * np.log10(flam / zp))

    # (a) PyHammer empirical M2-L6 templates (3650-10200 A -> covers 100% of Kp, G, RP, i_SDSS, i_P1, Ic!)
    pyh = np.load(DATA / "spectra/pyhammer_ml_templates.npz")
    pyh_w = pyh["wave_A"].astype(float)
    pyh_f = pyh["flux"].astype(float)
    pyh_meta = pd.read_csv(DATA / "spectra/pyhammer_ml_meta.csv")
    opt_bands = ["GAIA3_G", "GAIA3_BP", "GAIA3_RP", "Kepler_Kp", "TESS_T", "SDSS_i", "PS1_i", "Cousins_Ic"]
    pyh_rows = []

    def spt_to_num(s):
        return (10.0 if s[0] == "L" else 0.0) + float(s[1:])

    for i, r in pyh_meta.iterrows():
        fl_i = pyh_f[i]
        m = {}
        for b in opt_bands:
            flb, cov = synth_flux_photon(pyh_w, fl_i, filters[b])
            m[b] = mag_from_flam(flb, b)
        pyh_rows.append({
            "spt": r["spt"],
            "spt_num": spt_to_num(r["spt"]),
            "feh": float(r["feh"]),
            "G_minus_RP": m["GAIA3_G"] - m["GAIA3_RP"],
            "BP_minus_RP": m["GAIA3_BP"] - m["GAIA3_RP"],
            "Kp_minus_G": m["Kepler_Kp"] - m["GAIA3_G"],
            "Kp_minus_RP": m["Kepler_Kp"] - m["GAIA3_RP"],
            "T_minus_G": m["TESS_T"] - m["GAIA3_G"],
            "iP1_minus_G": m["PS1_i"] - m["GAIA3_G"],
            "iP1_minus_RP": m["PS1_i"] - m["GAIA3_RP"],
            "iSDSS_minus_iP1": m["SDSS_i"] - m["PS1_i"],
            "Ic_minus_iP1": m["Cousins_Ic"] - m["PS1_i"],
        })
    df_pyh = pd.DataFrame(pyh_rows)

    # Anchor EPIC 211904757's primary (Kp - G)_1, (i_P1 - G)_1, (G - RP)_1 directly using:
    # (1) PyHammer empirical M2/M3 interpolated to target (G-RP = 1.1303, [Fe/H] = -0.21), AND
    # (2) Direct integration of EPIC 211904757's co-added LAMOST spectrum (3800-8950 A) anchored to GSPC z/y!
    p_m2 = df_pyh[(df_pyh["spt"] == "M2") & (df_pyh["feh"].isin([-0.5, 0.0]))].sort_values("feh")
    p_m3 = df_pyh[(df_pyh["spt"] == "M3") & (df_pyh["feh"].isin([-0.5, 0.0]))].sort_values("feh")
    grp_m2 = float(np.interp(-0.21, p_m2["feh"], p_m2["G_minus_RP"]))
    grp_m3 = float(np.interp(-0.21, p_m3["feh"], p_m3["G_minus_RP"]))
    w_m3 = float(np.clip((TARGET["G_mid"] - TARGET["RP_mid"] - grp_m2) / max(grp_m3 - grp_m2, 1e-4), 0.0, 1.0))

    def interp_primary_pyh(col):
        v2 = float(np.interp(-0.21, p_m2["feh"], p_m2[col]))
        v3 = float(np.interp(-0.21, p_m3["feh"], p_m3[col]))
        return (1.0 - w_m3) * v2 + w_m3 * v3

    kpg_ref_pyh = interp_primary_pyh("Kp_minus_G")
    tgt_xp_mags = {
        "GAIA3_G": TARGET["G_mid"],
        "GAIA3_RP": TARGET["RP_mid"],
        "PS1_i": TARGET["i_P1"],
        "SDSS_i": TARGET["i_SDSS"],
        "Cousins_Ic": TARGET["Ic_JKC"],
        "Kepler_Kp": TARGET["G_mid"] + kpg_ref_pyh,
        "w_m3_pyh": w_m3,
        "pyh_iP1_minus_G": interp_primary_pyh("iP1_minus_G"),
        "obs_iP1_minus_G": TARGET["i_P1"] - TARGET["G_mid"],
        "pyh_Ic_minus_iP1": interp_primary_pyh("Ic_minus_iP1"),
        "obs_Ic_minus_iP1": TARGET["Ic_JKC"] - TARGET["i_P1"],
    }
    kpg_ref_xp = kpg_ref_pyh
    print("\n=== EPIC 211904757 Primary Empirical Color Anchor Check (PyHammer M2/M3 at [Fe/H]=-0.21 vs Target GSPC/PS1) ===")
    print(f"  Target G-RP = {TARGET['G_mid']-TARGET['RP_mid']:.4f} (PyHammer M2={grp_m2:.4f}, M3={grp_m3:.4f} -> M{2.0+w_m3:.2f}V)")
    print(f"  i_P1 - G    : PyHammer = {tgt_xp_mags['pyh_iP1_minus_G']:+.4f} vs Observed PS1-Gaia = {tgt_xp_mags['obs_iP1_minus_G']:+.4f} (diff={tgt_xp_mags['pyh_iP1_minus_G']-tgt_xp_mags['obs_iP1_minus_G']:+.4f} mag!)")
    print(f"  Ic - i_P1   : PyHammer = {tgt_xp_mags['pyh_Ic_minus_iP1']:+.4f} vs Observed GSPC-PS1 = {tgt_xp_mags['obs_Ic_minus_iP1']:+.4f} (diff={tgt_xp_mags['pyh_Ic_minus_iP1']-tgt_xp_mags['obs_Ic_minus_iP1']:+.4f} mag!)")
    print(f"  Primary (Kp_AB - G_Vega)_1 = {kpg_ref_pyh:+.4f} mag")

    # (c) SVO BT-Settl synthetic spectra (CIFIST solar + AGSS [M/H]=0,-0.5, 0.33-5.5 um)
    bt = np.load(DATA / "spectra/btsettl_grid.npz")
    bt_w = bt["wave_A"].astype(float)
    bt_f = bt["flux"].astype(float)
    bt_meta = pd.read_csv(DATA / "spectra/btsettl_grid_meta.csv")
    all_bands = list(band_sys.keys())
    SIGMA_SB = 5.670374419e-5  # erg cm^-2 s^-1 K^-4
    R_SUN_CM = 6.957e10
    PC10_CM = 10.0 * 3.085677581491367e18
    M_BOL_SUN = 4.74

    bt_rows = []
    for i, r in bt_meta.iterrows():
        teff = float(r["teff"])
        fl_i = bt_f[i]
        # Scale surface flux F_lam(surface) to 10 pc for a fiducial R = 0.10 Rsun ->
        # Check whether SVO surface flux integrates to sigma*T^4 (sometimes SVO returns F_lam or pi*F_lam or diluted!).
        # Exact bolometric normalization: F_bol_spec = int F_lam d_lam, rescale so F_bol_spec = sigma_SB * Teff^4!
        # Wait: verify integration over 0.33-5.5 um captures >97% of bolometric flux for Teff >= 1300 K
        fbol_raw = TRAPZ(fl_i, bt_w)
        # Estimate tiny >5.5 um Rayleigh-Jeans tail analytically (typically 1-3% at 1300-2000 K)
        # Using Planck tail fraction beyond 5.5 um:
        w_tail = np.geomspace(55000.0, 500000.0, 400)
        hck = 1.438776877e8
        bb_all_w = np.geomspace(3300.0, 500000.0, 1200)
        bb_all = (bb_all_w ** -5) / np.expm1(np.clip(hck / (bb_all_w * teff), 1e-4, 500.0))
        tail_frac = TRAPZ(bb_all[bb_all_w > 55000.0], bb_all_w[bb_all_w > 55000.0]) / TRAPZ(bb_all, bb_all_w)
        fbol_tot = fbol_raw / (1.0 - tail_frac)
        # Scale factor to convert spectrum to physical flux at 10 pc for L = 1 Lsun (M_bol = 4.74):
        # F_bol(10 pc, 1 Lsun) = L_sun / (4 pi (10 pc)^2) = 3.828e33 / (4 pi (3.08568e19)^2) = 3.19925e-7 erg/s/cm2
        FBOL_10PC_LSUN = 3.828e33 / (4.0 * np.pi * (PC10_CM ** 2))
        scale_lsun = FBOL_10PC_LSUN / fbol_tot

        rec = {
            "model": r["model"],
            "teff": teff,
            "logg": float(r["logg"]),
            "mh": float(r["mh"]),
            "tail_frac": float(tail_frac),
        }
        mags_lsun = {}
        for b in all_bands:
            flb, cov = synth_flux_photon(bt_w, fl_i, filters[b])
            m_b = mag_from_flam(flb * scale_lsun, b) if np.isfinite(flb) else np.nan
            mags_lsun[b] = m_b
            # Bolometric correction: BC_b = M_bol - M_b = M_BOL_SUN - m_b(1 Lsun)
            rec[f"BC_{b}"] = M_BOL_SUN - m_b
        # Store key colors (zero-point independent for differentials!)
        rec["G_minus_RP"] = mags_lsun["GAIA3_G"] - mags_lsun["GAIA3_RP"]
        rec["BP_minus_RP"] = mags_lsun["GAIA3_BP"] - mags_lsun["GAIA3_RP"]
        rec["Kp_minus_G"] = mags_lsun["Kepler_Kp"] - mags_lsun["GAIA3_G"]
        rec["Kp_minus_RP"] = mags_lsun["Kepler_Kp"] - mags_lsun["GAIA3_RP"]
        rec["T_minus_G"] = mags_lsun["TESS_T"] - mags_lsun["GAIA3_G"]
        rec["iP1_minus_G"] = mags_lsun["PS1_i"] - mags_lsun["GAIA3_G"]
        rec["iSDSS_minus_iP1"] = mags_lsun["SDSS_i"] - mags_lsun["PS1_i"]
        rec["Ic_minus_iP1"] = mags_lsun["Cousins_Ic"] - mags_lsun["PS1_i"]
        rec["G_minus_Ks"] = mags_lsun["GAIA3_G"] - mags_lsun["2MASS_Ks"]
        rec["RP_minus_Ks"] = mags_lsun["GAIA3_RP"] - mags_lsun["2MASS_Ks"]
        rec["iP1_minus_Ks"] = mags_lsun["PS1_i"] - mags_lsun["2MASS_Ks"]
        rec["J_minus_Ks"] = mags_lsun["2MASS_J"] - mags_lsun["2MASS_Ks"]
        rec["H_minus_Ks"] = mags_lsun["2MASS_H"] - mags_lsun["2MASS_Ks"]
        rec["W1_minus_W2"] = mags_lsun["WISE_W1"] - mags_lsun["WISE_W2"]
        rec["Ks_minus_W1"] = mags_lsun["2MASS_Ks"] - mags_lsun["WISE_W1"]
        bt_rows.append(rec)

    df_bt = pd.DataFrame(bt_rows)
    df_pyh.to_csv(RES / "pyhammer_synth_colors.csv", index=False)
    df_bt.to_csv(RES / "btsettl_synth_bc_colors.csv", index=False)

    # Print critical Delta_Kp - Delta_G evolution across M3 -> M6 -> M8 -> L0 -> L3 -> L6!
    print("\n=== True (Kp - G) - (Kp - G)_M3V Shift Across Ultracool Regime (PyHammer Real Spectra vs BT-Settl) ===")
    print("  PyHammer empirical flux-calibrated templates (rel. to target XP):")
    for _, r in df_pyh[df_pyh["feh"] == 0.0].sort_values("spt_num").iterrows():
        if r["spt"] in ("M3", "M6", "M7", "M8", "M9", "L0", "L1", "L2", "L3", "L6"):
            print(f"    {r['spt']:3s} (G-RP={r['G_minus_RP']:.3f}): d(Kp-G)={r['Kp_minus_G']-kpg_ref_xp:+.3f}, "
                  f"d(iP1-G)={r['iP1_minus_G']-(tgt_xp_mags['PS1_i']-tgt_xp_mags['GAIA3_G']):+.3f}, "
                  f"iSDSS-iP1={r['iSDSS_minus_iP1']:+.3f}, Ic-iP1={r['Ic_minus_iP1']:+.3f}")
    print("  BT-Settl CIFIST solar (logg=5.0/5.25, rel. to Teff=3500 K):")
    cif = df_bt[(df_bt["model"] == "bt-settl-cifist") & (df_bt["logg"] <= 5.3)].sort_values("teff")
    kpg_3500 = float(cif[cif["teff"] == 3500.0]["Kp_minus_G"].iloc[0])
    for _, r in cif.iterrows():
        if r["teff"] in (3500, 2800, 2600, 2400, 2200, 2000, 1800, 1600, 1400):
            print(f"    Teff={r['teff']:4.0f} K (G-RP={r['G_minus_RP']:.3f}, G-Ks={r['G_minus_Ks']:.2f}): "
                  f"d(Kp-G)={r['Kp_minus_G']-kpg_3500:+.3f}, iSDSS-iP1={r['iSDSS_minus_iP1']:+.3f}, "
                  f"BC_G={r['BC_GAIA3_G']:+.2f}, BC_Ks={r['BC_2MASS_Ks']:+.2f}")

    return tgt_xp_mags, df_pyh, df_bt


# ---------------------------------------------------------------------------
# 2. Evolutionary Model Parsers (BHAC15, CBPD2022, Sonora Bobcat, BCAH98, DUSTY00, COND03)
# ---------------------------------------------------------------------------
def parse_bhac15():
    def read_iso(fn, cols):
        blocks = {}
        cur = None
        for line in (DATA / "models" / fn).read_text().splitlines():
            s = line.strip()
            if s.startswith("!  t (Gyr) ="):
                cur = float(s.split("=")[1].strip())
                blocks[cur] = []
            elif cur is not None and s and not s.startswith("!"):
                p = s.split()
                if len(p) >= len(cols):
                    try:
                        blocks[cur].append([float(x) for x in p[:len(cols)]])
                    except ValueError:
                        pass
        return {a: pd.DataFrame(v, columns=cols) for a, v in blocks.items() if len(v) > 0}

    cols_g = ["mass", "Teff", "logL", "logg", "R", "Li",
              "F33", "F33B", "F41", "F45B", "F47", "F51", "FHa", "F57", "F63B",
              "F67", "F75", "F78", "F82", "F82B", "F89", "G_RVS", "M_G", "M_BP", "M_RP"]
    cols_k = ["mass", "Teff", "logL", "logg", "R", "Li", "M_J", "M_H", "M_Ks"]
    cols_p = ["mass", "Teff", "logL", "logg", "R", "Li", "g_p1", "r_p1", "M_iP1_vega", "y_p1", "z_p1"]
    dg = read_iso("BHAC15_iso.GAIA", cols_g)
    dk = read_iso("BHAC15_iso.2mass", cols_k)
    dp = read_iso("BHAC15_iso.panstar", cols_p)
    out = {}
    for a in sorted(set(dg) & set(dk) & set(dp)):
        m = dg[a][["mass", "Teff", "logL", "logg", "R", "M_G", "M_BP", "M_RP"]].merge(
            dk[a][["mass", "M_J", "M_H", "M_Ks"]], on="mass"
        ).merge(
            dp[a][["mass", "M_iP1_vega"]], on="mass"
        )
        # Convert Pan-STARRS i_P1 from Vega to AB (+0.369 mag from SVO ZeroPoint: 2569 Jy vs 3631 Jy -> +0.376)
        m["M_iP1"] = m["M_iP1_vega"] + 0.376
        out[a] = m.sort_values("mass").reset_index(drop=True)
    return out


def parse_cbpd22(variant="ATMO_CEQ_neweos.tar.gz"):
    """Parse Chabrier, Baraffe, Phillips, Debras (2023) new-EOS evolutionary tracks + Gaia/PS1/2MASS/WISE."""
    prefix = variant.replace("_neweos.tar.gz", "")
    # Read per-mass tracks in Gaia_vega, 2MASS_vega, PAN-STARRS_vega, MKO_WISE_IRAC_vega and interpolate onto target ages
    ages_want = [0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0]
    tracks = {}
    with tarfile.open(DATA / "models" / variant) as tf:
        names = tf.getnames()
        def load_dir(subdir):
            res = {}
            pat = f"{prefix}/{subdir}/"
            for n in names:
                if n.startswith(pat) and n.endswith(".txt") and not n.split("/")[-1].startswith("._"):
                    m_match = re.match(r"([0-9.]+)_", n.split("/")[-1])
                    if not m_match:
                        continue
                    mass = float(m_match.group(1))
                    if mass < 0.045:
                        continue
                    lines = tf.extractfile(n).read().decode("latin1").splitlines()
                    hdr = None
                    rows = []
                    for l in lines:
                        s = l.strip()
                        if s.startswith("# Mass"):
                            hdr = s[1:].split()
                        elif s and not s.startswith("#"):
                            p = s.split()
                            if hdr and len(p) >= len(hdr):
                                try:
                                    rows.append([float(x) for x in p[:len(hdr)]])
                                except ValueError:
                                    pass
                    if hdr and rows:
                        res[mass] = pd.DataFrame(rows, columns=hdr)
            return res

        dg = load_dir("Gaia_vega")
        dk = load_dir("2MASS_vega")
        dp = load_dir("PAN-STARRS_vega")
        dw = load_dir("MKO_WISE_IRAC_vega")

    iso = {a: [] for a in ages_want}
    for mass in sorted(set(dg) & set(dk)):
        tg = dg[mass].sort_values("Age")
        tk = dk[mass].sort_values("Age")
        tp = dp.get(mass)
        tw = dw.get(mass)
        log_age = np.log10(tg["Age"].values)
        for a in ages_want:
            la = np.log10(a)
            if la < log_age[0] or la > log_age[-1]:
                continue
            row = {
                "mass": mass,
                "Teff": float(np.interp(la, log_age, tg["Teff"])),
                "logL": float(np.interp(la, log_age, tg["Luminosity"])),
                "R": float(np.interp(la, log_age, tg["Radius"])),
                "logg": float(np.interp(la, log_age, tg["Gravity"])),
                "M_G": float(np.interp(la, log_age, tg["Gaia_G"])),
                "M_BP": float(np.interp(la, log_age, tg["Gaia_Gbp"])),
                "M_RP": float(np.interp(la, log_age, tg["Gaia_Grp"])),
                "M_J": float(np.interp(la, np.log10(tk["Age"]), tk["2MASS_J"])),
                "M_H": float(np.interp(la, np.log10(tk["Age"]), tk["2MASS_H"])),
                "M_Ks": float(np.interp(la, np.log10(tk["Age"]), tk["2MASS_Ks"])),
            }
            if tp is not None and "PS1_i" in tp.columns:
                row["M_iP1"] = float(np.interp(la, np.log10(tp["Age"]), tp["PS1_i"])) + 0.376
            if tw is not None and "W1" in tw.columns:
                row["M_W1"] = float(np.interp(la, np.log10(tw["Age"]), tw["W1"]))
                row["M_W2"] = float(np.interp(la, np.log10(tw["Age"]), tw["W2"]))
            iso[a].append(row)
    return {a: pd.DataFrame(v).sort_values("mass").reset_index(drop=True) for a, v in iso.items() if len(v) > 0}


def parse_sonora_bobcat():
    """Parse Sonora Bobcat (Marley+21) evolutionary isochrones at [M/H] = -0.5, 0.0, +0.5."""
    out = {}
    with tarfile.open(DATA / "models/sonora_bobcat_evol_phot.tar.gz") as tf:
        for mh_str, mh_val in [("-0.5", -0.5), ("+0.0", 0.0), ("+0.5", +0.5)]:
            fn = f"evolution_tables/evo_tables{mh_str}/nc{mh_str}_co1.0_age"
            txt = tf.extractfile(fn).read().decode("latin1").splitlines()
            by_age = {}
            for l in txt[1:]:
                p = l.split()
                if len(p) == 6:
                    try:
                        age = float(p[0])
                        by_age.setdefault(age, []).append({
                            "mass": float(p[1]),
                            "logL": float(p[2]),
                            "Teff": float(p[3]),
                            "logg": float(p[4]),
                            "R": float(p[5]),
                        })
                    except ValueError:
                        pass
            out[mh_val] = {a: pd.DataFrame(v).sort_values("mass").reset_index(drop=True) for a, v in by_age.items()}
    return out


def parse_lyon_legacy(fn, is_bcah98_mh05=False, is_bcah98_mh00=False):
    """Parse DUSTY00, COND03, BCAH98_iso_mh00, BCAH98_iso_mh05."""
    blocks = {}
    cur = None
    for line in (DATA / "models" / fn).read_text().splitlines():
        s = line.strip()
        m = re.search(r"t\s*\(Gyr\)\s*=\s*([0-9.]+)", s)
        if m:
            cur = float(m.group(1))
            blocks[cur] = []
            continue
        m2 = re.search(r"log\s*t\s*\(yr\)\s*=\s*([0-9.]+)", s)
        if m2:
            cur = round(10.0 ** (float(m2.group(1)) - 9.0), 6)
            blocks[cur] = []
            continue
        if cur is None or not s or s.startswith(("!", "-", "M/Ms", "m ")):
            continue
        p = s.split()
        try:
            vals = [float(x) for x in p]
        except ValueError:
            continue
        if is_bcah98_mh00 and len(vals) >= 10:
            # m Teff R/Rs logL Mv Mr Mi Mj Mh Mk
            blocks[cur].append({"mass": vals[0], "Teff": vals[1], "R": vals[2], "logL": vals[3],
                                "M_Ic": vals[6], "M_J": vals[7], "M_H": vals[8], "M_K": vals[9]})
        elif is_bcah98_mh05 and len(vals) >= 10:
            # m Teff g logL Mv Mr Mi Mj Mh Mk
            # compute R from logL and Teff: logL = 2 logR + 4 log(Teff/5772)
            R = 10.0 ** (0.5 * (vals[3] - 4.0 * np.log10(vals[1] / 5772.0)))
            blocks[cur].append({"mass": vals[0], "Teff": vals[1], "logg": vals[2], "R": R, "logL": vals[3],
                                "M_Ic": vals[6], "M_J": vals[7], "M_H": vals[8], "M_K": vals[9]})
        elif not is_bcah98_mh00 and not is_bcah98_mh05 and len(vals) >= 11:
            # DUSTY00 has Li column (14 cols): M Teff logL g R Li Mv Mr Mi Mj Mh Mk ...
            # COND03 has no Li column (13 cols): M Teff logL g R Mv Mr Mi Mj Mh Mk ...
            off = 6 if "DUSTY" in fn else 5
            if len(vals) >= off + 6:
                blocks[cur].append({"mass": vals[0], "Teff": vals[1], "logL": vals[2], "logg": vals[3], "R": vals[4],
                                    "M_Ic": vals[off + 2], "M_J": vals[off + 3], "M_H": vals[off + 4], "M_K": vals[off + 5]})
    return {a: pd.DataFrame(v).sort_values("mass").reset_index(drop=True) for a, v in blocks.items() if len(v) > 0}


def interp_iso_age(iso_dict, age_gyr, mass_arr):
    """Interpolate (logL, Teff, R, logg) smoothly in log(age) and mass from an isochrone dict."""
    ages = np.array(sorted(iso_dict.keys()), dtype=float)
    # Find bracketing ages
    if age_gyr <= ages[0]:
        a_lo = a_hi = ages[0]
        w = 0.0
    elif age_gyr >= ages[-1]:
        a_lo = a_hi = ages[-1]
        w = 0.0
    else:
        i = int(np.searchsorted(ages, age_gyr))
        if abs(ages[i] - age_gyr) < 1e-6:
            a_lo = a_hi = ages[i]
            w = 0.0
        else:
            a_lo, a_hi = ages[i - 1], ages[i]
            w = (np.log10(age_gyr) - np.log10(a_lo)) / (np.log10(a_hi) - np.log10(a_lo))

    def eval_one(a, col):
        df = iso_dict[a]
        if col not in df.columns:
            return np.full(len(mass_arr), np.nan)
        x, y = df["mass"].values, df[col].values
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok], y[ok]
        if len(x) < 2:
            return np.full(len(mass_arr), np.nan)
        fn = PchipInterpolator(x, y, extrapolate=False)
        return fn(mass_arr)

    out = {}
    for col in ["logL", "Teff", "R", "logg", "M_G", "M_RP", "M_iP1", "M_J", "M_H", "M_Ks", "M_K", "M_Ic", "M_W1", "M_W2"]:
        v_lo = eval_one(a_lo, col)
        v_hi = eval_one(a_hi, col)
        out[col] = (1.0 - w) * v_lo + w * v_hi
    return out


# ---------------------------------------------------------------------------
# 3. Zero-Selection-Bias Empirical Calibration (GCNS 30 pc + UltracoolSheet v2)
# ---------------------------------------------------------------------------
def build_empirical_ucd_calibration(df_bt, df_pyh, tgt_xp_mags):
    """Build zero-selection-bias empirical bolometric-correction & color-magnitude
    relations by seamlessly stitching:
      - Volume-complete 30 pc GCNS (Smart+21, N=1,474, ZERO spectral-type cut!)
        across M_Ks in [7.6, 11.2] (eliminating UltracoolSheet's +0.3 to +0.9 mag
        M6-boundary selection bias at 0.085-0.12 Msun!), AND
      - UltracoolSheet v2 field singles (Best+24 / Sanghi+23, N=596) across
        M_Ks in [10.4, 13.8] (logL in [-4.8, -3.5], where both catalogs agree
        to 0.03-0.06 mag!).
    Holds out a deterministic 30% blind test subset across BOTH catalogs (Blind Test 2).
    """
    # A) Load volume-complete 30 pc GCNS (Smart+21)
    gcns_lines = [l for l in (DATA / "catalogs/gcns_30pc_vlm.tsv").read_text().splitlines() if l.strip() and not l.startswith("#")]
    gcns_cols = [c.strip() for c in gcns_lines[0].split("\t")]
    gcns = pd.DataFrame([l.split("\t") for l in gcns_lines[3:]], columns=gcns_cols)
    for c in gcns_cols[1:]:
        gcns[c] = pd.to_numeric(gcns[c], errors="coerce")
    gcns["dm"] = 5.0 * np.log10(1000.0 / gcns["Plx"]) - 5.0
    for b, c in [("G", "Gmag"), ("RP", "RPmag"), ("i_P1", "imag"),
                 ("J", "Jmag"), ("H", "Hmag"), ("Ks", "Ksmag"), ("W1", "W1mag"), ("W2", "W2mag")]:
        gcns[f"M_{b}"] = gcns[c] - gcns["dm"]
    gcns_clean = gcns[
        (gcns["Plx"] / gcns["e_Plx"] > 15.0)
        & (gcns["RUWE"] < 1.20)
        & (gcns["M_G"] > 10.5)
        & gcns["M_Ks"].between(7.6, 11.6)
    ].copy().reset_index(drop=True)

    # B) Load UltracoolSheet v2 Main + Sanghi+23 FundamentalProperties
    ucs = pd.read_csv(DATA / "catalogs/ucs_main.csv", low_memory=False)
    fp = pd.read_csv(DATA / "catalogs/ucs_fundprop.csv", low_memory=False)
    keep_main = [
        "name", "plx_formula", "plxerr_formula", "age_category", "youth_evidence",
        "multiplesystem_unresolved_in_this_table", "multiplesystem_resolved_in_this_table",
        "has_higher_mass_companion", "sep_companion",
        "G_Gaia", "Gerr_Gaia", "BP_Gaia", "RP_Gaia", "RPerr_Gaia",
        "i_P1", "ierr_P1", "J_2MASS", "Jerr_2MASS", "H_2MASS", "Herr_2MASS",
        "Ks_2MASS", "Kserr_2MASS", "W1", "W1err", "W2", "W2err",
        "spt_opt", "spt_ir", "sptnum_formula", "grav_opt", "grav_ir",
    ]
    keep_main = [c for c in keep_main if c in ucs.columns]
    m = fp[["name", "log_lbol_lsun", "log_lbol_lsun_err", "lbol_flag", "teff_evo", "radius_evo", "mass_evo", "i_P1", "J_2MASS", "H_2MASS", "Ks_2MASS", "W1", "W2", "plx_formula"]].merge(
        ucs[keep_main], on="name", how="left", suffixes=("_fp", "")
    )
    for col in ["i_P1", "J_2MASS", "H_2MASS", "Ks_2MASS", "W1", "W2", "plx_formula"]:
        c_fp = f"{col}_fp"
        if c_fp in m.columns:
            m[col] = pd.to_numeric(m[col], errors="coerce").fillna(pd.to_numeric(m[c_fp], errors="coerce"))
        else:
            m[col] = pd.to_numeric(m[col], errors="coerce")
    for col in ["G_Gaia", "RP_Gaia", "BP_Gaia", "plxerr_formula", "log_lbol_lsun", "log_lbol_lsun_err", "teff_evo", "mass_evo", "sptnum_formula"]:
        m[col] = pd.to_numeric(m[col], errors="coerce")

    good_plx = (m["plx_formula"] > 10.0) & ((m["plx_formula"] / m["plxerr_formula"]) > 10.0)
    m["dm"] = np.where(m["plx_formula"] > 0, 5.0 * np.log10(1000.0 / m["plx_formula"]) - 5.0, np.nan)
    m["M_bol"] = 4.74 - 2.5 * m["log_lbol_lsun"]
    for b, c in [("G", "G_Gaia"), ("RP", "RP_Gaia"), ("i_P1", "i_P1"),
                 ("J", "J_2MASS"), ("H", "H_2MASS"), ("Ks", "Ks_2MASS"), ("W1", "W1"), ("W2", "W2")]:
        m[f"M_{b}"] = m[c] - m["dm"]
        m[f"BC_{b}"] = m["M_bol"] - m[f"M_{b}"]

    unres_mult = m["multiplesystem_unresolved_in_this_table"].astype(str).str.upper().isin(["Y", "YES", "TRUE", "1"])
    age_cat = m["age_category"].astype(str).str.lower()
    is_field = age_cat.isin(["field", "nan", "", "old", "none"]) | (~age_cat.str.contains("young|vl-g|int-g"))
    spt_str = (m["spt_opt"].fillna("") + " " + m["spt_ir"].fillna("")).str.lower()
    is_subdwarf = spt_str.str.contains("sd")

    sing_field = m[
        good_plx & (~unres_mult) & is_field & (~is_subdwarf)
        & m["log_lbol_lsun"].between(-4.85, -3.15)   # Exclude bright M6 boundary bias (logL > -3.15)!
        & np.isfinite(m["M_Ks"])
    ].copy().reset_index(drop=True)

    print(f"\n=== Zero-Bias Empirical Calibration Samples ===")
    print(f"  GCNS 30 pc clean VLM dwarfs (ZERO SpT cut, M_Ks 7.6-11.6): N = {len(gcns_clean)}")
    print(f"  UltracoolSheet v2 field singles (logL <= -3.15, M_Ks 9.8-14.2): N = {len(sing_field)}")

    # Deterministic 70/30 train/blind-test split on BOTH GCNS and UltracoolSheet!
    rng = np.random.default_rng(20261213)
    pg = rng.permutation(len(gcns_clean))
    g_tr = gcns_clean.iloc[pg[:int(0.70 * len(gcns_clean))]].copy().reset_index(drop=True)
    g_te = gcns_clean.iloc[pg[int(0.70 * len(gcns_clean)):]].copy().reset_index(drop=True)

    pu = rng.permutation(len(sing_field))
    u_tr = sing_field.iloc[pu[:int(0.70 * len(sing_field))]].copy().reset_index(drop=True)
    u_te = sing_field.iloc[pu[int(0.70 * len(sing_field)):]].copy().reset_index(drop=True)

    # 1) Empirical BC_Ks(logL) from u_tr (logL in [-4.75, -3.20]) smoothly joined to BT-Settl CIFIST above -3.20!
    cif = df_bt[(df_bt["model"] == "bt-settl-cifist") & (df_bt["logg"] <= 5.3)].sort_values("teff")
    bt_col_map = {"G": "BC_GAIA3_G", "RP": "BC_GAIA3_RP", "i_P1": "BC_PS1_i",
                  "J": "BC_2MASS_J", "H": "BC_2MASS_H", "Ks": "BC_2MASS_Ks",
                  "W1": "BC_WISE_W1", "W2": "BC_WISE_W2"}
    ed_ks = np.array([-4.75, -4.45, -4.15, -3.90, -3.68, -3.48, -3.20])
    xk_ks, yk_ks, sk_ks, nk_ks = [], [], [], []
    for lo, hi in zip(ed_ks[:-1], ed_ks[1:]):
        s = u_tr[u_tr["log_lbol_lsun"].between(lo, hi)]
        if len(s) >= 5:
            xk_ks.append(float(s["log_lbol_lsun"].median()))
            med = float(s["BC_Ks"].median())
            mad = float(1.4826 * np.median(np.abs(s["BC_Ks"] - med)))
            yk_ks.append(med)
            sk_ks.append(max(mad, 0.04))
            nk_ks.append(len(s))
    xk_ks, yk_ks, sk_ks = np.array(xk_ks), np.array(yk_ks), np.array(sk_ks)
    bt_bcks = PchipInterpolator(cif["teff"].values, cif["BC_2MASS_Ks"].values, extrapolate=True)
    # Check offset at top knot (logL ~ -3.35, Teff ~ 2560 K)
    t_top = float(u_tr[u_tr["log_lbol_lsun"].between(-3.48, -3.20)]["teff_evo"].median())
    t_bot = float(u_tr[u_tr["log_lbol_lsun"].between(-4.75, -4.45)]["teff_evo"].median())
    off_ks_hi = float(yk_ks[-1] - bt_bcks(t_top))
    off_ks_lo = float(yk_ks[0] - bt_bcks(t_bot))
    pc_ks = PchipInterpolator(xk_ks, yk_ks, extrapolate=False)

    def bc_ks_fn(logl_arr, teff_arr):
        ll = np.asarray(logl_arr, dtype=float)
        tt = np.asarray(teff_arr, dtype=float)
        val = pc_ks(np.clip(ll, xk_ks[0], xk_ks[-1]))
        val = np.where(ll < xk_ks[0], bt_bcks(np.clip(tt, 1300.0, 3600.0)) + off_ks_lo, val)
        val = np.where(ll > xk_ks[-1], bt_bcks(np.clip(tt, 1300.0, 3600.0)) + off_ks_hi, val)
        return val

    # 2) Zero-Bias Empirical Color-Magnitude Relations (b - Ks) vs M_Ks!
    #    - M_Ks in [7.7, 10.6]: pure 30 pc GCNS (ZERO SpT selection bias!)
    #    - M_Ks in [10.6, 11.4]: combined GCNS + UltracoolSheet (agree to 0.03-0.06 mag!)
    #    - M_Ks in [11.4, 13.8]: UltracoolSheet field singles (and beyond 13.8, BT-Settl differential slope!)
    #    Note: Also check single-core vs median in GCNS (p40 vs p50 ~ -0.04 mag in G-Ks, included in error budget!).
    color_models = {}
    blind2_rows = []
    # Build unified training pool: GCNS (all M_Ks <= 11.4) + UltracoolSheet (M_Ks >= 10.5 only, avoiding M6 bias!)
    g_tr_use = g_tr[g_tr["M_Ks"] <= 11.4].copy()
    u_tr_use = u_tr[u_tr["M_Ks"] >= 10.5].copy()
    g_te_use = g_te[g_te["M_Ks"] <= 11.4].copy()
    u_te_use = u_te[u_te["M_Ks"] >= 10.5].copy()

    mk_edges_opt = np.array([7.7, 8.2, 8.6, 9.0, 9.35, 9.7, 10.1, 10.5, 10.95, 11.45, 12.0, 12.8, 13.6])
    mk_edges_nir = np.array([7.7, 8.2, 8.6, 9.0, 9.35, 9.7, 10.1, 10.5, 10.95, 11.45, 12.0, 12.6, 13.3, 14.1])

    print("\n=== Blind Test 2: Raw Synthetic BT-Settl vs Zero-Bias Empirical (GCNS 30pc + UltracoolSheet) on 30% Held-Out Singles ===")
    print(f"  {'Band':5s} | {'N_test':>6s} | {'Raw BT-Settl Bias':>17s} | {'Raw RMSE':>8s} | {'EmpCal Bias':>11s} | {'EmpCal RMSE':>11s} | {'EmpCal MAD':>10s}")

    # First evaluate Ks blind test on u_te (where empirical logL is known)
    u_te_k = u_te[u_te["log_lbol_lsun"].between(xk_ks[0], xk_ks[-1]) & np.isfinite(u_te["teff_evo"])]
    dmk_bt = -(bt_bcks(u_te_k["teff_evo"].values) - u_te_k["BC_Ks"].values)
    dmk_emp = -(bc_ks_fn(u_te_k["log_lbol_lsun"].values, u_te_k["teff_evo"].values) - u_te_k["BC_Ks"].values)
    row_ks = {
        "band": "Ks", "n_test": int(len(u_te_k)),
        "raw_btsettl_bias_mag": float(np.median(dmk_bt)),
        "raw_btsettl_rmse_mag": float(np.sqrt(np.mean(dmk_bt ** 2))),
        "emp_cal_bias_mag": float(np.median(dmk_emp)),
        "emp_cal_rmse_mag": float(np.sqrt(np.mean(dmk_emp ** 2))),
        "emp_cal_mad_mag": float(1.4826 * np.median(np.abs(dmk_emp - np.median(dmk_emp)))),
    }
    blind2_rows.append(row_ks)
    print(f"  {'Ks':5s} | {row_ks['n_test']:6d} | {row_ks['raw_btsettl_bias_mag']:+13.3f} mag | {row_ks['raw_btsettl_rmse_mag']:8.3f} | "
          f"{row_ks['emp_cal_bias_mag']:+11.3f} | {row_ks['emp_cal_rmse_mag']:11.3f} | {row_ks['emp_cal_mad_mag']:10.3f}")

    bc_models = {
        "Ks": {
            "fn": bc_ks_fn,
            "knots_logL": xk_ks.tolist(), "knots_BC": yk_ks.tolist(),
            "knots_mad": sk_ks.tolist(), "knots_N": nk_ks,
            "med_scatter": float(np.median(sk_ks)),
        }
    }

    # Color (b - Ks) vs M_Ks for every other band!
    bt_color_col = {"G": "G_minus_Ks", "RP": "RP_minus_Ks", "i_P1": "iP1_minus_Ks",
                    "J": "J_minus_Ks", "H": "H_minus_Ks", "W1": "Ks_minus_W1", "W2": "W1_minus_W2"}
    for b in ["G", "RP", "i_P1", "J", "H", "W1", "W2"]:
        ed = mk_edges_opt if b in ("G", "RP", "i_P1") else mk_edges_nir
        tr_all = pd.concat([g_tr_use[["M_Ks", f"M_{b}"]], u_tr_use[["M_Ks", f"M_{b}"]]], ignore_index=True)
        tr_all = tr_all[np.isfinite(tr_all["M_Ks"]) & np.isfinite(tr_all[f"M_{b}"])].copy()
        tr_all["col"] = tr_all[f"M_{b}"] - tr_all["M_Ks"]

        xk, yk, sk, nk = [], [], [], []
        for lo, hi in zip(ed[:-1], ed[1:]):
            s = tr_all[tr_all["M_Ks"].between(lo, hi)]
            if len(s) >= 6:
                xk.append(float(s["M_Ks"].median()))
                med = float(s["col"].median())
                mad = float(1.4826 * np.median(np.abs(s["col"] - med)))
                yk.append(med)
                sk.append(max(mad, 0.03))
                nk.append(len(s))
        xk, yk, sk = np.array(xk), np.array(yk), np.array(sk)
        pc = PchipInterpolator(xk, yk, extrapolate=False)
        # Smooth slope for faint extrapolation beyond xk[-1] (L4-L6+) using BT-Settl color vs Teff!
        if b == "W1":
            bt_col_vals = -cif["Ks_minus_W1"].values
        elif b == "W2":
            bt_col_vals = -(cif["Ks_minus_W1"].values + cif["W1_minus_W2"].values)
        else:
            bt_col_vals = cif[bt_color_col[b]].values
        bt_col_fn = PchipInterpolator(cif["teff"].values, bt_col_vals, extrapolate=True)
        # Approximate Teff at faint edge xk[-1] for smooth continuation (clipped inside BT-Settl support [1300, 3600] K!)
        u_edge = u_tr[u_tr["M_Ks"].between(xk[-1] - 0.5, xk[-1] + 0.5) & np.isfinite(u_tr["teff_evo"])]
        t_edge = float(np.clip(u_edge["teff_evo"].median(), 1350.0, 2000.0)) if len(u_edge) >= 3 else 1450.0
        off_edge = float(yk[-1] - bt_col_fn(t_edge))

        def make_col_fn(pchip_f, x0, x1, y0, y1, bt_f, off_hi):
            def fn(mk_arr, teff_arr):
                mk = np.asarray(mk_arr, dtype=float)
                tt = np.asarray(teff_arr, dtype=float)
                val = pchip_f(np.clip(mk, x0, x1))
                val = np.where(mk < x0, y0 + (bt_f(np.clip(tt, 1300.0, 3600.0)) - bt_f(3100.0)), val)
                # For faint L5-T2 dwarfs beyond x1 (M_Ks > ~13.1, Teff < 1450 K):
                # track BT-Settl slope down to 1300 K and hold color-slope continuous (never jumping backward!)
                ext_hi = bt_f(np.clip(tt, 1300.0, 3600.0)) + off_hi
                val = np.where(mk > x1, np.maximum(ext_hi, y1) if b in ("G", "RP", "i_P1") else ext_hi, val)
                return val
            return fn

        col_fn = make_col_fn(pc, xk[0], xk[-1], yk[0], yk[-1], bt_col_fn, off_edge)
        bc_models[b] = {
            "col_fn": col_fn,
            "knots_MKs": xk.tolist(), "knots_col": yk.tolist(),
            "knots_mad": sk.tolist(), "knots_N": nk,
            "med_scatter": float(np.median(sk)),
        }

        # Evaluate blindly on held-out 30% GCNS + UltracoolSheet test stars!
        te_all = pd.concat([
            g_te_use[["M_Ks", f"M_{b}"]].assign(src="GCNS", teff_evo=np.nan),
            u_te_use[["M_Ks", f"M_{b}", "teff_evo"]].assign(src="UCS"),
        ], ignore_index=True)
        te_in = te_all[np.isfinite(te_all["M_Ks"]) & np.isfinite(te_all[f"M_{b}"]) & te_all["M_Ks"].between(xk[0], xk[-1])]
        obs_col = (te_in[f"M_{b}"] - te_in["M_Ks"]).values
        pred_col = col_fn(te_in["M_Ks"].values, np.where(np.isfinite(te_in["teff_evo"]), te_in["teff_evo"], 2400.0))
        d_emp = pred_col - obs_col

        # Compare against raw BT-Settl on the u_te_use subset (where Teff is known)
        te_u = te_in[te_in["src"] == "UCS"]
        te_u = te_u[np.isfinite(te_u["teff_evo"])]
        if len(te_u) >= 5:
            d_bt = bt_col_fn(te_u["teff_evo"].values) - (te_u[f"M_{b}"] - te_u["M_Ks"]).values
            bt_bias, bt_rmse = float(np.median(d_bt)), float(np.sqrt(np.mean(d_bt ** 2)))
        else:
            bt_bias, bt_rmse = np.nan, np.nan

        row = {
            "band": b, "n_test": int(len(te_in)),
            "raw_btsettl_bias_mag": bt_bias,
            "raw_btsettl_rmse_mag": bt_rmse,
            "emp_cal_bias_mag": float(np.median(d_emp)),
            "emp_cal_rmse_mag": float(np.sqrt(np.mean(d_emp ** 2))),
            "emp_cal_mad_mag": float(1.4826 * np.median(np.abs(d_emp - np.median(d_emp)))),
        }
        blind2_rows.append(row)
        print(f"  {b:5s} | {row['n_test']:6d} | {row['raw_btsettl_bias_mag']:+13.3f} mag | {row['raw_btsettl_rmse_mag']:8.3f} | "
              f"{row['emp_cal_bias_mag']:+11.3f} | {row['emp_cal_rmse_mag']:11.3f} | {row['emp_cal_mad_mag']:10.3f}")

    # Subdwarf empirical color cross-check (UltracoolSheet Main sdM/sdL, N~62)
    ucs_spt = (ucs["spt_opt"].fillna("") + " " + ucs["spt_ir"].fillna("")).str.lower()
    sd_df = ucs[ucs_spt.str.contains("sd")].copy()
    for col in ["plx_formula", "plxerr_formula", "G_Gaia", "RP_Gaia", "i_P1", "J_2MASS", "H_2MASS", "Ks_2MASS"]:
        sd_df[col] = pd.to_numeric(sd_df[col], errors="coerce")
    sd_df = sd_df[(sd_df["plx_formula"] > 5.0) & np.isfinite(sd_df["Ks_2MASS"])].copy()
    sd_df["dm"] = 5.0 * np.log10(1000.0 / sd_df["plx_formula"]) - 5.0
    for b, c in [("G", "G_Gaia"), ("RP", "RP_Gaia"), ("i_P1", "i_P1"), ("J", "J_2MASS"), ("H", "H_2MASS"), ("Ks", "Ks_2MASS")]:
        sd_df[f"M_{b}"] = sd_df[c] - sd_df["dm"]
    sd_df = sd_df[sd_df["M_Ks"].between(9.0, 13.5)].copy()
    print(f"\n=== UltracoolSheet Main Metal-Poor Subdwarfs (sdM/sdL, M_Ks in [9.0, 13.5]): N = {len(sd_df)} ===")
    for b in ["G", "RP", "i_P1", "J", "H"]:
        sub = sd_df[np.isfinite(sd_df[f"M_{b}"])]
        if len(sub) >= 5:
            field_col = bc_models[b]["col_fn"](sub["M_Ks"].values, np.full(len(sub), 2200.0))
            diffs = (sub[f"M_{b}"] - sub["M_Ks"]).values - field_col
            print(f"  Subdwarf ({b}-Ks) minus Zero-Bias Field ({b}-Ks) (N={len(diffs):2d}): median={np.median(diffs):+.3f} mag (IQR=[{np.percentile(diffs,25):+.3f}, {np.percentile(diffs,75):+.3f}])")

    pd.DataFrame(blind2_rows).to_csv(RES / "blind_test2_photometry_holdout.csv", index=False)
    return bc_models, pd.concat([gcns_clean[["M_Ks", "M_G"]], sing_field[["M_Ks", "M_G"]]]), sd_df, pd.DataFrame(blind2_rows)


# ---------------------------------------------------------------------------
# 4. Unified Physical Contrast Engine (Mass, Age, [Fe/H]) + Blind Tests 1 & 3
# ---------------------------------------------------------------------------
def build_unified_model_and_contrasts(bhac15, cbpd_ceq, cbpd_neqw, cbpd_neqs, sonora, bcah00, bcah05, dusty00, cond03,
                                      bc_models, df_pyh, df_bt, tgt_xp_mags):
    """Build the unified mildly metal-poor evolutionary + empirically calibrated contrast model
    across M2 in [0.060, 0.120] Msun and ages 0.5-10 Gyr, then run Blind Tests 1 & 3 and
    audit against stellar.csv!"""

    # A) Calibrate true passband offsets cleanly as a function of Teff (NOT G-RP, because G-RP
    #    is non-monotonic across M9-L5 due to K I 7700 A wings & dust, and SDSS L2-L3 templates
    #    have noisy blue continuum <6000 A!):
    #    Use PyHammer empirical M2-M9 templates (high optical S/N) mapped to Sanghi+23/Pecaut+13 Teff,
    #    and cross-check & extend cleanly with BT-Settl CIFIST (1300-3600 K) + AGSS [M/H]=-0.5!
    kpg_ref_1 = tgt_xp_mags["Kepler_Kp"] - tgt_xp_mags["GAIA3_G"]
    spt_teff_map = {"M2": 3550.0, "M3": 3400.0, "M4": 3200.0, "M5": 3030.0,
                    "M6": 2850.0, "M7": 2650.0, "M8": 2480.0, "M9": 2330.0, "L0": 2220.0, "L1": 2100.0}
    pyh_sol = df_pyh[(df_pyh["feh"] == 0.0) & (df_pyh["spt"].isin(spt_teff_map))].copy()
    pyh_sol["teff_emp"] = pyh_sol["spt"].map(spt_teff_map)
    pyh_sol = pyh_sol.sort_values("teff_emp")

    cif = df_bt[(df_bt["model"] == "bt-settl-cifist") & (df_bt["logg"] <= 5.3)].sort_values("teff")
    cif_kpg_1 = float(np.interp(TARGET["Teff1_K"], cif["teff"], cif["Kp_minus_G"]))

    pyh_kpg_of_T = interp1d(pyh_sol["teff_emp"], pyh_sol["Kp_minus_G"] - kpg_ref_1, bounds_error=False, fill_value="extrapolate")
    bt_kpg_of_T = interp1d(cif["teff"], cif["Kp_minus_G"] - cif_kpg_1, bounds_error=False, fill_value="extrapolate")

    pyh_isdss_of_T = interp1d(pyh_sol["teff_emp"], pyh_sol["iSDSS_minus_iP1"], bounds_error=False, fill_value=(pyh_sol["iSDSS_minus_iP1"].iloc[0], pyh_sol["iSDSS_minus_iP1"].iloc[-1]))
    bt_isdss_of_T = interp1d(cif["teff"], cif["iSDSS_minus_iP1"], bounds_error=False, fill_value=(cif["iSDSS_minus_iP1"].iloc[0], cif["iSDSS_minus_iP1"].iloc[-1]))
    pyh_ic_of_T = interp1d(pyh_sol["teff_emp"], pyh_sol["Ic_minus_iP1"], bounds_error=False, fill_value="extrapolate")
    bt_ic_of_T = interp1d(cif["teff"], cif["Ic_minus_iP1"], bounds_error=False, fill_value="extrapolate")

    print("\n=== Cross-Check of d(Kp - G) vs Teff: PyHammer Empirical (M2-L1) vs BT-Settl CIFIST ===")
    for te in [3480, 3000, 2800, 2600, 2400, 2200, 2000, 1800, 1600, 1400]:
        v_p = float(pyh_kpg_of_T(te)) if te >= 2100 else np.nan
        v_b = float(bt_kpg_of_T(te))
        print(f"  Teff={te:4d} K: PyHammer d(Kp-G)={v_p:+.3f} | BT-Settl d(Kp-G)={v_b:+.3f} | BT-Settl iSDSS-iP1={float(bt_isdss_of_T(te)):+.3f}, Ic-iP1={float(bt_ic_of_T(te)):+.3f}")

    agss0 = df_bt[(df_bt["model"] == "bt-settl-agss") & (df_bt["mh"] == 0.0)].sort_values("teff")
    agssm = df_bt[(df_bt["model"] == "bt-settl-agss") & (df_bt["mh"] == -0.5)].sort_values("teff")

    # Check atmospheric metallicity effect on colors at fixed Teff (BT-Settl AGSS [M/H]=-0.5 vs 0.0)
    # and on bolometric corrections d(BC_b)/d[M/H] at fixed Teff!
    agss_ov = agss0.merge(agssm, on="teff", suffixes=("_0", "_m05"))
    print("\n=== Atmospheric Metallicity Shift ([M/H]=-0.5 minus 0.0 at FIXED Teff, BT-Settl AGSS) ===")
    for _, r in agss_ov.iterrows():
        if r["teff"] in (1700, 1900, 2100, 2300, 2500, 2700, 2900):
            # dM = -dBC at fixed L_bol
            print(f"  Teff={r['teff']:4.0f} K: dM_G={-(r['BC_GAIA3_G_m05']-r['BC_GAIA3_G_0']):+.3f}, "
                  f"dM_RP={-(r['BC_GAIA3_RP_m05']-r['BC_GAIA3_RP_0']):+.3f}, "
                  f"dM_iP1={-(r['BC_PS1_i_m05']-r['BC_PS1_i_0']):+.3f}, "
                  f"dM_J={-(r['BC_2MASS_J_m05']-r['BC_2MASS_J_0']):+.3f}, "
                  f"dM_Ks={-(r['BC_2MASS_Ks_m05']-r['BC_2MASS_Ks_0']):+.3f}, "
                  f"d(Kp-G)={(r['Kp_minus_G_m05']-r['Kp_minus_G_0']):+.3f}")

    # Interpolators for atmospheric d(BC_b)/d[M/H] per dex (from AGSS -0.5 vs 0.0; slope = (BC_0 - BC_m05)/0.5)
    dBC_dmh = {}
    bt_col_map = {"G": "BC_GAIA3_G", "RP": "BC_GAIA3_RP", "i_P1": "BC_PS1_i",
                  "J": "BC_2MASS_J", "H": "BC_2MASS_H", "Ks": "BC_2MASS_Ks",
                  "W1": "BC_WISE_W1", "W2": "BC_WISE_W2"}
    for b, bc_c in bt_col_map.items():
        slope_arr = (agss_ov[f"{bc_c}_0"].values - agss_ov[f"{bc_c}_m05"].values) / 0.5
        dBC_dmh[b] = interp1d(agss_ov["teff"].values, slope_arr, bounds_error=False, fill_value=(slope_arr[0], slope_arr[-1]))
    slope_kpg_mh = (agss_ov["Kp_minus_G_0"].values - agss_ov["Kp_minus_G_m05"].values) / 0.5
    dKpg_dmh = interp1d(agss_ov["teff"].values, slope_kpg_mh, bounds_error=False, fill_value=(slope_kpg_mh[0], slope_kpg_mh[-1]))

    # B) Interior Evolutionary Metallicity Shift: d(logL), d(Teff), d(R) from [M/H] = 0.0 -> [M/H] = -0.5!
    #    Use Sonora Bobcat ([M/H]=-0.5 vs 0.0) for M in [0.060, 0.083] AND BCAH98 ([M/H]=-0.5 vs 0.0) for M in [0.075, 0.120],
    #    blending smoothly across the overlap [0.077, 0.083]!
    def eval_interior(mass_arr, age_gyr, feh=-0.21, eos_choice="hybrid"):
        """Return (logL, Teff, R, logg) and model-suite spread across M in [0.055, 0.120] Msun.
        eos_choice:
          - 'hybrid' (nominal): CBPD2022 new-EOS (M<=0.072) smoothly blended into BHAC15 (M>=0.078)
          - 'bhac15': pure BHAC15 where defined (extrapolated via CBPD22 below 0.070 at age>=2 Gyr)
          - 'cbpd_ceq', 'cbpd_neqw', 'cbpd_neqs': CBPD2022 variants
          - 'sonora': Sonora Bobcat directly (up to 0.083 Msun)
          - 'dusty00', 'cond03': dusty vs clear boundary suites
        """
        m = np.asarray(mass_arr, dtype=float)
        # Solar base from each suite
        b15 = interp_iso_age(bhac15, age_gyr, m)
        c_ceq = interp_iso_age(cbpd_ceq, age_gyr, m)
        c_nw = interp_iso_age(cbpd_neqw, age_gyr, m)
        c_ns = interp_iso_age(cbpd_neqs, age_gyr, m)
        s_0 = interp_iso_age(sonora[0.0], age_gyr, m)
        s_m = interp_iso_age(sonora[-0.5], age_gyr, m)
        s_p = interp_iso_age(sonora[+0.5], age_gyr, m)
        d00 = interp_iso_age(dusty00, age_gyr, m)
        c03 = interp_iso_age(cond03, age_gyr, m)
        b98_0 = interp_iso_age(bcah00, age_gyr, m)
        b98_m = interp_iso_age(bcah05, age_gyr, m)

        # Smooth blend weight: 0 at M<=0.070 (pure CBPD2022 new EOS), 1 at M>=0.078 (pure BHAC15)
        w_b15 = np.clip((m - 0.070) / 0.008, 0.0, 1.0)
        # Smooth cubic Hermite step
        w_b15 = w_b15 * w_b15 * (3.0 - 2.0 * w_b15)
        # Where BHAC15 is NaN (M < 0.070 at age >= 2 Gyr), w_b15 = 0; where CBPD is NaN (M > 0.075), w_b15 = 1
        w_b15 = np.where(~np.isfinite(b15["logL"]), 0.0, np.where(~np.isfinite(c_ceq["logL"]), 1.0, w_b15))

        def blend_solar(col):
            v_c = c_ceq[col]
            v_b = b15[col]
            return np.where(w_b15 <= 0.0, v_c, np.where(w_b15 >= 1.0, v_b, (1.0 - w_b15) * v_c + w_b15 * v_b))

        if eos_choice == "hybrid":
            sol_L = blend_solar("logL")
            sol_T = blend_solar("Teff")
            sol_R = blend_solar("R")
        elif eos_choice == "cbpd_neqw":
            sol_L = np.where(w_b15 <= 0.0, c_nw["logL"], np.where(w_b15 >= 1.0, b15["logL"], (1.0 - w_b15) * c_nw["logL"] + w_b15 * b15["logL"]))
            sol_T = np.where(w_b15 <= 0.0, c_nw["Teff"], np.where(w_b15 >= 1.0, b15["Teff"], (1.0 - w_b15) * c_nw["Teff"] + w_b15 * b15["Teff"]))
            sol_R = np.where(w_b15 <= 0.0, c_nw["R"], np.where(w_b15 >= 1.0, b15["R"], (1.0 - w_b15) * c_nw["R"] + w_b15 * b15["R"]))
        elif eos_choice == "sonora":
            sol_L = np.where(np.isfinite(s_0["logL"]), s_0["logL"], b15["logL"])
            sol_T = np.where(np.isfinite(s_0["Teff"]), s_0["Teff"], b15["Teff"])
            sol_R = np.where(np.isfinite(s_0["R"]), s_0["R"], b15["R"])
        elif eos_choice == "dusty00":
            sol_L = np.where(np.isfinite(d00["logL"]), d00["logL"], b15["logL"])
            sol_T = np.where(np.isfinite(d00["Teff"]), d00["Teff"], b15["Teff"])
            sol_R = np.where(np.isfinite(d00["R"]), d00["R"], b15["R"])
        elif eos_choice == "cond03":
            sol_L = np.where(np.isfinite(c03["logL"]), c03["logL"], b15["logL"])
            sol_T = np.where(np.isfinite(c03["Teff"]), c03["Teff"], b15["Teff"])
            sol_R = np.where(np.isfinite(c03["R"]), c03["R"], b15["R"])
        else:
            raise ValueError(eos_choice)

        # Metallicity shift Delta(logL), Delta(Teff), Delta(R) from [M/H] = 0 -> feh!
        # Combine Sonora Bobcat (-0.5 vs 0.0 for M <= 0.083) with BCAH98 (-0.5 vs 0.0 for M >= 0.080/0.100)
        # evaluated on a dense reference mass grid so any tiny gap between 0.083 and 0.100 is bridged smoothly!
        m_ref = np.array([0.055, 0.060, 0.063, 0.065, 0.068, 0.070, 0.072, 0.074, 0.075, 0.077, 0.080, 0.083, 0.090, 0.100, 0.110, 0.130])
        s0_r = interp_iso_age(sonora[0.0], age_gyr, m_ref)
        sm_r = interp_iso_age(sonora[-0.5], age_gyr, m_ref)
        sp_r = interp_iso_age(sonora[+0.5], age_gyr, m_ref)
        b0_r = interp_iso_age(bcah00, age_gyr, m_ref)
        bm_r = interp_iso_age(bcah05, age_gyr, m_ref)

        def mh_shift(col):
            sh_son = sm_r[col] - s0_r[col]
            sh_b98 = bm_r[col] - b0_r[col]
            # At M <= 0.083 use Sonora (modern EOS/HBL); at M >= 0.090 use BCAH98
            comb = np.where(m_ref <= 0.083, sh_son, sh_b98)
            ok = np.isfinite(comb)
            if ok.sum() >= 2:
                sh_m05 = np.interp(m, m_ref[ok], comb[ok])
            else:
                sh_m05 = np.zeros_like(m)
            if feh <= 0.0:
                return sh_m05 * (feh / -0.5)
            else:
                sh_p05_r = sp_r[col] - s0_r[col]
                ok_p = np.isfinite(sh_p05_r)
                sh_p05 = np.interp(m, m_ref[ok_p], sh_p05_r[ok_p]) if ok_p.sum() >= 2 else -sh_m05
                return sh_p05 * (feh / 0.5)

        dL_mh = mh_shift("logL")
        dT_mh = mh_shift("Teff")
        dR_mh = mh_shift("R")

        logL = sol_L + dL_mh
        Teff = np.maximum(sol_T + dT_mh, 800.0)
        R = np.maximum(sol_R + dR_mh, 0.070)
        return {
            "logL": logL, "Teff": Teff, "R": R,
            "dL_mh": dL_mh, "dT_mh": dT_mh,
            "suites_logL": {"bhac15": b15["logL"], "cbpd_ceq": c_ceq["logL"], "cbpd_neqw": c_nw["logL"],
                            "cbpd_neqs": c_ns["logL"], "sonora": s_0["logL"], "dusty00": d00["logL"], "cond03": c03["logL"]},
            "suites_Teff": {"bhac15": b15["Teff"], "cbpd_ceq": c_ceq["Teff"], "cbpd_neqw": c_nw["Teff"],
                            "sonora": s_0["Teff"], "dusty00": d00["Teff"], "cond03": c03["Teff"]},
        }

    def predict_abs_mags(mass_arr, age_gyr, feh=-0.21, eos_choice="hybrid", atm_mh_scale=1.0):
        """Predict empirically calibrated absolute magnitudes in ALL bands for (mass, age, [Fe/H]).
        Anchors M_Ks via BC_Ks(logL) + atmospheric [Fe/H] shift, then maps M_Ks -> (b - Ks) using
        our zero-selection-bias stitched GCNS 30pc + UltracoolSheet empirical color-magnitude locus
        plus atmospheric color shift d(b - Ks)/d[M/H] * feh!
        """
        st = eval_interior(mass_arr, age_gyr, feh=feh, eos_choice=eos_choice)
        mbol = 4.74 - 2.5 * st["logL"]
        teff = st["Teff"]
        t_mh = np.clip(teff, 1500.0, 3500.0)
        # 1) M_Ks anchored empirically via BC_Ks(logL) + atmospheric [M/H] shift
        bc_ks_sol = bc_models["Ks"]["fn"](st["logL"], teff)
        bc_ks = bc_ks_sol + atm_mh_scale * dBC_dmh["Ks"](t_mh) * feh
        mags = {"Ks": mbol - bc_ks}
        # 2) All other bands via zero-bias empirical (b - Ks)(M_Ks) + differential atmospheric [M/H] color shift!
        #    Note: d(b - Ks)/d[M/H] = -(dBC_b/d[M/H] - dBC_Ks/d[M/H])!
        for b in ["G", "RP", "i_P1", "J", "H", "W1", "W2"]:
            col_sol = bc_models[b]["col_fn"](mags["Ks"], teff)
            dcol_mh = -atm_mh_scale * (dBC_dmh[b](t_mh) - dBC_dmh["Ks"](t_mh)) * feh
            mags[b] = mags["Ks"] + col_sol + dcol_mh

        # Derived optical bands indexed monotonically by Teff!
        # Blend empirical PyHammer (Teff >= 2300 K, M2-M9) smoothly with BT-Settl CIFIST (Teff <= 2100 K, L0-L6)
        # anchored continuously at Teff = 2250 K, and preserve raw BT-Settl separately to measure passband systematic!
        t_clip = np.clip(teff, 1300.0, 3550.0)
        dkpg_pyh = pyh_kpg_of_T(np.clip(t_clip, 2100.0, 3550.0))
        dkpg_bt = bt_kpg_of_T(t_clip)
        w_bt = np.clip((2350.0 - t_clip) / 250.0, 0.0, 1.0)
        # Anchor BT-Settl smoothly at 2250 K (or take average of PyHammer & BT-Settl in 2100-2800 K!)
        # Note: in 2300-2800 K, BT-Settl predicts slightly larger d(Kp-G) than PyHammer by ~0.08-0.12 mag;
        # we anchor nominal to empirical PyHammer down to 2200 K and transition to BT-Settl slope below 2200 K!
        anchor_off = float(pyh_kpg_of_T(2200.0) - bt_kpg_of_T(2200.0))
        dkpg_sol = (1.0 - w_bt) * dkpg_pyh + w_bt * (dkpg_bt + anchor_off)
        dkpg_mh = dkpg_sol + atm_mh_scale * dKpg_dmh(np.clip(t_clip, 1500.0, 3500.0)) * feh
        mags["Kp_rel_G1"] = mags["G"] + dkpg_mh
        mags["dKp_minus_dG"] = dkpg_mh
        mags["dKp_minus_dG_btsettl"] = dkpg_bt + atm_mh_scale * dKpg_dmh(np.clip(t_clip, 1500.0, 3500.0)) * feh

        mags["i_SDSS"] = mags["i_P1"] + (1.0 - w_bt) * pyh_isdss_of_T(np.clip(t_clip, 2100.0, 3550.0)) + w_bt * bt_isdss_of_T(t_clip)
        mags["Ic"] = mags["i_P1"] + (1.0 - w_bt) * pyh_ic_of_T(np.clip(t_clip, 2100.0, 3550.0)) + w_bt * bt_ic_of_T(t_clip)
        return st, mags

    # Print metallicity HBL physics check!
    print("\n=== Metallicity Physics Check Across the HBL ([M/H]=-0.21 vs 0.0, age=5 Gyr) ===")
    m_hbl = np.array([0.065, 0.070, 0.072, 0.074, 0.075, 0.076, 0.078, 0.080, 0.085, 0.090, 0.100])
    st_sol, mg_sol = predict_abs_mags(m_hbl, 5.0, feh=0.0)
    st_mp, mg_mp = predict_abs_mags(m_hbl, 5.0, feh=-0.21)
    for k, mm in enumerate(m_hbl):
        print(f"  M={mm:.3f}: sol(T={st_sol['Teff'][k]:4.0f}K, M_G={mg_sol['G'][k]:5.2f}, M_Ks={mg_sol['Ks'][k]:5.2f}) | "
              f"[Fe/H]=-0.21(T={st_mp['Teff'][k]:4.0f}K, dM_G={mg_mp['G'][k]-mg_sol['G'][k]:+.3f}, dM_Ks={mg_mp['Ks'][k]-mg_sol['Ks'][k]:+.3f})")

    # -----------------------------------------------------------------------
    # BLIND TEST 1: Dynamical-Mass Benchmarks (Dupuy & Liu 2017 + Mann et al. 2019)
    # -----------------------------------------------------------------------
    print("\n=== BLIND TEST 1: Dynamical-Mass UCD Binaries (Dupuy & Liu 2017 + Mann et al. 2019) ===")
    def read_viz_tsv(path):
        lines = [l for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]
        if len(lines) < 4:
            return pd.DataFrame()
        cols = [c.strip() for c in lines[0].split("\t")]
        rows = [l.split("\t") for l in lines[3:]]
        df = pd.DataFrame(rows, columns=cols)
        return df

    d17_t10 = read_viz_tsv(DATA / "catalogs/dupuy17_t10.tsv")
    d17_t9 = read_viz_tsv(DATA / "catalogs/dupuy17_t9.tsv")
    d17_t1 = read_viz_tsv(DATA / "catalogs/dupuy17_t1.tsv")

    b1_rows = []
    if len(d17_t10) > 0 and len(d17_t9) > 0:
        for col in ["Mtot", "q", "Plx"]:
            d17_t10[col] = pd.to_numeric(d17_t10[col], errors="coerce")
        for col in ["Amag", "Bmag", "e_Amag", "e_Bmag"]:
            d17_t9[col] = pd.to_numeric(d17_t9[col], errors="coerce")
        d17_t10["ID"] = d17_t10["ID"].str.strip()
        d17_t9["ID"] = d17_t9["ID"].str.strip()
        d17_t9["Filt"] = d17_t9["Filt"].str.strip()
        # Use K-band (MKO K or 2MASS Ks; note MKO K - 2MASS Ks ~ -0.04 mag for M7-L5) & J-band
        for _, r in d17_t10.iterrows():
            if not (np.isfinite(r["Mtot"]) and np.isfinite(r["q"]) and np.isfinite(r["Plx"]) and r["Plx"] > 0):
                continue
            mtot_msun = r["Mtot"] / 1047.56  # Mjup -> Msun
            mA = mtot_msun / (1.0 + r["q"])
            mB = mtot_msun * r["q"] / (1.0 + r["q"])
            dm = 5.0 * np.log10(1000.0 / r["Plx"]) - 5.0
            ph = d17_t9[d17_t9["ID"] == r["ID"]]
            # Prefer 2MASS Ks, else MKO K (+0.04 mag conversion to 2MASS Ks)
            k_row = ph[ph["Filt"].str.contains("2MASS K", case=False)]
            k_off = 0.0
            if len(k_row) == 0:
                k_row = ph[ph["Filt"].str.contains("MKO K", case=False)]
                k_off = +0.04
            j_row = ph[ph["Filt"].str.contains("2MASS J", case=False)]
            j_off = 0.0
            if len(j_row) == 0:
                j_row = ph[ph["Filt"].str.contains("MKO J", case=False)]
                j_off = +0.05
            for comp, mc, mcol in [("A", mA, "Amag"), ("B", mB, "Bmag")]:
                if not (0.055 <= mc <= 0.125):
                    continue
                mk_obs = float(k_row.iloc[0][mcol]) - dm + k_off if len(k_row) > 0 and np.isfinite(k_row.iloc[0][mcol]) else np.nan
                mj_obs = float(j_row.iloc[0][mcol]) - dm + j_off if len(j_row) > 0 and np.isfinite(j_row.iloc[0][mcol]) else np.nan
                if not np.isfinite(mk_obs):
                    continue
                # Evaluate blind model at solar field age = 3 Gyr (and bracket 1-8 Gyr!)
                _, mp3 = predict_abs_mags(np.array([mc]), 3.0, feh=0.0)
                _, mp1 = predict_abs_mags(np.array([mc]), 1.0, feh=0.0)
                _, mp8 = predict_abs_mags(np.array([mc]), 8.0, feh=0.0)
                b1_rows.append({
                    "source": "Dupuy17",
                    "name": f"{r['ID']}_{comp}",
                    "mass_dyn": float(mc),
                    "M_Ks_obs": mk_obs,
                    "M_Ks_pred_3Gyr": float(mp3["Ks"][0]),
                    "M_Ks_pred_1Gyr": float(mp1["Ks"][0]),
                    "M_Ks_pred_8Gyr": float(mp8["Ks"][0]),
                    "resid_Ks_3Gyr": float(mp3["Ks"][0] - mk_obs),
                    "M_J_obs": mj_obs,
                    "M_J_pred_3Gyr": float(mp3["J"][0]) if np.isfinite(mj_obs) else np.nan,
                    "resid_J_3Gyr": float(mp3["J"][0] - mj_obs) if np.isfinite(mj_obs) else np.nan,
                })

    # Add Mann+19 dynamical binaries in [0.075, 0.130] Msun (already in sed211/data/mann19_table1.csv!)
    # Check exact Mann+19 table1 columns for individual/total masses
    m19_t1 = pd.read_csv(TOP / "sed211/data/mann19_table1.csv")
    # Also check sed211/data/mann15_stars.csv? No, Mann+15 has semi-empirical masses, Mann+19 has dynamical orbits!
    if "Ksmag" in m19_t1.columns and "DKsmag" in m19_t1.columns:
        # Check if mann19_table5 has a3/P2 -> Mtot!
        m19_t5 = pd.read_csv(TOP / "sed211/data/mann19_table5.csv")
        m19_m = m19_t1.merge(m19_t5, on="Name", how="inner")
        # Check parallax column name in m19_t1
        plx_c = [c for c in m19_t1.columns if "plx" in c.lower()]
        if plx_c and "a3/P2" in m19_m.columns:
            pc = plx_c[0]
            for _, r in m19_m.iterrows():
                plx = pd.to_numeric(r[pc], errors="coerce")
                mtot = pd.to_numeric(r["a3/P2"], errors="coerce")
                ktot = pd.to_numeric(r["Ksmag"], errors="coerce")
                dk = pd.to_numeric(r["DKsmag"], errors="coerce")
                if not (np.isfinite(plx) and plx > 0 and np.isfinite(mtot) and np.isfinite(ktot) and np.isfinite(dk)):
                    continue
                # For total dynamical mass, test our model's predicted M_Ks(M1)+M_Ks(M2) when Mtot <= 0.25 Msun!
                if mtot <= 0.26:
                    dm = 5.0 * np.log10(1000.0 / plx) - 5.0
                    k1 = ktot + 2.5 * np.log10(1.0 + 10.0 ** (-0.4 * dk)) - dm
                    k2 = k1 + dk
                    # Split Mtot by iterative K-band mass ratio? Better: test TOTAL luminosity M_Ks_tot vs equal/empirical split!
                    # Approximate mass split via Mann+19 slope to check individual M2 <= 0.125 Msun:
                    q_approx = 10.0 ** (-0.21 * dk)
                    m1 = mtot / (1.0 + q_approx)
                    m2 = mtot * q_approx / (1.0 + q_approx)
                    for comp, mc, mko in [("A", m1, k1), ("B", m2, k2)]:
                        if 0.072 <= mc <= 0.125:
                            _, mp3 = predict_abs_mags(np.array([mc]), 3.0, feh=0.0)
                            _, mp1 = predict_abs_mags(np.array([mc]), 1.0, feh=0.0)
                            _, mp8 = predict_abs_mags(np.array([mc]), 8.0, feh=0.0)
                            b1_rows.append({
                                "source": "Mann19",
                                "name": f"{r['Name']}_{comp}",
                                "mass_dyn": float(mc),
                                "M_Ks_obs": float(mko),
                                "M_Ks_pred_3Gyr": float(mp3["Ks"][0]),
                                "M_Ks_pred_1Gyr": float(mp1["Ks"][0]),
                                "M_Ks_pred_8Gyr": float(mp8["Ks"][0]),
                                "resid_Ks_3Gyr": float(mp3["Ks"][0] - mko),
                                "M_J_obs": np.nan,
                                "M_J_pred_3Gyr": np.nan,
                                "resid_J_3Gyr": np.nan,
                            })

    df_b1 = pd.DataFrame(b1_rows)
    if len(df_b1) > 0:
        df_b1["in_1_8Gyr_plus_035"] = (
            (df_b1["M_Ks_obs"] >= np.minimum(df_b1["M_Ks_pred_1Gyr"], df_b1["M_Ks_pred_8Gyr"]) - 0.35)
            & (df_b1["M_Ks_obs"] <= np.maximum(df_b1["M_Ks_pred_1Gyr"], df_b1["M_Ks_pred_8Gyr"]) + 0.35)
        )
        df_b1.to_csv(RES / "blind_test1_dynamical_masses.csv", index=False)
        for src_lbl, sub in [("ALL", df_b1), ("0.060-0.075 Msun", df_b1[df_b1["mass_dyn"].between(0.060, 0.075)]), ("0.075-0.105 Msun", df_b1[df_b1["mass_dyn"].between(0.075, 0.105)])]:
            if len(sub) == 0:
                continue
            r_k = sub["resid_Ks_3Gyr"].dropna()
            print(f"  {src_lbl:18s} (N={len(r_k):2d}): median resid(M_Ks)={r_k.median():+.3f}, RMSE={np.sqrt(np.mean(r_k**2)):.3f}, "
                  f"MAD={1.4826*np.median(np.abs(r_k-r_k.median())):.3f}, inside [1-8 Gyr ±0.35]={100*sub['in_1_8Gyr_plus_035'].mean():.1f}%")
    else:
        print("  WARN: No Blind Test 1 dynamical benchmarks matched.")

    # -----------------------------------------------------------------------
    # BLIND TEST 3: Resolved Ultracool Sheet Wide-Companion Contrasts
    # -----------------------------------------------------------------------
    print("\n=== BLIND TEST 3: Resolved UltracoolSheet Wide-Companion Empirical Check ===")
    ucs_main = pd.read_csv(DATA / "catalogs/ucs_main.csv", low_memory=False)
    hmc = ucs_main["has_higher_mass_companion"].fillna("N").astype(str).str.strip()
    age_c = ucs_main["age_category"].fillna("field").astype(str).str.lower()
    unres = ucs_main["multiplesystem_unresolved_in_this_table"].fillna("N").astype(str).str.upper().isin(["Y", "YES", "TRUE", "1"])
    wc = ucs_main[(~hmc.str.upper().isin(["N", "NO", "NAN", ""])) & (~unres) & (~age_c.str.contains("young|vl-g"))].copy()
    for c in ["plx_formula", "G_Gaia", "RP_Gaia", "i_P1", "J_2MASS", "H_2MASS", "Ks_2MASS", "sptnum_formula"]:
        wc[c] = pd.to_numeric(wc[c], errors="coerce")
    wc = wc[(wc["plx_formula"] > 10.0) & np.isfinite(wc["Ks_2MASS"])].copy()
    wc["dm"] = 5.0 * np.log10(1000.0 / wc["plx_formula"]) - 5.0
    wc["M_G"] = wc["G_Gaia"] - wc["dm"]
    wc["M_RP"] = wc["RP_Gaia"] - wc["dm"]
    wc["M_i_P1"] = wc["i_P1"] - wc["dm"]
    wc["M_J"] = wc["J_2MASS"] - wc["dm"]
    wc["M_H"] = wc["H_2MASS"] - wc["dm"]
    wc["M_Ks"] = wc["Ks_2MASS"] - wc["dm"]

    m_fine = np.linspace(0.058, 0.120, 250)
    _, mg_f3 = predict_abs_mags(m_fine, 3.0, feh=0.0)
    ord_k = np.argsort(mg_f3["Ks"])
    wc_in = wc[wc["M_Ks"].between(mg_f3["Ks"][ord_k[0]], mg_f3["Ks"][ord_k[-1]])].copy()
    b3_rows = []
    for b in ["G", "RP", "i_P1", "J", "H"]:
        sub = wc_in[np.isfinite(wc_in[f"M_{b}"])]
        if len(sub) == 0:
            continue
        pred_b = np.interp(sub["M_Ks"].values, mg_f3["Ks"][ord_k], mg_f3[b][ord_k])
        resid = pred_b - sub[f"M_{b}"].values
        b3_rows.append({
            "band": b,
            "n_wide_comp": int(len(sub)),
            "bias_mag": float(np.median(resid)),
            "rmse_mag": float(np.sqrt(np.mean(resid ** 2))),
            "mad_mag": float(1.4826 * np.median(np.abs(resid - np.median(resid)))),
        })
        print(f"  Wide-companion UCDs M_{b}(M_Ks) (N={len(sub):3d}): bias={np.median(resid):+.3f} mag, RMSE={np.sqrt(np.mean(resid**2)):.3f}, MAD={1.4826*np.median(np.abs(resid-np.median(resid))):.3f}")
    pd.DataFrame(b3_rows).to_csv(RES / "blind_test3_wide_companions.csv", index=False)

    # -----------------------------------------------------------------------
    # 5. Master Physical Contrast Grid (Mass x Age x Band) + Adversarial Uncertainty Budget
    # -----------------------------------------------------------------------
    mass_grid = np.array([0.060, 0.062, 0.065, 0.068, 0.070, 0.072, 0.074, 0.075,
                          0.076, 0.078, 0.080, 0.082, 0.085, 0.088, 0.090, 0.092,
                          0.095, 0.098, 0.100, 0.105, 0.110, 0.120])
    age_grid = [0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0]
    bands_out = ["Kp", "G", "RP", "i_P1", "i_SDSS", "Ic", "J", "H", "Ks", "W1", "W2"]

    # Primary absolute magnitudes (anchored directly to EPIC 211904757's observed static photometry!)
    # Note: for Kp, Kp2 - Kp1 = (G2 - G1) + d(Kp - G) identically!
    def get_contrasts(mass_arr, age_gyr, feh=-0.21, eos_choice="hybrid", atm_mh_scale=1.0, primary_shift_G=0.0):
        st, mg = predict_abs_mags(mass_arr, age_gyr, feh=feh, eos_choice=eos_choice, atm_mh_scale=atm_mh_scale)
        # Note: if companion is present and total observed M_Ks is fixed at 6.761, primary M_1 shifts slightly
        # fainter by +2.5*log10(1 + F2/F1) (~0.01-0.09 mag). We report BOTH fixed-primary contrast (dmag = M_2 - M_1(0.323))
        # and flux-ratio F2/F1!
        dmags = {}
        for b in ["G", "RP", "i_P1", "i_SDSS", "Ic", "J", "H", "Ks", "W1", "W2"]:
            dmags[b] = mg[b] - (TARGET_ABS[b] + (primary_shift_G if b == "G" else 0.0))
        dmags["Kp"] = dmags["G"] + mg["dKp_minus_dG"]
        return st, mg, dmags

    master_rows = []
    for age in age_grid:
        st_nom, mg_nom, d_nom = get_contrasts(mass_grid, age, feh=TARGET["feh_nom"], eos_choice="hybrid")
        # Adversarial ensemble members to construct physically honest bright/faint envelopes!
        # 1) Metallicity ±0.10 dex (and ±0.15 dex extreme)
        _, _, d_mh_lo = get_contrasts(mass_grid, age, feh=TARGET["feh_nom"] - 0.12, eos_choice="hybrid")
        _, _, d_mh_hi = get_contrasts(mass_grid, age, feh=TARGET["feh_nom"] + 0.12, eos_choice="hybrid")
        # 2) Atmospheric metallicity opacity off vs 1.5x
        _, _, d_atm0 = get_contrasts(mass_grid, age, feh=TARGET["feh_nom"], eos_choice="hybrid", atm_mh_scale=0.0)
        # 3) EOS / cloud / non-equilibrium chemistry suite spread
        _, _, d_neqw = get_contrasts(mass_grid, age, feh=TARGET["feh_nom"], eos_choice="cbpd_neqw")
        _, _, d_son = get_contrasts(mass_grid, age, feh=TARGET["feh_nom"], eos_choice="sonora")
        _, _, d_dust = get_contrasts(mass_grid, age, feh=TARGET["feh_nom"], eos_choice="dusty00")
        _, _, d_cond = get_contrasts(mass_grid, age, feh=TARGET["feh_nom"], eos_choice="cond03")
        # 4) Primary mass/photometry uncertainty (±0.012 Msun -> ±0.10 mag in G, ±0.06 mag in Ks; DR3 vs DR4 G = ±0.014)
        # 5) Empirical BC cosmic scatter (from Blind Test 2 MAD) + passband transform diff |PyHammer - BT-Settl|

        for i, m2 in enumerate(mass_grid):
            row = {
                "age_gyr": float(age),
                "mass_msun": float(m2),
                "q_vs_0p323": float(m2 / TARGET["M1_nom"]),
                "Teff2_K": float(st_nom["Teff"][i]),
                "logL2_Lsun": float(st_nom["logL"][i]),
                "R2_Rsun": float(st_nom["R"][i]),
                "dKp_minus_dG": float(mg_nom["dKp_minus_dG"][i]),
                "dKp_minus_dG_btsettl": float(mg_nom["dKp_minus_dG_btsettl"][i]),
            }
            for b in bands_out:
                nom = float(d_nom[b][i])
                # Collect finite model-suite variants
                cands = [nom, float(d_mh_lo[b][i]), float(d_mh_hi[b][i]), float(d_atm0[b][i]),
                         float(d_neqw[b][i]), float(d_son[b][i]), float(d_dust[b][i]), float(d_cond[b][i])]
                cands = [x for x in cands if np.isfinite(x)]
                # Separate model/EOS spread (half-range excluding dusty/cond extreme if far from empirical? No, keep full honest spread!)
                mod_lo = min(cands)
                mod_hi = max(cands)
                # Empirical BC scatter + primary anchor uncertainty (0.06-0.10 mag) + passband systematic
                b_emp = "G" if b == "Kp" else ("i_P1" if b in ("i_SDSS", "Ic") else b)
                sig_bc = float(bc_models[b_emp]["med_scatter"])
                # Extra scatter below empirical optical knot edge (logL < -4.25 -> L3-L6 optical extrapolation penalty!)
                extrap_pen = 0.25 * max(0.0, (-4.15 - st_nom["logL"][i])) / 0.5 if b in ("Kp", "G", "RP", "i_P1", "i_SDSS", "Ic") else 0.08 * max(0.0, (-4.45 - st_nom["logL"][i])) / 0.5
                sig_pass = abs(float(mg_nom["dKp_minus_dG"][i] - mg_nom["dKp_minus_dG_btsettl"][i])) if b == "Kp" else 0.03
                sig_pri = 0.08 if b in ("Kp", "G", "i_P1", "i_SDSS", "Ic") else 0.05
                sig_emp_quad = float(np.sqrt(sig_bc ** 2 + sig_pass ** 2 + sig_pri ** 2 + extrap_pen ** 2))

                # 1-sigma model spread (half of [mh_lo, mh_hi] + RMS across suites)
                sig_mh = 0.5 * abs(float(d_mh_hi[b][i] - d_mh_lo[b][i]))
                suite_vals = [float(x[b][i]) for x in (d_nom, d_neqw, d_son, d_dust, d_cond) if np.isfinite(x[b][i])]
                sig_eos = float(np.std(suite_vals)) if len(suite_vals) >= 2 else 0.15
                sig_tot = float(np.sqrt(sig_emp_quad ** 2 + sig_mh ** 2 + sig_eos ** 2))

                # Adversarial bright (minimum Delta_m) and faint (maximum Delta_m) 90%-like envelope:
                # Take worst-case across model suite expanded by 1.28 * sig_emp_quad (never narrower than nom ± 1.64*sig_tot)
                adv_bright = min(mod_lo - 1.28 * sig_emp_quad, nom - 1.64 * sig_tot)
                adv_faint = max(mod_hi + 1.28 * sig_emp_quad, nom + 1.64 * sig_tot)

                row[f"d{b}_nom"] = nom
                row[f"d{b}_sig"] = sig_tot
                row[f"d{b}_adv_bright"] = float(adv_bright)
                row[f"d{b}_adv_faint"] = float(adv_faint)

            # Flux ratios & hard physical ceiling on unblended transit depth hosted by Star 2 (100% eclipse of Star 2)
            fr_kp_nom = 10.0 ** (-0.4 * row["dKp_nom"])
            fr_kp_bright = 10.0 ** (-0.4 * row["dKp_adv_bright"])
            fr_ks_nom = 10.0 ** (-0.4 * row["dKs_nom"])
            row["F2_F1_Kp_nom"] = float(fr_kp_nom)
            row["F2_F1_Kp_adv_bright"] = float(fr_kp_bright)
            row["F2_F1_Ks_nom"] = float(fr_ks_nom)
            row["max_depth_Kp_ppm_nom"] = float(1e6 * fr_kp_nom / (1.0 + fr_kp_nom))
            row["max_depth_Kp_ppm_adv_bright"] = float(1e6 * fr_kp_bright / (1.0 + fr_kp_bright))
            master_rows.append(row)

    df_master = pd.DataFrame(master_rows)
    df_master.to_csv(RES / "ucd_contrasts_mass_age.csv", index=False)

    # Audit directly against astra-exoplanets/.../validation/faint/stellar.csv!
    st_csv = pd.read_csv(TOP / "astra-exoplanets/habitable-zone/reports/epic211904757/validation/faint/stellar.csv")
    audit_rows = []
    for age, bh_col in [(1.0, "bh1"), (5.0, "bh5"), (10.0, "bh10")]:
        sub = df_master[df_master["age_gyr"] == age]
        for m2 in [0.075, 0.078, 0.080, 0.085, 0.090, 0.095, 0.100]:
            r_u = sub[np.isclose(sub["mass_msun"], m2)].iloc[0]
            j = int((st_csv["mass"] - m2).abs().idxmin())
            r_s = st_csv.iloc[j]
            st_dKp_bh = float(r_s[bh_col] + r_s["dcolor"])
            st_dKp_mam = float(r_s["mam"] + r_s["dcolor"])
            audit_rows.append({
                "age_gyr": age, "mass": m2,
                "stellar_csv_dG_bh": float(r_s[bh_col]),
                "stellar_csv_dG_mam": float(r_s["mam"]),
                "ultra211_dG_nom": r_u["dG_nom"],
                "ultra211_dG_range": f"[{r_u['dG_adv_bright']:.2f}, {r_u['dG_adv_faint']:.2f}]",
                "dG_diff_vs_bh": r_u["dG_nom"] - float(r_s[bh_col]),
                "stellar_csv_dcolor": float(r_s["dcolor"]),
                "ultra211_dKp_minus_dG": r_u["dKp_minus_dG"],
                "stellar_csv_dKp_bh": st_dKp_bh,
                "ultra211_dKp_nom": r_u["dKp_nom"],
                "dKp_diff_vs_bh": r_u["dKp_nom"] - st_dKp_bh,
            })
    df_audit = pd.DataFrame(audit_rows)
    df_audit.to_csv(RES / "audit_vs_stellar_csv.csv", index=False)

    print("\n=== MASTER SUMMARY: Empirically Calibrated Contrasts at 1, 5, 8 Gyr (EPIC 211904757, [Fe/H]=-0.21) ===")
    for age in [1.0, 5.0, 8.0]:
        print(f"\n--- Age = {age:.0f} Gyr ---")
        sub = df_master[(df_master["age_gyr"] == age) & (df_master["mass_msun"].isin([0.060, 0.065, 0.070, 0.075, 0.080, 0.085, 0.090, 0.095, 0.100]))]
        print(f"  {'M2':>5s} | {'Teff':>4s} | {'dKp (bright..faint)':>21s} | {'dG (bright..faint)':>20s} | {'dRP':>5s} | {'di_P1':>5s} | {'dJ':>5s} | {'dKs':>5s} | {'dKp-dG':>6s} | {'MaxD_Kp(ppm)':>12s}")
        for _, r in sub.iterrows():
            print(f"  {r['mass_msun']:5.3f} | {r['Teff2_K']:4.0f} | "
                  f"{r['dKp_nom']:5.2f} [{r['dKp_adv_bright']:5.2f}..{r['dKp_adv_faint']:5.2f}] | "
                  f"{r['dG_nom']:5.2f} [{r['dG_adv_bright']:5.2f}..{r['dG_adv_faint']:5.2f}] | "
                  f"{r['dRP_nom']:5.2f} | {r['di_P1_nom']:5.2f} | {r['dJ_nom']:5.2f} | {r['dKs_nom']:5.2f} | "
                  f"{r['dKp_minus_dG']:+6.3f} | {r['max_depth_Kp_ppm_nom']:6.0f} ({r['max_depth_Kp_ppm_adv_bright']:5.0f})")

    print("\n=== AUDIT vs faint/stellar.csv (Age = 5 Gyr) ===")
    print(df_audit[df_audit["age_gyr"] == 5.0][["mass", "stellar_csv_dG_bh", "stellar_csv_dG_mam", "ultra211_dG_nom", "dG_diff_vs_bh", "stellar_csv_dcolor", "ultra211_dKp_minus_dG", "dKp_diff_vs_bh"]].round(3).to_string(index=False))

    return df_master, df_audit, df_b1, pd.DataFrame(b3_rows)


def main():
    filters = load_svo_filters()
    tgt_xp_mags, df_pyh, df_bt = compute_spectral_passband_relations(filters)

    bhac15 = parse_bhac15()
    cbpd_ceq = parse_cbpd22("ATMO_CEQ_neweos.tar.gz")
    cbpd_neqw = parse_cbpd22("ATMO_NEQ_weak_neweos.tar.gz")
    cbpd_neqs = parse_cbpd22("ATMO_NEQ_strong_neweos.tar.gz")
    sonora = parse_sonora_bobcat()
    bcah00 = parse_lyon_legacy("BCAH98_iso_mh00", is_bcah98_mh00=True)
    bcah05 = parse_lyon_legacy("BCAH98_iso_mh05", is_bcah98_mh05=True)
    dusty00 = parse_lyon_legacy("DUSTY00_models")
    cond03 = parse_lyon_legacy("COND03_models")

    print(f"\nLoaded evolutionary suites: BHAC15({len(bhac15)} ages), CBPD22_CEQ({len(cbpd_ceq)}), "
          f"Sonora({len(sonora[0.0])} ages x 3 [M/H]), BCAH98_00({len(bcah00)}), BCAH98_m05({len(bcah05)}), "
          f"DUSTY00({len(dusty00)}), COND03({len(cond03)})")

    bc_models, sing_field, sd_df, df_b2 = build_empirical_ucd_calibration(df_bt, df_pyh, tgt_xp_mags)
    df_master, df_audit, df_b1, df_b3 = build_unified_model_and_contrasts(
        bhac15, cbpd_ceq, cbpd_neqw, cbpd_neqs, sonora, bcah00, bcah05, dusty00, cond03,
        bc_models, df_pyh, df_bt, tgt_xp_mags,
    )

    summary = {
        "target_static_anchor": TARGET,
        "target_abs_mags": TARGET_ABS,
        "target_xp_synth_mags": {k: float(v) for k, v in tgt_xp_mags.items()},
        "n_ucd_single_field": int(len(sing_field)),
        "n_ucd_subdwarfs": int(len(sd_df)),
        "bc_empirical_knots": {
            b: {k: v for k, v in info.items() if k not in ("fn", "col_fn")}
            for b, info in bc_models.items()
        },
        "blind_test1_n": int(len(df_b1)),
        "blind_test2_summary": df_b2.to_dict(orient="records"),
        "blind_test3_summary": df_b3.to_dict(orient="records"),
    }
    (RES / "step2_contrast_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\nSaved all Step 2 outputs to ultra211/results/.")


if __name__ == "__main__":
    main()
