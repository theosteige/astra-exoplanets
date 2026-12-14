"""Independent audit of coeval M-dwarf passband transformations and contrast bounds.

Compares epic211_contrast.py (Pecaut & Mamajek 2013 / Mamajek 2022.04.16 mapped
onto TRICERATOPS flux_relation) against:
  1. Baraffe et al. (2015, BHAC15) 1, 5, 10 Gyr isochrones (Gaia G, BP, RP & 2MASS K)
  2. Empirical nearby single M dwarfs in Gaia DR3 + LAMOST + 2MASS (metal-poor
     [-0.45,-0.15] matching EPIC 211904757, solar [-0.10,+0.10], metal-rich [+0.15,+0.40])
     calibrated via Mann et al. (2019, ApJ 871, 63) M_Ks-Mass relation
  3. Direct synthetic photometry of SVO Gaia DR3 G, Kepler Kp, and TESS T passbands
     over LAMOST M-dwarf spectra (sed211/data/lamost_spectra_cube.npz)
  4. Mann et al. (2015, ApJ 804, 64) empirical M-dwarf benchmark sample (V, R, I, J, Ks)
  5. TRICERATOPS internal flux_relation(M, 'Vis'/'TESS'/'K') and background-star
     (211904757_TRILEGAL.csv) Delta_G vs Delta_T passband mismatch.

Read-only with respect to all upstream files; outputs strictly under ./review211/.
"""
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

from triceratops.funcs import flux_relation, gaia_to_Tmag

TRAPZ = getattr(np, "trapezoid", np.trapz)

TOP = Path(__file__).resolve().parents[1]
OUT = TOP / "review211"
REFS = OUT / "refs"
MSTAR_TIC = 0.323295
MASS_GRID = np.array([0.323295, 0.30, 0.27, 0.25, 0.23, 0.20, 0.18, 0.16, 0.15, 0.13, 0.12, 0.11, 0.10, 0.09, 0.08])


def mann19_mass(mk, feh=None):
    """Mann et al. (2019, ApJ 871, 63) Table 6 M_Ks-Mass relation (n=5, zp=7.5).
    Without [Fe/H]: a = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
    With [Fe/H] (Table 6, n=5 with f=-0.0035): M = 10^(sum a_i (M_Ks - 7.5)^i) * (1 + f * [Fe/H])
    Note: Mann+2019 Table 6 finds f = -0.0035 +/- 0.0047 (weak [Fe/H] term on M_Ks-Mass).
    """
    x = np.asarray(mk, dtype=float) - 7.5
    # Exact Table 6 (no Fe/H, order 5) coefficients from Mann+2019 (also in epic211_physics.py)
    a = [-0.642, -0.208, -8.43e-4, 0.00787, 0.000142, -0.000213]
    logm = np.polynomial.polynomial.polyval(x, a)
    m = 10.0 ** logm
    if feh is not None:
        # Mann+2019 Table 6 metallicity coefficient f = -0.0035 (very small)
        m = m * (1.0 - 0.0035 * np.asarray(feh, dtype=float))
    return m


def load_mamajek():
    path = TOP / "astrom211/data/mamajek_mlr.txt"
    rows = []
    for line in path.read_text().splitlines():
        u = line.split()
        if len(u) < 31 or u[0][:1] not in ("M", "K", "L"):
            continue
        try:
            m = float(u[30])
            mg = float(u[13])
            mks = float(u[22])
            bprp = float(u[11]) if u[11] != "..." else np.nan
            teff = float(u[1])
            mv = float(u[7]) if u[7] != "..." else np.nan
            vi = float(u[17]) if u[17] != "..." else np.nan
        except ValueError:
            continue
        if 0.075 <= m <= 0.75:
            rows.append(dict(spt=u[0], mass=m, M_G=mg, M_Ks=mks, bp_rp=bprp, Teff=teff, M_V=mv, V_Ic=vi))
    df = pd.DataFrame(rows).drop_duplicates(subset=["mass"]).sort_values("mass").reset_index(drop=True)
    # TESS M_T from Stassun et al. (2019) G - T relation (note clip at BP-RP=3.5 in gaia_to_Tmag!)
    # Also compute unclipped polynomial check vs G - RP
    df["M_T_stassun"] = gaia_to_Tmag(df["M_G"], df["M_G"] + df["bp_rp"] * 0.5, df["M_G"] - df["bp_rp"] * 0.5)
    # Note: gaia_to_Tmag only uses G and (BP - RP), so passing BP=bp_rp, RP=0 gives identical result:
    df["M_T_stassun"] = gaia_to_Tmag(df["M_G"], df["bp_rp"], np.zeros(len(df)))
    return df


def load_bhac15(age_gyr=5.0):
    def parse_file(path, cols):
        blocks = {}
        cur_age = None
        for line in path.read_text().splitlines():
            s = line.strip()
            if s.startswith("!  t (Gyr) ="):
                cur_age = float(s.split("=")[1].strip())
                blocks[cur_age] = []
            elif cur_age is not None and s and not s.startswith("!"):
                parts = s.split()
                if len(parts) >= len(cols):
                    try:
                        vals = [float(x) for x in parts[:len(cols)]]
                        blocks[cur_age].append(vals)
                    except ValueError:
                        pass
        ages = sorted(blocks.keys())
        best = min(ages, key=lambda a: abs(a - age_gyr))
        return best, pd.DataFrame(blocks[best], columns=cols)

    cols_g = [
        "mass", "Teff", "logL", "logg", "R_Rsun", "Li",
        "F33", "F33B", "F41", "F45B", "F47", "F51", "FHa", "F57", "F63B",
        "F67", "F75", "F78", "F82", "F82B", "F89", "G_RVS", "M_G", "M_BP", "M_RP"
    ]
    cols_k = ["mass", "Teff", "logL", "logg", "R_Rsun", "Li", "M_J", "M_H", "M_Ks"]
    age_g, dg = parse_file(REFS / "BHAC15_iso.GAIA", cols_g)
    age_k, dk = parse_file(REFS / "BHAC15_iso.2mass", cols_k)
    assert abs(age_g - age_k) < 1e-6
    df = dg.merge(dk[["mass", "M_J", "M_H", "M_Ks"]], on="mass")
    df["bp_rp"] = df["M_BP"] - df["M_RP"]
    df["M_T_stassun"] = gaia_to_Tmag(df["M_G"], df["M_BP"], df["M_RP"])
    return age_g, df


def load_svo_filter(vot_path):
    tree = ET.parse(vot_path)
    rows = []
    for tr in tree.findall(".//{*}TR"):
        tds = [td.text for td in tr.findall("{*}TD")]
        if len(tds) >= 2:
            rows.append((float(tds[0]), float(tds[1])))
    arr = np.array(rows)
    return arr[:, 0], arr[:, 1]  # Angstrom, transmission


def compute_synthetic_colors_from_lamost():
    """Integrate official SVO Gaia G, Kepler Kp, and TESS T photon-weighted
    passbands over real LAMOST M-dwarf spectra to measure d(Kp - G) and d(T - G)
    across M-dwarf Teff / BP-RP / [M/H] (relative to an M3V primary at ~3500 K).

    Note: LAMOST spectra span ~3800-9000 A (covering ~99% of Kepler Kp and ~96%
    of Gaia G, but truncating TESS Red beyond 9000 A; therefore we use LAMOST
    specifically for Kp - G where both passbands lie within 3800-9000 A, and we
    check the small 9000-10500 A Gaia G red tail with a Planck/Rayleigh-Jeans
    extension!).
    """
    wg, tg = load_svo_filter(REFS / "svo_gaia_g.vot")
    wk, tk = load_svo_filter(REFS / "svo_kepler.vot")
    wt, tt = load_svo_filter(REFS / "svo_tess.vot")

    cube = np.load(TOP / "sed211/data/lamost_spectra_cube.npz")
    meta = pd.read_csv(TOP / "sed211/data/lamost_spectra_meta.csv")
    wave = cube["wave"] if "wave" in cube.files else cube[cube.files[0]]
    # Inspect keys dynamically
    keys = cube.files
    if "flux" in keys:
        flux = cube["flux"]
    else:
        flux = cube[keys[1]]
    print(f"LAMOST cube keys={keys}, wave=[{wave.min():.1f}, {wave.max():.1f}] A (N={len(wave)}), n_spec={flux.shape[0]}")

    # Check fraction of filter area inside LAMOST wavelength coverage
    in_g = (wg >= wave.min()) & (wg <= wave.max())
    in_k = (wk >= wave.min()) & (wk <= wave.max())
    in_t = (wt >= wave.min()) & (wt <= wave.max())
    frac_g = TRAPZ(tg[in_g], wg[in_g]) / TRAPZ(tg, wg)
    frac_k = TRAPZ(tk[in_k], wk[in_k]) / TRAPZ(tk, wk)
    frac_t = TRAPZ(tt[in_t], wt[in_t]) / TRAPZ(tt, wt)
    print(f"SVO passband area inside LAMOST wave range: G={frac_g:.3f}, Kp={frac_k:.3f}, T={frac_t:.3f}")

    # Evaluate photon-counting flux ratio F_Kp / F_G and F_T / F_G on extended grid
    # (extend smoothly 3800-5800 A and 8900-10800 A via Planck(Teff) anchored to LAMOST blue/red edges)
    w_ext = np.arange(3800.0, 10800.0, 2.0)
    tg_e = np.interp(w_ext, wg, tg, left=0.0, right=0.0)
    tk_e = np.interp(w_ext, wk, tk, left=0.0, right=0.0)
    tt_e = np.interp(w_ext, wt, tt, left=0.0, right=0.0)

    def bb_lambda(w_ang, teff):
        h_c_k = 1.438776877e8  # Angstrom * K
        x = np.clip(h_c_k / (w_ang * teff), 1e-3, 500.0)
        return (w_ang ** -5) / np.expm1(x)

    # Pure Planck differential color shifts across Teff = 3500 -> 2800 K
    print("  Pure Planck synthetic d(Kp-G) and d(T-G) relative to 3500 K:")
    bb3500 = bb_lambda(w_ext, 3500.0)
    r_kp_g_3500 = -2.5 * np.log10(TRAPZ(bb3500 * tk_e * w_ext, w_ext) / TRAPZ(bb3500 * tg_e * w_ext, w_ext))
    r_t_g_3500 = -2.5 * np.log10(TRAPZ(bb3500 * tt_e * w_ext, w_ext) / TRAPZ(bb3500 * tg_e * w_ext, w_ext))
    for t_eff in [3500, 3300, 3100, 2950, 2800]:
        bb = bb_lambda(w_ext, t_eff)
        dkg = -2.5 * np.log10(TRAPZ(bb * tk_e * w_ext, w_ext) / TRAPZ(bb * tg_e * w_ext, w_ext)) - r_kp_g_3500
        dtg = -2.5 * np.log10(TRAPZ(bb * tt_e * w_ext, w_ext) / TRAPZ(bb * tg_e * w_ext, w_ext)) - r_t_g_3500
        print(f"    Teff={t_eff} K: d(Kp-G)={dkg:+.3f} mag, d(T-G)={dtg:+.3f} mag")

    kp_minus_g_lamost = []
    kp_minus_g_ext = []
    t_minus_g_ext = []
    teff_col = "teff" if "teff" in meta.columns else [c for c in meta.columns if "teff" in c.lower()][0]
    w_in = (w_ext >= wave.min()) & (w_ext <= wave.max())
    w_blue = (wave >= 5820.0) & (wave <= 6100.0)
    w_red = (wave >= 8600.0) & (wave <= 8880.0)

    for i in range(len(meta)):
        f_i = flux[i]
        teff_i = float(meta.iloc[i][teff_col]) if np.isfinite(meta.iloc[i][teff_col]) else 3400.0
        good = np.isfinite(f_i) & (f_i > 0)
        if good.sum() < 500:
            kp_minus_g_lamost.append(np.nan)
            kp_minus_g_ext.append(np.nan)
            t_minus_g_ext.append(np.nan)
            continue
        f_interp = np.interp(w_ext, wave[good], f_i[good], left=0.0, right=0.0)
        ng_in = TRAPZ(f_interp[w_in] * tg_e[w_in] * w_ext[w_in], w_ext[w_in])
        nk_in = TRAPZ(f_interp[w_in] * tk_e[w_in] * w_ext[w_in], w_ext[w_in])
        kp_minus_g_lamost.append(-2.5 * np.log10(nk_in / ng_in))

        med_blue = np.nanmedian(f_i[w_blue & good])
        med_red = np.nanmedian(f_i[w_red & good])
        bb = bb_lambda(w_ext, teff_i)
        bb_b = np.median(bb[(w_ext >= 5820.0) & (w_ext <= 6100.0)])
        bb_r = np.median(bb[(w_ext >= 8600.0) & (w_ext <= 8880.0)])
        f_full = np.where(
            w_ext < wave.min(), bb * (med_blue / bb_b),
            np.where(w_ext > wave.max(), bb * (med_red / bb_r), f_interp)
        )
        ng_f = TRAPZ(f_full * tg_e * w_ext, w_ext)
        nk_f = TRAPZ(f_full * tk_e * w_ext, w_ext)
        nt_f = TRAPZ(f_full * tt_e * w_ext, w_ext)
        kp_minus_g_ext.append(-2.5 * np.log10(nk_f / ng_f))
        t_minus_g_ext.append(-2.5 * np.log10(nt_f / ng_f))

    meta = meta.copy()
    meta["syn_Kp_minus_G_raw"] = kp_minus_g_lamost
    meta["syn_Kp_minus_G_ext"] = kp_minus_g_ext
    meta["syn_T_minus_G_ext"] = t_minus_g_ext
    return meta


def empirical_gaia_lamost_relations():
    df = pd.read_csv(TOP / "sed211/data/gaia_lamost_2mass_wise.csv.gz")
    # Strict single nearby M-dwarf selection
    good = (
        (df["parallax"] > 10.0)
        & (df["parallax"] / df["parallax_error"] > 20.0)
        & (df["ruwe"] < 1.15)
        & (df["ipd_frac_multi_peak"] == 0)
        & (df["non_single_star"] == 0)
        & (df["tmass_qual"] == "AAA")
        & (df["phot_g_mean_flux_over_error"] > 50.0)
        & (df["bp_rp"].between(1.6, 4.8))
        & np.isfinite(df["m_h"])
        & np.isfinite(df["k_m"])
        & np.isfinite(df["phot_g_mean_mag"])
    )
    d = df.loc[good].copy()
    dmod = 5.0 * np.log10(1000.0 / d["parallax"]) - 5.0
    d["M_G"] = d["phot_g_mean_mag"] - dmod
    d["M_Ks"] = d["k_m"] - dmod
    d["M_T"] = gaia_to_Tmag(d["M_G"], d["phot_bp_mean_mag"] - dmod, d["phot_rp_mean_mag"] - dmod)
    d["mass_mann19"] = mann19_mass(d["M_Ks"])
    d["mass_mann19_feh"] = mann19_mass(d["M_Ks"], d["m_h"])
    # Restrict to valid Mann+2019 range (M_Ks in [4.0, 11.0], mass in [0.075, 0.70])
    d = d[d["M_Ks"].between(4.5, 10.5) & d["mass_mann19"].between(0.08, 0.65)].copy()

    # Also compute Gaia DR3 nearby catalog (no LAMOST requirement, goes deeper to M6V!)
    raw = pd.read_csv(TOP / "sed211/data/gaia_dr3_nearby_raw.csv.gz")
    # Note: gaia_dr3_nearby_raw has G, BP, RP, plx (no Ks) - good for BP-RP vs M_G check
    print(f"Clean Gaia+LAMOST+2MASS single M dwarfs: N={len(d)}, mass=[{d.mass_mann19.min():.3f}, {d.mass_mann19.max():.3f}], [M/H] p10/p50/p90={np.percentile(d.m_h,[10,50,90]).round(2)}")
    return d


def fit_binned_curve(x, y, edges):
    xm, ym, n = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (x >= a) & (x < b) & np.isfinite(y)
        if sel.sum() >= 5:
            xm.append(np.median(x[sel]))
            ym.append(np.median(y[sel]))
            n.append(int(sel.sum()))
    return np.array(xm), np.array(ym), np.array(n)


def main():
    mam = load_mamajek()
    age5, bhac5 = load_bhac15(5.0)
    age1, bhac1 = load_bhac15(1.0)
    age10, bhac10 = load_bhac15(10.0)
    emp = empirical_gaia_lamost_relations()

    # Target observed values (bias-corrected plx = 12.6580 mas, d = 79.00 pc, dmod = 4.4882)
    dmod_tgt = 5.0 * np.log10(1000.0 / (12.590340666508022 + 0.06761530348774909)) - 5.0
    tgt_MG = 14.659771 - dmod_tgt
    tgt_MKs = 11.249 - dmod_tgt
    tgt_MT = 13.4839 - dmod_tgt
    tgt_MKp = 14.058 - dmod_tgt
    print(f"\nEPIC 211904757 observed (ZP-corr d=79.00 pc, A=0): M_G={tgt_MG:.3f}, M_Kp={tgt_MKp:.3f}, M_T={tgt_MT:.3f}, M_Ks={tgt_MKs:.3f}, BP-RP=2.404, G-Kp={14.660-14.058:.3f}, G-T={14.660-13.484:.3f}")

    # 1. Mamajek interpolators
    mam_G = PchipInterpolator(np.log10(mam["mass"]), mam["M_G"])
    mam_Ks = PchipInterpolator(np.log10(mam["mass"]), mam["M_Ks"])
    mam_T = PchipInterpolator(np.log10(mam["mass"]), mam["M_T_stassun"])
    mam_bprp = PchipInterpolator(np.log10(mam["mass"].values[mam["bp_rp"].notna()]), mam["bp_rp"].dropna())

    # 2. BHAC15 interpolators (5 Gyr, 1 Gyr, 10 Gyr)
    bhac5_G = PchipInterpolator(np.log10(bhac5["mass"]), bhac5["M_G"])
    bhac5_Ks = PchipInterpolator(np.log10(bhac5["mass"]), bhac5["M_Ks"])
    bhac5_T = PchipInterpolator(np.log10(bhac5["mass"]), bhac5["M_T_stassun"])
    bhac1_G = PchipInterpolator(np.log10(bhac1["mass"]), bhac1["M_G"])

    # 3. Empirical Gaia+LAMOST+2MASS binned curves by metallicity
    edges = np.array([0.09, 0.12, 0.145, 0.17, 0.20, 0.23, 0.26, 0.295, 0.335, 0.38, 0.44, 0.52])
    slices = {
        "emp_metal_poor": emp[emp["m_h"].between(-0.45, -0.15)],
        "emp_solar": emp[emp["m_h"].between(-0.10, 0.10)],
        "emp_metal_rich": emp[emp["m_h"].between(0.15, 0.40)],
        "emp_all": emp,
    }
    emp_interps = {}
    print("\n=== Empirical Gaia+LAMOST+2MASS M_G vs Mass by [M/H] ===")
    for name, sub in slices.items():
        xm, ym_g, nn = fit_binned_curve(sub["mass_mann19"].values, sub["M_G"].values, edges)
        _, ym_t, _ = fit_binned_curve(sub["mass_mann19"].values, sub["M_T"].values, edges)
        _, ym_k, _ = fit_binned_curve(sub["mass_mann19"].values, sub["M_Ks"].values, edges)
        print(f"  {name} (N={len(sub)}, [M/H] med={sub.m_h.median():+.2f}): bins M={np.round(xm,3).tolist()}, N={nn.tolist()}, M_G={np.round(ym_g,2).tolist()}")
        emp_interps[name] = (
            xm.min(), xm.max(),
            PchipInterpolator(np.log10(xm), ym_g),
            PchipInterpolator(np.log10(xm), ym_t),
            PchipInterpolator(np.log10(xm), ym_k),
        )

    # 4. Synthetic Kp - G shift vs Teff / BP-RP from LAMOST spectra + SVO filters
    lam_meta = compute_synthetic_colors_from_lamost()
    # Match LAMOST spectra to empirical sample to get Mass & BP-RP
    if "source_id" in lam_meta.columns:
        m_lam = lam_meta.merge(emp[["source_id", "mass_mann19", "bp_rp", "m_h", "M_G", "M_Ks"]], on="source_id", how="inner")
    elif "obsid" in lam_meta.columns:
        m_lam = lam_meta.merge(emp[["obsid", "mass_mann19", "bp_rp", "m_h", "M_G", "M_Ks"]], on="obsid", how="inner")
    else:
        m_lam = pd.DataFrame()
    print(f"LAMOST spectra matched to clean Gaia+2MASS M dwarfs: N={len(m_lam)}")

    # Compute differential color d(Kp - G) relative to M1 = 0.3233 Msun
    # Note: zero-point cancels in Delta_Kp - Delta_G = (Kp2 - G2) - (Kp1 - G1)!
    if len(m_lam) > 20:
        # Fit linear/quadratic trend of syn_Kp_minus_G_ext vs log10(mass) and vs Teff
        ok = np.isfinite(m_lam["syn_Kp_minus_G_ext"]) & np.isfinite(m_lam["mass_mann19"])
        ml = m_lam.loc[ok]
        bins_l = np.array([0.10, 0.15, 0.20, 0.25, 0.30, 0.36, 0.45])
        xl, yk_raw, nl = fit_binned_curve(ml["mass_mann19"].values, ml["syn_Kp_minus_G_raw"].values, bins_l)
        _, yk_ext, _ = fit_binned_curve(ml["mass_mann19"].values, ml["syn_Kp_minus_G_ext"].values, bins_l)
        _, yt_ext, _ = fit_binned_curve(ml["mass_mann19"].values, ml["syn_T_minus_G_ext"].values, bins_l)
        print("  LAMOST synthetic color bins M:", np.round(xl, 3).tolist(), "N:", nl.tolist())
        # Anchor relative to M = 0.3233
        kpg_ref_raw = float(np.interp(np.log10(MSTAR_TIC), np.log10(xl), yk_raw))
        kpg_ref_ext = float(np.interp(np.log10(MSTAR_TIC), np.log10(xl), yk_ext))
        tg_ref_ext = float(np.interp(np.log10(MSTAR_TIC), np.log10(xl), yt_ext))
        print("  d(Kp - G) raw rel to 0.323 Msun:", np.round(yk_raw - kpg_ref_raw, 3).tolist())
        print("  d(Kp - G) ext rel to 0.323 Msun:", np.round(yk_ext - kpg_ref_ext, 3).tolist())
        print("  d(T  - G) ext rel to 0.323 Msun:", np.round(yt_ext - tg_ref_ext, 3).tolist())
        kpg_shift_fn = PchipInterpolator(np.log10(xl), yk_ext - kpg_ref_ext, extrapolate=True)
    else:
        kpg_shift_fn = lambda lm: np.zeros_like(lm)

    # 5. Also check Mann+2015 empirical M_V, M_R, M_I, M_Ks vs Mass (metal-poor vs solar)
    m15 = pd.read_csv(TOP / "sed211/data/mann15_stars.csv")
    # Convert M_V, M_I -> approximate Gaia G via Riello et al. (2021, A&A 649, A3) Table C.2:
    # G - V = -0.01597 - 0.02809*(V-I) - 0.2483*(V-I)^2 + 0.03656*(V-I)^3 - 0.002939*(V-I)^4 (for -0.5 < V-I < 5.0)
    # Wait: let's check both Riello+21 G-V(V-I) and direct V, I, Ks!
    vi = m15["Vmag"] - m15["Imag"]
    # Riello et al. 2021 (Gaia EDR3) Table C.2 G-V as fn of V-Ic (valid -0.5 < V-Ic < 5.0):
    gv_riello = -0.01597 - 0.02809 * vi - 0.2483 * vi**2 + 0.03656 * vi**3 - 0.002939 * vi**4
    # Distance modulus from Fbol + R + Teff? Wait: mann15_stars.csv has apparent mags, not plx!
    # Check if we can get M_G - M_Ks = (G - Ks) directly (distance-independent!) and add Mann+19 M_Ks(Mass)!
    m15["G_minus_Ks_riello"] = (m15["Vmag"] + gv_riello) - m15["Ksmag"]
    m15["I_minus_Ks"] = m15["Imag"] - m15["Ksmag"]
    m15_ok = m15[np.isfinite(m15["M"]) & np.isfinite(m15["G_minus_Ks_riello"]) & m15["M"].between(0.08, 0.55)]
    # Invert Mann+19 M_Ks(M) to get M_Ks at each mass, then M_G = M_Ks + (G - Ks)
    mk_grid = np.linspace(4.5, 11.0, 2000)
    m_grid_m19 = mann19_mass(mk_grid)
    order = np.argsort(m_grid_m19)
    mk_of_m = PchipInterpolator(m_grid_m19[order], mk_grid[order])
    m15_ok = m15_ok.copy()
    m15_ok["M_G_syn"] = mk_of_m(m15_ok["M"].values) + m15_ok["G_minus_Ks_riello"].values

    # Build master comparison table across MASS_GRID
    rows = []
    f1_pkg_vis = flux_relation(np.array([MSTAR_TIC]), "Vis")[0]
    f1_pkg_k = flux_relation(np.array([MSTAR_TIC]), "K")[0]
    for m in MASS_GRID:
        lm = np.log10(m)
        lm1 = np.log10(MSTAR_TIC)
        row = dict(mass=m, q=m / MSTAR_TIC)
        row["pkg_dVis"] = float(-2.5 * np.log10(flux_relation(np.array([m]), "Vis")[0] / f1_pkg_vis))
        row["pkg_dK"] = float(-2.5 * np.log10(flux_relation(np.array([m]), "K")[0] / f1_pkg_k))
        row["mam_dG"] = float(mam_G(lm) - mam_G(lm1))
        row["mam_dT"] = float(mam_T(lm) - mam_T(lm1))
        row["mam_dKs"] = float(mam_Ks(lm) - mam_Ks(lm1))
        row["bhac5_dG"] = float(bhac5_G(lm) - bhac5_G(lm1))
        row["bhac5_dT"] = float(bhac5_T(lm) - bhac5_T(lm1))
        row["bhac5_dKs"] = float(bhac5_Ks(lm) - bhac5_Ks(lm1))
        row["bhac1_dG"] = float(bhac1_G(lm) - bhac1_G(lm1))
        for name, (lo, hi, fg, ft, fk) in emp_interps.items():
            if lo <= m <= hi:
                row[f"{name}_dG"] = float(fg(lm) - fg(lm1))
                row[f"{name}_dT"] = float(ft(lm) - ft(lm1))
                row[f"{name}_dKs"] = float(fk(lm) - fk(lm1))
            else:
                row[f"{name}_dG"] = np.nan
                row[f"{name}_dT"] = np.nan
                row[f"{name}_dKs"] = np.nan
        # Estimated Delta_Kp = Delta_G + d(Kp - G) from LAMOST SVO integration
        dkpg = float(kpg_shift_fn(lm)) if m >= 0.10 else np.nan
        row["syn_dKp_minus_dG"] = dkpg
        row["mam_dKp_est"] = row["mam_dG"] + dkpg if np.isfinite(dkpg) else np.nan
        row["emp_mp_dKp_est"] = row["emp_metal_poor_dG"] + dkpg if np.isfinite(row["emp_metal_poor_dG"]) and np.isfinite(dkpg) else np.nan
        rows.append(row)

    tab = pd.DataFrame(rows)
    tab.to_csv(OUT / "passband_comparison.csv", index=False)
    print("\n=== Coeval M-dwarf Contrast Comparison (M1 = 0.3233 Msun) ===")
    cols_show = ["mass", "pkg_dVis", "mam_dG", "bhac5_dG", "emp_metal_poor_dG", "emp_solar_dG", "emp_metal_rich_dG", "mam_dT", "bhac5_dT", "emp_metal_poor_dT", "mam_dKp_est", "pkg_dK", "mam_dKs", "bhac5_dKs"]
    print(tab[cols_show].round(3).to_string(index=False))

    # Also check primary mass sensitivity (M1 = 0.29, 0.3233, 0.35, 0.382 Gaia FLAME)
    m1_rows = []
    for m1 in [0.29, 0.323295, 0.35, 0.3818]:
        for m2 in [0.20, 0.15, 0.12, 0.10]:
            m1_rows.append(dict(
                M1=m1, M2=m2, q=m2 / m1,
                mam_dG=float(mam_G(np.log10(m2)) - mam_G(np.log10(m1))),
                bhac5_dG=float(bhac5_G(np.log10(m2)) - bhac5_G(np.log10(m1))),
                pkg_dVis=float(-2.5 * np.log10(flux_relation(np.array([m2]), "Vis")[0] / flux_relation(np.array([m1]), "Vis")[0])),
            ))
    m1_df = pd.DataFrame(m1_rows)
    m1_df.to_csv(OUT / "primary_mass_contrast_sensitivity.csv", index=False)
    print("\n=== Primary Mass Sensitivity (dG at fixed M2) ===")
    print(m1_df.round(3).to_string(index=False))

    # 6. Check TRILEGAL background star Delta_G vs Delta_T passband mismatch!
    tri = pd.read_csv(TOP / "fpp211/211904757_TRILEGAL.csv")
    tri = tri[pd.to_numeric(tri["Mact"], errors="coerce").notna()].copy()
    for c in ["TESS", "J", "Ks", "logTe", "logg", "Mact"]:
        tri[c] = pd.to_numeric(tri[c], errors="coerce")
    tri_bg = tri[tri["TESS"] >= 13.4839].copy()
    # Estimate G - T for background stars from Teff using Mamajek (G - T_stassun) vs Teff
    teff_m = mam["Teff"].values
    gt_m = (mam["M_G"] - mam["M_T_stassun"]).values
    ok_m = np.isfinite(teff_m) & np.isfinite(gt_m)
    ord_m = np.argsort(teff_m[ok_m])
    bg_teff = 10.0 ** tri_bg["logTe"].values
    bg_G_minus_T = np.interp(bg_teff, teff_m[ok_m][ord_m], gt_m[ok_m][ord_m])
    tri_bg["G_est"] = tri_bg["TESS"] + bg_G_minus_T
    tri_bg["dT"] = tri_bg["TESS"] - 13.4839
    tri_bg["dG_est"] = tri_bg["G_est"] - 14.6598
    tri_bg["dG_minus_dT"] = tri_bg["dG_est"] - tri_bg["dT"]
    print("\n=== TRILEGAL Background Stars (N=%d, T >= 13.484) Delta_G - Delta_T ===" % len(tri_bg))
    for label, sub in [("All bg", tri_bg), ("dT <= 3.31 (where primary.csv acts!)", tri_bg[tri_bg["dT"] <= 3.31]), ("dT in [3.31, 6.5]", tri_bg[tri_bg["dT"].between(3.31, 6.5)])]:
        q = np.percentile(sub["dG_minus_dT"], [5, 25, 50, 75, 95])
        print(f"  {label} (N={len(sub)}): dG - dT p05/p25/p50/p75/p95 = {np.round(q, 3)}")

    summary = {
        "target_obs_zpcorr": {"M_G": tgt_MG, "M_Kp": tgt_MKp, "M_T": tgt_MT, "M_Ks": tgt_MKs},
        "mamajek_at_MSTAR": {"M_G": float(mam_G(np.log10(MSTAR_TIC))), "M_Ks": float(mam_Ks(np.log10(MSTAR_TIC)))},
        "bhac5_at_MSTAR": {"M_G": float(bhac5_G(np.log10(MSTAR_TIC))), "M_Ks": float(bhac5_Ks(np.log10(MSTAR_TIC)))},
        "dG_at_0p10Msun": {
            "mamajek": float(tab.loc[tab.mass == 0.10, "mam_dG"].iloc[0]),
            "bhac5": float(tab.loc[tab.mass == 0.10, "bhac5_dG"].iloc[0]),
            "bhac1": float(tab.loc[tab.mass == 0.10, "bhac1_dG"].iloc[0]),
            "pkg_dVis": float(tab.loc[tab.mass == 0.10, "pkg_dVis"].iloc[0]),
        },
        "dG_at_0p15Msun": {
            "mamajek": float(tab.loc[tab.mass == 0.15, "mam_dG"].iloc[0]),
            "bhac5": float(tab.loc[tab.mass == 0.15, "bhac5_dG"].iloc[0]),
            "emp_metal_poor": float(tab.loc[tab.mass == 0.15, "emp_metal_poor_dG"].iloc[0]),
            "emp_solar": float(tab.loc[tab.mass == 0.15, "emp_solar_dG"].iloc[0]),
            "emp_metal_rich": float(tab.loc[tab.mass == 0.15, "emp_metal_rich_dG"].iloc[0]),
            "pkg_dVis": float(tab.loc[tab.mass == 0.15, "pkg_dVis"].iloc[0]),
        },
        "dG_at_0p20Msun": {
            "mamajek": float(tab.loc[tab.mass == 0.20, "mam_dG"].iloc[0]),
            "bhac5": float(tab.loc[tab.mass == 0.20, "bhac5_dG"].iloc[0]),
            "emp_metal_poor": float(tab.loc[tab.mass == 0.20, "emp_metal_poor_dG"].iloc[0]),
            "emp_solar": float(tab.loc[tab.mass == 0.20, "emp_solar_dG"].iloc[0]),
            "emp_metal_rich": float(tab.loc[tab.mass == 0.20, "emp_metal_rich_dG"].iloc[0]),
            "pkg_dVis": float(tab.loc[tab.mass == 0.20, "pkg_dVis"].iloc[0]),
        },
    }
    (OUT / "passband_summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
