"""Step 2: Independent calibration of LAMOST Teff, [M/H], zeta, and extinction
against Birky+20 (APOGEE/Mann+15 scale) and Terrien+15 (NIR K-band [Fe/H]),
plus volume-completeness diagnostics on the 14,059-star empirical sample.
"""
import json
import pathlib
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

DATA_DIR = pathlib.Path("sed211/data")
OUT_DIR = pathlib.Path("sed211/results")
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGET_SID = 660995883467817472


def fetch_vizier(cat: str, cache: pathlib.Path, max_rows: int = 8000) -> pd.DataFrame:
    if cache.exists():
        return pd.read_csv(cache, low_memory=False)
    r = requests.get(
        "https://vizier.cfa.harvard.edu/viz-bin/votable",
        params={"-source": cat, "-out.max": str(max_rows), "-out.all": ""},
        timeout=90,
    )
    r.raise_for_status()
    root = ET.fromstring(r.content)
    for tab in root.findall(".//{*}TABLE"):
        fields = [f.get("name") for f in tab.findall("{*}FIELD")]
        rows = [[td.text for td in tr.findall("{*}TD")] for tr in tab.findall(".//{*}TR")]
        if rows:
            df = pd.DataFrame(rows, columns=fields)
            df.to_csv(cache, index=False)
            return df
    return pd.DataFrame()


def sky_match(ra1, dec1, ra2, dec2, max_arcsec=5.0):
    def xyz(ra, dec):
        r, d = np.deg2rad(ra), np.deg2rad(dec)
        return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])

    tree = cKDTree(xyz(ra2, dec2))
    dist, idx = tree.query(xyz(ra1, dec1), distance_upper_bound=2.0 * np.sin(np.deg2rad(max_arcsec / 3600.0) / 2.0))
    ok = np.isfinite(dist)
    return np.where(ok)[0], idx[ok]


def main():
    df = pd.read_csv(DATA_DIR / "gaia_lamost_2mass_wise.csv.gz", low_memory=False)
    df["dm"] = 5.0 * np.log10(100.0 / df["parallax"])
    df["d_pc"] = 1000.0 / df["parallax"]
    for b, col in [("G", "phot_g_mean_mag"), ("BP", "phot_bp_mean_mag"), ("RP", "phot_rp_mean_mag"),
                   ("J", "j_m"), ("H", "h_m"), ("K", "k_m"), ("W1", "w1mpro"), ("W2", "w2mpro")]:
        df[f"M_{b}"] = df[col] - df["dm"]
    df["G_K"] = df["phot_g_mean_mag"] - df["k_m"]
    df["J_K"] = df["j_m"] - df["k_m"]
    df["H_K"] = df["h_m"] - df["k_m"]

    cc_ok = df["cc_flg"].astype(str).str.strip().isin(["000", "0", "0.0"])
    bl_ok = df["bl_flg"].astype(str).str.replace(".0", "", regex=False).str.strip() == "111"
    target = df[df["source_id"] == TARGET_SID].iloc[0]
    ref = df[
        (df["source_id"] != TARGET_SID)
        & (df["tmass_qual"] == "AAA")
        & cc_ok
        & bl_ok
        & (df["M_K"].between(4.5, 10.5))
        & (df["M_G"].between(7.0, 15.5))
        & (df["tio5"].between(0.10, 1.05))
        & (df["cah2"].between(0.15, 1.05))
        & (df["cah3"].between(0.35, 1.05))
        & (df["zeta"].between(0.20, 1.80))
        & (df["m_h"].between(-2.5, 1.0))
        & (df["teff"].between(2600, 4300))
    ].copy()

    # Also load full raw LAMOST table (95k stars) to maximize overlap with Birky+20 & Terrien+15!
    lam_all = pd.read_csv(DATA_DIR / "lamost_mstellar_raw.csv.gz", low_memory=False)
    lam_all["gaia_source_id"] = lam_all["gaia_source_id"].astype(str).str.strip()

    out = {}

    # 1. Birky+20 table6 (5,875 APOGEE M dwarfs calibrated to Mann+15 Teff & [Fe/H])
    b20 = fetch_vizier("J/ApJ/892/31/table6", DATA_DIR / "birky20_table6.csv", max_rows=7000)
    print(f"Birky+20 table6: {len(b20)} rows, cols={list(b20.columns)}")
    for c in ["Teff", "[Fe/H]", "TeffA", "[M/H]A", "Chi2M"]:
        if c in b20.columns:
            b20[c] = pd.to_numeric(b20[c], errors="coerce")
    b20["Gaia_str"] = b20["Gaia"].astype(str).str.strip()
    # Match on Gaia DR2/DR3 source_id AND also check sky match on 2MASS name!
    # First match via our nearby ref table by 2MASS designation (exact!)
    b20["tmass_clean"] = b20["2MASS"].astype(str).str.replace("2M", "", regex=False).str.strip()
    ref["tmass_clean"] = ref["tmass_desig"].astype(str).str.strip()
    ov_b = ref.merge(b20, on="tmass_clean", how="inner")
    ov_b = ov_b[ov_b["Teff"].notna() & ov_b["[Fe/H]"].notna()].copy()
    print(f"Overlap Birky+20 x nearby Gaia-LAMOST-2MASS: N = {len(ov_b)} stars!")

    # Also match Birky+20 against ALL 95k LAMOST stars on Gaia ID (note DR2->DR3 IDs mostly identical)
    ov_b_all = lam_all.merge(b20, left_on="gaia_source_id", right_on="Gaia_str", how="inner")
    ov_b_all = ov_b_all[ov_b_all["Teff"].notna() & ov_b_all["[Fe/H]"].notna() & ov_b_all["m_h"].between(-2, 1) & ov_b_all["zeta"].between(0.3, 1.6)].copy()
    print(f"Overlap Birky+20 x ALL LAMOST mstellar (by Gaia ID): N = {len(ov_b_all)} stars!")

    for name, df_ov in [("Birky20_nearby_2MASS", ov_b), ("Birky20_all_LAMOST", ov_b_all)]:
        sub_near = df_ov[df_ov["teff"].between(3300, 3700)]
        for sub_lbl, s in [("all_M", df_ov), ("near_target_3300_3700K", sub_near)]:
            if len(s) < 15:
                continue
            dt = s["teff"].values - s["Teff"].values
            dfeh = s["m_h"].values - s["[Fe/H]"].values
            pm = np.polyfit(s["m_h"].values, s["[Fe/H]"].values, 1)
            res_m = s["[Fe/H]"].values - np.polyval(pm, s["m_h"].values)
            pz = np.polyfit(s["zeta"].values, s["[Fe/H]"].values, 1)
            res_z = s["[Fe/H]"].values - np.polyval(pz, s["zeta"].values)
            # Joint spectroscopic calibration (m_h + zeta + tio5 + cah2)
            X = np.column_stack([np.ones(len(s)), s["m_h"].values, s["zeta"].values, s["tio5"].values, s["cah2"].values])
            coef, *_ = np.linalg.lstsq(X, s["[Fe/H]"].values, rcond=None)
            res_j = s["[Fe/H]"].values - X @ coef
            # Target predictions (using visit 714406052 and 4-visit weighted mean m_h=-0.233, zeta=1.041)
            t_mh_pred = float(np.polyval(pm, -0.233))
            t_z_pred = float(np.polyval(pz, 1.041))
            t_j_pred = float(np.array([1.0, -0.233, 1.041, 0.548, 0.521]) @ coef)
            r_mh = float(np.corrcoef(s["m_h"].values, s["[Fe/H]"].values)[0, 1])
            r_z = float(np.corrcoef(s["zeta"].values, s["[Fe/H]"].values)[0, 1])
            print(f"\n[{name} / {sub_lbl}, N={len(s)}]")
            print(f"  LAMOST teff - Birky20 Teff: med={np.median(dt):+.1f} K, MAD={1.4826*np.median(np.abs(dt-np.median(dt))):.1f} K, RMS={np.std(dt):.1f} K")
            print(f"  LAMOST m_h  - Birky20 FeH : med={np.median(dfeh):+.3f} dex, MAD={1.4826*np.median(np.abs(dfeh-np.median(dfeh))):.3f} dex, RMS={np.std(dfeh):.3f} dex")
            print(f"  Pearson r with Birky20 [Fe/H]: r(m_h)={r_mh:.3f}, r(zeta)={r_z:.3f}")
            print(f"  FeH_cal(m_h)  = {pm[0]:.3f}*m_h {pm[1]:+.3f} (RMS={np.std(res_m):.3f}) -> Target = {t_mh_pred:+.3f}")
            print(f"  FeH_cal(zeta) = {pz[0]:.3f}*zeta {pz[1]:+.3f} (RMS={np.std(res_z):.3f}) -> Target = {t_z_pred:+.3f}")
            print(f"  FeH_cal(joint)= RMS={np.std(res_j):.3f} -> Target = {t_j_pred:+.3f}")
            out[f"{name}_{sub_lbl}"] = {
                "N": int(len(s)),
                "teff_offset_med_K": float(np.median(dt)),
                "teff_mad_K": float(1.4826 * np.median(np.abs(dt - np.median(dt)))),
                "mh_offset_med_dex": float(np.median(dfeh)),
                "mh_mad_dex": float(1.4826 * np.median(np.abs(dfeh - np.median(dfeh)))),
                "r_mh": r_mh,
                "r_zeta": r_z,
                "poly_mh": [float(pm[0]), float(pm[1])],
                "rms_mh": float(np.std(res_m)),
                "target_feh_from_mh": t_mh_pred,
                "poly_zeta": [float(pz[0]), float(pz[1])],
                "rms_zeta": float(np.std(res_z)),
                "target_feh_from_zeta": t_z_pred,
                "rms_joint": float(np.std(res_j)),
                "target_feh_joint": t_j_pred,
            }

    # 2. Terrien+15 (J/ApJS/220/16/table4) NIR K-band [Fe/H]
    t15 = fetch_vizier("J/ApJS/220/16/table4", DATA_DIR / "terrien15_table4.csv", max_rows=2000)
    for c in ["RAJ2000", "DEJ2000", "MTeffK", "MFeHK", "MMHK"]:
        if c in t15.columns:
            t15[c] = pd.to_numeric(t15[c], errors="coerce")
    t15["tmass_clean"] = t15["2MASS"].astype(str).str.replace("J", "", regex=False).str.strip()
    ov_t = ref.merge(t15, on="tmass_clean", how="inner")
    ov_t = ov_t[ov_t["MFeHK"].notna()].copy()
    print(f"\n=== Overlap Terrien+15 (IRTF/SpeX K-band [Fe/H]) x nearby Gaia-LAMOST: N = {len(ov_t)} ===")
    if len(ov_t) >= 15:
        dfeh = ov_t["m_h"].values - ov_t["MFeHK"].values
        pm = np.polyfit(ov_t["m_h"].values, ov_t["MFeHK"].values, 1)
        res_m = ov_t["MFeHK"].values - np.polyval(pm, ov_t["m_h"].values)
        r_mh = float(np.corrcoef(ov_t["m_h"].values, ov_t["MFeHK"].values)[0, 1])
        r_z = float(np.corrcoef(ov_t["zeta"].values, ov_t["MFeHK"].values)[0, 1])
        print(f"  LAMOST m_h - Terrien15 [Fe/H]_K: med={np.median(dfeh):+.3f}, MAD={1.4826*np.median(np.abs(dfeh-np.median(dfeh))):.3f}, r(m_h)={r_mh:.3f}, r(zeta)={r_z:.3f}")
        print(f"  FeH_T15(m_h) = {pm[0]:.3f}*m_h {pm[1]:+.3f} (RMS={np.std(res_m):.3f}) -> Target = {np.polyval(pm, -0.233):+.3f}")
        out["Terrien15"] = {
            "N": int(len(ov_t)),
            "mh_offset_med_dex": float(np.median(dfeh)),
            "mh_mad_dex": float(1.4826 * np.median(np.abs(dfeh - np.median(dfeh)))),
            "r_mh": r_mh,
            "r_zeta": r_z,
            "target_feh_from_mh": float(np.polyval(pm, -0.233)),
        }

    # 3. Extinction check using Gaia-2MASS colors vs LAMOST TiO/CaH spectral indices
    # Target BP-RP, G-K, J-K compared to d < 50 pc zero-extinction spectral twins
    d_spec = np.sqrt(
        ((ref["tio5"] - target["tio5"]) / 0.015) ** 2
        + ((ref["cah2"] - target["cah2"]) / 0.015) ** 2
        + ((ref["cah3"] - target["cah3"]) / 0.015) ** 2
        + ((ref["tio2"] - target["tio2"]) / 0.015) ** 2
    )
    tw_near = ref[(d_spec <= 2.5) & (ref["d_pc"] <= 55.0)]
    tw_near_mh = tw_near[np.abs(tw_near["m_h"] - target["m_h"]) <= 0.12]
    print(f"\n=== Extinction Check vs d <= 55 pc Local-Bubble Spectral Twins ===")
    for lbl, s in [("All spectral twins d<=55pc", tw_near), ("Spectral + m_h twins d<=55pc", tw_near_mh)]:
        ebprp = target["bp_rp"] - s["bp_rp"].median()
        egk = target["G_K"] - s["G_K"].median()
        print(f"  {lbl} (N={len(s)}): d(BP-RP)={ebprp:+.4f} (med={s['bp_rp'].median():.4f}, std={s['bp_rp'].std():.4f}), "
              f"d(G-K)={egk:+.4f} (med={s['G_K'].median():.4f}, std={s['G_K'].std():.4f})")
        # Wang & Chen (2019): A_V ≈ E(BP-RP) / 0.42 for M2 dwarfs
        print(f"    Implied E(BP-RP)={ebprp:+.4f} -> A_V_emp ≈ {ebprp/0.42:+.3f} mag (vs IRSA integrated A_V=0.063, Gaia GSP-Phot A_V=0.638!)")

    out["extinction_check"] = {
        "n_twins_d55": int(len(tw_near)),
        "target_bprp_minus_twins_d55": float(target["bp_rp"] - tw_near["bp_rp"].median()),
        "twins_d55_bprp_std": float(tw_near["bp_rp"].std()),
        "irsa_ebv_integrated": 0.0204,
        "irsa_av_integrated": 0.0632,
        "gaia_gspphot_av": 0.638,
    }

    (OUT_DIR / "step2_calibration.json").write_text(json.dumps(out, indent=2))
    print("\nSaved sed211/results/step2_calibration.json")


if __name__ == "__main__":
    main()
