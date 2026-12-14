"""
Step 2b: Strictly pre-retrieval (ZERO pixels) Gaia DR4 field catalog projection onto
NEWFIRM im4 (8 interior exposures) and im3 (4 interior exposures), color-predicted
J/H/K brightness mapping, and frozen TRAIN / AUDIT / BRIGHT_PROBE / POSITIVE_CONTROL design.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

RAW_META = Path("newfirm211/raw_meta")
DATA_DIR = Path("newfirm211/data")
DATA_DIR.mkdir(parents=True, exist_ok=True)

TGT_ID = 660995883467817472


def approx_chip_xy_vec(hdu: dict, ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    crval1 = float(hdu["CRVAL1"])
    crval2 = float(hdu["CRVAL2"])
    crpix1 = float(hdu["CRPIX1"])
    crpix2 = float(hdu["CRPIX2"])
    M = np.array([
        [float(hdu["CD1_1"]), float(hdu["CD1_2"])],
        [float(hdu["CD2_1"]), float(hdu["CD2_2"])],
    ], dtype=float)
    a0, d0 = math.radians(crval1), math.radians(crval2)
    a = np.radians(ra_deg)
    d = np.radians(dec_deg)
    cos_c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    xi = np.degrees(np.cos(d) * np.sin(a - a0) / cos_c)
    eta = np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / cos_c)
    Minv = np.linalg.inv(M)
    dx = Minv[0, 0] * xi + Minv[0, 1] * eta
    dy = Minv[1, 0] * xi + Minv[1, 1] * eta
    return crpix1 + dx, crpix2 + dy


def fit_color_relations_from_wfcam06():
    """Read-only empirical G-J, G-H, G-K vs BP-RP from wfcam06 static catalog (ONLY to predict brightness pre-retrieval)."""
    wdf = pd.read_csv("wfcam06/data/cam2_frozen_catalog.csv")
    print("wfcam06 catalog cols:", list(wdf.columns))
    # Find G, BP-RP, J, H, K columns
    g_col, c_col, j_col, h_col, k_col = "Gmag", "bp_rp", "Jmag", "Hmag", "Kmag"
    sub = wdf[[g_col, c_col, j_col, h_col, k_col]].dropna()
    x = sub[c_col].to_numpy()
    rels = {}
    for band, bcol in [("J", j_col), ("H", h_col), ("K", k_col)]:
        y = (sub[g_col] - sub[bcol]).to_numpy()
        coef = np.polyfit(x, y, 2)
        resid = np.std(y - np.polyval(coef, x))
        rels[band] = coef.tolist()
        print(f"  G-{band} vs BP-RP (N={len(sub)}): coef={np.round(coef,4)}, rms={resid:.3f} mag")
    return rels


def main():
    rels = fit_color_relations_from_wfcam06()

    gaia = pd.read_parquet("cfh2000/data/gaia_dr4_field_cfh12k.parquet")
    print(f"\nLoaded Gaia DR4 field: {len(gaia)} sources")

    # Compute nearest Gaia neighbor distance (arcsec) for every star
    ra_rad = np.radians(gaia["ra"].to_numpy())
    dec_rad = np.radians(gaia["dec"].to_numpy())
    cosd = np.cos(dec_rad)
    # Use xyz KDTree for exact spherical nearest neighbor
    from scipy.spatial import cKDTree
    xyz = np.column_stack([np.cos(dec_rad) * np.cos(ra_rad), np.cos(dec_rad) * np.sin(ra_rad), np.sin(dec_rad)])
    tree = cKDTree(xyz)
    dists, idxs = tree.query(xyz, k=2)
    nn_arcsec = np.degrees(2.0 * np.arcsin(np.clip(dists[:, 1] / 2.0, 0.0, 1.0))) * 3600.0
    gaia["nn_gaia_arcsec"] = nn_arcsec
    gaia["nn_gaia_id"] = gaia["source_id"].to_numpy()[idxs[:, 1]]
    gaia["nn_gaia_g"] = gaia["phot_g_mean_mag"].to_numpy()[idxs[:, 1]]

    # Target separation
    tgt = gaia[gaia["source_id"] == TGT_ID].iloc[0]
    t_xyz = np.array([
        math.cos(math.radians(tgt["dec"])) * math.cos(math.radians(tgt["ra"])),
        math.cos(math.radians(tgt["dec"])) * math.sin(math.radians(tgt["ra"])),
        math.sin(math.radians(tgt["dec"])),
    ])
    dot = np.clip(xyz @ t_xyz, -1.0, 1.0)
    gaia["sep_tgt_arcsec"] = np.degrees(np.arccos(dot)) * 3600.0

    # Predicted J, H, K from G and BP-RP (clipped BP-RP to [0.5, 3.5] for safe poly eval)
    bprp_clip = np.clip(gaia["bp_rp"].fillna(1.2).to_numpy(), 0.4, 3.5)
    gmag = gaia["phot_g_mean_mag"].to_numpy()
    for b in ("J", "H", "K"):
        gaia[f"{b}_pred"] = gmag - np.polyval(rels[b], bprp_clip)

    # Propagate positions to 2015.184 (MJD 57090.15) roughly for footprint check
    t_obs = Time(57090.15, format="mjd", scale="utc")
    t_ref = Time(2017.5, format="jyear", scale="tcb")
    dt_yr = (t_obs.tcb.mjd - t_ref.tcb.mjd) / 365.25
    pmra = gaia["pmra"].fillna(0.0).to_numpy()
    pmdec = gaia["pmdec"].fillna(0.0).to_numpy()
    ra_15 = gaia["ra"].to_numpy() + (pmra * dt_yr / 3600000.0) / np.cos(dec_rad)
    dec_15 = gaia["dec"].to_numpy() + (pmdec * dt_yr / 3600000.0)

    # Load parsed headers for the 36 interior exposures (8 im4 + 4 im3 per band)
    audit = pd.read_csv(RAW_META / "02_header_footprint_audit.csv")
    interior = audit[(audit["on_chip"]) & (audit["margin_pix"] >= 30.0)].copy()
    parsed = json.loads((RAW_META / "02_parsed_headers_sanitized.json").read_text())

    # Count how many of the 8 im4 KXs exposures and 4 im3 KXs exposures each star sits on with margin >= 30 pix
    for chip_name, hdu_idx in [("im4", 4), ("im3", 3)]:
        sub_exp = interior[(interior["filter"] == "KXs") & (interior["best_chip"] == chip_name)]
        min_marg = np.full(len(gaia), 1e9)
        n_hit = np.zeros(len(gaia), dtype=int)
        xs_list, ys_list = [], []
        for fname in sub_exp["archive_name"]:
            hc = parsed[fname]["hdus"][str(hdu_idx)]
            x, y = approx_chip_xy_vec(hc, ra_15, dec_15)
            m = np.minimum.reduce([x - 1.0, 2046.0 - x, y - 1.0, 2046.0 - y])
            n_hit += (m >= 30.0).astype(int)
            min_marg = np.minimum(min_marg, m)
            xs_list.append(x)
            ys_list.append(y)
        gaia[f"n_hit_{chip_name}"] = n_hit
        gaia[f"min_marg_{chip_name}"] = min_marg
        gaia[f"x_med_{chip_name}"] = np.median(xs_list, axis=0)
        gaia[f"y_med_{chip_name}"] = np.median(ys_list, axis=0)

    # Check clean single-star pool on im4 (n_hit_im4 >= 6) and im3 (n_hit_im3 >= 3)
    base_clean = (
        (gaia["source_id"] != TGT_ID)
        & (gaia["sep_tgt_arcsec"] >= 45.0)
        & (gaia["ruwe"].fillna(99.0) < 1.25)
        & (gaia["ipd_frac_multi_peak"].fillna(99) == 0)
        & (gaia["blended"].fillna(1) == 0)
        & (~gaia["unreliable_astrometry"].fillna(True))
        & (~gaia["in_long211_nss"].fillna(True))
        & (gaia["nn_gaia_arcsec"] >= 8.0)
        & (gaia["pmra_error"].fillna(99.0) <= 0.35)
        & (gaia["pmdec_error"].fillna(99.0) <= 0.35)
        & (gaia["parallax_error"].fillna(99.0) <= 0.35)
        & (gaia["bp_rp"].notna())
    )

    for chip, req_n in [("im4", 8), ("im4", 6), ("im3", 4)]:
        c_all = gaia[base_clean & (gaia[f"n_hit_{chip}"] >= req_n)]
        c_bright = c_all[(c_all["K_pred"] >= 9.5) & (c_all["K_pred"] <= 12.2)]
        c_faint = c_all[(c_all["K_pred"] > 12.2) & (c_all["K_pred"] <= 15.2)]
        c_red = c_all[(c_all["K_pred"] >= 11.0) & (c_all["K_pred"] <= 15.2) & (c_all["bp_rp"] >= 2.0)]
        print(f"\n=== Clean controls on {chip} (n_hit >= {req_n}) ===")
        print(f"  Total clean: {len(c_all)} | Bright K=[9.5..12.2]: {len(c_bright)} | Linear-cand K=[12.2..15.2]: {len(c_faint)} | Red (BP-RP>=2.0): {len(c_red)}")
        # Distribution by K_pred bin
        bins = [9.0, 10.5, 11.5, 12.0, 12.5, 13.0, 13.5, 14.0, 14.5, 15.0, 16.0]
        hist, _ = np.histogram(c_all["K_pred"], bins=bins)
        print("  K_pred bins:", [(f"{bins[i]:.1f}-{bins[i+1]:.1f}", int(hist[i])) for i in range(len(hist))])

    # Positive controls on im4 (n_hit_im4 >= 6) or im3 (n_hit_im3 >= 3): resolved Gaia pairs 0.2..2.0" or RUWE > 2.5
    for chip, req_n in [("im4", 6), ("im3", 3)]:
        pos_pair = gaia[
            (gaia["source_id"] != TGT_ID)
            & (gaia["sep_tgt_arcsec"] >= 45.0)
            & (gaia[f"n_hit_{chip}"] >= req_n)
            & (gaia["K_pred"].between(11.0, 15.0))
            & (gaia["nn_gaia_arcsec"].between(0.18, 2.0))
        ].sort_values("nn_gaia_arcsec")
        pos_ruwe = gaia[
            (gaia["source_id"] != TGT_ID)
            & (gaia["sep_tgt_arcsec"] >= 45.0)
            & (gaia[f"n_hit_{chip}"] >= req_n)
            & (gaia["K_pred"].between(11.0, 15.0))
            & (gaia["ruwe"] >= 2.5)
            & (gaia["nn_gaia_arcsec"] >= 6.0)
        ].sort_values("ruwe", ascending=False)
        print(f"\n=== Positive controls on {chip} (n_hit >= {req_n}) ===")
        print(f"  Gaia pairs (0.18-2.0\"): {len(pos_pair)}")
        if len(pos_pair):
            print(pos_pair[["source_id","phot_g_mean_mag","bp_rp","K_pred","nn_gaia_arcsec","nn_gaia_g","ruwe"]].head(8).to_string(index=False))
        print(f"  High-RUWE (>=2.5) isolated: {len(pos_ruwe)}")
        if len(pos_ruwe):
            print(pos_ruwe[["source_id","phot_g_mean_mag","bp_rp","K_pred","ruwe","in_long211_nss"]].head(6).to_string(index=False))

    # Also check target's predicted values vs actual
    print(f"\nTarget sanity check: actual J/H/K=(12.04, 11.45, 11.25), pred=({tgt['phot_g_mean_mag']-np.polyval(rels['J'], tgt['bp_rp']):.2f}, {tgt['phot_g_mean_mag']-np.polyval(rels['H'], tgt['bp_rp']):.2f}, {tgt['phot_g_mean_mag']-np.polyval(rels['K'], tgt['bp_rp']):.2f})")


if __name__ == "__main__":
    main()
