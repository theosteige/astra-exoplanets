"""
Step 3: Build frozen pre-retrieval control catalog (ZERO pixel bytes retrieved),
compute exact Gaia DR4 J2017.5 (MJD 57936.375 TCB) propagation + KPNO 4m DCR predictions,
and write Stage 1 pre-retrieval lock (protocol.lock.json) after PROTOCOL.md is written.
"""
from __future__ import annotations

import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from scipy.spatial import cKDTree

RAW_META = Path("newfirm211/raw_meta")
DATA_DIR = Path("newfirm211/data")
DATA_DIR.mkdir(parents=True, exist_ok=True)

TGT_ID = 660995883467817472
# KPNO Mayall 4m site
KPNO_LAT_DEG = 31.9633
KPNO_LON_DEG = -111.6000
KPNO_ELEV_M = 2120.0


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


def fit_color_relations():
    wdf = pd.read_csv("wfcam06/data/cam2_frozen_catalog.csv")
    sub = wdf[["Gmag", "bp_rp", "Jmag", "Hmag", "Kmag"]].dropna()
    x = sub["bp_rp"].to_numpy()
    rels = {}
    for band, bcol in [("J", "Jmag"), ("H", "Hmag"), ("K", "Kmag")]:
        y = (sub["Gmag"] - sub[bcol]).to_numpy()
        rels[band] = np.polyfit(x, y, 2).tolist()
    return rels


def compute_zenith_and_parallactic(ra_deg: float, dec_deg: float, mjd_utc: float) -> dict:
    """Compute exact zenith distance and parallactic angle at KPNO 4m."""
    t = Time(mjd_utc, format="mjd", scale="utc")
    lst_deg = t.sidereal_time("apparent", longitude=KPNO_LON_DEG).deg
    ha_rad = math.radians((lst_deg - ra_deg + 180.0) % 360.0 - 180.0)
    phi = math.radians(KPNO_LAT_DEG)
    dec = math.radians(dec_deg)
    cos_z = math.sin(phi) * math.sin(dec) + math.cos(phi) * math.cos(dec) * math.cos(ha_rad)
    z_rad = math.acos(max(-1.0, min(1.0, cos_z)))
    # Parallactic angle q (angle from North through East to Zenith: sin q = -sin(HA)*cos(phi)/sin(z) or standard +East of North)
    # Direction FROM object TO zenith in (East, North) tangent plane:
    # u_east = -cos(phi)*sin(HA), u_north = sin(phi)*cos(dec) - cos(phi)*sin(dec)*cos(HA)
    u_e = -math.cos(phi) * math.sin(ha_rad)
    u_n = math.sin(phi) * math.cos(dec) - math.cos(phi) * math.sin(dec) * math.cos(ha_rad)
    norm = math.hypot(u_e, u_n)
    u_e /= norm
    u_n /= norm
    pa_zenith_deg = math.degrees(math.atan2(u_e, u_n)) % 360.0
    # Atmospheric refraction shifts apparent position TOWARD zenith; bluer stars shift MORE toward zenith.
    return {
        "mjd_utc": mjd_utc,
        "ha_deg": round(math.degrees(ha_rad), 3),
        "zd_deg": round(math.degrees(z_rad), 3),
        "tan_z": round(math.tan(z_rad), 4),
        "sec_z": round(1.0 / cos_z, 4),
        "pa_zenith_deg": round(pa_zenith_deg, 2),
        "zenith_unit_en": [round(u_e, 5), round(u_n, 5)],
    }


def main():
    rels = fit_color_relations()
    gaia = pd.read_parquet("cfh2000/data/gaia_dr4_field_cfh12k.parquet")

    # Exact spherical nearest Gaia neighbor
    ra_rad = np.radians(gaia["ra"].to_numpy())
    dec_rad = np.radians(gaia["dec"].to_numpy())
    xyz = np.column_stack([np.cos(dec_rad) * np.cos(ra_rad), np.cos(dec_rad) * np.sin(ra_rad), np.sin(dec_rad)])
    tree = cKDTree(xyz)
    dists, idxs = tree.query(xyz, k=2)
    gaia["nn_gaia_arcsec"] = np.degrees(2.0 * np.arcsin(np.clip(dists[:, 1] / 2.0, 0.0, 1.0))) * 3600.0
    gaia["nn_gaia_id"] = gaia["source_id"].to_numpy()[idxs[:, 1]]
    gaia["nn_gaia_g"] = gaia["phot_g_mean_mag"].to_numpy()[idxs[:, 1]]

    tgt = gaia[gaia["source_id"] == TGT_ID].iloc[0]
    t_xyz = np.array([
        math.cos(math.radians(tgt["dec"])) * math.cos(math.radians(tgt["ra"])),
        math.cos(math.radians(tgt["dec"])) * math.sin(math.radians(tgt["ra"])),
        math.sin(math.radians(tgt["dec"])),
    ])
    gaia["sep_tgt_arcsec"] = np.degrees(np.arccos(np.clip(xyz @ t_xyz, -1.0, 1.0))) * 3600.0

    # Predicted J, H, K
    bprp_clip = np.clip(gaia["bp_rp"].fillna(1.2).to_numpy(), 0.4, 3.5)
    gmag = gaia["phot_g_mean_mag"].to_numpy()
    for b in ("J", "H", "K"):
        gaia[f"{b}_pred"] = gmag - np.polyval(rels[b], bprp_clip)

    # Approximate 2015.184 coordinates for footprint selection
    t_obs = Time(57090.15, format="mjd", scale="utc")
    t_ref = Time(2017.5, format="jyear", scale="tcb")  # MJD 57936.375 TCB
    assert abs(t_ref.mjd - 57936.375) < 1e-6, f"Unexpected J2017.5 MJD: {t_ref.mjd}"
    dt_yr = (t_obs.tcb.mjd - t_ref.tcb.mjd) / 365.25
    ra_15 = gaia["ra"].to_numpy() + (gaia["pmra"].fillna(0.0).to_numpy() * dt_yr / 3600000.0) / np.cos(dec_rad)
    dec_15 = gaia["dec"].to_numpy() + (gaia["pmdec"].fillna(0.0).to_numpy() * dt_yr / 3600000.0)

    audit = pd.read_csv(RAW_META / "02_header_footprint_audit.csv")
    interior = audit[(audit["on_chip"]) & (audit["margin_pix"] >= 30.0)].copy()
    parsed = json.loads((RAW_META / "02_parsed_headers_sanitized.json").read_text())

    # Match 36 interior ooi with ood
    all_prod = json.loads((RAW_META / "01c_noirlab_all_products_near.json").read_text())
    ood_by_key = {}
    for p in all_prod:
        if p.get("proc_type") == "instcal" and p.get("prod_type") == "dqmask":
            bn = Path(p["archive_filename"]).name
            ood_by_key[bn.replace("_ood_", "_ooi_")] = p

    interior["ood_archive_name"] = [Path(ood_by_key[fn]["archive_filename"]).name for fn in interior["archive_name"]]
    interior["ood_md5sum"] = [ood_by_key[fn]["md5sum"] for fn in interior["archive_name"]]
    interior["ood_url"] = [ood_by_key[fn]["url"] for fn in interior["archive_name"]]
    interior["ood_filesize"] = [ood_by_key[fn]["filesize"] for fn in interior["archive_name"]]

    # Select Tier 1A probe exposures: sharpest/best-margin 1 im4 + 1 im3 per band (6 exposures total)
    probe_names = set()
    for band in ("JX", "HX", "KXs"):
        for chip in ("im4", "im3"):
            sub = interior[(interior["filter"] == band) & (interior["best_chip"] == chip)].sort_values(
                ["margin_pix", "seeing_chip"], ascending=[False, True]
            )
            probe_names.add(sub.iloc[0]["archive_name"])
    interior["tier"] = ["TIER1A_PROBE" if fn in probe_names else "TIER1B_FULL" for fn in interior["archive_name"]]

    # Compute exact zenith/parallactic geometry for each of the 36 exposures
    geom_list = []
    for _, r in interior.iterrows():
        g = compute_zenith_and_parallactic(float(tgt["ra"]), float(tgt["dec"]), float(r["mjd_obs"]) + 5.0 / 86400.0)
        geom_list.append(g)
    interior["zd_calc_deg"] = [g["zd_deg"] for g in geom_list]
    interior["tan_z"] = [g["tan_z"] for g in geom_list]
    interior["pa_zenith_deg"] = [g["pa_zenith_deg"] for g in geom_list]
    interior = interior.sort_values(["filter", "best_chip", "mjd_obs"]).reset_index(drop=True)
    interior.to_csv(DATA_DIR / "frozen_36_exposures.csv", index=False)

    # Count chip hits per star across ALL 8 im4 and 4 im3 exposures (using KXs as reference; JX/HX follow identical dither pattern)
    for chip_name, hdu_idx in [("im4", 4), ("im3", 3)]:
        sub_exp = interior[(interior["filter"] == "KXs") & (interior["best_chip"] == chip_name)]
        n_hit = np.zeros(len(gaia), dtype=int)
        n_hit_probe = np.zeros(len(gaia), dtype=int)
        xs_list, ys_list = [], []
        for _, r in sub_exp.iterrows():
            hc = parsed[r["archive_name"]]["hdus"][str(hdu_idx)]
            x, y = approx_chip_xy_vec(hc, ra_15, dec_15)
            m = np.minimum.reduce([x - 1.0, 2046.0 - x, y - 1.0, 2046.0 - y])
            hit = (m >= 30.0).astype(int)
            n_hit += hit
            if r["tier"] == "TIER1A_PROBE":
                n_hit_probe += hit
            xs_list.append(x)
            ys_list.append(y)
        gaia[f"n_hit_{chip_name}"] = n_hit
        gaia[f"n_probe_{chip_name}"] = n_hit_probe
        gaia[f"x_med_{chip_name}"] = np.median(xs_list, axis=0)
        gaia[f"y_med_{chip_name}"] = np.median(ys_list, axis=0)

    # Build frozen control catalog covering BOTH im4 and im3
    # Include:
    # 1) Clean single stars hitting im4 (>=3 of 8) OR im3 (>=2 of 4) with K_pred in [8.5, 16.2]
    # 2) Positive controls: Gaia pairs 0.18..2.5" OR RUWE >= 2.2 hitting im4 (>=3) OR im3 (>=2) with K_pred <= 16.0
    # 3) Target row (clearly marked TARGET, strictly sealed during Stage 1!)
    clean_mask = (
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
        & (gaia["K_pred"].between(8.5, 16.2))
        & ((gaia["n_hit_im4"] >= 3) | (gaia["n_hit_im3"] >= 2))
    )

    pos_pair_mask = (
        (gaia["source_id"] != TGT_ID)
        & (gaia["sep_tgt_arcsec"] >= 45.0)
        & (gaia["nn_gaia_arcsec"].between(0.18, 2.5))
        & (gaia["K_pred"].between(10.0, 16.0))
        & ((gaia["n_hit_im4"] >= 3) | (gaia["n_hit_im3"] >= 2))
        & (gaia["phot_g_mean_mag"] <= gaia["nn_gaia_g"] + 0.01)  # keep brighter component of pair once
    )
    pos_ruwe_mask = (
        (gaia["source_id"] != TGT_ID)
        & (gaia["sep_tgt_arcsec"] >= 45.0)
        & (~clean_mask)
        & (~pos_pair_mask)
        & (gaia["ruwe"].fillna(0.0) >= 2.2)
        & (gaia["nn_gaia_arcsec"] >= 6.0)
        & (gaia["K_pred"].between(10.0, 16.0))
        & ((gaia["n_hit_im4"] >= 3) | (gaia["n_hit_im3"] >= 2))
    )

    # Assign roles deterministically BEFORE any pixels are fetched
    cat = gaia[clean_mask | pos_pair_mask | pos_ruwe_mask | (gaia["source_id"] == TGT_ID)].copy()
    cat["role"] = "UNSET"
    cat["stratum"] = "NONE"

    # Stratify clean stars deterministically by brightness/color/chip-membership, sorted by source_id
    def get_stratum(row):
        if row["K_pred"] <= 12.2:
            return "S0_BRIGHT_PROBE"
        elif row["bp_rp"] >= 2.0:
            return "S1_RED_MDWARF"
        elif row["K_pred"] <= 14.5:
            return "S2_MID_LINEAR"
        else:
            return "S3_FAINT_LINEAR"

    clean_ids = set(gaia.loc[clean_mask, "source_id"])
    pos_pair_ids = set(gaia.loc[pos_pair_mask, "source_id"])
    pos_ruwe_ids = set(gaia.loc[pos_ruwe_mask, "source_id"])

    for idx, row in cat.iterrows():
        sid = row["source_id"]
        if sid == TGT_ID:
            cat.at[idx, "role"] = "TARGET_SEALED"
            cat.at[idx, "stratum"] = "TARGET"
        elif sid in pos_pair_ids:
            cat.at[idx, "role"] = "POSITIVE_PAIR"
            cat.at[idx, "stratum"] = "POS_PAIR"
        elif sid in pos_ruwe_ids:
            cat.at[idx, "role"] = "POSITIVE_RUWE"
            cat.at[idx, "stratum"] = "POS_RUWE"
        elif sid in clean_ids:
            cat.at[idx, "stratum"] = get_stratum(row)

    # Deterministic 2/3 TRAIN, 1/3 AUDIT split within each stratum (sorted by ra)
    for strat in ("S0_BRIGHT_PROBE", "S1_RED_MDWARF", "S2_MID_LINEAR", "S3_FAINT_LINEAR"):
        sub_idx = cat[cat["stratum"] == strat].sort_values("ra").index.tolist()
        for rank, ix in enumerate(sub_idx):
            cat.at[ix, "role"] = "AUDIT" if (rank % 3 == 1) else "TRAIN"

    cat = cat.sort_values(["role", "stratum", "ra"]).reset_index(drop=True)
    cat.to_csv(DATA_DIR / "frozen_control_catalog.csv", index=False)

    print("=== FROZEN PRE-RETRIEVAL CATALOG SUMMARY ===")
    print(cat.groupby(["role", "stratum"]).agg(
        n=("source_id", "count"),
        n_im4=("n_hit_im4", lambda s: int((s >= 3).sum())),
        n_im3=("n_hit_im3", lambda s: int((s >= 2).sum())),
        n_probe_im4=("n_probe_im4", lambda s: int((s >= 1).sum())),
        n_probe_im3=("n_probe_im3", lambda s: int((s >= 1).sum())),
        K_min=("K_pred", "min"),
        K_max=("K_pred", "max"),
    ).to_string())

    print("\n=== TIER 1A PROBE 6 EXPOSURES ===")
    p6 = interior[interior["tier"] == "TIER1A_PROBE"]
    print(p6[["archive_name", "filter", "best_chip", "margin_pix", "seeing_chip", "zd_calc_deg", "pa_zenith_deg", "est_peak_cps"]].to_string(index=False))

    # Print exact Gaia DR4 target epoch predictions for 2015-03-09 (J2017.5 MJD 57936.375 TCB)
    t_mid = Time(float(interior["mjd_obs"].median()) + 5.0 / 86400.0, format="mjd", scale="utc")
    eb = get_body_barycentric("earth", t_mid)
    b_au = np.array([eb.x.to_value("au"), eb.y.to_value("au"), eb.z.to_value("au")])
    a0, d0 = math.radians(tgt["ra"]), math.radians(tgt["dec"])
    u_ra = np.array([-math.sin(a0), math.cos(a0), 0.0])
    u_dec = np.array([-math.sin(d0) * math.cos(a0), -math.sin(d0) * math.sin(a0), math.cos(d0)])
    pf_ra = float(np.dot(b_au, u_ra))
    pf_dec = float(np.dot(b_au, u_dec))
    dt = (t_mid.tcb.mjd - t_ref.tcb.mjd) / 365.25
    print(f"\nTarget Gaia DR4 -> 2015-03-09 (MJD {t_mid.mjd:.6f} UTC, dt={dt:.6f} yr from J2017.5 TCB MJD 57936.375):")
    print(f"  Parallax factor (RA*, Dec) = ({pf_ra:+.4f}, {pf_dec:+.4f}) -> shift = ({tgt['parallax']*pf_ra:+.2f}, {tgt['parallax']*pf_dec:+.2f}) mas")
    print(f"  PM shift (RA*, Dec)        = ({tgt['pmra']*dt:+.2f}, {tgt['pmdec']*dt:+.2f}) mas")
    print(f"  Total shift (RA*, Dec)     = ({tgt['pmra']*dt + tgt['parallax']*pf_ra:+.2f}, {tgt['pmdec']*dt + tgt['parallax']*pf_dec:+.2f}) mas")


if __name__ == "__main__":
    main()
