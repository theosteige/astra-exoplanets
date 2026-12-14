#!/usr/bin/env python3
"""Step 1: Discover K2 EPIC / TIC targets falling inside the exact UKIRT WFCAM Cam 3
detector footprint of w20160122_02084_sf_st.fit[3], cross-match static Gaia DR4 + 2MASS
catalogs (no epoch data), and query ExoFOP static image file-list metadata ONLY for
UKIRT K-band FITS stills.
"""
import csv
import io
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u

ROOT = Path("./wfcam211")
RAW_DIR = ROOT / "raw_meta"
RAW_DIR.mkdir(parents=True, exist_ok=True)

TARGET_FITS = Path("./image211/data/exofop_ukirt/211904757I-kc20160122.fits")
TARGET_EPIC = 211904757
TARGET_TIC = 175264879
TARGET_GAIA = 660995883467817472

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "wfcam211-archival-static-psf/1.0"})

transfer_bytes = 0
network_log = []


def logged_request(method, url, tag, **kwargs):
    global transfer_bytes
    t0 = time.time()
    r = SESSION.request(method, url, **kwargs)
    dt = time.time() - t0
    nbytes = len(r.content)
    transfer_bytes += nbytes
    network_log.append({
        "utc": datetime.now(timezone.utc).isoformat(),
        "tag": tag,
        "method": method,
        "url": url,
        "status": r.status_code,
        "bytes": nbytes,
        "elapsed_s": round(dt, 3),
    })
    r.raise_for_status()
    return r


# 1. Load target WCS (full-frame Cam 3 WCS preserved in HDU 1 header)
with fits.open(TARGET_FITS) as hdul:
    hdr0 = hdul[0].header
    hdr1 = hdul[1].header

wcs_cam3 = WCS(hdr1)
cam3_corners_pix = np.array([[0, 0], [4096, 0], [4096, 4096], [0, 4096], [2048, 2048]], dtype=float)
cam3_corners_sky = wcs_cam3.pixel_to_world(cam3_corners_pix[:, 0], cam3_corners_pix[:, 1])
ra_min = float(np.min(cam3_corners_sky.ra.deg)) - 0.015
ra_max = float(np.max(cam3_corners_sky.ra.deg)) + 0.015
dec_min = float(np.min(cam3_corners_sky.dec.deg)) - 0.015
dec_max = float(np.max(cam3_corners_sky.dec.deg)) + 0.015
ra_cen = float(cam3_corners_sky[4].ra.deg)
dec_cen = float(cam3_corners_sky[4].dec.deg)

print(f"Cam 3 footprint: RA [{ra_min:.4f}, {ra_max:.4f}], Dec [{dec_min:.4f}, {dec_max:.4f}], center ({ra_cen:.5f}, {dec_cen:.5f})")

# 2. Query NASA Exoplanet Archive static k2targets catalog inside Cam 3 footprint
q_k2 = (
    "SELECT epic_number, ra, dec, k2_campaign_str, k2_kmag, k2_kmagerr, "
    "k2_jmag, k2_hmag, k2_vjmag, k2_teff, k2_logg "
    f"FROM k2targets WHERE ra BETWEEN {ra_min:.5f} AND {ra_max:.5f} "
    f"AND dec BETWEEN {dec_min:.5f} AND {dec_max:.5f}"
)
r_k2 = logged_request(
    "GET",
    "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
    tag="nea_k2targets_cam3",
    params={"query": q_k2, "format": "csv"},
    timeout=45,
)
(RAW_DIR / "nea_k2targets_cam3.csv").write_bytes(r_k2.content)
k2_df = pd.read_csv(io.BytesIO(r_k2.content))
# Deduplicate by epic_number (a star observed in multiple campaigns can appear once or more)
k2_df = k2_df.drop_duplicates(subset=["epic_number"]).reset_index(drop=True)
print(f"NEA k2targets unique EPICs in Cam 3 box: {len(k2_df)}")
time.sleep(0.4)

# 3. Query MAST TIC v8.2 static stellar catalog in Cam 3 cone to map EPIC -> TIC and 2MASS/Gaia IDs
tic_payload = {
    "service": "Mast.Catalogs.Tic.Cone",
    "format": "json",
    "params": {"ra": ra_cen, "dec": dec_cen, "radius": 0.185},
    "pagesize": 5000,
    "page": 1,
}
r_tic = logged_request(
    "POST",
    "https://mast.stsci.edu/api/v0/invoke",
    tag="mast_tic_cam3",
    data={"request": json.dumps(tic_payload)},
    timeout=60,
)
tic_json = r_tic.json()
tic_rows = tic_json.get("data", [])
tic_cols_keep = ["ID", "K2", "GAIA", "TWOMASS", "ra", "dec", "Kmag", "e_Kmag", "Jmag", "Hmag", "Tmag", "Teff", "logg", "contratio"]
tic_slim = [{c: row.get(c) for c in tic_cols_keep} for row in tic_rows]
tic_df = pd.DataFrame(tic_slim)
tic_df.to_csv(RAW_DIR / "mast_tic_cam3.csv", index=False)
print(f"MAST TIC v8.2 rows in Cam 3 cone: {len(tic_df)}")
time.sleep(0.4)

# Match each EPIC star to TIC by exact K2 column first, fallback to <2 arcsec sky match
tic_by_k2 = {}
for _, row in tic_df.iterrows():
    k2val = row.get("K2")
    if pd.notna(k2val) and str(k2val).strip():
        try:
            tic_by_k2[int(float(str(k2val).strip()))] = row
        except ValueError:
            pass

sc_tic = SkyCoord(tic_df["ra"].values * u.deg, tic_df["dec"].values * u.deg)
sc_k2 = SkyCoord(k2_df["ra"].values * u.deg, k2_df["dec"].values * u.deg)
idx_nn, sep_nn, _ = sc_k2.match_to_catalog_sky(sc_tic)

matched_rows = []
for i, row in k2_df.iterrows():
    epic = int(row["epic_number"])
    x_full, y_full = wcs_cam3.world_to_pixel(SkyCoord(row["ra"], row["dec"], unit="deg"))
    trow = tic_by_k2.get(epic)
    match_mode = "exact_K2"
    if trow is None and sep_nn[i].arcsec < 2.5:
        trow = tic_df.iloc[int(idx_nn[i])]
        match_mode = f"sky_{sep_nn[i].arcsec:.2f}as"
    matched_rows.append({
        "epic": epic,
        "tic": int(trow["ID"]) if trow is not None and pd.notna(trow["ID"]) else None,
        "tic_match_mode": match_mode if trow is not None else "unmatched",
        "ra_epic": float(row["ra"]),
        "dec_epic": float(row["dec"]),
        "x_full_cam3": float(x_full),
        "y_full_cam3": float(y_full),
        "in_cam3_detector": bool(0 <= x_full <= 4096 and 0 <= y_full <= 4096),
        "k2_campaigns": str(row["k2_campaign_str"]),
        "kmag_2mass": float(trow["Kmag"]) if trow is not None and pd.notna(trow["Kmag"]) else (float(row["k2_kmag"]) if pd.notna(row["k2_kmag"]) else np.nan),
        "jmag_2mass": float(trow["Jmag"]) if trow is not None and pd.notna(trow["Jmag"]) else (float(row["k2_jmag"]) if pd.notna(row["k2_jmag"]) else np.nan),
        "hmag_2mass": float(trow["Hmag"]) if trow is not None and pd.notna(trow["Hmag"]) else (float(row["k2_hmag"]) if pd.notna(row["k2_hmag"]) else np.nan),
        "teff_epic": float(row["k2_teff"]) if pd.notna(row["k2_teff"]) else np.nan,
        "gaia_dr2_tic": str(trow["GAIA"]) if trow is not None and pd.notna(trow["GAIA"]) else "",
    })

cand_df = pd.DataFrame(matched_rows)
in_det = cand_df[cand_df["in_cam3_detector"]].copy().reset_index(drop=True)
print(f"EPIC stars strictly inside Cam 3 [0..4096, 0..4096]: {len(in_det)} (matched to TIC: {in_det['tic'].notna().sum()})")

# 4. Query static Gaia DR4 catalog (gaiadr4.gaia_source + DR3 NSS flags, NO epoch data!) over Cam 3 cone (indexed!)
q_g4 = f"""
SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
       ruwe, astrometric_excess_noise, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
       blended, unreliable_astrometry,
       phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag
FROM gaiadr4.gaia_source
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_cen:.5f}, {dec_cen:.5f}, 0.20))
"""
r_g4 = logged_request(
    "POST",
    "https://gea.esac.esa.int/tap-server/tap/sync",
    tag="gaia_dr4_static_cam3",
    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_g4},
    timeout=45,
)
(RAW_DIR / "gaia_dr4_static_cam3.csv").write_bytes(r_g4.content)
g4_df = pd.read_csv(io.BytesIO(r_g4.content))
g4_df["bp_rp"] = g4_df["phot_bp_mean_mag"] - g4_df["phot_rp_mean_mag"]
print(f"Gaia DR4 static sources in Cam 3 cone: {len(g4_df)}")
time.sleep(0.4)

# Also check Gaia DR3 static non_single_star & duplicated_source flags in the same cone
q_g3_nss = f"""
SELECT source_id, non_single_star, duplicated_source
FROM gaiadr3.gaia_source
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_cen:.5f}, {dec_cen:.5f}, 0.20))
  AND (non_single_star > 0 OR duplicated_source = 'true')
"""
r_g3_nss = logged_request(
    "POST",
    "https://gea.esac.esa.int/tap-server/tap/sync",
    tag="gaia_dr3_nss_cam3",
    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_g3_nss},
    timeout=45,
)
(RAW_DIR / "gaia_dr3_nss_cam3.csv").write_bytes(r_g3_nss.content)
g3_nss_df = pd.read_csv(io.BytesIO(r_g3_nss.content))
g3_nss_ids = set(g3_nss_df["source_id"].astype(int).tolist()) if len(g3_nss_df) > 0 else set()
print(f"Gaia DR3 NSS/duplicated flagged sources in Cam 3 box: {len(g3_nss_ids)}")
time.sleep(0.4)

# Propagate Gaia DR4 positions from 2017.5 to 2016.0574 for accurate matching & neighbor checks
dt_yr = 2016.0574 - 2017.5
pmra_fill = g4_df["pmra"].fillna(0.0).values
pmdec_fill = g4_df["pmdec"].fillna(0.0).values
g4_ra16 = g4_df["ra"].values + (pmra_fill / 3.6e6) * dt_yr / np.cos(np.radians(g4_df["dec"].values))
g4_dec16 = g4_df["dec"].values + (pmdec_fill / 3.6e6) * dt_yr
sc_g4 = SkyCoord(g4_ra16 * u.deg, g4_dec16 * u.deg)

# Match Cam 3 EPIC stars to Gaia DR4 and compute nearest Gaia neighbor distance
sc_in = SkyCoord(in_det["ra_epic"].values * u.deg, in_det["dec_epic"].values * u.deg)
idx1, sep1, _ = sc_in.match_to_catalog_sky(sc_g4, nthneighbor=1)
idx2, sep2, _ = sc_in.match_to_catalog_sky(sc_g4, nthneighbor=2)

gaia_cols = []
for i in range(len(in_det)):
    if sep1[i].arcsec < 2.0:
        grow = g4_df.iloc[int(idx1[i])]
        # Check nearest neighbor to the matched Gaia star itself (excluding self)
        s_self = sc_g4[int(idx1[i])]
        d_all = s_self.separation(sc_g4).arcsec
        d_all[int(idx1[i])] = 9999.0
        nn_idx = int(np.argmin(d_all))
        nn_sep = float(d_all[nn_idx])
        nn_gmag = float(g4_df.iloc[nn_idx]["phot_g_mean_mag"]) if pd.notna(g4_df.iloc[nn_idx]["phot_g_mean_mag"]) else np.nan
        # Count neighbors within 6" and 12"
        n_lt6 = int(np.sum(d_all < 6.0))
        n_lt12 = int(np.sum(d_all < 12.0))
        gaia_cols.append({
            "gaia_dr4_id": int(grow["source_id"]),
            "gaia_match_sep_as": round(float(sep1[i].arcsec), 3),
            "ra_2016": float(g4_ra16[int(idx1[i])]),
            "dec_2016": float(g4_dec16[int(idx1[i])]),
            "gmag": float(grow["phot_g_mean_mag"]) if pd.notna(grow["phot_g_mean_mag"]) else np.nan,
            "bp_rp": float(grow["bp_rp"]) if pd.notna(grow["bp_rp"]) else np.nan,
            "ruwe": float(grow["ruwe"]) if pd.notna(grow["ruwe"]) else np.nan,
            "aen": float(grow["astrometric_excess_noise"]) if pd.notna(grow["astrometric_excess_noise"]) else np.nan,
            "ipd_multi": float(grow["ipd_frac_multi_peak"]) if pd.notna(grow["ipd_frac_multi_peak"]) else np.nan,
            "ipd_harm": float(grow["ipd_gof_harmonic_amplitude"]) if pd.notna(grow["ipd_gof_harmonic_amplitude"]) else np.nan,
            "blended": int(grow["blended"]) if pd.notna(grow["blended"]) else 0,
            "unrel_astro": int(grow["unreliable_astrometry"]) if pd.notna(grow["unreliable_astrometry"]) else 0,
            "g3_nss_or_dup": bool(int(grow["source_id"]) in g3_nss_ids),
            "nn_gaia_sep_as": round(nn_sep, 2),
            "nn_gaia_gmag": round(nn_gmag, 2) if np.isfinite(nn_gmag) else np.nan,
            "n_gaia_lt6as": n_lt6,
            "n_gaia_lt12as": n_lt12,
        })
    else:
        gaia_cols.append({
            "gaia_dr4_id": None, "gaia_match_sep_as": round(float(sep1[i].arcsec), 3),
            "ra_2016": np.nan, "dec_2016": np.nan, "gmag": np.nan, "bp_rp": np.nan,
            "ruwe": np.nan, "aen": np.nan, "ipd_multi": np.nan, "ipd_harm": np.nan,
            "blended": 0, "unrel_astro": 0, "g3_nss_or_dup": False, "nn_gaia_sep_as": np.nan, "nn_gaia_gmag": np.nan,
            "n_gaia_lt6as": -1, "n_gaia_lt12as": -1,
        })

in_det = pd.concat([in_det, pd.DataFrame(gaia_cols)], axis=1)

# 5. Query ExoFOP static image file-list metadata sequentially for every TIC in Cam 3
# Strictly filter to Type == 'Image' and UKIRT/WFCAM K-band FITS files ONLY!
ukirt_records = []
exofop_receipts = []
print(f"Querying ExoFOP static filelist metadata sequentially for {in_det['tic'].notna().sum()} Cam 3 TICs...")

for idx, row in in_det.iterrows():
    tic = row["tic"]
    if pd.isna(tic):
        continue
    tic = int(tic)
    url = f"https://exofop.ipac.caltech.edu/tess/download_filelist.php?id={tic}&output=pipe"
    try:
        r = logged_request("GET", url, tag=f"exofop_filelist_tic_{tic}", timeout=25)
        text = r.text
        lines = [l for l in text.splitlines() if l.strip()]
        ukirt_fits = []
        if len(lines) >= 2 and lines[0].startswith("Type|"):
            hdr_cols = lines[0].split("|")
            for line in lines[1:]:
                parts = line.split("|")
                if len(parts) < len(hdr_cols):
                    continue
                rec = dict(zip(hdr_cols, parts))
                ftype = rec.get("Type", "").strip()
                fname = rec.get("File Name", "").strip()
                fdesc = rec.get("Description", "").strip()
                fid = rec.get("File ID", "").strip()
                # STRICT FILTER: ONLY Image + UKIRT/WFCAM K-band FITS
                if ftype == "Image" and fname.lower().endswith(".fits") and ("ukirt" in fdesc.lower() or "wfcam" in fdesc.lower() or "-kc20" in fname.lower()):
                    ukirt_fits.append({
                        "epic": int(row["epic"]),
                        "tic": tic,
                        "fid": fid,
                        "fname": fname,
                        "fdate": rec.get("Date", "").strip(),
                        "fuser": rec.get("User", "").strip(),
                        "ftag": rec.get("Tag", "").strip(),
                        "fdesc": fdesc,
                    })
        exofop_receipts.append({
            "epic": int(row["epic"]),
            "tic": tic,
            "status": r.status_code,
            "n_ukirt_fits": len(ukirt_fits),
            "ukirt_fits": ukirt_fits,
        })
        for uf in ukirt_fits:
            ukirt_records.append(uf)
    except Exception as e:
        exofop_receipts.append({"epic": int(row["epic"]), "tic": tic, "error": str(e)})
    time.sleep(0.20)

ukirt_df = pd.DataFrame(ukirt_records)
print(f"\n=== DISCOVERY SUMMARY ===")
print(f"Total Cam 3 EPIC stars queried: {len(exofop_receipts)}")
print(f"Total UKIRT K-band FITS entries found on ExoFOP: {len(ukirt_df)}")
if len(ukirt_df) > 0:
    n_20160122 = int(ukirt_df["fname"].str.contains("20160122", na=False).sum())
    print(f"Entries matching '20160122' in filename: {n_20160122}")
    merged = in_det.merge(ukirt_df, on=["epic", "tic"], how="inner")
    merged.to_csv(RAW_DIR / "cam3_exofop_ukirt_candidates.csv", index=False)
    print(f"Merged candidate rows: {len(merged)}")
    # Print breakdown by Kmag & date
    merged["date_tag"] = merged["fname"].str.extract(r"(\d{8})")
    print("Date tags:", merged["date_tag"].value_counts().to_dict())
    print("Kmag range:", round(merged["kmag_2mass"].min(), 2), "to", round(merged["kmag_2mass"].max(), 2))
    print("Target Kmag = 11.249; stars with Kmag in [9.5, 13.5]:", int(((merged["kmag_2mass"] >= 9.5) & (merged["kmag_2mass"] <= 13.5)).sum()))
else:
    in_det.to_csv(RAW_DIR / "cam3_epic_in_detector.csv", index=False)

in_det.to_csv(RAW_DIR / "cam3_all_epics.csv", index=False)
(RAW_DIR / "exofop_ukirt_filelist_receipts.json").write_text(json.dumps(exofop_receipts, indent=2) + "\n")
(RAW_DIR / "network_log_step1.json").write_text(json.dumps({
    "total_transfer_bytes": transfer_bytes,
    "total_transfer_mb": round(transfer_bytes / 1e6, 3),
    "n_requests": len(network_log),
    "requests": network_log,
}, indent=2) + "\n")
print(f"Step 1 total network transfer: {transfer_bytes / 1e6:.3f} MB ({len(network_log)} requests)")
