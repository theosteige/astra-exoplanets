"""Step 1 (Blinded Control Phase): Select isolated color-matched single-star
controls, bright M2-M3 calibration twins, and cool M4.5-L4 companion standards,
then extract their SPHEREx DR1 All-Sky Cube sub-cubes via HTTP Range requests.

Strictly excludes EPIC 211904757 (enforced by blind_exclude_target=True).
Never fetches individual Level 2 exposures.
"""

from __future__ import annotations

import io
import json
import math
import os
import resource
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spherex_cube_io as sio

TARGET_SOURCE_ID = 660995883467817472
TARGET_RA = 130.14671082
TARGET_DEC = 18.79649230
DR1_REF_EPOCH = 2025.85  # Midpoint of DR1 Year-1 survey (~MJD 60990)


def check_gaia_isolation(candidates: pd.DataFrame, radius_arcsec: float = 45.0, g_lim: float = 18.0) -> pd.DataFrame:
    """Query Gaia DR3 TAP in small batches to reject stars with nearby bright neighbors."""
    isolated_flags = {}
    max_nbr_flux_ratio = {}
    session = requests.Session()
    rad_deg = radius_arcsec / 3600.0

    rows = list(candidates.itertuples(index=False))
    batch_size = 20
    for start in range(0, len(rows), batch_size):
        batch = rows[start : start + batch_size]
        # Build union ADQL query for this batch
        parts = []
        for r in batch:
            sid = int(r.source_id)
            parts.append(
                f"SELECT {sid} AS q_id, source_id, phot_g_mean_mag, phot_rp_mean_mag, "
                f"DISTANCE(POINT('ICRS', {r.ra_2025:.6f}, {r.dec_2025:.6f}), POINT('ICRS', ra, dec))*3600.0 AS sep_arcsec "
                f"FROM gaiadr3.gaia_source "
                f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r.ra_2025:.6f}, {r.dec_2025:.6f}, {rad_deg:.6f})) "
                f"AND source_id != {sid}"
            )
        adql = " UNION ALL ".join(parts)
        for attempt in range(3):
            try:
                resp = session.post(
                    "https://gea.esac.esa.int/tap-server/tap/sync",
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                    timeout=45,
                )
                resp.raise_for_status()
                nbrs = pd.read_csv(io.StringIO(resp.text))
                break
            except Exception as e:
                if attempt == 2:
                    raise
                time.sleep(2.0)

        for r in batch:
            sid = int(r.source_id)
            sub = nbrs[nbrs["q_id"] == sid] if len(nbrs) > 0 else pd.DataFrame()
            if len(sub) == 0:
                isolated_flags[sid] = True
                max_nbr_flux_ratio[sid] = 0.0
            else:
                g_src = float(r.phot_g_mean_mag) if np.isfinite(r.phot_g_mean_mag) else 15.0
                rp_src = float(r.phot_rp_mean_mag) if np.isfinite(r.phot_rp_mean_mag) else g_src - 1.2
                # Reject if any neighbor within 45" has G < g_lim or RP < rp_src + 4.0 (flux > 2.5%)
                g_n = pd.to_numeric(sub["phot_g_mean_mag"], errors="coerce")
                rp_n = pd.to_numeric(sub["phot_rp_mean_mag"], errors="coerce")
                sep_n = pd.to_numeric(sub["sep_arcsec"], errors="coerce")
                bad_close = ((sep_n < 38.0) & ((g_n < g_lim) | (rp_n < rp_src + 4.2)))
                bad_ann = ((sep_n >= 38.0) & ((g_n < g_src + 2.5) | (rp_n < rp_src + 2.5)))
                isolated_flags[sid] = not bool((bad_close | bad_ann).any())
                fr = np.nanmax(10.0 ** (-0.4 * (rp_n - rp_src))) if rp_n.notna().any() else 0.0
                max_nbr_flux_ratio[sid] = float(fr)

    out = candidates.copy()
    out["is_isolated"] = [isolated_flags[int(s)] for s in out["source_id"]]
    out["max_nbr_rp_ratio_45as"] = [max_nbr_flux_ratio[int(s)] for s in out["source_id"]]
    return out


def build_candidate_pool() -> pd.DataFrame:
    df = pd.read_csv("sed211/data/gaia_lamost_2mass_wise.csv.gz")
    # Strict target exclusion
    d_ra = (df["ra_gaia"] - TARGET_RA) * np.cos(np.deg2rad(TARGET_DEC))
    d_dec = df["dec_gaia"] - TARGET_DEC
    df = df[(df["source_id"] != TARGET_SOURCE_ID) & (np.hypot(d_ra, d_dec) > 0.5)].copy()

    coords = SkyCoord(df["ra_gaia"].values * u.deg, df["dec_gaia"].values * u.deg, frame="icrs")
    df["ecl_lat"] = coords.barycentricmeanecliptic.lat.deg
    df["M_Ks"] = df["k_m"] - 5.0 * np.log10(1000.0 / df["parallax"]) + 5.0
    dt = DR1_REF_EPOCH - 2016.0
    df["ra_2025"] = df["ra_gaia"] + (df["pmra"] * dt / 3.6e6) / np.cos(np.deg2rad(df["dec_gaia"]))
    df["dec_2025"] = df["dec_gaia"] + (df["pmdec"] * dt / 3.6e6)

    clean = (
        (df["ruwe"] < 1.15)
        & (df["non_single_star"] == 0)
        & (df["ipd_frac_multi_peak"] == 0)
        & (df["ewha"] < 0.5)
        & (df["b"].abs() > 22.0)
        & (df["tmass_qual"] == "AAA")
        & (df["cc_flags"] == "0000")
        & df["w1mpro"].notna()
        & df["w2mpro"].notna()
        & df["j_m"].notna()
        & df["h_m"].notna()
        & df["k_m"].notna()
    )

    color_m2m3 = (
        clean
        & df["bp_rp"].between(2.26, 2.52)
        & df["M_Ks"].between(6.30, 7.20)
        & df["m_h"].between(-0.45, +0.05)
    )

    # Sort deterministically by closeness to EPIC 211904757 in (bp_rp, M_Ks, m_h, k_m)
    dist_score = (
        ((df["bp_rp"] - 2.390) / 0.06) ** 2
        + ((df["M_Ks"] - 6.761) / 0.20) ** 2
        + ((df["m_h"] - (-0.21)) / 0.15) ** 2
        + ((df["k_m"] - 11.249) / 0.35) ** 2
    )
    df["match_score"] = dist_score

    # Pool 1: Low ecliptic latitude (|beta| < 15 deg) matched controls
    p_low = df[color_m2m3 & df["k_m"].between(10.70, 11.80) & (df["ecl_lat"].abs() < 15.0)].sort_values("match_score").head(55).copy()
    p_low["group"] = "matched_low_ecl"

    # Pool 2: High ecliptic latitude (|beta| >= 25 deg) matched controls
    p_high = df[color_m2m3 & df["k_m"].between(10.70, 11.80) & (df["ecl_lat"].abs() >= 25.0)].sort_values("match_score").head(22).copy()
    p_high["group"] = "matched_high_ecl"

    # Pool 3: Bright high-S/N M2-M3 calibration twins
    p_bright = df[color_m2m3 & df["k_m"].between(8.50, 10.30)].sort_values("k_m").head(24).copy()
    p_bright["group"] = "bright_m2m3"

    # Pool 4a: M4.5-M5.5 dwarfs (0.11-0.15 Msun, M_Ks in [8.0, 9.2]) from sed211
    p_m45 = df[clean & df["M_Ks"].between(8.1, 9.1) & df["k_m"].between(8.5, 11.8)].sort_values("k_m").head(10).copy()
    p_m45["group"] = "cool_m45"

    keep_cols = [
        "source_id", "group", "ra_gaia", "dec_gaia", "ra_2025", "dec_2025", "ecl_lat",
        "parallax", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
        "j_m", "h_m", "k_m", "M_Ks", "w1mpro", "w2mpro", "teff", "m_h", "subclass",
    ]
    pool_sed = pd.concat([p_low, p_high, p_bright, p_m45], ignore_index=True)[keep_cols]

    # Pool 4b: Bright isolated M6-L3 ultracool standards from UltracoolSheet
    ucs = pd.read_csv("ultra211/data/catalogs/ucs_main.csv", low_memory=False)
    for col in ["ra_epoch_Gaia", "dec_epoch_Gaia", "pmra_Gaia", "pmdec_Gaia", "plx_Gaia",
                "RUWE_Gaia", "G_Gaia", "BP_Gaia", "RP_Gaia", "J_2MASS", "H_2MASS", "Ks_2MASS",
                "W1", "W2", "sptnum_formula", "sourceID_Gaia_DR3"]:
        ucs[col] = pd.to_numeric(ucs[col], errors="coerce")

    u_clean = (
        ucs["sourceID_Gaia_DR3"].notna()
        & ucs["ra_epoch_Gaia"].notna()
        & ucs["Ks_2MASS"].between(8.8, 12.2)
        & ucs["W1"].notna() & ucs["W2"].notna()
        & ucs["J_2MASS"].notna() & ucs["H_2MASS"].notna()
        & (ucs["RUWE_Gaia"].fillna(1.0) < 1.3)
        & (ucs["multiplesystem_unresolved_in_this_table"].fillna("N").astype(str) == "N")
        & (ucs["multiplesystem_resolved_in_this_table"].fillna("N").astype(str) == "N")
        & ucs["sptnum_formula"].between(6.0, 14.0)  # M6 to L4
    )
    u_sub = ucs[u_clean].copy()
    c_u = SkyCoord(u_sub["ra_epoch_Gaia"].values * u.deg, u_sub["dec_epoch_Gaia"].values * u.deg, frame="icrs")
    u_sub["b_gal"] = c_u.galactic.b.deg
    u_sub["ecl_lat"] = c_u.barycentricmeanecliptic.lat.deg
    u_sub = u_sub[u_sub["b_gal"].abs() > 22.0].copy()
    u_sub["M_Ks"] = u_sub["Ks_2MASS"] - 5.0 * np.log10(1000.0 / u_sub["plx_Gaia"]) + 5.0

    # Pick spread across M6, M7, M8, M9, L0-L3
    u_picks = []
    for s_lo, s_hi, n_take in [(6.0, 7.5, 4), (7.5, 9.5, 4), (9.5, 11.5, 4), (11.5, 14.0, 4)]:
        chunk = u_sub[u_sub["sptnum_formula"].between(s_lo, s_hi)].sort_values("Ks_2MASS").head(n_take)
        u_picks.append(chunk)
    u_sel = pd.concat(u_picks, ignore_index=True)

    # Note: Gaia epoch in UCS is DR3 (2016.0)
    u_sel["ra_2025"] = u_sel["ra_epoch_Gaia"] + (u_sel["pmra_Gaia"].fillna(0.0) * dt / 3.6e6) / np.cos(np.deg2rad(u_sel["dec_epoch_Gaia"]))
    u_sel["dec_2025"] = u_sel["dec_epoch_Gaia"] + (u_sel["pmdec_Gaia"].fillna(0.0) * dt / 3.6e6)
    u_df = pd.DataFrame({
        "source_id": u_sel["sourceID_Gaia_DR3"].astype("int64"),
        "group": "cool_ucd",
        "ra_gaia": u_sel["ra_epoch_Gaia"],
        "dec_gaia": u_sel["dec_epoch_Gaia"],
        "ra_2025": u_sel["ra_2025"],
        "dec_2025": u_sel["dec_2025"],
        "ecl_lat": u_sel["ecl_lat"],
        "parallax": u_sel["plx_Gaia"],
        "phot_g_mean_mag": u_sel["G_Gaia"],
        "phot_bp_mean_mag": u_sel["BP_Gaia"],
        "phot_rp_mean_mag": u_sel["RP_Gaia"],
        "bp_rp": u_sel["BP_Gaia"] - u_sel["RP_Gaia"],
        "j_m": u_sel["J_2MASS"],
        "h_m": u_sel["H_2MASS"],
        "k_m": u_sel["Ks_2MASS"],
        "M_Ks": u_sel["M_Ks"],
        "w1mpro": u_sel["W1"],
        "w2mpro": u_sel["W2"],
        "teff": np.nan,
        "m_h": np.nan,
        "subclass": u_sel["spt_opt"].fillna(u_sel["spt_ir"]).astype(str),
    })

    pool = pd.concat([pool_sed, u_df], ignore_index=True).drop_duplicates(subset=["source_id"])
    return pool


def main():
    os.makedirs("spherex211/data", exist_ok=True)
    t_start = time.time()

    pool = build_candidate_pool()
    print(f"Candidate pool built: {len(pool)} stars across groups:")
    print(pool["group"].value_counts().to_string())

    print("Checking Gaia DR3 45-arcsec isolation via ESA TAP...")
    pool = check_gaia_isolation(pool, radius_arcsec=45.0, g_lim=18.0)
    iso = pool[pool["is_isolated"]].copy()
    print(f"Isolated stars passing 45\" check: {len(iso)} / {len(pool)}")
    print(iso["group"].value_counts().to_string())

    # Target sample sizes per group
    quotas = {
        "matched_low_ecl": 30,
        "matched_high_ecl": 10,
        "bright_m2m3": 12,
        "cool_m45": 4,
        "cool_ucd": 8,
    }
    selected_parts = []
    for grp, q in quotas.items():
        sub = iso[iso["group"] == grp].head(q + 4)  # small buffer in case any star sits near tile edge
        selected_parts.append(sub)
    to_try = pd.concat(selected_parts, ignore_index=True)

    session = sio.make_session(pool_size=14)
    records = []
    img_list = []
    nhits_list = []
    flags_list = []
    spec_channels = None
    counts = {k: 0 for k in quotas}

    for idx, row in to_try.iterrows():
        grp = row["group"]
        if counts[grp] >= quotas[grp]:
            continue
        ra = float(row["ra_2025"])
        dec = float(row["dec_2025"])
        try:
            sub = sio.extract_subcube_cutout(
                ra, dec, half_size=5, fetch_nhits=True, fetch_flags=True,
                session=session, use_s3=True, io_workers=8, blind_exclude_target=True
            )
            # Require full 11x11 cutout (away from tile edge)
            if sub["image"].shape != (102, 11, 11):
                print(f"  Skip edge star {row['source_id']} shape={sub['image'].shape}")
                continue
            counts[grp] += 1
            if spec_channels is None:
                spec_channels = sub["spectral_channels"]
            rec = row.to_dict()
            rec.update({
                "ipix": sub["ipix"],
                "cube_url": sub["url"],
                "x_tile": sub["x_tile"],
                "y_tile": sub["y_tile"],
                "x_sub": sub["x_sub"],
                "y_sub": sub["y_sub"],
                "pix_area_sr": sub["pix_area_sr"],
                "pixscale_arcsec": sub["pixscale_arcsec"],
                "mjd_beg": sub["mjd_beg"],
                "mjd_end": sub["mjd_end"],
                "version": sub["version"],
                "nhits_center_med": float(np.nanmedian(sub["nhits"][[i for i in range(102) if i not in (50, 51)], 5, 5])),
            })
            records.append(rec)
            img_list.append(sub["image"])
            nhits_list.append(sub["nhits"].astype(np.int16))
            flags_list.append(sub["flags"])
            print(
                f"  [{len(records):2d}] {grp:16s} sid={int(row['source_id'])} Ks={row['k_m']:.2f} "
                f"ecl={row['ecl_lat']:+5.1f} ipix={sub['ipix']:5d} nhits_med={rec['nhits_center_med']:4.1f} "
                f"net={sio.NETWORK_BYTES_TRANSFERRED/1e6:.1f} MB",
                flush=True,
            )
        except Exception as e:
            print(f"  WARN failed sid={int(row['source_id'])}: {e}", flush=True)

    session.close()
    cat_df = pd.DataFrame(records)
    cat_df.to_csv("spherex211/data/control_catalog.csv", index=False)

    np.savez_compressed(
        "spherex211/data/control_subcubes.npz",
        source_id=cat_df["source_id"].values.astype(np.int64),
        image=np.stack(img_list, axis=0).astype(np.float32),
        nhits=np.stack(nhits_list, axis=0).astype(np.int16),
        flags=np.stack(flags_list, axis=0).astype(np.int32),
        wavelength=spec_channels["WAVELENGTH"].astype(np.float32),
        wl_min=spec_channels["WL_MIN"].astype(np.float32),
        wl_max=spec_channels["WL_MAX"].astype(np.float32),
        bandwidth=spec_channels["BANDWIDTH"].astype(np.float32),
        detector=spec_channels["DETECTOR"].astype(np.int16),
        subchan=spec_channels["SUBCHAN"].astype(np.int16),
        R=spec_channels["R"].astype(np.float32),
    )

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)
    log = {
        "n_fetched": len(records),
        "group_counts": counts,
        "network_bytes": int(sio.NETWORK_BYTES_TRANSFERRED),
        "network_mb": round(sio.NETWORK_BYTES_TRANSFERRED / 1e6, 2),
        "elapsed_sec": round(time.time() - t_start, 1),
        "peak_rss_mb": round(rss_mb, 1),
        "blind_exclude_target_enforced": True,
        "dr1_ref_epoch": DR1_REF_EPOCH,
    }
    with open("spherex211/data/fetch_controls_log.json", "w") as f:
        json.dump(log, f, indent=2)
    print("DONE:", json.dumps(log, indent=2))


if __name__ == "__main__":
    main()
