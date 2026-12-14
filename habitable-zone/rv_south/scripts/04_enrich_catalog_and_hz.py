#!/usr/bin/env python3
"""
Step 2C: Enrich all 460 post-2022 ESO Phase 3 HARPS/NIRPS clusters with:
  1. Fresh NASA Exoplanet Archive pscomppars (Dec 2026)
  2. Static Gaia DR3 astrometry/photometry + 2MASS J/H/Ks (ZERO epoch time series)
  3. Proper-motion-propagated matching (epoch 2016 -> 2024.5 and 2016 -> 2000)
  4. Mann+2015/2019 M-dwarf M_star, R_star, Teff, L_star & Kopparapu+2014 Optimistic/Conservative HZ
  5. Exact cross-match against prior opened exposures & prior campaigns (HARPS 2003-16, CARMENES, $PREV)
"""

import io
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

ROOT = Path(".").resolve()
PREV = Path(__import__("os").environ["PREV"]).resolve()
CAT_DIR = ROOT / "rv_south" / "catalog"

NEA_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
GAIA_URL = "https://gea.esac.esa.int/tap-server/tap/sync"


def radec_to_xyz(ra_deg, dec_deg):
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def fetch_nea():
    out_p = CAT_DIR / "nea_pscomppars_2026.parquet"
    if out_p.exists():
        return pd.read_parquet(out_p)
    q = (
        "select pl_name, hostname, sy_snum, sy_pnum, discoverymethod, disc_year, "
        "pl_orbper, pl_orbpererr1, pl_orbpererr2, pl_bmasse, pl_bmassprov, pl_rade, "
        "pl_rvamp, st_teff, st_rad, st_mass, st_lum, ra, dec, sy_dist, sy_vmag, sy_kmag "
        "from pscomppars"
    )
    r = requests.post(NEA_URL, data={"query": q, "format": "csv"}, timeout=120)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text))
    df.to_parquet(out_p, index=False)
    print(f"Fetched fresh NEA pscomppars: {len(df)} planets ({df['hostname'].nunique()} hosts)")
    return df


def fetch_gaia_static_for_clusters(cl_df: pd.DataFrame) -> pd.DataFrame:
    out_p = CAT_DIR / "gaia_dr3_static_matches.parquet"
    if out_p.exists():
        return pd.read_parquet(out_p)

    # Bounding-box batched static Gaia DR3 query (25 targets/batch, G < 15.5)
    all_parts = []
    batch_size = 25
    for i0 in range(0, len(cl_df), batch_size):
        sub = cl_df.iloc[i0 : i0 + batch_size]
        conds = []
        for _, r in sub.iterrows():
            ra0 = float(r["ra_deg"])
            dec0 = float(r["dec_deg"])
            ddec = 0.028  # ~100 arcsec (handles Barnard's star 85" PM over 8.5 yr)
            dra = min(ddec / max(np.cos(np.deg2rad(dec0)), 0.10), 2.0)
            r1, r2 = ra0 - dra, ra0 + dra
            d1, d2 = max(-90.0, dec0 - ddec), min(90.0, dec0 + ddec)
            if r1 < 0:
                ra_c = f"((ra >= {r1+360:.5f}) OR (ra <= {r2:.5f}))"
            elif r2 > 360:
                ra_c = f"((ra >= {r1:.5f}) OR (ra <= {r2-360:.5f}))"
            else:
                ra_c = f"(ra BETWEEN {r1:.5f} AND {r2:.5f})"
            conds.append(f"({ra_c} AND dec BETWEEN {d1:.5f} AND {d2:.5f})")
        adql = (
            "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, "
            "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe, "
            "ipd_frac_multi_peak, non_single_star, teff_gspphot, logg_gspphot, "
            "mh_gspphot, radial_velocity "
            f"FROM gaiadr3.gaia_source WHERE phot_g_mean_mag < 15.5 AND ({' OR '.join(conds)})"
        )
        for attempt in range(3):
            try:
                r = requests.post(
                    GAIA_URL,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                    timeout=90,
                )
                if r.status_code == 200:
                    part = pd.read_csv(io.StringIO(r.text))
                    print(f"  Gaia batch {i0}..{i0+len(sub)}/{len(cl_df)}: {len(part)} rows", flush=True)
                    all_parts.append(part)
                    break
                else:
                    print(f"  Gaia batch {i0} HTTP {r.status_code} attempt {attempt+1}", flush=True)
            except Exception as e:
                print(f"  Gaia batch {i0} err attempt {attempt+1}: {e}", flush=True)
            time.sleep(2.0 * (attempt + 1))
        time.sleep(0.7)

    raw_g = pd.concat(all_parts, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    print(f"Total unique static Gaia DR3 sources retrieved: {len(raw_g)}", flush=True)

    # Match returned Gaia sources back to clusters locally (using PM-propagated 2024.5 coordinates!)
    pmra = raw_g["pmra"].fillna(0.0).to_numpy(dtype=float)
    pmdec = raw_g["pmdec"].fillna(0.0).to_numpy(dtype=float)
    dec_rad = np.deg2rad(raw_g["dec"].to_numpy(dtype=float))
    ra_24 = (raw_g["ra"].to_numpy(dtype=float) + (pmra / 3.6e6) * 8.5 / np.maximum(np.cos(dec_rad), 0.05)) % 360.0
    dec_24 = np.clip(raw_g["dec"].to_numpy(dtype=float) + (pmdec / 3.6e6) * 8.5, -90.0, 90.0)
    g_xyz_24 = radec_to_xyz(ra_24, dec_24)
    g_tree = cKDTree(g_xyz_24)
    cl_xyz = radec_to_xyz(cl_df["ra_deg"].to_numpy(dtype=float), cl_df["dec_deg"].to_numpy(dtype=float))
    chord30 = 2.0 * np.sin(np.deg2rad(30.0 / 3600.0) / 2.0)

    matched_rows = []
    for idx_c, r_c in cl_df.iterrows():
        hits = g_tree.query_ball_point(cl_xyz[idx_c], r=chord30)
        for j in hits:
            row_d = raw_g.iloc[j].to_dict()
            row_d["cluster_id"] = int(r_c["cluster_id"])
            row_d["ra_obs"] = float(r_c["ra_deg"])
            row_d["dec_obs"] = float(r_c["dec_deg"])
            matched_rows.append(row_d)

    gdf = pd.DataFrame(matched_rows)
    cand_sids = sorted(set(gdf["source_id"].dropna().astype(int).tolist()))
    print(f"Fetching static 2MASS J/H/Ks for {len(cand_sids)} matched Gaia source_ids...", flush=True)
    tm_parts = []
    for j0 in range(0, len(cand_sids), 250):
        sids_str = ",".join(str(x) for x in cand_sids[j0 : j0 + 250])
        adql_tm = f"""
        SELECT x.source_id, tm.j_m, tm.h_m, tm.ks_m
        FROM gaiadr3.tmass_psc_xsc_best_neighbour AS x
        JOIN gaiadr1.tmass_original_valid AS tm
          ON x.original_ext_source_id = tm.designation
        WHERE x.source_id IN ({sids_str})
        """
        r = requests.post(
            GAIA_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql_tm},
            timeout=90,
        )
        if r.status_code == 200:
            tm_parts.append(pd.read_csv(io.StringIO(r.text)))
        else:
            print(f"  2MASS chunk {j0} warn {r.status_code}: {r.text[:200]}", flush=True)
        time.sleep(0.8)

    if tm_parts:
        tmdf = pd.concat(tm_parts, ignore_index=True).drop_duplicates(subset=["source_id"])
        gdf = gdf.merge(tmdf, on="source_id", how="left")
    else:
        gdf["j_m"] = np.nan
        gdf["h_m"] = np.nan
        gdf["ks_m"] = np.nan

    print(f"Matched {len(gdf)} static Gaia DR3 rows across {gdf['cluster_id'].nunique()} clusters", flush=True)
    gdf.to_parquet(out_p, index=False)
    return gdf


def kopparapu2014_hz(teff, lum_lsun, mass_msun):
    """
    Kopparapu et al. (2014, ApJL 787, L29) 1 M_earth Habitable Zone boundaries:
      - Recent Venus (Optimistic inner)
      - Runaway Greenhouse (Conservative inner)
      - Maximum Greenhouse (Conservative outer)
      - Early Mars (Optimistic outer)
    Returns dict of S_eff, a_AU, and P_days.
    """
    if not (np.isfinite(teff) and np.isfinite(lum_lsun) and np.isfinite(mass_msun) and lum_lsun > 0 and mass_msun > 0):
        return {k: np.nan for k in ["a_rv", "a_rg", "a_mg", "a_em", "p_opt_in", "p_cons_in", "p_cons_out", "p_opt_out"]}
    tstar = np.clip(teff, 2600.0, 7200.0) - 5780.0
    coeffs = {
        "rv": (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15),
        "rg": (1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15),
        "mg": (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16),
        "em": (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16),
    }
    res = {}
    for k, (s0, a, b, c, d) in coeffs.items():
        seff = s0 + a * tstar + b * tstar**2 + c * tstar**3 + d * tstar**4
        a_au = np.sqrt(lum_lsun / seff)
        p_d = 365.25 * np.sqrt(a_au**3 / mass_msun)
        res[f"a_{k}"] = float(a_au)
        res[f"p_{k}"] = float(p_d)
    return {
        "a_rv": res["a_rv"],
        "a_rg": res["a_rg"],
        "a_mg": res["a_mg"],
        "a_em": res["a_em"],
        "p_opt_in": res["p_rv"],
        "p_cons_in": res["p_rg"],
        "p_cons_out": res["p_mg"],
        "p_opt_out": res["p_em"],
    }


def estimate_mdwarf_params(row):
    """
    Estimate M_star, R_star, Teff, L_star for M dwarfs (and approximate for K/G dwarfs):
    - Mann et al. (2019) Table 6 empirical M_Ks -> log10(M_star/Msun) for 4.0 < M_Ks < 11.0
    - Mann et al. (2015) Table 1 M_Ks -> R_star/Rsun for 4.6 < M_Ks < 9.8 (extrapolated carefully to 11.0)
    - Mann et al. (2015) / Pecaut & Mamajek BP-RP -> Teff and BC_K -> L_star
    """
    plx = row["parallax"]
    ks = row["ks_m"]
    gmag = row["phot_g_mean_mag"]
    bprp = row["bp_rp"]
    teff_gaia = row["teff_gspphot"]

    if not (np.isfinite(plx) and plx > 0.5):
        return pd.Series({
            "dist_pc": np.nan, "M_G": np.nan, "M_Ks": np.nan,
            "mass_msun": np.nan, "rad_rsun": np.nan, "teff_k": np.nan, "lum_lsun": np.nan,
            "is_mdwarf": False,
        })

    dist_pc = 1000.0 / plx
    M_G = gmag - 5.0 * np.log10(dist_pc) + 5.0 if np.isfinite(gmag) else np.nan
    M_Ks = ks - 5.0 * np.log10(dist_pc) + 5.0 if np.isfinite(ks) else np.nan

    # M-dwarf classification: main-sequence dwarf (M_G > 7.5 and BP-RP > 1.75) OR (4.5 <= M_Ks <= 11.5 and BP-RP > 1.70)
    is_mdwarf = False
    if np.isfinite(M_G) and np.isfinite(bprp):
        if M_G >= 7.5 and bprp >= 1.75 and M_G < 17.5:
            is_mdwarf = True
        elif np.isfinite(M_Ks) and 4.5 <= M_Ks <= 11.5 and bprp >= 1.70 and M_G >= 7.0:
            is_mdwarf = True

    # Mann+2019 M_Ks -> M_star (valid 4.0 <= M_Ks <= 11.0, zp=7.5)
    mass = np.nan
    rad = np.nan
    teff = np.nan
    lum = np.nan

    if np.isfinite(M_Ks) and 4.0 <= M_Ks <= 11.2 and is_mdwarf:
        x = M_Ks - 7.5
        a = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
        logm = sum(c * (x**i) for i, c in enumerate(a))
        mass = 10.0 ** logm
        # Mann+2015 Eq 4: R_star / Rsun = a + b*M_Ks + c*M_Ks^2
        rad = 1.9515 - 0.3520 * M_Ks + 0.01680 * (M_Ks**2)
        rad = float(np.clip(rad, 0.085, 0.72))
        # Teff from BP-RP polynomial (calibrated to Mann+2015 / Pecaut & Mamajek 2013 for M0-M7)
        if np.isfinite(bprp) and 1.7 <= bprp <= 5.0:
            # Piecewise smooth table interpolation (Pecaut & Mamajek 2022)
            xp = np.array([1.70, 1.84, 2.00, 2.22, 2.50, 2.82, 3.15, 3.55, 4.00, 4.50, 5.00])
            tp = np.array([3950, 3850, 3700, 3550, 3400, 3250, 3100, 2950, 2800, 2650, 2500], dtype=float)
            teff = float(np.interp(bprp, xp, tp))
        elif np.isfinite(teff_gaia):
            teff = float(teff_gaia)
        if np.isfinite(teff) and np.isfinite(rad):
            lum = (rad**2) * ((teff / 5772.0) ** 4)
    elif np.isfinite(M_G) and is_mdwarf:
        # Fallback if 2MASS Ks missing (e.g. crowded / high-PM crossmatch miss): use BP-RP & M_G
        xp = np.array([1.70, 1.84, 2.00, 2.22, 2.50, 2.82, 3.15, 3.55, 4.00, 4.50, 5.00])
        tp = np.array([3950, 3850, 3700, 3550, 3400, 3250, 3100, 2950, 2800, 2650, 2500], dtype=float)
        mp = np.array([0.60, 0.57, 0.51, 0.44, 0.36, 0.27, 0.20, 0.14, 0.11, 0.09, 0.08], dtype=float)
        rp = np.array([0.59, 0.56, 0.50, 0.44, 0.37, 0.29, 0.22, 0.17, 0.14, 0.12, 0.11], dtype=float)
        teff = float(np.interp(bprp, xp, tp))
        mass = float(np.interp(bprp, xp, mp))
        rad = float(np.interp(bprp, xp, rp))
        lum = (rad**2) * ((teff / 5772.0) ** 4)
    else:
        teff = float(teff_gaia) if np.isfinite(teff_gaia) else np.nan

    return pd.Series({
        "dist_pc": float(dist_pc),
        "M_G": float(M_G) if np.isfinite(M_G) else np.nan,
        "M_Ks": float(M_Ks) if np.isfinite(M_Ks) else np.nan,
        "mass_msun": float(mass) if np.isfinite(mass) else np.nan,
        "rad_rsun": float(rad) if np.isfinite(rad) else np.nan,
        "teff_k": float(teff) if np.isfinite(teff) else np.nan,
        "lum_lsun": float(lum) if np.isfinite(lum) else np.nan,
        "is_mdwarf": bool(is_mdwarf),
    })


def main():
    cl_df = pd.read_csv(CAT_DIR / "eso_p3_harps_nirps_clusters.csv")
    nea = fetch_nea()
    gdf = fetch_gaia_static_for_clusters(cl_df)

    # Propagate Gaia DR3 (epoch 2016.0) to epoch 2024.5 using static pmra/pmdec and pick exact match!
    dt_yr = 8.5  # 2024.5 - 2016.0
    pmra = gdf["pmra"].fillna(0.0).to_numpy(dtype=float)
    pmdec = gdf["pmdec"].fillna(0.0).to_numpy(dtype=float)
    dec_rad = np.deg2rad(gdf["dec"].to_numpy(dtype=float))
    ra_2024 = gdf["ra"].to_numpy(dtype=float) + (pmra / 3.6e6) * dt_yr / np.maximum(np.cos(dec_rad), 0.05)
    dec_2024 = gdf["dec"].to_numpy(dtype=float) + (pmdec / 3.6e6) * dt_yr
    ra_2000 = gdf["ra"].to_numpy(dtype=float) - (pmra / 3.6e6) * 16.0 / np.maximum(np.cos(dec_rad), 0.05)
    dec_2000 = gdf["dec"].to_numpy(dtype=float) - (pmdec / 3.6e6) * 16.0

    # Angular separation at 2024.5
    dra = (ra_2024 - gdf["ra_obs"].to_numpy(dtype=float)) * np.cos(dec_rad) * 3600.0
    ddec = (dec_2024 - gdf["dec_obs"].to_numpy(dtype=float)) * 3600.0
    gdf["sep_2024_arcsec"] = np.hypot(dra, ddec)
    gdf["ra_j2000"] = ra_2000
    gdf["dec_j2000"] = dec_2000

    # For each cluster, select the match with sep_2024 < 12" (preferring brightest G if multiple within 6", else closest)
    best_rows = []
    for cid, grp in gdf.groupby("cluster_id"):
        close = grp[grp["sep_2024_arcsec"] <= 15.0].copy()
        if len(close) == 0:
            close = grp.sort_values("sep_2024_arcsec").head(1).copy()
        else:
            # Prefer bright target within 8" over faint background star at 1"
            very_close = close[close["sep_2024_arcsec"] <= 8.0]
            if len(very_close):
                close = very_close.sort_values("phot_g_mean_mag").head(1).copy()
            else:
                close = close.sort_values("sep_2024_arcsec").head(1).copy()
        best = close.iloc[0].to_dict()
        # Count bright Gaia neighbors within 10" (delta_G < 4 mag) as binary/blending guard
        if len(grp) > 1:
            g0 = best["phot_g_mean_mag"]
            r0, d0 = best["ra"], best["dec"]
            seps_nb = np.hypot(
                (grp["ra"] - r0) * np.cos(np.deg2rad(d0)) * 3600.0,
                (grp["dec"] - d0) * 3600.0,
            )
            n_nb10 = int(((seps_nb > 0.1) & (seps_nb <= 10.0) & (grp["phot_g_mean_mag"] < g0 + 4.0)).sum())
        else:
            n_nb10 = 0
        best["n_bright_nb_10as"] = n_nb10
        best_rows.append(best)

    best_df = pd.DataFrame(best_rows)
    keep_cols = [
        "cluster_id", "source_id", "ra", "dec", "ra_j2000", "dec_j2000",
        "parallax", "parallax_error", "pmra", "pmdec",
        "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "non_single_star",
        "teff_gspphot", "j_m", "h_m", "ks_m", "sep_2024_arcsec", "n_bright_nb_10as",
    ]
    m = cl_df.merge(best_df[keep_cols], on="cluster_id", how="left")

    # Compute M-dwarf physical parameters + Kopparapu 2014 HZ
    phys = m.apply(estimate_mdwarf_params, axis=1)
    m = pd.concat([m, phys], axis=1)
    hz_list = [kopparapu2014_hz(r["teff_k"], r["lum_lsun"], r["mass_msun"]) for _, r in m.iterrows()]
    m = pd.concat([m, pd.DataFrame(hz_list)], axis=1)

    # Re-match fresh NEA pscomppars using J2000 coordinates (within 25") so high-PM stars match accurately!
    nea_hosts = nea.groupby("hostname").agg(
        ra=("ra", "first"),
        dec=("dec", "first"),
        n_planets=("pl_name", "nunique"),
        periods=("pl_orbper", lambda s: ",".join(f"{x:.3f}" for x in sorted(s.dropna()))),
        names=("pl_name", lambda s: ";".join(sorted(s.dropna().astype(str)))),
    ).reset_index()
    nea_hosts = nea_hosts[np.isfinite(nea_hosts["ra"]) & np.isfinite(nea_hosts["dec"])].reset_index(drop=True)
    n_tree = cKDTree(radec_to_xyz(nea_hosts["ra"].to_numpy(), nea_hosts["dec"].to_numpy()))

    ra_j2 = m["ra_j2000"].fillna(m["ra_deg"]).to_numpy(dtype=float)
    dec_j2 = m["dec_j2000"].fillna(m["dec_deg"]).to_numpy(dtype=float)
    m_xyz_j2 = radec_to_xyz(ra_j2, dec_j2)
    chord25 = 2.0 * np.sin(np.deg2rad(25.0 / 3600.0) / 2.0)
    d_n, i_n = n_tree.query(m_xyz_j2, distance_upper_bound=chord25)
    m["nea26_known"] = d_n < chord25
    m["nea26_hostname"] = [str(nea_hosts.iloc[i]["hostname"]) if d < chord25 else "" for d, i in zip(d_n, i_n)]
    m["nea26_n_planets"] = [int(nea_hosts.iloc[i]["n_planets"]) if d < chord25 else 0 for d, i in zip(d_n, i_n)]
    m["nea26_periods"] = [str(nea_hosts.iloc[i]["periods"]) if d < chord25 else "" for d, i in zip(d_n, i_n)]

    # Re-match HARPS pre-2022 QI416 and CARMENES DR1 using J2000 coords (within 25") so high-PM stars match!
    h_old = pd.read_parquet(PREV / "data/rv/harps.parquet", columns=["tel_targ_alpha", "tel_targ_delta", "mjd_obs", "main_id_simbad", "ra_simbad", "dec_simbad"])
    h_old["night"] = (h_old["mjd_obs"].astype(float) + 0.5).astype(int)
    h_old_pre22 = h_old[h_old["mjd_obs"] < 59580.0]
    h_grp = h_old_pre22.groupby("main_id_simbad", dropna=False).agg(
        ra=("ra_simbad", "first"),
        dec=("dec_simbad", "first"),
        ra_tel=("tel_targ_alpha", "median"),
        dec_tel=("tel_targ_delta", "median"),
        n_nights=("night", "nunique"),
    ).reset_index()
    h_grp["ra_use"] = h_grp["ra"].fillna(h_grp["ra_tel"])
    h_grp["dec_use"] = h_grp["dec"].fillna(h_grp["dec_tel"])
    h_grp = h_grp[np.isfinite(h_grp["ra_use"]) & np.isfinite(h_grp["dec_use"])].reset_index(drop=True)
    h_tree = cKDTree(radec_to_xyz(h_grp["ra_use"].to_numpy(), h_grp["dec_use"].to_numpy()))
    d_h, i_h = h_tree.query(m_xyz_j2, distance_upper_bound=chord25)
    m["n_harps_pre2022_j2000"] = [int(h_grp.iloc[i]["n_nights"]) if d < chord25 else 0 for d, i in zip(d_h, i_h)]
    m["simbad_id_j2000"] = [str(h_grp.iloc[i]["main_id_simbad"]) if d < chord25 else "" for d, i in zip(d_h, i_h)]

    carm = pd.read_parquet(ROOT / "rv_neon/data/carmenes_objects.parquet")
    c_ra = next(c for c in carm.columns if c.lower() in {"ra", "raj2000", "ra_deg", "ra_j2000"})
    c_dec = next(c for c in carm.columns if c.lower() in {"dec", "dej2000", "dec_deg", "de_j2000"})
    c_tree = cKDTree(radec_to_xyz(carm[c_ra].to_numpy(dtype=float), carm[c_dec].to_numpy(dtype=float)))
    d_c, _ = c_tree.query(m_xyz_j2, distance_upper_bound=chord25)
    m["in_carmenes_j2000"] = d_c < chord25

    out_all = CAT_DIR / "eso_p3_enriched_clusters.csv"
    m.to_csv(out_all, index=False)

    md = m[m["is_mdwarf"]].copy().sort_values("n_union_nights", ascending=False).reset_index(drop=True)
    out_md = CAT_DIR / "eso_p3_mdwarf_sample.csv"
    md.to_csv(out_md, index=False)

    print(f"\n=== ENRICHED M-DWARF SAMPLE SUMMARY ===")
    print(f"Total clusters: {len(m)} | Identified M dwarfs: {len(md)}")
    print(f"  Dual HARPS+NIRPS M dwarfs (>=15 HARPS & >=15 NIRPS nights): {int(((md['n_harps_nights']>=15) & (md['n_nirps_nights']>=15)).sum())}")
    print(f"  Dual HARPS+NIRPS M dwarfs (>=25 HARPS & >=25 NIRPS nights): {int(((md['n_harps_nights']>=25) & (md['n_nirps_nights']>=25)).sum())}")
    print(f"  Fresh M dwarfs (HARPS pre-2022 < 10 & !CARMENES & !PREV557): {int(((md['n_harps_pre2022_j2000']<10) & (~md['in_carmenes_j2000']) & (~md['in_prev_557'])).sum())}")
    print(f"  M dwarfs with >=25 HARPS OR >=40 NIRPS nights: {int(((md['n_harps_nights']>=25) | (md['n_nirps_nights']>=40)).sum())}")

    cols = [
        "target_name", "dist_pc", "mass_msun", "teff_k", "phot_g_mean_mag", "ruwe",
        "n_harps_nights", "n_nirps_nights", "n_simul_nights", "n_nirps_only_nights",
        "p_opt_in", "p_opt_out", "n_harps_pre2022_j2000", "in_carmenes_j2000", "nea26_hostname", "nea26_periods",
    ]
    print("\n--- TOP 60 M DWARFS IN POST-2022 ESO PHASE 3 HARPS+NIRPS ---")
    pd.set_option("display.max_columns", 25)
    pd.set_option("display.width", 220)
    print(md[cols].head(60).to_string(index=False))


if __name__ == "__main__":
    main()
