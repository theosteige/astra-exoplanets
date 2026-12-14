#!/usr/bin/env python3
"""
Step 2B: Cluster public post-2022 ESO Phase 3 HARPS and NIRPS metadata by sky position
(with binary-safe 15" angular grouping + exact night accounting), and cross-match against
read-only prior campaigns (HARPS 2003-2016, CARMENES DR1, $PREV 557, rv_coord, rv_neon,
rv_infrared) and known planets.

Metadata only — zero spectra/RVs opened.
"""

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(".").resolve()
PREV = Path(__import__("os").environ["PREV"]).resolve()
CAT_DIR = ROOT / "rv_south" / "catalog"


def radec_to_xyz(ra_deg, dec_deg):
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def cluster_sky(ra, dec, radius_arcsec=20.0):
    xyz = radec_to_xyz(ra, dec)
    tree = cKDTree(xyz)
    chord = 2.0 * np.sin(np.deg2rad(radius_arcsec / 3600.0) / 2.0)
    pairs = tree.query_pairs(r=chord)
    n = len(ra)
    parent = np.arange(n)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra_, rb_ = find(a), find(b)
        if ra_ != rb_:
            parent[rb_] = ra_

    for a, b in pairs:
        union(a, b)
    roots = np.array([find(i) for i in range(n)])
    _, inv = np.unique(roots, return_inverse=True)
    return inv


def main():
    harps = pd.read_parquet(CAT_DIR / "eso_p3_harps_post2022_meta.parquet")
    nirps = pd.read_parquet(CAT_DIR / "eso_p3_nirps_meta.parquet")
    print(f"Loaded HARPS post-2022: {len(harps)} rows; NIRPS: {len(nirps)} rows")

    # Exclude obvious solar/calibration/telluric/sky/moon/planet targets by name
    cal_pat = re.compile(r"^(SUN|SKY|MOON|JUPITER|SATURN|VENUS|MARS|URANUS|NEPTUNE|CALIB|THAR|FP|WAVE|FLAT|BIAS|DARK|SOLAR|DAYTIME|TEST)", re.I)
    harps = harps[~harps["target_name"].fillna("").str.match(cal_pat)].copy()
    nirps = nirps[~nirps["target_name"].fillna("").str.match(cal_pat)].copy()
    harps = harps[np.isfinite(harps["s_ra"]) & np.isfinite(harps["s_dec"])].copy()
    nirps = nirps[np.isfinite(nirps["s_ra"]) & np.isfinite(nirps["s_dec"])].copy()

    comb = pd.concat([
        harps[["dp_id", "instrument_name", "target_name", "s_ra", "s_dec", "t_min", "t_exptime", "snr", "night", "proposal_id"]],
        nirps[["dp_id", "instrument_name", "target_name", "s_ra", "s_dec", "t_min", "t_exptime", "snr", "night", "proposal_id"]],
    ], ignore_index=True)

    # First cluster within 15" (safe for wide binaries like GJ 15 A/B @ 35" and Gl 725 @ 11" check later)
    cid = cluster_sky(comb["s_ra"].to_numpy(), comb["s_dec"].to_numpy(), radius_arcsec=15.0)
    comb["cluster_id"] = cid

    rows = []
    for cl, g in comb.groupby("cluster_id"):
        gh = g[g["instrument_name"] == "HARPS"]
        gn = g[g["instrument_name"] == "NIRPS"]
        hn = set(gh["night"].tolist())
        nn = set(gn["night"].tolist())
        if len(hn) < 12 and len(nn) < 12:
            continue
        names = g["target_name"].dropna().value_counts()
        top_name = names.index[0] if len(names) else f"CL_{cl}"
        all_names = ";".join(names.index[:5].tolist())
        simul = hn & nn
        union = hn | nn
        rows.append({
            "cluster_id": int(cl),
            "target_name": top_name,
            "all_names": all_names,
            "ra_deg": float(np.median(g["s_ra"])),
            "dec_deg": float(np.median(g["s_dec"])),
            "n_harps_exp": int(len(gh)),
            "n_harps_nights": int(len(hn)),
            "harps_min_mjd": float(gh["t_min"].min()) if len(gh) else np.nan,
            "harps_max_mjd": float(gh["t_min"].max()) if len(gh) else np.nan,
            "harps_span_d": float(gh["t_min"].max() - gh["t_min"].min()) if len(gh) else 0.0,
            "harps_med_snr": float(gh["snr"].median()) if len(gh) else np.nan,
            "n_nirps_exp": int(len(gn)),
            "n_nirps_nights": int(len(nn)),
            "nirps_min_mjd": float(gn["t_min"].min()) if len(gn) else np.nan,
            "nirps_max_mjd": float(gn["t_min"].max()) if len(gn) else np.nan,
            "nirps_span_d": float(gn["t_min"].max() - gn["t_min"].min()) if len(gn) else 0.0,
            "nirps_med_snr": float(gn["snr"].median()) if len(gn) else np.nan,
            "n_simul_nights": int(len(simul)),
            "n_nirps_only_nights": int(len(nn - hn)),
            "n_harps_only_nights": int(len(hn - nn)),
            "n_union_nights": int(len(union)),
            "proposals": ";".join(sorted(set(g["proposal_id"].dropna().astype(str)))[:5]),
        })

    cl_df = pd.DataFrame(rows).sort_values("n_union_nights", ascending=False).reset_index(drop=True)
    print(f"Found {len(cl_df)} sky clusters with >=12 HARPS or >=12 NIRPS post-2022 nights")
    print(f"  Dual HARPS+NIRPS (>=12 each): {int(((cl_df['n_harps_nights']>=12) & (cl_df['n_nirps_nights']>=12)).sum())}")
    print(f"  HARPS post-2022 >= 25 nights: {int((cl_df['n_harps_nights']>=25).sum())}")
    print(f"  NIRPS >= 25 nights:           {int((cl_df['n_nirps_nights']>=25).sum())}")

    # Cross-match against local read-only catalogs by sky coordinate (90" to account for PM since J2000)
    cl_xyz = radec_to_xyz(cl_df["ra_deg"].to_numpy(), cl_df["dec_deg"].to_numpy())
    chord90 = 2.0 * np.sin(np.deg2rad(90.0 / 3600.0) / 2.0)

    # 1. HARPS 2003-2016 QI416 ($PREV/data/rv/harps.parquet)
    h_old = pd.read_parquet(PREV / "data/rv/harps.parquet", columns=["tel_targ_alpha", "tel_targ_delta", "mjd_obs", "main_id_simbad", "sp_type_simbad", "Vmag_simbad", "Kmag_simbad", "plx_simbad"])
    h_old["night"] = (h_old["mjd_obs"].astype(float) + 0.5).astype(int)
    h_old_pre22 = h_old[h_old["mjd_obs"] < 59580.0]
    h_grp = h_old_pre22.groupby("main_id_simbad", dropna=False).agg(
        ra=("tel_targ_alpha", "median"),
        dec=("tel_targ_delta", "median"),
        n_old_harps_nights=("night", "nunique"),
        sp_type=("sp_type_simbad", "first"),
        vmag=("Vmag_simbad", "first"),
        kmag=("Kmag_simbad", "first"),
        plx=("plx_simbad", "first"),
    ).reset_index()
    h_grp = h_grp[np.isfinite(h_grp["ra"]) & np.isfinite(h_grp["dec"])].reset_index(drop=True)
    h_tree = cKDTree(radec_to_xyz(h_grp["ra"].to_numpy(), h_grp["dec"].to_numpy()))
    d_h, i_h = h_tree.query(cl_xyz, distance_upper_bound=chord90)
    cl_df["in_harps_pre2022"] = d_h < chord90
    cl_df["n_harps_pre2022_nights"] = [int(h_grp.iloc[i]["n_old_harps_nights"]) if d < chord90 else 0 for d, i in zip(d_h, i_h)]
    cl_df["simbad_id_old"] = [str(h_grp.iloc[i]["main_id_simbad"]) if d < chord90 else "" for d, i in zip(d_h, i_h)]
    cl_df["sp_type_old"] = [str(h_grp.iloc[i]["sp_type"]) if d < chord90 else "" for d, i in zip(d_h, i_h)]

    # 2. CARMENES DR1 (rv_neon/data/carmenes_objects.parquet)
    carm = pd.read_parquet(ROOT / "rv_neon/data/carmenes_objects.parquet")
    c_ra = next(c for c in carm.columns if c.lower() in {"ra", "raj2000", "ra_deg", "ra_j2000"})
    c_dec = next(c for c in carm.columns if c.lower() in {"dec", "dej2000", "dec_deg", "de_j2000"})
    c_tree = cKDTree(radec_to_xyz(carm[c_ra].to_numpy(dtype=float), carm[c_dec].to_numpy(dtype=float)))
    d_c, i_c = c_tree.query(cl_xyz, distance_upper_bound=chord90)
    cl_df["in_carmenes"] = d_c < chord90

    # 3. $PREV 557 cohort ($PREV/results/rv_targets.csv)
    pt = pd.read_csv(PREV / "results/rv_targets.csv", usecols=["tic", "ra", "dec", "harps_name"])
    p_tree = cKDTree(radec_to_xyz(pt["ra"].to_numpy(dtype=float), pt["dec"].to_numpy(dtype=float)))
    d_p, i_p = p_tree.query(cl_xyz, distance_upper_bound=chord90)
    cl_df["in_prev_557"] = d_p < chord90
    cl_df["prev_tic"] = [int(pt.iloc[i]["tic"]) if d < chord90 else 0 for d, i in zip(d_p, i_p)]

    # 4. Prior opened post-2022 HARPS or NIRPS audit
    aud = pd.read_csv(ROOT / "rv_south/audit/prior_opened_exposures.csv")
    aud_p22 = aud[aud["n_post2022"] > 0]
    aud_coords = aud_p22.dropna(subset=["ra_deg", "dec_deg"])
    if len(aud_coords):
        a_tree = cKDTree(radec_to_xyz(aud_coords["ra_deg"].to_numpy(dtype=float), aud_coords["dec_deg"].to_numpy(dtype=float)))
        d_a, _ = a_tree.query(cl_xyz, distance_upper_bound=chord90)
        cl_df["in_prior_opened_post2022_coord"] = d_a < chord90
    else:
        cl_df["in_prior_opened_post2022_coord"] = False

    # 5. Known planets from NEA local copy (rv_neon/data/nea_planets.parquet)
    nea = pd.read_parquet(ROOT / "rv_neon/data/nea_planets.parquet")
    nea_hosts = nea.groupby("hostname").agg(
        ra=("ra", "first"),
        dec=("dec", "first"),
        n_known_planets=("pl_name", "nunique"),
        known_periods=("pl_orbper", lambda s: ",".join(f"{x:.2f}" for x in sorted(s.dropna()))),
    ).reset_index()
    nea_hosts = nea_hosts[np.isfinite(nea_hosts["ra"]) & np.isfinite(nea_hosts["dec"])].reset_index(drop=True)
    n_tree = cKDTree(radec_to_xyz(nea_hosts["ra"].to_numpy(), nea_hosts["dec"].to_numpy()))
    d_n, i_n = n_tree.query(cl_xyz, distance_upper_bound=chord90)
    cl_df["in_nea"] = d_n < chord90
    cl_df["nea_hostname"] = [str(nea_hosts.iloc[i]["hostname"]) if d < chord90 else "" for d, i in zip(d_n, i_n)]
    cl_df["nea_n_planets"] = [int(nea_hosts.iloc[i]["n_known_planets"]) if d < chord90 else 0 for d, i in zip(d_n, i_n)]
    cl_df["nea_periods"] = [str(nea_hosts.iloc[i]["known_periods"]) if d < chord90 else "" for d, i in zip(d_n, i_n)]

    out_path = CAT_DIR / "eso_p3_harps_nirps_clusters.csv"
    cl_df.to_csv(out_path, index=False)
    print(f"\nSaved {out_path} ({len(cl_df)} clusters)")

    # Print top dual HARPS+NIRPS clusters
    dual = cl_df[(cl_df["n_harps_nights"] >= 12) & (cl_df["n_nirps_nights"] >= 12)]
    print(f"\n=== TOP DUAL HARPS+NIRPS CLUSTERS ({len(dual)} total) ===")
    cols = ["target_name", "ra_deg", "dec_deg", "n_harps_nights", "n_nirps_nights", "n_simul_nights", "n_harps_pre2022_nights", "in_carmenes", "in_prev_557", "nea_hostname", "nea_n_planets", "sp_type_old"]
    print(dual[cols].head(50).to_string(index=False))

    # Print top FRESH post-2022 clusters NOT in HARPS pre-2022 and NOT in CARMENES and NOT in PREV 557
    fresh = cl_df[(cl_df["n_harps_pre2022_nights"] < 10) & (~cl_df["in_carmenes"]) & (~cl_df["in_prev_557"])]
    print(f"\n=== TOP FRESH CLUSTERS (HARPS pre22 <10, !CARMENES, !PREV557): {len(fresh)} total ===")
    print(fresh[cols].head(50).to_string(index=False))


if __name__ == "__main__":
    main()
