#!/usr/bin/env python3
"""
Step 02:
1) Sky-cluster all 23,750 public NEID L2 Sci exposures (metadata ONLY, zero RVs).
2) Apply strict >=300 arcsec guard check against all HARD_BLOCK_UNSPENT_RV and PRIOR_EXACT_NEID lists,
   and tag PRIOR_NON_NEID_RV overlap (keeping NEID exposure-based disjoint).
3) Enrich all >=15-night NEID targets with stellar parameters (Teff, M*, R*, L*, V/G mag, plx, RUWE)
   and known planet inventory from NASA Exoplanet Archive (pscomppars), SIMBAD, and Gaia DR3 / TIC
   (pure catalog metadata — ZERO RV measurements!).
4) Compute exact Kopparapu (2013/2014) optimistic & conservative HZ period bounds, K(3 M_earth),
   K(10 M_earth), and NEID observing window / coverage metrics.
No personal paths in any output.
"""
import hashlib
import io
import json
import os
import re
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
WS = ROOT.parent
PREV = Path(os.environ["PREV"]).resolve()
AUDIT_DIR = ROOT / "audit"
CAT_DIR = ROOT / "catalog"

NEA_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
SIMBAD_TAP = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def norm_name(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "", str(s or "")).upper()


def radec_to_vec(ra_deg, dec_deg):
    r = np.radians(ra_deg)
    d = np.radians(dec_deg)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def kopparapu_hz_au(teff: float, lum_lsun: float):
    """
    Kopparapu et al. (2013 ApJ 765 131; 2014 ApJ 787 L29) HZ inner/outer edges in AU.
    Returns (d_RV, d_RG, d_MG, d_EM) = (Recent Venus, Runaway Greenhouse 1Me, Max Greenhouse, Early Mars).
    Valid roughly 2600 K <= Teff <= 7200 K.
    """
    if not (np.isfinite(teff) and np.isfinite(lum_lsun) and lum_lsun > 0 and 2500 <= teff <= 7500):
        return (np.nan, np.nan, np.nan, np.nan)
    ts = np.clip(teff, 2600.0, 7200.0) - 5780.0
    # Coefficients: (Seff_sun, a, b, c, d) from Kopparapu et al. (2014) Table 1 (1 M_earth for RG)
    params = [
        (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15),  # Recent Venus (opt inner)
        (1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15),  # Runaway Greenhouse 1 Me (cons inner)
        (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16),  # Maximum Greenhouse (cons outer)
        (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16),  # Early Mars (opt outer)
    ]
    out = []
    for s0, a, b, c, d in params:
        seff = s0 + a * ts + b * ts**2 + c * ts**3 + d * ts**4
        out.append(np.sqrt(lum_lsun / seff) if seff > 0 else np.nan)
    return tuple(out)


def rv_semiamp_ms(m_earth: float, p_days: float, m_star_msun: float) -> float:
    """Circular edge-on RV semi-amplitude K in m/s."""
    if not (np.isfinite(m_earth) and np.isfinite(p_days) and np.isfinite(m_star_msun) and p_days > 0 and m_star_msun > 0):
        return np.nan
    # K = 28.4329 * (M_p / M_jup) * (P / 1 yr)^(-1/3) * (M_star / M_sun)^(-2/3)
    # 1 M_jup = 317.8284 M_earth; 1 yr = 365.25636 d
    return float(28.4329 * (m_earth / 317.8284) * (p_days / 365.25636) ** (-1.0 / 3.0) * (m_star_msun) ** (-2.0 / 3.0))


def cluster_neid_exposures(meta: pd.DataFrame, radius_arcsec: float = 60.0):
    """Connected-components sky clustering of all valid-coordinate NEID Sci exposures."""
    df = meta.copy()
    df["ra_use"] = pd.to_numeric(df["qrad"], errors="coerce").fillna(pd.to_numeric(df["tcsrad"], errors="coerce"))
    df["dec_use"] = pd.to_numeric(df["qdecd"], errors="coerce").fillna(pd.to_numeric(df["tcsdecd"], errors="coerce"))
    valid = df["ra_use"].notna() & df["dec_use"].notna() & (df["ra_use"].between(0, 360)) & (df["dec_use"].between(-90, 90))
    df = df[valid].copy().reset_index(drop=True)
    # Exclude obvious Solar / calibration / bogus zero coords if any
    df["night_int"] = np.floor(df["obsmjd"].astype(float)).astype(int)

    vecs = radec_to_vec(df["ra_use"].to_numpy(), df["dec_use"].to_numpy())
    tree = cKDTree(vecs)
    rad = np.radians(radius_arcsec / 3600.0)
    # Union-find on neighbor pairs
    n = len(df)
    parent = np.arange(n, dtype=int)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra_p, rb_p = find(a), find(b)
        if ra_p != rb_p:
            parent[rb_p] = ra_p

    # Deduplicate exact positions first for speed!
    pos_key = np.round(df["ra_use"].to_numpy(), 4) * 1000.0 + np.round(df["dec_use"].to_numpy(), 4)
    uniq_idx = np.unique(pos_key, return_index=True, return_inverse=True)
    first_idx = uniq_idx[1]
    inv = uniq_idx[2]
    u_vecs = vecs[first_idx]
    u_tree = cKDTree(u_vecs)
    pairs = u_tree.query_pairs(r=rad)
    # Union unique position reps
    u_parent = np.arange(len(first_idx), dtype=int)

    def ufind(x):
        while u_parent[x] != x:
            u_parent[x] = u_parent[u_parent[x]]
            x = u_parent[x]
        return x

    for i, j in pairs:
        ri, rj = ufind(i), ufind(j)
        if ri != rj:
            u_parent[rj] = ri
    u_roots = np.array([ufind(i) for i in range(len(first_idx))])
    # Remap to dense cluster IDs
    _, cid_map = np.unique(u_roots, return_inverse=True)
    df["cluster_id"] = cid_map[inv]

    # Summarize each cluster
    rows = []
    for cid, g in df.groupby("cluster_id"):
        g_clean = g[(g["rejected"].fillna(0) == 0) & (g["flagged"].fillna(0) == 0)]
        g_hr = g_clean[g_clean["obsmode"].str.lower() == "hr"]
        g_he = g_clean[g_clean["obsmode"].str.lower() == "he"]

        # Choose cleanest name
        def top_nonempty(col):
            s = g[col].dropna().astype(str).str.strip()
            s = s[~s.str.lower().isin({"none", "nan", "", "unknown", "null"})]
            return s.value_counts().index[0] if len(s) else ""

        simb = top_nonempty("simbadmainid")
        qobj = top_nonempty("qobject")
        obj = top_nonempty("object")
        sci = top_nonempty("sciobj")
        best_name = simb or qobj or obj or sci or f"NEID_CL_{cid:04d}"

        all_names = sorted({x for x in [simb, qobj, obj, sci] if x})
        n_hr_nights = int(g_hr["night_int"].nunique())
        n_he_nights = int(g_he["night_int"].nunique())
        n_all_nights = int(g_clean["night_int"].nunique())
        mjd_min = float(g_clean["obsmjd"].min()) if len(g_clean) else float(g["obsmjd"].min())
        mjd_max = float(g_clean["obsmjd"].max()) if len(g_clean) else float(g["obsmjd"].max())
        hr_mjd_min = float(g_hr["obsmjd"].min()) if len(g_hr) else np.nan
        hr_mjd_max = float(g_hr["obsmjd"].max()) if len(g_hr) else np.nan
        # Distinct observing seasons (gaps > 60 d)
        hr_nights_sorted = np.sort(g_hr["night_int"].unique())
        n_hr_seasons = int(1 + np.sum(np.diff(hr_nights_sorted) > 60)) if len(hr_nights_sorted) else 0

        rows.append({
            "cluster_id": int(cid),
            "best_name": best_name,
            "simbad_neid": simb,
            "qobject": qobj,
            "object_hdr": obj,
            "sciobj": sci,
            "all_names": "|".join(all_names),
            "ra_deg": round(float(g["ra_use"].median()), 6),
            "dec_deg": round(float(g["dec_use"].median()), 6),
            "n_exp_total": int(len(g)),
            "n_exp_clean": int(len(g_clean)),
            "n_nights_clean": n_all_nights,
            "n_hr_exp": int(len(g_hr)),
            "n_hr_nights": n_hr_nights,
            "n_he_exp": int(len(g_he)),
            "n_he_nights": n_he_nights,
            "n_hr_seasons": n_hr_seasons,
            "mjd_min": round(mjd_min, 4),
            "mjd_max": round(mjd_max, 4),
            "span_d": round(mjd_max - mjd_min, 2),
            "hr_span_d": round(hr_mjd_max - hr_mjd_min, 2) if np.isfinite(hr_mjd_max) else 0.0,
            "med_extsnr_hr": round(float(g_hr["extsnr"].median()), 1) if len(g_hr) else np.nan,
            "p25_extsnr_hr": round(float(g_hr["extsnr"].quantile(0.25)), 1) if len(g_hr) else np.nan,
            "med_exptime_hr": round(float(g_hr["exptime"].median()), 1) if len(g_hr) else np.nan,
            "frac_etalon_hr": round(float((g_hr["calobj"] == "Etalon").mean()), 3) if len(g_hr) else np.nan,
            "programs": "|".join(sorted(g_clean["program"].dropna().astype(str).unique())[:6]),
            "swversions": "|".join(sorted(g_clean["swversion"].dropna().astype(str).unique())),
        })
    cl = pd.DataFrame(rows).sort_values(["n_hr_nights", "n_nights_clean"], ascending=False).reset_index(drop=True)
    df[["cntr", "cluster_id"]].to_parquet(CAT_DIR / "neidl2_cluster_map.parquet", index=False)
    cl.to_csv(CAT_DIR / "neidl2_all_clusters.csv", index=False)
    print(f"[CLUSTER] {len(df)} valid-coord Sci rows -> {len(cl)} sky clusters "
          f"(>=15 HR nights: {int((cl['n_hr_nights']>=15).sum())}, >=30 HR nights: {int((cl['n_hr_nights']>=30).sum())}, "
          f">=50 HR nights: {int((cl['n_hr_nights']>=50).sum())})", flush=True)
    return cl


def apply_guards(pool: pd.DataFrame, guard_df: pd.DataFrame, radius_arcsec: float = 300.0):
    """Apply strict 300 arcsec sky + name matching against guard_df."""
    p_vecs = radec_to_vec(pool["ra_deg"].to_numpy(), pool["dec_deg"].to_numpy())
    rad = np.radians(radius_arcsec / 3600.0)

    # Also add Teegarden's Star explicitly to HARD_BLOCK_UNSPENT_RV
    extra = pd.DataFrame([{
        "source": "outer_teeg_lock", "tier": "HARD_BLOCK_UNSPENT_RV",
        "ra": 43.277049, "dec": 16.857235, "names": "TEEGARDEN|TEEGARDENSSTAR|TIC257870150", "primary_name": "TEEGARDEN"
    }])
    gdf = pd.concat([guard_df, extra], ignore_index=True)

    tier_hits = {t: [set() for _ in range(len(pool))] for t in [
        "HARD_BLOCK_UNSPENT_RV", "PRIOR_EXACT_NEID", "PRIOR_NON_NEID_RV", "PRIOR_TRANSIT_LIST"
    ]}
    min_block_sep = np.full(len(pool), np.nan)

    for tier in tier_hits:
        sub = gdf[gdf["tier"] == tier].reset_index(drop=True)
        # Position tree
        has_pos = sub["ra"].notna() & sub["dec"].notna()
        sub_pos = sub[has_pos].reset_index(drop=True)
        tree = cKDTree(radec_to_vec(sub_pos["ra"].to_numpy(), sub_pos["dec"].to_numpy())) if len(sub_pos) else None
        # Name map
        name_to_srcs = {}
        for _, r in sub.iterrows():
            for nm in str(r["names"]).split("|"):
                if len(nm) >= 4:
                    name_to_srcs.setdefault(nm, set()).add(r["source"])

        for i, row in pool.iterrows():
            if tree is not None:
                idxs = tree.query_ball_point(p_vecs[i], r=rad)
                for j in idxs:
                    src = sub_pos.at[j, "source"]
                    tier_hits[tier][i].add(src)
                    if tier in ("HARD_BLOCK_UNSPENT_RV", "PRIOR_EXACT_NEID"):
                        dist_as = float(np.linalg.norm(
                            radec_to_vec([sub_pos.at[j, "ra"]], [sub_pos.at[j, "dec"]])[0] - p_vecs[i]
                        ) * 206265.0)
                        if np.isnan(min_block_sep[i]) or dist_as < min_block_sep[i]:
                            min_block_sep[i] = round(dist_as, 2)
            # Name match
            pnames = set()
            for raw_n in str(row["all_names"]).split("|"):
                nn = norm_name(raw_n)
                if len(nn) >= 4:
                    pnames.add(nn)
                    if nn.startswith("GL"):
                        pnames.add("GJ" + nn[2:])
                    elif nn.startswith("GJ"):
                        pnames.add("GL" + nn[2:])
            for nn in pnames:
                if nn in name_to_srcs:
                    tier_hits[tier][i].update(name_to_srcs[nn])

    out = pool.copy()
    out["hard_block_unspent_rv"] = ["|".join(sorted(s)) for s in tier_hits["HARD_BLOCK_UNSPENT_RV"]]
    out["prior_exact_neid"] = ["|".join(sorted(s)) for s in tier_hits["PRIOR_EXACT_NEID"]]
    out["prior_non_neid_rv"] = ["|".join(sorted(s)) for s in tier_hits["PRIOR_NON_NEID_RV"]]
    out["prior_transit_list"] = ["|".join(sorted(s)) for s in tier_hits["PRIOR_TRANSIT_LIST"]]
    out["is_hard_blocked"] = (out["hard_block_unspent_rv"] != "") | (out["prior_exact_neid"] != "")
    out["nearest_block_arcsec"] = min_block_sep
    return out


def fetch_nea_pscomppars():
    """Fetch NASA Exoplanet Archive pscomppars (catalog metadata & known planet inventory ONLY)."""
    out_pq = CAT_DIR / "nea_pscomppars.parquet"
    if out_pq.exists():
        return pd.read_parquet(out_pq)
    # Check if rv_south already cached nea_pscomppars_2026.parquet (read-only!)
    local_nea = WS / "rv_south/catalog/nea_pscomppars_2026.parquet"
    if local_nea.exists():
        df = pd.read_parquet(local_nea)
        df.to_parquet(out_pq, index=False)
        print(f"[NEA] Copied local 2026 pscomppars snapshot ({len(df)} planets)", flush=True)
        return df
    q = ("SELECT pl_name, hostname, tic_id, hd_name, hip_name, ra, dec, sy_dist, sy_vmag, sy_gaiamag, "
         "st_teff, st_rad, st_mass, st_lum, pl_orbper, pl_bmasse, pl_bmassprov, pl_rade, discoverymethod, disc_year "
         "FROM pscomppars")
    r = requests.get(NEA_TAP, params={"query": q, "format": "csv"}, timeout=90)
    r.raise_for_status()
    df = pd.read_csv(io.BytesIO(r.content), low_memory=False)
    df.to_parquet(out_pq, index=False)
    print(f"[NEA] Fetched live pscomppars ({len(df)} planets)", flush=True)
    return df


def enrich_with_catalogs(pool: pd.DataFrame, nea: pd.DataFrame):
    """
    Enrich all >=15-night NEID clusters with stellar parameters from:
      1) Local $PREV/data/rv/stars.parquet & rv_neon/data/carmenes_objects.parquet (read-only metadata)
      2) NASA Exoplanet Archive pscomppars (known planets + stellar params)
      3) SIMBAD TAP (main_id, sp_type, plx, V, G, Teff/spectral class)
      4) Gaia DR3 / TIC via VizieR or Gaia TAP for any remaining missing Teff/M*/R*/L*!
    """
    p = pool.copy().reset_index(drop=True)
    p_vecs = radec_to_vec(p["ra_deg"].to_numpy(), p["dec_deg"].to_numpy())

    # 1. Crossmatch NEA known planets (within 90 arcsec)
    nea_valid = nea[nea["ra"].notna() & nea["dec"].notna()].reset_index(drop=True)
    nea_tree = cKDTree(radec_to_vec(nea_valid["ra"].to_numpy(), nea_valid["dec"].to_numpy()))
    rad90 = np.radians(90.0 / 3600.0)

    n_known_pl = []
    known_pl_str = []
    nea_host = []
    nea_teff, nea_mass, nea_rad, nea_lum, nea_vmag, nea_dist = [], [], [], [], [], []
    for i in range(len(p)):
        idxs = nea_tree.query_ball_point(p_vecs[i], r=rad90)
        if idxs:
            sub = nea_valid.iloc[idxs]
            # Pick closest hostname
            dists = np.linalg.norm(
                radec_to_vec(sub["ra"].to_numpy(), sub["dec"].to_numpy()) - p_vecs[i], axis=1
            ) * 206265.0
            best_h = sub.iloc[int(np.argmin(dists))]["hostname"]
            sub_h = sub[sub["hostname"] == best_h]
            n_known_pl.append(len(sub_h))
            pls = []
            for _, rr in sub_h.sort_values("pl_orbper").iterrows():
                per = f"{rr['pl_orbper']:.2f}d" if pd.notna(rr["pl_orbper"]) else "?"
                ms = f"{rr['pl_bmasse']:.1f}Me" if pd.notna(rr["pl_bmasse"]) else "?"
                pls.append(f"{rr['pl_name']}({per},{ms})")
            known_pl_str.append("; ".join(pls))
            nea_host.append(str(best_h))
            nea_teff.append(float(sub_h["st_teff"].dropna().iloc[0]) if sub_h["st_teff"].notna().any() else np.nan)
            nea_mass.append(float(sub_h["st_mass"].dropna().iloc[0]) if sub_h["st_mass"].notna().any() else np.nan)
            nea_rad.append(float(sub_h["st_rad"].dropna().iloc[0]) if sub_h["st_rad"].notna().any() else np.nan)
            nea_lum.append(10.0 ** float(sub_h["st_lum"].dropna().iloc[0]) if sub_h["st_lum"].notna().any() else np.nan)
            nea_vmag.append(float(sub_h["sy_vmag"].dropna().iloc[0]) if sub_h["sy_vmag"].notna().any() else np.nan)
            nea_dist.append(float(sub_h["sy_dist"].dropna().iloc[0]) if sub_h["sy_dist"].notna().any() else np.nan)
        else:
            n_known_pl.append(0)
            known_pl_str.append("")
            nea_host.append("")
            nea_teff.append(np.nan); nea_mass.append(np.nan); nea_rad.append(np.nan)
            nea_lum.append(np.nan); nea_vmag.append(np.nan); nea_dist.append(np.nan)

    p["nea_hostname"] = nea_host
    p["n_known_planets"] = n_known_pl
    p["known_planets"] = known_pl_str
    p["teff"] = nea_teff
    p["mass_msun"] = nea_mass
    p["rad_rsun"] = nea_rad
    p["lum_lsun"] = nea_lum
    p["vmag"] = nea_vmag
    p["dist_pc"] = nea_dist

    # 2. Fill missing stellar params from local $PREV/data/rv/stars.parquet (read-only metadata)
    prev_stars_pq = PREV / "data/rv/stars.parquet"
    if prev_stars_pq.exists():
        ps = pd.read_parquet(prev_stars_pq, columns=["name", "ra", "dec", "vmag", "sptype", "Teff", "mass_cls", "rad_cls"])
        ps = ps[ps["ra"].notna() & ps["dec"].notna()].reset_index(drop=True)
        ps_tree = cKDTree(radec_to_vec(ps["ra"].to_numpy(), ps["dec"].to_numpy()))
        d_ps, idx_ps = ps_tree.query(p_vecs)
        for i in range(len(p)):
            if d_ps[i] * 206265.0 < 90.0:
                r = ps.iloc[idx_ps[i]]
                if pd.isna(p.at[i, "teff"]) and pd.notna(r["Teff"]) and r["Teff"] > 0:
                    p.at[i, "teff"] = float(r["Teff"])
                if pd.isna(p.at[i, "mass_msun"]) and pd.notna(r["mass_cls"]) and r["mass_cls"] > 0:
                    p.at[i, "mass_msun"] = float(r["mass_cls"])
                if pd.isna(p.at[i, "rad_rsun"]) and pd.notna(r["rad_cls"]) and r["rad_cls"] > 0:
                    p.at[i, "rad_rsun"] = float(r["rad_cls"])
                if pd.isna(p.at[i, "vmag"]) and pd.notna(r["vmag"]):
                    p.at[i, "vmag"] = float(r["vmag"])

    # 3. Query SIMBAD TAP + Gaia DR3 (via VizieR/Gaia TAP) for ALL >=15 HR-night targets to get exact sp_type, plx, G, V, RUWE, Teff!
    # Query SIMBAD in batches of 40 using cone matches around each cluster coordinate
    print(f"[ENRICH] Querying SIMBAD + TIC/Gaia metadata for {len(p)} >=15-night NEID clusters...", flush=True)
    simbad_rows = []
    for i, row in p.iterrows():
        ra, dec = row["ra_deg"], row["dec_deg"]
        # Use quick single query or batch VALUES? Batch via ADQL OR condition!
        simbad_rows.append((i, ra, dec))

    # Build batched SIMBAD TAP query (25 targets per query)
    simb_matches = {}
    for start in range(0, len(simbad_rows), 25):
        batch = simbad_rows[start:start + 25]
        conds = " OR ".join(
            f"(ra BETWEEN {ra - 0.025/max(np.cos(np.radians(dec)),0.1):.5f} AND {ra + 0.025/max(np.cos(np.radians(dec)),0.1):.5f} "
            f"AND dec BETWEEN {dec - 0.025:.5f} AND {dec + 0.025:.5f})"
            for _, ra, dec in batch
        )
        q = (
            "SELECT b.main_id, b.ra, b.dec, b.sp_type, b.plx_value, b.otype, "
            "f.V, f.G, f.J, f.K, m.teff, m.logg, m.fe_h "
            "FROM basic AS b "
            "LEFT JOIN allfluxes AS f ON b.oid = f.oidref "
            "LEFT JOIN mesFe_h AS m ON b.oid = m.oidref "
            f"WHERE ({conds}) AND b.plx_value IS NOT NULL"
        )
        try:
            r = requests.post(SIMBAD_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
            if r.status_code == 200 and len(r.content) > 50:
                sdf = pd.read_csv(io.BytesIO(r.content), low_memory=False)
                if len(sdf):
                    # Collapse multiple mesFe_h rows per main_id
                    sdf = sdf.groupby("main_id", as_index=False).agg({
                        "ra": "first", "dec": "first", "sp_type": "first", "plx_value": "first",
                        "otype": "first", "V": "first", "G": "first", "J": "first", "K": "first",
                        "teff": "median", "logg": "median", "fe_h": "median",
                    })
                    sv = radec_to_vec(sdf["ra"].to_numpy(), sdf["dec"].to_numpy())
                    for idx, ra, dec in batch:
                        v0 = radec_to_vec([ra], [dec])[0]
                        dists = np.linalg.norm(sv - v0, axis=1) * 206265.0
                        # Prefer brightest star within 90 arcsec (handles high-PM stars nicely)
                        cand = sdf[dists < 90.0].copy()
                        if len(cand):
                            cand["_sep"] = dists[dists < 90.0]
                            cand["_g"] = cand["G"].fillna(cand["V"]).fillna(20.0)
                            # Sort by G mag if multiple within 90" (bright NEID target vs faint background)
                            cand = cand.sort_values(["_g", "_sep"])
                            simb_matches[idx] = cand.iloc[0].to_dict()
        except Exception as e:
            print(f"  [SIMBAD batch {start}] warn: {e}", flush=True)
        time.sleep(0.2)

    # Also query Gaia DR3 static catalog (gaia_source + astrophysical_parameters) via ESA Gaia TAP for Teff, Lum, Mass, Rad, RUWE, G, BP-RP!
    GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
    gaia_matches = {}
    for start in range(0, len(simbad_rows), 25):
        batch = simbad_rows[start:start + 25]
        conds = " OR ".join(
            f"(g.ra BETWEEN {ra - 0.025/max(np.cos(np.radians(dec)),0.1):.5f} AND {ra + 0.025/max(np.cos(np.radians(dec)),0.1):.5f} "
            f"AND g.dec BETWEEN {dec - 0.025:.5f} AND {dec + 0.025:.5f})"
            for _, ra, dec in batch
        )
        q = (
            "SELECT g.source_id, g.ra, g.dec, g.parallax, g.phot_g_mean_mag, g.bp_rp, g.ruwe, "
            "g.teff_gspphot, a.radius_flame, a.mass_flame, a.lum_flame, a.teff_gspspec "
            "FROM gaiadr3.gaia_source AS g "
            "LEFT JOIN gaiadr3.astrophysical_parameters AS a ON g.source_id = a.source_id "
            f"WHERE ({conds}) AND g.phot_g_mean_mag < 16"
        )
        try:
            r = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=35)
            if r.status_code == 200 and len(r.content) > 50:
                gdf = pd.read_csv(io.BytesIO(r.content), low_memory=False)
                if len(gdf):
                    gv = radec_to_vec(gdf["ra"].to_numpy(), gdf["dec"].to_numpy())
                    for idx, ra, dec in batch:
                        v0 = radec_to_vec([ra], [dec])[0]
                        dists = np.linalg.norm(gv - v0, axis=1) * 206265.0
                        cand = gdf[dists < 90.0].copy()
                        if len(cand):
                            cand["_sep"] = dists[dists < 90.0]
                            cand["_g"] = cand["phot_g_mean_mag"].fillna(20.0)
                            cand = cand.sort_values(["_g", "_sep"])
                            gaia_matches[idx] = cand.iloc[0].to_dict()
        except Exception as e:
            print(f"  [Gaia batch {start}] warn: {e}", flush=True)
        time.sleep(0.2)

    # Merge SIMBAD & Gaia DR3 static catalog into p
    simb_id_col, sp_col, plx_col, gmag_col, ruwe_col, gaia_col, otype_col, bprp_col = [], [], [], [], [], [], [], []
    for i in range(len(p)):
        sm = simb_matches.get(i, {})
        gm = gaia_matches.get(i, {})
        simb_id_col.append(str(sm.get("main_id", "")))
        sp_col.append(str(sm.get("sp_type", "")))
        otype_col.append(str(sm.get("otype", "")))
        plx_val = gm.get("parallax", sm.get("plx_value", np.nan))
        if pd.isna(plx_val):
            plx_val = sm.get("plx_value", np.nan)
        plx_col.append(float(plx_val) if pd.notna(plx_val) else np.nan)
        gmag_val = gm.get("phot_g_mean_mag", sm.get("G", np.nan))
        gmag_col.append(float(gmag_val) if pd.notna(gmag_val) else np.nan)
        ruwe_col.append(float(gm["ruwe"]) if pd.notna(gm.get("ruwe")) else np.nan)
        bprp_col.append(float(gm["bp_rp"]) if pd.notna(gm.get("bp_rp")) else np.nan)
        gaia_col.append(str(int(gm["source_id"])) if pd.notna(gm.get("source_id")) else "")

        if pd.isna(p.at[i, "vmag"]):
            vm = sm.get("V", np.nan)
            if pd.notna(vm):
                p.at[i, "vmag"] = float(vm)
        if pd.isna(p.at[i, "dist_pc"]) and pd.notna(plx_val) and float(plx_val) > 0:
            p.at[i, "dist_pc"] = 1000.0 / float(plx_val)
        if pd.isna(p.at[i, "teff"]):
            tv = gm.get("teff_gspphot", np.nan)
            if pd.isna(tv):
                tv = sm.get("teff", np.nan)
            if pd.isna(tv):
                tv = gm.get("teff_gspspec", np.nan)
            if pd.notna(tv) and float(tv) > 0:
                p.at[i, "teff"] = float(tv)
        if pd.isna(p.at[i, "mass_msun"]):
            mv = gm.get("mass_flame", np.nan)
            if pd.notna(mv) and float(mv) > 0:
                p.at[i, "mass_msun"] = float(mv)
        if pd.isna(p.at[i, "rad_rsun"]):
            rv = gm.get("radius_flame", np.nan)
            if pd.notna(rv) and float(rv) > 0:
                p.at[i, "rad_rsun"] = float(rv)
        if pd.isna(p.at[i, "lum_lsun"]):
            lv = gm.get("lum_flame", np.nan)
            if pd.notna(lv) and float(lv) > 0:
                p.at[i, "lum_lsun"] = float(lv)
        # Fallback for cool dwarfs missing mass_flame: Mann+2019 M_K relation using SIMBAD K + parallax!
        kmag = sm.get("K", np.nan)
        if pd.isna(p.at[i, "mass_msun"]) and pd.notna(kmag) and pd.notna(plx_val) and float(plx_val) > 0:
            mk = float(kmag) + 5.0 * np.log10(float(plx_val) / 100.0)
            if 4.0 <= mk <= 11.0:
                # Mann et al. 2019 empirical M_K -> log10(M/Msun)
                zp = mk - 7.5
                a = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
                logm = sum(c * (zp ** k) for k, c in enumerate(a))
                p.at[i, "mass_msun"] = float(10.0 ** logm)
            elif 2.0 <= mk < 4.0 and pd.notna(p.at[i, "teff"]):
                # Approximate main-sequence K/G dwarf mass from Teff
                p.at[i, "mass_msun"] = float(np.clip((p.at[i, "teff"] / 5772.0) ** 2.2, 0.55, 1.3))
        if pd.isna(p.at[i, "rad_rsun"]) and pd.notna(kmag) and pd.notna(plx_val) and float(plx_val) > 0:
            mk = float(kmag) + 5.0 * np.log10(float(plx_val) / 100.0)
            if 4.0 <= mk <= 10.5:
                # Mann et al. 2015 M_K -> R/Rsun
                p.at[i, "rad_rsun"] = float(1.9515 - 0.3520 * mk + 0.01680 * mk**2)
        if pd.isna(p.at[i, "lum_lsun"]) and pd.notna(p.at[i, "rad_rsun"]) and pd.notna(p.at[i, "teff"]):
            p.at[i, "lum_lsun"] = float((p.at[i, "rad_rsun"] ** 2) * ((p.at[i, "teff"] / 5772.0) ** 4))

    p["simbad_id"] = simb_id_col
    p["sp_type"] = sp_col
    p["otype"] = otype_col
    p["plx_mas"] = plx_col
    p["gmag"] = gmag_col
    p["bp_rp"] = bprp_col
    p["ruwe"] = ruwe_col
    p["gaia_dr3_id"] = gaia_col

    # 4. Compute Kopparapu HZ periods and expected K(3 M_earth), K(10 M_earth)
    p_rv, p_rg, p_mg, p_em = [], [], [], []
    k3_in, k3_mid, k3_out, k10_mid, hz_cycles = [], [], [], [], []
    for i, r in p.iterrows():
        d_rv, d_rg, d_mg, d_em = kopparapu_hz_au(r["teff"], r["lum_lsun"])
        mstar = r["mass_msun"]
        if np.isfinite(mstar) and mstar > 0 and np.isfinite(d_rv):
            # Kepler's 3rd law: P_yr = sqrt(a_au^3 / M_star)
            pr_rv = 365.25636 * np.sqrt(d_rv**3 / mstar)
            pr_rg = 365.25636 * np.sqrt(d_rg**3 / mstar)
            pr_mg = 365.25636 * np.sqrt(d_mg**3 / mstar)
            pr_em = 365.25636 * np.sqrt(d_em**3 / mstar)
            pr_mid = np.sqrt(pr_rg * pr_mg)
            p_rv.append(round(pr_rv, 2))
            p_rg.append(round(pr_rg, 2))
            p_mg.append(round(pr_mg, 2))
            p_em.append(round(pr_em, 2))
            k3_in.append(round(rv_semiamp_ms(3.0, pr_rv, mstar), 3))
            k3_mid.append(round(rv_semiamp_ms(3.0, pr_mid, mstar), 3))
            k3_out.append(round(rv_semiamp_ms(3.0, pr_em, mstar), 3))
            k10_mid.append(round(rv_semiamp_ms(10.0, pr_mid, mstar), 3))
            hz_cycles.append(round(r["hr_span_d"] / pr_mid, 2) if pr_mid > 0 else np.nan)
        else:
            for lst in (p_rv, p_rg, p_mg, p_em, k3_in, k3_mid, k3_out, k10_mid, hz_cycles):
                lst.append(np.nan)

    p["P_hz_opt_in"] = p_rv
    p["P_hz_cons_in"] = p_rg
    p["P_hz_cons_out"] = p_mg
    p["P_hz_opt_out"] = p_em
    p["K3_hz_in_ms"] = k3_in
    p["K3_hz_mid_ms"] = k3_mid
    p["K3_hz_out_ms"] = k3_out
    p["K10_hz_mid_ms"] = k10_mid
    p["hr_hz_cycles"] = hz_cycles
    return p


def main():
    meta = pd.read_parquet(CAT_DIR / "neidl2_public_sci_meta.parquet")
    guard_df = pd.read_parquet(AUDIT_DIR / "guard_catalog.parquet")

    clusters = cluster_neid_exposures(meta, radius_arcsec=60.0)
    # Focus enrichment on all clusters with >= 15 clean HR nights (or >= 20 total clean nights)
    pool_raw = clusters[(clusters["n_hr_nights"] >= 15) | (clusters["n_nights_clean"] >= 20)].copy().reset_index(drop=True)
    pool_guarded = apply_guards(pool_raw, guard_df, radius_arcsec=300.0)
    nea = fetch_nea_pscomppars()
    pool_enriched = enrich_with_catalogs(pool_guarded, nea)
    pool_enriched.to_csv(CAT_DIR / "neid_enriched_pool_ge15n.csv", index=False)

    print(f"\n=== ENRICHED >=15-NIGHT NEID POOL SUMMARY ({len(pool_enriched)} clusters) ===", flush=True)
    print(f"Hard-blocked (<=300\" of unspent RV or prior NEID): {int(pool_enriched['is_hard_blocked'].sum())}", flush=True)
    unblocked = pool_enriched[~pool_enriched["is_hard_blocked"]].copy()
    print(f"Unblocked eligible targets: {len(unblocked)}", flush=True)

    # Sort unblocked by scientific sensitivity figure of merit: K3_hz_mid * sqrt(n_hr_nights) (for cool/main-seq stars)
    unblocked["fom_k3"] = unblocked["K3_hz_mid_ms"].fillna(0) * np.sqrt(unblocked["n_hr_nights"].clip(lower=0))
    cols_show = [
        "cluster_id", "best_name", "sp_type", "n_hr_nights", "hr_span_d", "n_hr_seasons",
        "med_extsnr_hr", "teff", "mass_msun", "P_hz_opt_in", "P_hz_opt_out",
        "K3_hz_mid_ms", "K10_hz_mid_ms", "hr_hz_cycles", "n_known_planets", "prior_non_neid_rv"
    ]
    print("\n=== TOP 45 UNBLOCKED NEID TARGETS RANKED BY K3_HZ * sqrt(N_HR_NIGHTS) ===", flush=True)
    print(unblocked.sort_values("fom_k3", ascending=False)[cols_show].head(45).to_string(index=False), flush=True)

    print("\n=== HARD-BLOCKED NEID TARGETS (excluded at <=300 arcsec) ===", flush=True)
    blocked = pool_enriched[pool_enriched["is_hard_blocked"]].sort_values("n_hr_nights", ascending=False)
    print(blocked[["cluster_id", "best_name", "n_hr_nights", "hard_block_unspent_rv", "nearest_block_arcsec"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
