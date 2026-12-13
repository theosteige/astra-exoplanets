#!/usr/bin/env python3
"""Step 1: Strictly METADATA-ONLY complete DACE ESPRESSO18/19 + HARPN inventory
with full coordinate clustering of anonymous (blank target_name) rows,
strict prior-accessed audit, and cross-matching against HARPS (ESO QI 416),
CLS (HIRES/APF), CARMENES DR1, Gaia DR3 nearby catalog, and NEA known planets.
ZERO holdout RV values are retrieved or read here."""
import io
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
LOCKS = ROOT / "locks"
PRIOR = Path(__import__('os').environ['PREV'])
RV_NEON = Path(__file__).resolve().parent.parent.parent / "rv_neon"
DACE_RC = PRIOR / "ref/anonymous"


def kopparapu_hz(mass, rad, teff):
    tc = np.clip(teff, 2600.0, 7200.0)
    ts = tc - 5780.0
    lum = (rad ** 2) * ((teff / 5778.0) ** 4)
    def seff(s0, a, b, c, d):
        return s0 + a * ts + b * ts**2 + c * ts**3 + d * ts**4
    s_rv = seff(1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15)
    s_rg = seff(1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15)
    s_mg = seff(0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16)
    s_em = seff(0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16)
    def per(s):
        return 365.25636 * (np.sqrt(lum / s) ** 1.5) / np.sqrt(mass)
    return per(s_rv), per(s_rg), per(s_mg), per(s_em)


def stellar_from_mk(M_K: float, sp_type: str = ""):
    mk_tab = np.array([2.5, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.5])
    m_tab  = np.array([1.02, 0.85, 0.76, 0.66, 0.57, 0.49, 0.41, 0.34, 0.27, 0.21, 0.16, 0.13, 0.11, 0.095, 0.080])
    r_tab  = np.array([1.00, 0.82, 0.74, 0.65, 0.56, 0.49, 0.41, 0.35, 0.28, 0.23, 0.19, 0.16, 0.14, 0.12, 0.10])
    t_tab  = np.array([5750, 5050, 4650, 4250, 3900, 3680, 3500, 3370, 3250, 3130, 3020, 2900, 2780, 2650, 2450])
    if not np.isfinite(M_K):
        return np.nan, np.nan, np.nan
    return (
        float(np.interp(M_K, mk_tab, m_tab)),
        float(np.interp(M_K, mk_tab, r_tab)),
        float(np.interp(M_K, mk_tab, t_tab)),
    )


def teff_from_bprp(bp_rp: np.ndarray) -> np.ndarray:
    c_tab = np.array([0.80, 1.00, 1.20, 1.50, 1.85, 2.00, 2.20, 2.45, 2.75, 3.10, 3.55, 4.10, 4.70])
    t_tab = np.array([5850, 5200, 4600, 4150, 3850, 3700, 3550, 3400, 3250, 3100, 2950, 2750, 2550])
    return np.interp(bp_rp, c_tab, t_tab)


def fetch_all_dace_espresso_meta() -> pd.DataFrame:
    out_path = DATA / "dace_espresso_all_meta.parquet"
    if out_path.exists():
        df = pd.read_parquet(out_path)
        print(f"Loaded cached {out_path}: {len(df)} rows", flush=True)
        return df

    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    keep_cols = [
        "spectrum_id", "target_name", "target_catname", "instrument_name",
        "obs_start_mjd", "date_night", "ra_deg", "dec_deg", "sp_type",
        "mag_v", "parallax", "dpr_catg", "dpr_type", "program_code",
        "file_rootname", "has_rv",
    ]
    frames = []
    # Slice by 180-day chunks from MJD 58000 (Sep 2017) to 61600 (May 2027) so limit=50000 never truncates!
    for inst in ["ESPRESSO18", "ESPRESSO19"]:
        t0 = time.time()
        n_inst = 0
        for m0 in range(58000, 61600, 180):
            m1 = m0 + 180
            try:
                df = dace.query_database(
                    limit=50000,
                    filters={
                        "instrument_name": {"contains": [inst]},
                        "has_rv": {"is": True},
                        "obs_start_mjd": {"min": m0, "max": m1},
                    },
                    output_format="pandas",
                )
            except Exception as e:
                print(f"  {inst} [{m0},{m1}) ERR: {e}", flush=True)
                continue
            if isinstance(df, pd.DataFrame) and len(df):
                cols = [c for c in keep_cols if c in df.columns]
                sub = df[cols].copy()
                if len(sub) >= 49000:
                    print(f"  WARNING: {inst} [{m0},{m1}) hit limit {len(sub)}!", flush=True)
                frames.append(sub)
                n_inst += len(sub)
                nb = int((sub["target_name"].fillna("").str.strip() == "").sum())
                print(f"  {inst} [{m0},{m1}): n={len(sub):5d}, blank_name={nb:5d}", flush=True)
        print(f"Total {inst} (has_rv=True): {n_inst} rows in {time.time()-t0:.1f}s", flush=True)

    full = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["spectrum_id"])
    full.to_parquet(out_path, index=False)
    print(f"Saved {out_path}: {len(full)} unique spectra", flush=True)
    return full


def cluster_sky_coords(ra_deg: np.ndarray, dec_deg: np.ndarray, radius_arcsec: float = 60.0) -> np.ndarray:
    """Fast 3D unit-sphere union-find coordinate clustering via cKDTree."""
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    xyz = np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    chord = 2.0 * np.sin(0.5 * np.deg2rad(radius_arcsec / 3600.0))
    tree = cKDTree(xyz)
    pairs = tree.query_pairs(r=chord, output_type="ndarray")

    n = len(ra_deg)
    parent = np.arange(n, dtype=np.int64)
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in pairs:
        ra_, rb_ = find(int(a)), find(int(b))
        if ra_ != rb_:
            if ra_ < rb_:
                parent[rb_] = ra_
            else:
                parent[ra_] = rb_
    roots = np.array([find(i) for i in range(n)], dtype=np.int64)
    _, labels = np.unique(roots, return_inverse=True)
    return labels


def build_cluster_table(meta: pd.DataFrame, min_nights: int = 8) -> pd.DataFrame:
    """Exclude ESPRESSO commissioning (MJD < 58390) and solar-system moving objects,
    cluster by sky coordinates (60\" radius), and summarize per star."""
    d = meta.copy()
    d = d[np.isfinite(d["ra_deg"]) & np.isfinite(d["dec_deg"]) & np.isfinite(d["obs_start_mjd"])].copy()
    # Keep post-commissioning science spectra (MJD >= 58390 = 2018-09-29)
    d = d[d["obs_start_mjd"] >= 58390.0].copy()
    # Exclude obvious Solar System / sky / dark targets
    tcat_low = d["target_catname"].fillna("").astype(str).str.lower()
    bad_ss = tcat_low.isin(["sun", "moon", "venus", "mars", "jupiter", "saturn", "mercury", "uranus", "neptune", "ceres", "vesta", "sky", "twilight"]) | tcat_low.str.contains("sky|twilight|moon|sun", regex=True)
    d = d[~bad_ss].copy()
    d["night"] = np.floor(d["obs_start_mjd"] + 0.5).astype(np.int64)

    # First collapse identical (round(ra, 3), round(dec, 3), target_catname) for fast KDTree clustering
    d["ra_r"] = np.round(d["ra_deg"], 3)
    d["dec_r"] = np.round(d["dec_deg"], 3)
    pts = d[["ra_r", "dec_r"]].drop_duplicates().reset_index(drop=True)
    pts["cluster_id"] = cluster_sky_coords(pts["ra_r"].to_numpy(), pts["dec_r"].to_numpy(), radius_arcsec=60.0)
    d = d.merge(pts, on=["ra_r", "dec_r"], how="left")

    rows = []
    for cid, g in d.groupby("cluster_id"):
        n_nights = int(g["night"].nunique())
        if n_nights < min_nights:
            continue
        tnames = [x for x in g["target_name"].fillna("").astype(str).str.strip().unique() if x]
        tcats = [x for x in g["target_catname"].fillna("").astype(str).str.strip().unique() if x]
        # Reject clusters whose RA/Dec scatter > 0.05 deg (moving asteroid/planet)
        ra_med = float(g["ra_deg"].median())
        dec_med = float(g["dec_deg"].median())
        cosd = max(np.cos(np.deg2rad(dec_med)), 0.1)
        sep_max = float(np.max(np.hypot((g["ra_deg"] - ra_med) * cosd, g["dec_deg"] - dec_med)))
        if sep_max > 0.05:
            continue
        mjd_min = float(g["obs_start_mjd"].min())
        mjd_max = float(g["obs_start_mjd"].max())
        nights_sorted = np.sort(g["night"].unique())
        mid_mjd = float(nights_sorted[len(nights_sorted) // 2])
        n_early = int(np.sum(nights_sorted < mid_mjd))
        n_late = int(np.sum(nights_sorted >= mid_mjd))
        span_early = float(nights_sorted[n_early - 1] - nights_sorted[0]) if n_early > 1 else 0.0
        span_late = float(nights_sorted[-1] - nights_sorted[n_early]) if n_late > 1 else 0.0
        # Best query target string for DACE get_timeseries
        best_tname = g["target_name"].fillna("").astype(str).str.strip()
        best_tname = best_tname[best_tname != ""].mode()
        tname_main = str(best_tname.iloc[0]) if len(best_tname) else ""
        tcat_series = g["target_catname"].fillna("").astype(str).str.strip()
        tcat_series = tcat_series[tcat_series != ""].mode()
        tcat_main = str(tcat_series.iloc[0]) if len(tcat_series) else ""
        sp_s = g["sp_type"].fillna("").astype(str).str.strip()
        sp_s = sp_s[sp_s != ""].mode()
        sp_main = str(sp_s.iloc[0]) if len(sp_s) else ""
        rows.append({
            "cluster_id": int(cid),
            "target_name": tname_main,
            "is_anonymous": (tname_main == ""),
            "target_catname": tcat_main,
            "all_catnames": "|".join(tcats[:5]),
            "n_esp_spec": int(len(g)),
            "n_esp_nights": n_nights,
            "esp_mjd_min": mjd_min,
            "esp_mjd_max": mjd_max,
            "esp_span_d": mjd_max - mjd_min,
            "split_mjd": mid_mjd,
            "n_esp_early": n_early,
            "n_esp_late": n_late,
            "span_early_d": span_early,
            "span_late_d": span_late,
            "ra_deg": ra_med,
            "dec_deg": dec_med,
            "sp_type_dace": sp_main,
            "mag_v_dace": float(g["mag_v"].replace(0, np.nan).median()) if "mag_v" in g.columns else np.nan,
            "insts": ",".join(sorted(g["instrument_name"].dropna().unique())),
        })
    return pd.DataFrame(rows).sort_values("n_esp_nights", ascending=False).reset_index(drop=True)


def enrich_and_audit(clusters: pd.DataFrame) -> pd.DataFrame:
    c = clusters.copy()
    sc_c = SkyCoord(c["ra_deg"].to_numpy() * u.deg, c["dec_deg"].to_numpy() * u.deg)

    # 1. Cross-match against Gaia DR3 nearby catalog (read-only $PREV/results/nearby.csv)
    nb = pd.read_csv(PRIOR / "results/nearby.csv", usecols=[
        "tic", "ra16", "dec16", "parallax", "pmra", "pmdec",
        "mg", "mk", "color", "rad", "mass", "ruwe", "phot_g_mean_mag"
    ]).dropna(subset=["ra16", "dec16"]).reset_index(drop=True)
    sc_nb = SkyCoord(nb["ra16"].to_numpy() * u.deg, nb["dec16"].to_numpy() * u.deg)
    idx, sep2d, _ = sc_c.match_to_catalog_sky(sc_nb)
    c["tic"] = [int(nb.iloc[j]["tic"]) if s < 60.0 else -1 for j, s in zip(idx, sep2d.arcsec)]
    c["nb_sep_arcsec"] = sep2d.arcsec
    for col in ["mass", "rad", "color", "mg", "mk", "parallax", "ruwe", "phot_g_mean_mag"]:
        c[f"nb_{col}"] = [float(nb.iloc[j][col]) if s < 60.0 else np.nan for j, s in zip(idx, sep2d.arcsec)]

    # 2. Cross-match against ESO QI 416 HARPS metadata (NO RV values read!)
    harps = pd.read_parquet(PRIOR / "data/rv/harps.parquet", columns=[
        "main_id_simbad", "sp_type_simbad", "ra_simbad", "dec_simbad",
        "plx_simbad", "Vmag_simbad", "Kmag_simbad", "drs_bjd"
    ])
    hg = harps.dropna(subset=["main_id_simbad", "ra_simbad", "dec_simbad", "drs_bjd"]).groupby("main_id_simbad", as_index=False).agg(
        n_harps_nights=("drs_bjd", lambda s: np.floor(s).nunique()),
        harps_bjd_min=("drs_bjd", "min"),
        harps_bjd_max=("drs_bjd", "max"),
        sp_type=("sp_type_simbad", "first"),
        ra=("ra_simbad", "median"),
        dec=("dec_simbad", "median"),
        plx=("plx_simbad", "median"),
        Vmag=("Vmag_simbad", "median"),
        Kmag=("Kmag_simbad", "median"),
    )
    sc_h = SkyCoord(hg["ra"].to_numpy() * u.deg, hg["dec"].to_numpy() * u.deg)
    idx, sep2d, _ = sc_c.match_to_catalog_sky(sc_h)
    c["harps_main_id"] = [str(hg.iloc[j]["main_id_simbad"]) if s < 90.0 else "" for j, s in zip(idx, sep2d.arcsec)]
    c["n_harps_qi416"] = [int(hg.iloc[j]["n_harps_nights"]) if s < 90.0 else 0 for j, s in zip(idx, sep2d.arcsec)]
    c["harps_sp_type"] = [str(hg.iloc[j]["sp_type"]) if s < 90.0 else "" for j, s in zip(idx, sep2d.arcsec)]
    c["harps_plx"] = [float(hg.iloc[j]["plx"]) if s < 90.0 else np.nan for j, s in zip(idx, sep2d.arcsec)]
    c["harps_Kmag"] = [float(hg.iloc[j]["Kmag"]) if s < 90.0 else np.nan for j, s in zip(idx, sep2d.arcsec)]

    # 3. Cross-match against CLS (Keck/HIRES + APF) metadata (NO RV values read!)
    cls2 = pd.read_parquet(PRIOR / "data/rv/cls2.parquet")
    cls6_n = pd.read_parquet(PRIOR / "data/rv/cls6.parquet", columns=["CPS", "BJD"])
    cls_counts = cls6_n.groupby("CPS")["BJD"].apply(lambda s: int(np.floor(s).nunique())).to_dict()
    sc_cls = SkyCoord(cls2["_RA"].to_numpy() * u.deg, cls2["_DE"].to_numpy() * u.deg)
    idx, sep2d, _ = sc_c.match_to_catalog_sky(sc_cls)
    c["cls_cps"] = [str(cls2.iloc[j]["CPS"]) if s < 60.0 else "" for j, s in zip(idx, sep2d.arcsec)]
    c["n_cls_nights"] = [int(cls_counts.get(str(cls2.iloc[j]["CPS"]), 0)) if s < 60.0 else 0 for j, s in zip(idx, sep2d.arcsec)]

    # 4. Cross-match against CARMENES DR1 metadata
    carm = pd.read_parquet(RV_NEON / "data/carmenes_catalog_hz.parquet")
    sc_cm = SkyCoord(carm["ra"].to_numpy() * u.deg, carm["dec"].to_numpy() * u.deg)
    idx, sep2d, _ = sc_c.match_to_catalog_sky(sc_cm)
    c["carmenes_id"] = [str(carm.iloc[j]["carmenes_id"]) if s < 60.0 else "" for j, s in zip(idx, sep2d.arcsec)]
    c["n_carm_rv"] = [int(carm.iloc[j]["n_rv"]) if (s < 60.0 and pd.notna(carm.iloc[j]["n_rv"])) else 0 for j, s in zip(idx, sep2d.arcsec)]

    # 5. Cross-match against NEA confirmed planets (pscomppars)
    nea = pd.read_parquet(RV_NEON / "data/nea_planets.parquet").dropna(subset=["ra", "dec"]).reset_index(drop=True)
    sc_nea = SkyCoord(nea["ra"].to_numpy() * u.deg, nea["dec"].to_numpy() * u.deg)
    n_nea, nea_hosts, nea_st_mass, nea_st_rad, nea_st_teff = [], [], [], [], []
    for i in range(len(c)):
        seps = sc_c[i].separation(sc_nea).arcsec
        hits = np.where(seps < 60.0)[0]
        if len(hits):
            sub = nea.iloc[hits]
            n_nea.append(int(len(sub)))
            nea_hosts.append(str(sub["hostname"].iloc[0]))
            nea_st_mass.append(float(sub["st_mass"].median()) if sub["st_mass"].notna().any() else np.nan)
            nea_st_rad.append(float(sub["st_rad"].median()) if sub["st_rad"].notna().any() else np.nan)
            nea_st_teff.append(float(sub["st_teff"].median()) if sub["st_teff"].notna().any() else np.nan)
        else:
            n_nea.append(0)
            nea_hosts.append("")
            nea_st_mass.append(np.nan)
            nea_st_rad.append(np.nan)
            nea_st_teff.append(np.nan)
    c["n_nea_planets"] = n_nea
    c["nea_hostname"] = nea_hosts
    c["nea_st_mass"] = nea_st_mass
    c["nea_st_rad"] = nea_st_rad
    c["nea_st_teff"] = nea_st_teff

    # 6. STRICT PRIOR-ACCESSED AUDIT
    # (a) Prior 557-star RV search
    prt = pd.read_csv(PRIOR / "results/rv_targets.csv")
    sc_p = SkyCoord(prt["ra16"].fillna(prt["ra"]).to_numpy() * u.deg, prt["dec16"].fillna(prt["dec"]).to_numpy() * u.deg)
    _, sep_p, _ = sc_c.match_to_catalog_sky(sc_p)
    c["in_prior_557"] = sep_p.arcsec < 90.0

    # (b) Prior later_eso.csv (242 TICs whose post-2022 ESO metadata/data was touched)
    le = pd.read_csv(PRIOR / "results/rv_search/later_eso.csv", usecols=["s_ra", "s_dec"]).drop_duplicates()
    sc_le = SkyCoord(le["s_ra"].to_numpy() * u.deg, le["s_dec"].to_numpy() * u.deg)
    _, sep_le, _ = sc_c.match_to_catalog_sky(sc_le)
    c["in_prior_later_eso"] = sep_le.arcsec < 90.0

    # (c) rv_neon already-downloaded DACE & ESPRESSO holdouts
    neon_coords = []
    for folder in [RV_NEON / "data/holdout_dace", RV_NEON / "data/holdout_espresso"]:
        for pf in folder.glob("*.parquet"):
            try:
                tmp = pd.read_parquet(pf, columns=["ra_deg", "dec_deg"])
                if len(tmp):
                    neon_coords.append((float(tmp["ra_deg"].median()), float(tmp["dec_deg"].median()), pf.stem))
            except Exception:
                pass
    if neon_coords:
        sc_n = SkyCoord([x[0] for x in neon_coords] * u.deg, [x[1] for x in neon_coords] * u.deg)
        _, sep_n, _ = sc_c.match_to_catalog_sky(sc_n)
        c["in_rv_neon_retrieved"] = sep_n.arcsec < 90.0
    else:
        c["in_rv_neon_retrieved"] = False

    # (d) Best stellar parameters (prefer nearby.csv Gaia DR3, then HARPS M_K, then NEA)
    masses, rads, teffs, p_src = [], [], [], []
    for r in c.itertuples():
        if np.isfinite(r.nb_mass) and np.isfinite(r.nb_rad) and np.isfinite(r.nb_color):
            masses.append(float(r.nb_mass))
            rads.append(float(r.nb_rad))
            teffs.append(float(teff_from_bprp(np.array([r.nb_color]))[0]))
            p_src.append("gaia_nearby")
        elif np.isfinite(r.harps_Kmag) and np.isfinite(r.harps_plx) and r.harps_plx > 1.0:
            mk = r.harps_Kmag + 5.0 * np.log10(r.harps_plx / 100.0)
            m, rad, t = stellar_from_mk(mk, r.harps_sp_type)
            masses.append(m); rads.append(rad); teffs.append(t); p_src.append("harps_mk")
        elif np.isfinite(r.nea_st_mass) and np.isfinite(r.nea_st_rad) and np.isfinite(r.nea_st_teff):
            masses.append(float(r.nea_st_mass)); rads.append(float(r.nea_st_rad)); teffs.append(float(r.nea_st_teff)); p_src.append("nea")
        else:
            masses.append(np.nan); rads.append(np.nan); teffs.append(np.nan); p_src.append("")
    c["mass_est"] = masses
    c["rad_est"] = rads
    c["teff_est"] = teffs
    c["param_src"] = p_src

    p_in_o, p_in_c, p_out_c, p_out_o = kopparapu_hz(
        np.where(np.isfinite(c["mass_est"]), c["mass_est"], 1.0),
        np.where(np.isfinite(c["rad_est"]), c["rad_est"], 1.0),
        np.where(np.isfinite(c["teff_est"]), c["teff_est"], 5778.0),
    )
    ok_p = np.isfinite(c["mass_est"]) & np.isfinite(c["rad_est"]) & np.isfinite(c["teff_est"])
    c["p_hz_in_opt"] = np.where(ok_p, p_in_o, np.nan)
    c["p_hz_in_cons"] = np.where(ok_p, p_in_c, np.nan)
    c["p_hz_out_cons"] = np.where(ok_p, p_out_c, np.nan)
    c["p_hz_out_opt"] = np.where(ok_p, p_out_o, np.nan)

    return c


def main():
    meta = fetch_all_dace_espresso_meta()
    print(f"\nPost-commissioning (MJD>=58390) spectra: {(meta['obs_start_mjd']>=58390).sum()} "
          f"(blank target_name: {((meta['obs_start_mjd']>=58390) & (meta['target_name'].fillna('').str.strip()=='')).sum()})", flush=True)

    clusters = build_cluster_table(meta, min_nights=8)
    print(f"Coordinate-clustered ESPRESSO targets (>=8 post-commissioning nights): {len(clusters)} "
          f"(anonymous/blank-name clusters: {clusters['is_anonymous'].sum()})", flush=True)

    full = enrich_and_audit(clusters)
    full.to_parquet(DATA / "dace_espresso_coord_clusters.parquet", index=False)
    full.to_csv(REPORTS / "dace_espresso_coord_inventory.csv", index=False)

    # Summary statistics of UNSEARCHED, BLIND-ELIGIBLE populations!
    unsearched = full[(~full["in_prior_557"]) & (~full["in_prior_later_eso"]) & (~full["in_rv_neon_retrieved"])].copy()
    print(f"\n=== UNSEARCHED & STRICTLY UNRETRIEVED ESPRESSO CLUSTERS (>=8 nights): {len(unsearched)} ===", flush=True)
    print(f"  Of which anonymous (blank target_name): {unsearched['is_anonymous'].sum()}", flush=True)
    print(f"  With stellar params (M/K dwarfs mass <= 0.85): {((unsearched['mass_est'] <= 0.85)).sum()}", flush=True)
    print(f"  With stellar params (M dwarfs mass <= 0.65): {((unsearched['mass_est'] <= 0.65)).sum()}", flush=True)

    pop1 = unsearched[(unsearched["mass_est"] <= 0.85) & (unsearched["n_esp_nights"] >= 12) & (
        (unsearched["n_harps_qi416"] >= 20) | (unsearched["n_cls_nights"] >= 20) | (unsearched["n_carm_rv"] >= 20)
    )]
    print(f"\n>>> POPULATION 1 (Unsearched M/K dwarfs, >=12 ESPRESSO nights + >=20 HARPS/CLS/CARMENES nights): {len(pop1)}", flush=True)
    if len(pop1):
        show = ["cluster_id", "is_anonymous", "target_name", "target_catname", "mass_est", "teff_est",
                "p_hz_in_opt", "p_hz_out_opt", "n_harps_qi416", "n_cls_nights", "n_carm_rv", "n_esp_nights", "n_nea_planets"]
        print(pop1[show].head(45).to_string(index=False), flush=True)

    pop2 = unsearched[(unsearched["mass_est"] <= 0.85) & (unsearched["n_esp_nights"] >= 35) & (unsearched["esp_span_d"] >= 400)]
    print(f"\n>>> POPULATION 2 (Unsearched M/K dwarfs, >=35 ESPRESSO nights & >=400d span for Disjoint Temporal Epochs): {len(pop2)}", flush=True)
    if len(pop2):
        show2 = ["cluster_id", "is_anonymous", "target_name", "target_catname", "mass_est", "teff_est",
                 "p_hz_in_opt", "p_hz_out_opt", "n_esp_nights", "n_esp_early", "n_esp_late", "esp_span_d", "n_nea_planets"]
        print(pop2[show2].head(45).to_string(index=False), flush=True)

    # Also check unsearched clusters WITHOUT local Gaia nearby match (might be M/K dwarfs beyond 50 pc or missed!)
    no_param = unsearched[(unsearched["mass_est"].isna()) & (unsearched["n_esp_nights"] >= 20)]
    print(f"\n>>> UNMATCHED (no local nearby/HARPS/NEA params yet) unsearched ESPRESSO clusters >=20 nights: {len(no_param)}", flush=True)
    if len(no_param):
        print(no_param[["cluster_id", "is_anonymous", "target_name", "target_catname", "sp_type_dace", "mag_v_dace", "n_esp_nights", "esp_span_d", "ra_deg", "dec_deg"]].head(40).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
