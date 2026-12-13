#!/usr/bin/env python3
"""Step 1/2: Fetch CARMENES DR1 catalog & RVs (GAVO TAP), NASA Exoplanet Archive
known planets, compute Kopparapu (2014) optimistic HZ bounds, and cross-match
against the read-only prior search cache."""
import io
import json
import math
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
DATA.mkdir(parents=True, exist_ok=True)
PRIOR_DIR = (Path(__import__('os').environ.get('PREV','previous')) / '')

GAVO_TAP = "https://dc.g-vo.org/tap/sync"
NEA_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"


def tap_csv(url: str, query: str, timeout: int = 90) -> pd.DataFrame:
    r = requests.post(
        url,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
        timeout=timeout,
    )
    r.raise_for_status()
    return pd.read_csv(io.BytesIO(r.content), low_memory=False)


def nea_csv(query: str, timeout: int = 90) -> pd.DataFrame:
    r = requests.post(
        NEA_TAP,
        data={"query": query, "format": "csv"},
        timeout=timeout,
    )
    r.raise_for_status()
    return pd.read_csv(io.BytesIO(r.content), low_memory=False)


def kopparapu_hz(mass_msun: np.ndarray, rad_rsun: np.ndarray, teff_k: np.ndarray):
    """Kopparapu et al. (2014) ApJL 787 L29 optimistic & conservative HZ."""
    t_clamped = np.clip(teff_k, 2600.0, 7200.0)
    ts = t_clamped - 5780.0
    lum = (rad_rsun ** 2) * ((teff_k / 5778.0) ** 4)

    def seff(s0, a, b, c, d):
        return s0 + a * ts + b * ts**2 + c * ts**3 + d * ts**4

    s_rv = seff(1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15)  # Recent Venus
    s_rg = seff(1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15)  # Runaway GH (1 Me)
    s_mg = seff(0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16)  # Max GH
    s_em = seff(0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16)  # Early Mars

    def period_days(s):
        a_au = np.sqrt(lum / s)
        return 365.25636 * (a_au ** 1.5) / np.sqrt(mass_msun)

    return pd.DataFrame({
        "lum_lsun": lum,
        "a_hz_in_opt": np.sqrt(lum / s_rv),
        "a_hz_out_opt": np.sqrt(lum / s_em),
        "p_hz_in_opt": period_days(s_rv),
        "p_hz_in_cons": period_days(s_rg),
        "p_hz_out_cons": period_days(s_mg),
        "p_hz_out_opt": period_days(s_em),
    })


def angsep_arcsec(ra1, dec1, ra2, dec2):
    """Vectorized spherical separation in arcsec (ra1,dec1 scalar; ra2,dec2 arrays)."""
    r1, d1 = np.deg2rad(ra1), np.deg2rad(dec1)
    r2, d2 = np.deg2rad(ra2), np.deg2rad(dec2)
    sin_d = np.sin(0.5 * (d2 - d1))
    sin_r = np.sin(0.5 * (r2 - r1))
    a = sin_d**2 + np.cos(d1) * np.cos(d2) * sin_r**2
    return np.rad2deg(2.0 * np.arcsin(np.minimum(1.0, np.sqrt(a)))) * 3600.0


def main():
    t0 = time.time()
    print("[1/4] Fetching carmenes.objects from GAVO TAP...")
    obj_path = DATA / "carmenes_objects.parquet"
    if not obj_path.exists():
        objs = tap_csv(GAVO_TAP, "SELECT * FROM carmenes.objects")
        objs.to_parquet(obj_path, index=False)
    else:
        objs = pd.read_parquet(obj_path)
    print(f"  -> {len(objs)} CARMENES objects ({time.time()-t0:.1f}s)")

    print("[2/4] Fetching carmenes.rvs summary columns from GAVO TAP...")
    rvs_path = DATA / "carmenes_rvs.parquet"
    if not rvs_path.exists():
        cols = [
            "object", "bjd", "rv", "err_rv", "a_rv", "err_a_rv",
            "dlw", "err_dlw",
            "ccf_rv", "err_ccf_rv", "ccf_fwhm", "err_ccf_fwhm",
            "ccf_contrast", "err_ccf_contrast", "ccf_bis", "err_ccf_bis",
            "halpha", "err_halpha", "cai", "err_cai",
            "cai_8498", "err_cai_8498", "cai_8542", "err_cai_8542",
            "cai_8698", "err_cai_8698", "nad1", "err_nad1", "nad2", "err_nad2",
            "spec_flag", "drift", "err_drift", "berv", "sadrift",
            "rvmean", "err_rvmean", "rvmed", "err_rvmed",
        ]
        q = "SELECT " + ", ".join(cols) + " FROM carmenes.rvs"
        rvs = tap_csv(GAVO_TAP, q, timeout=180)
        # Note units in carmenes.rvs: rv/a_rv/ccf_rv/ccf_fwhm/ccf_bis are in km/s!
        # Verify by inspecting median err_a_rv later; keep native units & document.
        rvs.to_parquet(rvs_path, index=False)
    else:
        rvs = pd.read_parquet(rvs_path)
    print(f"  -> {len(rvs)} RV epochs across {rvs['object'].nunique()} stars ({time.time()-t0:.1f}s)")
    print(f"  -> units check: median err_a_rv = {rvs['err_a_rv'].median():.6g}, std(a_rv per star) median = {rvs.groupby('object')['a_rv'].std().median():.6g}")

    print("[3/4] Fetching NASA Exoplanet Archive confirmed planets (pscomppars + ps distinct)...")
    nea_path = DATA / "nea_planets.parquet"
    if not nea_path.exists():
        nea = nea_csv(
            "select pl_name, hostname, ra, dec, pl_orbper, pl_orbpererr1, pl_bmasse, pl_bmassj, "
            "pl_rvamp, pl_orbeccen, st_mass, st_rad, st_teff, disc_year, disc_facility, discoverymethod "
            "from pscomppars"
        )
        nea.to_parquet(nea_path, index=False)
    else:
        nea = pd.read_parquet(nea_path)
    print(f"  -> {len(nea)} NEA planets ({time.time()-t0:.1f}s)")

    print("[4/4] Computing Kopparapu HZ, cross-matching NEA planets & prior search exclusions...")
    hz = kopparapu_hz(objs["mass"].to_numpy(), objs["radius"].to_numpy(), objs["teff"].to_numpy())
    cat = pd.concat([objs.reset_index(drop=True), hz], axis=1)

    # Prior search exclusion cross-match (read-only)
    prior_rt = pd.read_csv(PRIOR_DIR / "results/rv_targets.csv")
    prior_ra = prior_rt["ra16"].fillna(prior_rt["ra"]).to_numpy()
    prior_dec = prior_rt["dec16"].fillna(prior_rt["dec"]).to_numpy()
    prior_tics = prior_rt["tic"].to_numpy()

    # NEA coordinates
    nea_valid = nea.dropna(subset=["ra", "dec"]).reset_index(drop=True)
    nea_ra = nea_valid["ra"].to_numpy()
    nea_dec = nea_valid["dec"].to_numpy()

    prior_match_tic = []
    prior_match_sep = []
    known_planets_json = []
    n_known_planets = []

    for row in cat.itertuples():
        if np.isfinite(row.ra) and np.isfinite(row.dec):
            seps_p = angsep_arcsec(row.ra, row.dec, prior_ra, prior_dec)
            ip = int(np.argmin(seps_p))
            if seps_p[ip] < 90.0:
                prior_match_tic.append(int(prior_tics[ip]))
                prior_match_sep.append(float(seps_p[ip]))
            else:
                prior_match_tic.append(-1)
                prior_match_sep.append(np.nan)

            seps_n = angsep_arcsec(row.ra, row.dec, nea_ra, nea_dec)
            hit = np.where(seps_n < 120.0)[0]
            if len(hit):
                sub = nea_valid.iloc[hit].sort_values("pl_orbper")
                plist = [
                    {
                        "pl_name": str(r.pl_name),
                        "hostname": str(r.hostname),
                        "period": None if pd.isna(r.pl_orbper) else float(r.pl_orbper),
                        "bmasse": None if pd.isna(r.pl_bmasse) else float(r.pl_bmasse),
                        "rvamp": None if pd.isna(r.pl_rvamp) else float(r.pl_rvamp),
                        "disc_year": None if pd.isna(r.disc_year) else int(r.disc_year),
                        "sep_arcsec": float(seps_n[idx]),
                    }
                    for idx, r in zip(hit, sub.itertuples())
                ]
                known_planets_json.append(json.dumps(plist))
                n_known_planets.append(len(plist))
            else:
                known_planets_json.append("[]")
                n_known_planets.append(0)
        else:
            prior_match_tic.append(-1)
            prior_match_sep.append(np.nan)
            known_planets_json.append("[]")
            n_known_planets.append(0)

    cat["prior_tic"] = prior_match_tic
    cat["prior_sep_arcsec"] = prior_match_sep
    cat["n_known_planets"] = n_known_planets
    cat["known_planets"] = known_planets_json

    # Add RV summary stats per star
    g = rvs.dropna(subset=["bjd", "a_rv", "err_a_rv"]).groupby("object")
    rv_stats = pd.DataFrame({
        "n_rv": g.size(),
        "span_days": g["bjd"].max() - g["bjd"].min(),
        "bjd_min": g["bjd"].min(),
        "bjd_max": g["bjd"].max(),
        "rv_std_raw": g["a_rv"].std(),
        "rv_med_err": g["err_a_rv"].median(),
    }).reset_index().rename(columns={"object": "carmenes_id"})
    cat = cat.merge(rv_stats, on="carmenes_id", how="left")

    cat_path = DATA / "carmenes_catalog_hz.parquet"
    cat.to_parquet(cat_path, index=False)

    print(f"\nSaved {cat_path}")
    print(f"Total CARMENES stars: {len(cat)}")
    print(f"  With >= 20 RVs: {(cat['n_rv'] >= 20).sum()}")
    print(f"  With >= 40 RVs: {(cat['n_rv'] >= 40).sum()}")
    print(f"  SB2/ST3/Visual remarks: {cat['remarks'].notna().sum()}")
    print(f"  Overlap with prior 557-star search (<90\"): {(cat['prior_tic'] > 0).sum()}")
    print(f"  Hosts with known NEA planets: {(cat['n_known_planets'] > 0).sum()} ({cat['n_known_planets'].sum()} planets total)")
    print(f"  Median optimistic HZ period range: {cat['p_hz_in_opt'].median():.1f} - {cat['p_hz_out_opt'].median():.1f} d")


if __name__ == "__main__":
    main()
