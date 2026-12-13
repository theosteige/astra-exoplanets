#!/usr/bin/env python3
"""Prong 2A: Strictly metadata-only inventory of ALL unsearched M dwarfs in DACE
Public ESPRESSO (2018-2026) that ALSO have disjoint HARPS coverage.
Caches ESPRESSO target metadata, queries Gaia DR3 TAP for M-dwarf classification
(bp_rp >= 1.80 / M_G >= 8.0) and stellar parameters, computes Kopparapu (2014)
optimistic HZ bounds via Mann+2019/Pecaut&Mamajek M_G relations, and excludes
all 557 prior-searched stars. Zero RV values retrieved here."""
import io
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord, Angle
import astropy.units as u

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
PRIOR_RT = (Path(__import__('os').environ.get('PREV','previous')) / 'results/rv_targets.csv')
DACE_RC = (Path(__import__('os').environ.get('PREV','previous')) / 'ref/anonymous')
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def query_gaia_batch(tdf: pd.DataFrame) -> pd.DataFrame:
    rows = []
    tlist = tdf.dropna(subset=["ra_deg", "dec_deg"]).reset_index(drop=True)
    for i0 in range(0, len(tlist), 20):
        sub = tlist.iloc[i0:i0 + 20]
        conds = []
        for r in sub.itertuples():
            ra, dec = float(r.ra_deg), float(r.dec_deg)
            dra = 0.025 / max(np.cos(np.deg2rad(dec)), 0.1)
            conds.append(f"(ra BETWEEN {ra-dra:.5f} AND {ra+dra:.5f} AND dec BETWEEN {dec-0.025:.5f} AND {dec+0.025:.5f})")
        q = (
            "SELECT source_id, ra, dec, parallax, pmra, pmdec, "
            "phot_g_mean_mag, bp_rp, teff_gspphot, radius_gspphot "
            "FROM gaiadr3.gaia_source "
            "WHERE (" + " OR ".join(conds) + ") AND parallax > 15 AND phot_g_mean_mag < 16"
        )
        try:
            r = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=35)
            r.raise_for_status()
            df = pd.read_csv(io.BytesIO(r.content))
            if len(df):
                rows.append(df)
        except Exception as e:
            print(f"Gaia batch {i0} err: {e}", flush=True)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def mdwarf_params_from_gaia(M_G: np.ndarray, bp_rp: np.ndarray):
    """Empirical main-sequence M-dwarf mass, radius, Teff from Gaia M_G & BP-RP
    (interpolated Pecaut & Mamajek 2013/2022 + Mann+2015/2019 M-dwarf sequence)."""
    # Anchor table: M_G -> (Mass_Msun, Rad_Rsun, Teff_K)
    mg_tab = np.array([6.5, 7.5, 8.2, 8.8, 9.5, 10.2, 11.0, 11.8, 12.6, 13.5, 14.5, 15.5])
    m_tab  = np.array([0.72, 0.62, 0.55, 0.48, 0.40, 0.32, 0.23, 0.17, 0.13, 0.105, 0.090, 0.080])
    r_tab  = np.array([0.70, 0.61, 0.54, 0.48, 0.41, 0.33, 0.25, 0.19, 0.15, 0.125, 0.110, 0.100])
    t_tab  = np.array([4250, 3900, 3700, 3550, 3400, 3270, 3130, 3000, 2880, 2750, 2600, 2450])
    mass = np.interp(M_G, mg_tab, m_tab)
    rad = np.interp(M_G, mg_tab, r_tab)
    teff = np.interp(M_G, mg_tab, t_tab)
    return mass, rad, teff


def kopparapu_opt_hz(mass, rad, teff):
    tc = np.clip(teff, 2600.0, 7200.0)
    ts = tc - 5780.0
    lum = (rad**2) * ((teff / 5778.0)**4)
    s_rv = 1.776 + 2.136e-4 * ts + 2.533e-8 * ts**2 - 1.332e-11 * ts**3 - 3.097e-15 * ts**4
    s_em = 0.320 + 5.547e-5 * ts + 1.526e-9 * ts**2 - 2.874e-12 * ts**3 - 5.011e-16 * ts**4
    p_in = 365.25636 * (np.sqrt(lum / s_rv) ** 1.5) / np.sqrt(mass)
    p_out = 365.25636 * (np.sqrt(lum / s_em) ** 1.5) / np.sqrt(mass)
    return p_in, p_out


def main():
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    cache_path = DATA / "dace_espresso_targets.parquet"
    if cache_path.exists():
        g = pd.read_parquet(cache_path)
    else:
        frames = []
        for inst in ["ESPRESSO18", "ESPRESSO19"]:
            df = dace.query_database(limit=100000, filters={"instrument_name": {"contains": [inst]}}, output_format="pandas")
            print(f"DACE {inst}: {len(df)} rows, {df['target_name'].nunique()} targets", flush=True)
            frames.append(df)
        esp = pd.concat(frames, ignore_index=True)
        esp["night"] = np.floor(esp["obs_start_mjd"] + 0.5).astype(int)
        g = esp.groupby("target_name", as_index=False).agg(
            n_esp_spec=("obs_start_mjd", "size"),
            n_esp_nights=("night", "nunique"),
            esp_mjd_min=("obs_start_mjd", "min"),
            esp_mjd_max=("obs_start_mjd", "max"),
            ra_deg=("ra_deg", "median"),
            dec_deg=("dec_deg", "median"),
            mag_v=("mag_v", "median"),
            mag_i=("mag_i", "median"),
            parallax=("parallax", "median"),
        )
        g = g[g["n_esp_nights"] >= 12].sort_values("n_esp_nights", ascending=False).reset_index(drop=True)
        g.to_parquet(cache_path, index=False)
    print(f"Cached {len(g)} ESPRESSO targets (>=12 nights)", flush=True)

    gaia = query_gaia_batch(g)
    print(f"Gaia DR3 nearby matches (plx>15 mas): {len(gaia)}", flush=True)
    gaia = gaia.dropna(subset=["ra", "dec"]).drop_duplicates("source_id").reset_index(drop=True)

    # Match each ESPRESSO target to closest bright Gaia star within 90"
    c_gaia = SkyCoord(gaia["ra"].to_numpy() * u.deg, gaia["dec"].to_numpy() * u.deg)
    c_g = SkyCoord(g["ra_deg"].to_numpy() * u.deg, g["dec_deg"].to_numpy() * u.deg)
    idx, sep2d, _ = c_g.match_to_catalog_sky(c_gaia)

    for col in ["source_id", "parallax", "phot_g_mean_mag", "bp_rp", "teff_gspphot"]:
        g[f"gaia_{col}"] = [gaia.iloc[j][col] if s < 90.0 else np.nan for j, s in zip(idx, sep2d.arcsec)]
    g["gaia_sep"] = sep2d.arcsec
    g["M_G"] = g["gaia_phot_g_mean_mag"] + 5.0 * np.log10(np.maximum(g["gaia_parallax"], 1e-3) / 100.0)

    # Select M dwarfs: BP-RP >= 1.75 AND M_G >= 7.5 (or M_G >= 8.0)
    md = g[((g["gaia_bp_rp"] >= 1.75) & (g["M_G"] >= 7.5)) | (g["M_G"] >= 8.2)].copy().reset_index(drop=True)
    mass, rad, teff = mdwarf_params_from_gaia(md["M_G"].to_numpy(), md["gaia_bp_rp"].to_numpy())
    p_in, p_out = kopparapu_opt_hz(mass, rad, teff)
    md["mass_est"] = mass
    md["rad_est"] = rad
    md["teff_est"] = teff
    md["p_hz_in_opt"] = p_in
    md["p_hz_out_opt"] = p_out
    print(f"Identified {len(md)} ESPRESSO M dwarfs (>=12 ESPRESSO nights)!", flush=True)

    # Check overlap with prior 557-star search & CARMENES 361 & HARPS counts in DACE (metadata only!)
    prior_rt = pd.read_csv(PRIOR_RT)
    c_prior = SkyCoord(prior_rt["ra16"].fillna(prior_rt["ra"]).to_numpy() * u.deg,
                       prior_rt["dec16"].fillna(prior_rt["dec"]).to_numpy() * u.deg)
    carm = pd.read_parquet(DATA / "carmenes_catalog_hz.parquet")
    c_carm = SkyCoord(carm["ra"].to_numpy() * u.deg, carm["dec"].to_numpy() * u.deg)

    harps_n, in_prior, in_carm = [], [], []
    for r in md.itertuples():
        sc = SkyCoord(r.ra_deg * u.deg, r.dec_deg * u.deg)
        in_prior.append(bool(sc.separation(c_prior).arcsec.min() < 90.0))
        in_carm.append(bool(sc.separation(c_carm).arcsec.min() < 90.0))
        try:
            reg = dace.query_region(sky_coord=sc, angle=Angle(90 * u.arcsec), output_format="pandas")
            if isinstance(reg, pd.DataFrame) and len(reg):
                hs = reg[reg["instrument_name"].str.contains("HARPS", na=False)]
                hn = int(np.floor(hs["obs_start_mjd"] + 0.5).nunique()) if len(hs) else 0
            else:
                hn = 0
        except Exception:
            hn = -1
        harps_n.append(hn)
        time.sleep(0.12)

    md["n_harps_nights"] = harps_n
    md["in_prior_557"] = in_prior
    md["in_carmenes"] = in_carm
    md.to_csv(REPORTS / "dace_espresso_mdwarf_inventory.csv", index=False)

    sub = md[(~md["in_prior_557"]) & (md["n_harps_nights"] >= 15)].sort_values("n_esp_nights", ascending=False)
    print(f"\n=== UNSEARCHED ESPRESSO+HARPS M DWARFS (not in prior 557, HARPS>=15, ESPRESSO>=12): {len(sub)} ===")
    print(sub[["target_name", "ra_deg", "dec_deg", "M_G", "gaia_bp_rp", "mass_est", "p_hz_in_opt", "p_hz_out_opt", "n_harps_nights", "n_esp_nights", "in_carmenes"]].to_string(index=False))


if __name__ == "__main__":
    main()
