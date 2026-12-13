#!/usr/bin/env python3
"""Prong 2A (fast local Gaia cross-match): Match cached DACE ESPRESSO targets (>=12 nights)
against the read-only local Gaia nearby M-dwarf catalog (nearby.csv), exclude all 557
prior-searched stars, compute Kopparapu (2014) optimistic HZ, and query metadata-only
HARPS night counts in DACE."""
import time
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, Angle
import astropy.units as u

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
PRIOR = (Path(__import__('os').environ.get('PREV','previous')) / '')
DACE_RC = PRIOR / "ref/anonymous"


def teff_from_color(bp_rp: np.ndarray) -> np.ndarray:
    # Pecaut & Mamajek (2022) M/K dwarf BP-RP -> Teff interpolation
    c_tab = np.array([1.20, 1.50, 1.85, 2.00, 2.20, 2.45, 2.75, 3.10, 3.55, 4.10, 4.70])
    t_tab = np.array([4600, 4150, 3850, 3700, 3550, 3400, 3250, 3100, 2950, 2750, 2550])
    return np.interp(bp_rp, c_tab, t_tab)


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
    g = pd.read_parquet(DATA / "dace_espresso_targets.parquet")
    g = g[g["target_name"].fillna("").str.strip() != ""].reset_index(drop=True)

    nb = pd.read_csv(PRIOR / "results/nearby.csv", usecols=[
        "tic", "ra16", "dec16", "parallax", "pmra", "pmdec",
        "mg", "mk", "color", "rad", "mass", "ruwe", "phot_g_mean_mag"
    ])
    nb = nb.dropna(subset=["ra16", "dec16", "mass", "rad", "color"]).reset_index(drop=True)
    c_nb = SkyCoord(nb["ra16"].to_numpy() * u.deg, nb["dec16"].to_numpy() * u.deg)
    c_g = SkyCoord(g["ra_deg"].to_numpy() * u.deg, g["dec_deg"].to_numpy() * u.deg)
    idx, sep2d, _ = c_g.match_to_catalog_sky(c_nb)

    g["tic"] = [int(nb.iloc[j]["tic"]) if s < 90.0 else -1 for j, s in zip(idx, sep2d.arcsec)]
    for col in ["mass", "rad", "color", "mg", "parallax", "ruwe", "phot_g_mean_mag"]:
        g[col] = [float(nb.iloc[j][col]) if s < 90.0 else np.nan for j, s in zip(idx, sep2d.arcsec)]
    g["nb_sep"] = sep2d.arcsec

    # Filter to M dwarfs (mass <= 0.65 Msun or color BP-RP >= 1.80)
    md = g[(g["tic"] > 0) & ((g["mass"] <= 0.65) | (g["color"] >= 1.80))].copy().reset_index(drop=True)
    md["teff"] = teff_from_color(md["color"].to_numpy())
    p_in, p_out = kopparapu_opt_hz(md["mass"].to_numpy(), md["rad"].to_numpy(), md["teff"].to_numpy())
    md["p_hz_in_opt"] = p_in
    md["p_hz_out_opt"] = p_out

    # Exclude prior 557-star search
    prior_rt = pd.read_csv(PRIOR / "results/rv_targets.csv")
    prior_tics = set(prior_rt["tic"].astype(int))
    carm = pd.read_parquet(DATA / "carmenes_catalog_hz.parquet")
    c_carm = SkyCoord(carm["ra"].to_numpy() * u.deg, carm["dec"].to_numpy() * u.deg)

    md["in_prior_557"] = md["tic"].isin(prior_tics)
    in_carm = []
    for r in md.itertuples():
        sc = SkyCoord(r.ra_deg * u.deg, r.dec_deg * u.deg)
        in_carm.append(bool(sc.separation(c_carm).arcsec.min() < 90.0))
    md["in_carmenes"] = in_carm

    print(f"Matched {len(md)} ESPRESSO M dwarfs (>=12 nights); NOT in prior 557: {(~md['in_prior_557']).sum()}", flush=True)

    # Check HARPS counts in DACE (metadata only!) for unsearched ESPRESSO M dwarfs
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    dace = SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=DACE_RC))

    harps_n, harps_mjd_max = [], []
    for r in md.itertuples():
        if r.in_prior_557:
            harps_n.append(-1)
            harps_mjd_max.append(np.nan)
            continue
        try:
            sc = SkyCoord(r.ra_deg * u.deg, r.dec_deg * u.deg)
            reg = dace.query_region(sky_coord=sc, angle=Angle(90 * u.arcsec), output_format="pandas")
            if isinstance(reg, pd.DataFrame) and len(reg):
                hs = reg[reg["instrument_name"].str.contains("HARPS", na=False)]
                hn = int(np.floor(hs["obs_start_mjd"] + 0.5).nunique()) if len(hs) else 0
                hmax = float(hs["obs_start_mjd"].max()) if len(hs) else np.nan
            else:
                hn, hmax = 0, np.nan
        except Exception:
            hn, hmax = -1, np.nan
        harps_n.append(hn)
        harps_mjd_max.append(hmax)
        time.sleep(0.1)

    md["n_harps_nights"] = harps_n
    md["harps_mjd_max"] = harps_mjd_max
    md.to_csv(REPORTS / "dace_espresso_mdwarf_inventory.csv", index=False)

    sub = md[~md["in_prior_557"]].sort_values(["n_harps_nights", "n_esp_nights"], ascending=[False, False])
    print(f"\n=== ALL UNSEARCHED ESPRESSO M DWARFS (NOT in prior 557): {len(sub)} ===")
    print(sub[["target_name", "tic", "ra_deg", "dec_deg", "mass", "teff", "p_hz_in_opt", "p_hz_out_opt", "n_harps_nights", "n_esp_nights", "in_carmenes", "esp_mjd_max"]].to_string(index=False))


if __name__ == "__main__":
    main()
