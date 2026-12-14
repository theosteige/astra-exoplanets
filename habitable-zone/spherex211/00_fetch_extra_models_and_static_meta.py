"""Step 0: Compile verified static catalog metadata for EPIC 211904757 and its
16-arcsec SE background neighbor (Gaia 660995879171405952), and fetch a few
supplemental static SVO BT-Settl model spectra (1000-1200 K, 3100 K, 4500 K)
to complement ultra211/data/spectra/btsettl_grid.npz across 0.75-5.0 um.
"""

from __future__ import annotations

import json
import math
import os
import re
import xml.etree.ElementTree as ET

import numpy as np
import requests


def fetch_svo_btsettl(model: str, teff: float, logg: float, mh: float) -> tuple[np.ndarray, np.ndarray, str]:
    """Query SVO Theory SSAP for a single static BT-Settl spectrum and resample to ultra211 wave grid."""
    params = {
        "model": model,
        "teff_min": teff - 10,
        "teff_max": teff + 10,
        "logg_min": logg - 0.1,
        "logg_max": logg + 0.1,
        "meta_min": mh - 0.1,
        "meta_max": mh + 0.1,
        "format": "votable",
    }
    r = requests.get("https://svo2.cab.inta-csic.es/theory/newov2/ssap.php", params=params, timeout=30)
    r.raise_for_status()
    urls = re.findall(r"https?://svo2\.cab\.inta-csic\.es/theory/newov2/ssap\.php\?model=[^&<\"\']+&(?:amp;)?fid=\d+", r.text)
    if not urls:
        raise RuntimeError(f"No SVO spectrum found for {model} Teff={teff} logg={logg} mh={mh}")
    spec_url = urls[0].replace("&amp;", "&")
    r2 = requests.get(spec_url + "&format=ascii", timeout=45)
    r2.raise_for_status()
    w_list, f_list = [], []
    for line in r2.text.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) >= 2:
            try:
                w = float(parts[0])
                fl = float(parts[1])
                if 3000.0 <= w <= 56000.0:
                    w_list.append(w)
                    f_list.append(fl)
            except ValueError:
                continue
    w_arr = np.asarray(w_list, dtype=np.float64)
    f_arr = np.asarray(f_list, dtype=np.float64)
    if len(w_arr) < 100:
        # fallback: parse VOTABLE
        r3 = requests.get(spec_url, timeout=45)
        r3.raise_for_status()
        root = ET.fromstring(r3.content)
        for tr in root.iter():
            if tr.tag.endswith("TR"):
                tds = [td.text for td in tr]
                if len(tds) >= 2:
                    w = float(tds[0])
                    if 3000.0 <= w <= 56000.0:
                        w_list.append(w)
                        f_list.append(float(tds[1]))
        w_arr = np.asarray(w_list, dtype=np.float64)
        f_arr = np.asarray(f_list, dtype=np.float64)
    order = np.argsort(w_arr)
    return w_arr[order], f_arr[order], spec_url


def main():
    os.makedirs("spherex211/data", exist_ok=True)

    # 1. Load ultra211 BT-Settl wavelength grid so our supplemental spectra sit on the exact same grid
    bt_u = np.load("ultra211/data/spectra/btsettl_grid.npz")
    wave_A = bt_u["wave_A"].astype(np.float64)

    targets = [
        ("bt-settl-cifist", 1000.0, 5.0, 0.0),
        ("bt-settl-cifist", 1100.0, 5.0, 0.0),
        ("bt-settl-cifist", 1200.0, 5.0, 0.0),
        ("bt-settl-cifist", 3100.0, 5.0, 0.0),
        ("bt-settl-cifist", 3300.0, 5.0, 0.0),
        ("bt-settl-agss", 4500.0, 4.5, -0.5),
        ("bt-settl-agss", 3500.0, 5.0, -0.5),
        ("bt-settl-agss", 3000.0, 5.0, -0.5),
    ]
    extra_flux = []
    extra_meta = []
    for model, teff, logg, mh in targets:
        try:
            w, f, url = fetch_svo_btsettl(model, teff, logg, mh)
            # Boxcar smooth onto wave_A bins to avoid aliasing
            edges = np.empty(len(wave_A) + 1)
            edges[1:-1] = 0.5 * (wave_A[:-1] + wave_A[1:])
            edges[0] = wave_A[0] - 0.5 * (wave_A[1] - wave_A[0])
            edges[-1] = wave_A[-1] + 0.5 * (wave_A[-1] - wave_A[-2])
            idx = np.searchsorted(edges, w) - 1
            valid = (idx >= 0) & (idx < len(wave_A))
            sums = np.bincount(idx[valid], weights=f[valid], minlength=len(wave_A))
            cnts = np.bincount(idx[valid], minlength=len(wave_A))
            f_bin = np.where(cnts > 0, sums / np.maximum(cnts, 1), np.interp(wave_A, w, f))
            extra_flux.append(f_bin.astype(np.float32))
            extra_meta.append({"model": model, "teff": teff, "logg": logg, "mh": mh, "url": url})
            print(f"Fetched SVO {model} Teff={teff} logg={logg} mh={mh} ({len(w)} pts)")
        except Exception as e:
            print(f"WARN SVO {model} Teff={teff}: {e}")

    np.savez_compressed(
        "spherex211/data/btsettl_extra.npz",
        wave_A=wave_A.astype(np.float32),
        flux=np.stack(extra_flux, axis=0),
    )
    with open("spherex211/data/btsettl_extra_meta.json", "w") as f:
        json.dump(extra_meta, f, indent=2)

    # 2. Compile verified static metadata for EPIC 211904757 and 16" SE neighbor
    # Gaia DR3 epoch 2016.0 positions & proper motions
    tgt_ra_2016 = 130.14668956605556
    tgt_dec_2016 = 18.796530726467214
    tgt_pmra = 48.26656203090195
    tgt_pmdec = -92.24858387771673

    nbr_ra_2016 = 130.14855776794357
    nbr_dec_2016 = 18.79238181242748
    nbr_pmra = -1.9997390765877932
    nbr_pmdec = -4.005244440399835

    def prop(ra0, dec0, pmra, pmdec, epoch):
        dt = epoch - 2016.0
        ra = ra0 + (pmra * dt / 3.6e6) / math.cos(math.radians(dec0))
        dec = dec0 + (pmdec * dt / 3.6e6)
        return ra, dec

    def sep_pa(ra1, dec1, ra2, dec2):
        dra = (ra2 - ra1) * math.cos(math.radians(0.5 * (dec1 + dec2))) * 3600.0
        ddec = (dec2 - dec1) * 3600.0
        sep = math.hypot(dra, ddec)
        pa = math.degrees(math.atan2(dra, ddec)) % 360.0
        return sep, pa, dra, ddec

    ep_dr1 = 2025.85
    t_ra_25, t_dec_25 = prop(tgt_ra_2016, tgt_dec_2016, tgt_pmra, tgt_pmdec, ep_dr1)
    n_ra_25, n_dec_25 = prop(nbr_ra_2016, nbr_dec_2016, nbr_pmra, nbr_pmdec, ep_dr1)
    sep_16, pa_16, _, _ = sep_pa(tgt_ra_2016, tgt_dec_2016, nbr_ra_2016, nbr_dec_2016)
    sep_25, pa_25, dra_25, ddec_25 = sep_pa(t_ra_25, t_dec_25, n_ra_25, n_dec_25)

    meta = {
        "target": {
            "epic": "EPIC 211904757",
            "tic": "TIC 175264879",
            "gaia_source_id": 660995883467817472,
            "twomass": "J08403514+1847490",
            "ra_2016": tgt_ra_2016,
            "dec_2016": tgt_dec_2016,
            "pmra_mas_yr": tgt_pmra,
            "pmdec_mas_yr": tgt_pmdec,
            "ra_2025p85": t_ra_25,
            "dec_2025p85": t_dec_25,
            "parallax_dr3_mas": 12.6494,
            "parallax_dr4_mas": 12.5903,
            "distance_pc": 79.43,
            "ecliptic_lat_deg": 0.45,
            "galactic_lat_deg": 32.2,
            "m1_msun": 0.323,
            "m1_err_msun": 0.008,
            "teff_k": 3480.0,
            "teff_err_k": 75.0,
            "feh_dex": -0.21,
            "feh_err_dex": 0.10,
            "av_mag": 0.03,
            "photometry_static": {
                "G_dr3": 14.632, "BP_dr3": 15.904, "RP_dr3": 13.514, "BP_RP_dr3": 2.390,
                "g_ps1": 16.512, "r_ps1": 15.171, "i_ps1": 13.961, "z_ps1": 13.381, "y_ps1": 13.095,
                "J": 12.038, "e_J": 0.020,
                "H": 11.450, "e_H": 0.020,
                "Ks": 11.249, "e_Ks": 0.016,
                "W1": 11.095, "e_W1": 0.023,
                "W2": 10.946, "e_W2": 0.021,
                "W3": 10.841, "e_W3": 0.184,
            },
        },
        "neighbor_16as_se": {
            "gaia_source_id": 660995879171405952,
            "twomass": "08403565+1847328",
            "catwise": "J084035.66+184732.5",
            "ra_2016": nbr_ra_2016,
            "dec_2016": nbr_dec_2016,
            "pmra_mas_yr": nbr_pmra,
            "pmdec_mas_yr": nbr_pmdec,
            "ra_2025p85": n_ra_25,
            "dec_2025p85": n_dec_25,
            "sep_2016_arcsec": round(sep_16, 3),
            "pa_2016_deg": round(pa_16, 2),
            "sep_2025p85_arcsec": round(sep_25, 3),
            "pa_2025p85_deg": round(pa_25, 2),
            "dra_2025p85_arcsec": round(dra_25, 3),
            "ddec_2025p85_arcsec": round(ddec_25, 3),
            "parallax_dr3_mas": 0.587,
            "teff_gspphot_k": 4509.0,
            "logg_gspphot": 4.70,
            "mh_gspphot": -0.41,
            "photometry_static": {
                "G_dr3": 17.803, "BP_dr3": 18.396, "RP_dr3": 17.100, "BP_RP_dr3": 1.296,
                "g_ps1": 18.532, "r_ps1": 17.753, "i_ps1": 17.449, "z_ps1": 17.319, "y_ps1": 17.234,
                "J": 16.155, "e_J": 0.089,
                "H": 15.370, "e_H": 0.101,
                "Ks_2mass": 15.902, "e_Ks_2mass": 0.310,
                "K_ukirt": 15.578, "e_K_ukirt": 0.04,
                "W1_catwise": 15.529, "e_W1_catwise": 0.021,
                "W2_catwise": 15.978, "e_W2_catwise": 0.071,
            },
        },
        "other_neighbors_within_60as": [
            {"gaia_source_id": 660995673013644416, "sep_2017p5_arcsec": 45.82, "pa_deg": 133.5, "G": 20.90},
            {"gaia_source_id": 660995707372714624, "sep_2017p5_arcsec": 49.40, "pa_deg": 100.3, "G": 19.97},
            {"gaia_source_id": 660995917827555584, "sep_2017p5_arcsec": 52.42, "pa_deg": 55.6, "G": 14.46, "Ks": 13.063},
        ],
    }
    # Check exact PS1 photometry for target (closest match to target RA/Dec)
    ps1_path = "ultra211/data/catalogs/target_ps1_dr2_mean.csv"
    if os.path.exists(ps1_path):
        import pandas as pd
        p_df = pd.read_csv(ps1_path)
        if len(p_df) > 0 and "raMean" in p_df.columns:
            sep = np.hypot((p_df["raMean"] - tgt_ra_2016) * math.cos(math.radians(tgt_dec_2016)), p_df["decMean"] - tgt_dec_2016) * 3600.0
            row0 = p_df.iloc[int(np.argmin(sep))]
            if sep.min() < 2.0:
                for b, col in [("g_ps1", "gMeanPSFMag"), ("r_ps1", "rMeanPSFMag"),
                               ("i_ps1", "iMeanPSFMag"), ("z_ps1", "zMeanPSFMag"), ("y_ps1", "yMeanPSFMag")]:
                    if col in row0 and np.isfinite(row0[col]) and row0[col] > 0:
                        meta["target"]["photometry_static"][b] = round(float(row0[col]), 4)

    with open("spherex211/data/target_and_neighbor_static.json", "w") as f:
        json.dump(meta, f, indent=2)
    print(f"Saved static target+neighbor metadata. Sep(2016)={sep_16:.2f}\", Sep(2025.85)={sep_25:.2f}\" (PA={pa_25:.1f} deg)")


if __name__ == "__main__":
    main()
