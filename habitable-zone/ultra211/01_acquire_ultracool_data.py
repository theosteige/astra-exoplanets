"""Step 1: Acquire compact public static ultracool dwarf catalogs, filter curves,
flux-calibrated empirical spectra, and evolutionary/atmospheric model grids.

Strictly static archival data only (ZERO time-series, epoch photometry, RV, or
target astrometric multiplicity selectors). Writes strictly inside ./ultra211/.
"""
import gzip
import hashlib
import io
import json
import os
import pathlib
import re
import tarfile
import time
import urllib.parse
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"
FILT_DIR = DATA / "filters"
MOD_DIR = DATA / "models"
CAT_DIR = DATA / "catalogs"
SPEC_DIR = DATA / "spectra"
for d in (DATA, FILT_DIR, MOD_DIR, CAT_DIR, SPEC_DIR):
    d.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "ultra211-research/1.0 (static-archival-audit)"})
PROVENANCE_LOG = []


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(url, dest, label, timeout=45, sleep_s=0.35, retries=2, optional=False):
    dest = pathlib.Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        PROVENANCE_LOG.append({
            "label": label,
            "url": url,
            "path": str(dest.relative_to(ROOT)),
            "bytes": int(dest.stat().st_size),
            "sha256": sha256_file(dest),
            "cached": True,
        })
        return dest
    last_err = None
    for attempt in range(retries):
        try:
            t0 = time.time()
            r = SESSION.get(url, timeout=timeout)
            r.raise_for_status()
            dest.write_bytes(r.content)
            dt = time.time() - t0
            PROVENANCE_LOG.append({
                "label": label,
                "url": url,
                "path": str(dest.relative_to(ROOT)),
                "bytes": int(dest.stat().st_size),
                "sha256": sha256_file(dest),
                "utc": datetime.now(timezone.utc).isoformat(),
                "elapsed_s": round(dt, 2),
                "cached": False,
            })
            time.sleep(sleep_s)
            return dest
        except Exception as e:
            last_err = e
            print(f"    Retry {attempt+1}/{retries} for {label}: {type(e).__name__}: {str(e)[:100]}")
            time.sleep(1.5)
    if optional:
        print(f"    WARN: optional download {label} failed: {last_err}")
        PROVENANCE_LOG.append({"label": label, "url": url, "status": "failed_optional", "error": str(last_err)[:200]})
        return None
    raise last_err


def fetch_svo_filters():
    print("[1/6] Fetching official SVO filter transmission curves...")
    filters = {
        "GAIA3_G": "GAIA/GAIA3.G",
        "GAIA3_BP": "GAIA/GAIA3.Gbp",
        "GAIA3_RP": "GAIA/GAIA3.Grp",
        "Kepler_Kp": "Kepler/Kepler.K",
        "TESS_T": "TESS/TESS.Red",
        "SDSS_i": "SLOAN/SDSS.i",
        "PS1_i": "PAN-STARRS/PS1.i",
        "Cousins_Ic": "Generic/Bessell.I",
        "2MASS_J": "2MASS/2MASS.J",
        "2MASS_H": "2MASS/2MASS.H",
        "2MASS_Ks": "2MASS/2MASS.Ks",
        "WISE_W1": "WISE/WISE.W1",
        "WISE_W2": "WISE/WISE.W2",
    }
    for name, fid in filters.items():
        url = f"http://svo2.cab.inta-csic.es/theory/fps/fps.php?ID={urllib.parse.quote(fid)}"
        download_file(url, FILT_DIR / f"{name}.vot", f"svo_{name}", timeout=30, sleep_s=0.25)
    print(f"  Downloaded {len(filters)} SVO filter profiles.")


def fetch_ultracoolsheet_and_vizier():
    print("[2/6] Fetching UltracoolSheet v2 (Zenodo 10573247) and VizieR UCD benchmarks...")
    # UltracoolSheet v2 (Best et al. 2024; Sanghi et al. 2023)
    ucs_base = "https://zenodo.org/records/10573247/files"
    ucs_files = [
        ("UltracoolSheet - Main.csv", "ucs_main.csv"),
        ("UltracoolSheet - FundamentalProperties.csv", "ucs_fundprop.csv"),
        ("UltracoolSheet - Binaries.csv", "ucs_binaries.csv"),
        ("UltracoolSheet - AgeValues.csv", "ucs_ages.csv"),
        ("CMD-field-singles.dat", "ucs_cmd_field_singles.dat"),
        ("CMD-widecompanions-singles.dat", "ucs_cmd_widecomp_singles.dat"),
        ("CMD-binaries-resolvedcomponents.dat", "ucs_cmd_bin_resolved.dat"),
    ]
    for remote, local in ucs_files:
        url = f"{ucs_base}/{urllib.parse.quote(remote)}?download=1"
        download_file(url, CAT_DIR / local, f"zenodo_ucs_{local}", timeout=60, sleep_s=0.4)

    # VizieR CfA benchmarks: Dupuy & Liu (2017) dynamical masses, Dieterich+14 HBL, Filippazzo+15
    viz_base = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    viz_queries = [
        ("dupuy17_t1", "J/ApJS/231/15/table1", "&-out.max=500"),
        ("dupuy17_t9", "J/ApJS/231/15/table9", "&-out.max=500"),
        ("dupuy17_t10", "J/ApJS/231/15/table10", "&-out.max=500"),
        ("dieterich14_t4", "J/AJ/147/94/table4", "&-out.max=500"),
        ("filippazzo15_t1", "J/ApJ/810/158/table1", "&-out.max=500"),
        ("filippazzo15_t9", "J/ApJ/810/158/table9", "&-out.max=500"),
    ]
    for label, src, extra in viz_queries:
        url = f"{viz_base}?-source={urllib.parse.quote(src)}{extra}"
        download_file(url, CAT_DIR / f"{label}.tsv", f"vizier_{label}", timeout=35, sleep_s=0.5, retries=2, optional=True)
    # Volume-complete 30 pc Gaia Catalogue of Nearby Stars (GCNS, Smart+21, ZERO SpT selection bias!)
    gcns_url = (
        f"{viz_base}?-source=J/A%2BA/649/A6/table1c&Plx=%3E%3D33.33&Gmag=%3E%3D10.0"
        "&-out=GaiaEDR3,Plx,e_Plx,Gmag,BPmag,RPmag,RUWE,Jmag,Hmag,Ksmag,imag,W1mag,W2mag&-out.max=5000"
    )
    download_file(gcns_url, CAT_DIR / "gcns_30pc_vlm.tsv", "vizier_gcns_30pc_vlm", timeout=45, sleep_s=0.4, retries=2)
    print("  Done UltracoolSheet v2, GCNS 30pc & VizieR benchmark downloads.")


def fetch_evolutionary_models():
    print("[3/6] Fetching evolutionary model grids (BHAC15, CBPD2022/ATMO, Sonora Bobcat, DUSTY00, COND03, BCAH98)...")
    lyon = "https://perso.ens-lyon.fr/isabelle.baraffe"
    lyon_files = [
        (f"{lyon}/BHAC15dir/BHAC15_iso.GAIA", "BHAC15_iso.GAIA"),
        (f"{lyon}/BHAC15dir/BHAC15_iso.2mass", "BHAC15_iso.2mass"),
        (f"{lyon}/BHAC15dir/BHAC15_iso.panstar", "BHAC15_iso.panstar"),
        (f"{lyon}/BHAC15dir/BHAC15_iso.CFHT", "BHAC15_iso.CFHT"),
        (f"{lyon}/DUSTY00_models", "DUSTY00_models"),
        (f"{lyon}/COND03_models", "COND03_models"),
        (f"{lyon}/BCAH98_iso.3", "BCAH98_iso_mh00"),
        (f"{lyon}/BCAH98_iso.mh05", "BCAH98_iso_mh05"),
    ]
    for url, fn in lyon_files:
        download_file(url, MOD_DIR / fn, f"lyon_{fn}", timeout=45, sleep_s=0.3)

    # CBPD2022 (Chabrier+2023 new EOS + ATMO2020): compact evolutionary + photometry tarballs (already include 2MASS/MKO/etc.)
    for fn in ["ATMO_CEQ_neweos.tar.gz", "ATMO_NEQ_weak_neweos.tar.gz", "ATMO_NEQ_strong_neweos.tar.gz"]:
        url = f"{lyon}/CBPD2022/{fn}"
        if not (MOD_DIR / fn).exists():
            hr = SESSION.head(url, timeout=15)
            sz_mb = int(hr.headers.get("Content-Length", "0")) / 1e6
            print(f"  CBPD2022 {fn}: {sz_mb:.2f} MB")
            if sz_mb < 15.0:
                download_file(url, MOD_DIR / fn, f"lyon_cbpd22_{fn}", timeout=60, sleep_s=1.0)
        else:
            download_file(url, MOD_DIR / fn, f"lyon_cbpd22_{fn}", timeout=60, sleep_s=1.0)

    # Sonora Bobcat (Marley et al. 2021, Zenodo 5063476): evolution_and_photometery.tar.gz (0.95 MB!)
    sonora_url = "https://zenodo.org/records/5063476/files/evolution_and_photometery.tar.gz?download=1"
    download_file(sonora_url, MOD_DIR / "sonora_bobcat_evol_phot.tar.gz", "zenodo_sonora_bobcat_evol", timeout=60, sleep_s=0.5)
    print("  Done evolutionary model downloads.")


def fetch_pyhammer_templates():
    print("[4/6] Fetching Kesseli et al. (2017) PyHammer empirical flux-calibrated M0-L6 templates...")
    raw_base = "https://raw.githubusercontent.com/BU-hammerTeam/PyHammer/master/resources/templates"
    # Selected M2-M9 across metallicities [-0.5, 0.0, +0.5] plus L0-L6!
    tpl_names = [
        "M2_-0.5_Dwarf.fits", "M2_+0.0_Dwarf.fits", "M2_+0.5_Dwarf.fits",
        "M3_-0.5_Dwarf.fits", "M3_+0.0_Dwarf.fits", "M3_+0.5_Dwarf.fits",
        "M4_-0.5_Dwarf.fits", "M4_+0.0_Dwarf.fits",
        "M5_-0.5_Dwarf.fits", "M5_+0.0_Dwarf.fits",
        "M6_-0.5_Dwarf.fits", "M6_+0.0_Dwarf.fits", "M6_+0.5_Dwarf.fits",
        "M7_-0.5_Dwarf.fits", "M7_+0.0_Dwarf.fits", "M7_+0.5_Dwarf.fits",
        "M8_-0.5_Dwarf.fits", "M8_+0.0_Dwarf.fits", "M8_+0.5_Dwarf.fits",
        "M9.fits", "L0.fits", "L1.fits", "L2.fits", "L3.fits", "L6.fits",
    ]
    out_npz = SPEC_DIR / "pyhammer_ml_templates.npz"
    if out_npz.exists():
        print("  Cached pyhammer_ml_templates.npz already exists.")
        PROVENANCE_LOG.append({
            "label": "pyhammer_ml_templates_npz",
            "url": raw_base,
            "path": str(out_npz.relative_to(ROOT)),
            "bytes": int(out_npz.stat().st_size),
            "sha256": sha256_file(out_npz),
            "cached": True,
        })
        return

    w_common = np.arange(3650.0, 10201.0, 2.0)  # 2 A grid covering 3650-10200 A
    flux_mat = []
    err_mat = []
    meta_rows = []
    for fn in tpl_names:
        url = f"{raw_base}/{urllib.parse.quote(fn)}"
        r = SESSION.get(url, timeout=30)
        if r.status_code != 200:
            print(f"  WARN: {fn} -> HTTP {r.status_code}")
            continue
        with fits.open(io.BytesIO(r.content)) as hdul:
            # Inspect structure
            data = hdul[1].data
            cols = [c.lower() for c in data.names]
            if "loglam" in cols:
                lam = 10.0 ** np.asarray(data["LogLam"], dtype=float)
            else:
                lam = np.asarray(data[data.names[0]], dtype=float)
            fl = np.asarray(data["Flux"], dtype=float)
            sd = np.asarray(data["Std"], dtype=float) if "std" in cols else np.full_like(fl, np.nan)
        ok = np.isfinite(lam) & np.isfinite(fl) & (fl > 0)
        f_int = np.interp(w_common, lam[ok], fl[ok], left=np.nan, right=np.nan)
        e_int = np.interp(w_common, lam[ok], np.where(np.isfinite(sd[ok]), sd[ok], 0.0), left=np.nan, right=np.nan)
        flux_mat.append(f_int.astype(np.float32))
        err_mat.append(e_int.astype(np.float32))
        # Parse SpT and [Fe/H]
        m = re.match(r"([ML]\d)_([+-]\d\.\d)_Dwarf\.fits", fn)
        if m:
            spt, feh = m.group(1), float(m.group(2))
        else:
            spt, feh = fn.replace(".fits", ""), 0.0
        meta_rows.append({"filename": fn, "spt": spt, "feh": feh, "lam_min": float(lam[ok].min()), "lam_max": float(lam[ok].max())})
        time.sleep(0.2)

    np.savez_compressed(out_npz, wave_A=w_common.astype(np.float32), flux=np.array(flux_mat), std=np.array(err_mat))
    pd.DataFrame(meta_rows).to_csv(SPEC_DIR / "pyhammer_ml_meta.csv", index=False)
    PROVENANCE_LOG.append({
        "label": "pyhammer_ml_templates_npz",
        "url": raw_base,
        "path": str(out_npz.relative_to(ROOT)),
        "bytes": int(out_npz.stat().st_size),
        "sha256": sha256_file(out_npz),
        "n_templates": len(meta_rows),
        "utc": datetime.now(timezone.utc).isoformat(),
    })
    print(f"  Saved {len(meta_rows)} PyHammer empirical templates -> {out_npz.name} ({out_npz.stat().st_size/1e6:.2f} MB)")


def fetch_svo_btsettl_spectra():
    """Fetch a compact, well-spaced grid of SVO BT-Settl synthetic spectra
    (CIFIST2011 solar + AGSS2009 [M/H]=0.0 and -0.5) spanning Teff = 1300-3600 K, logg=5.0-5.5.
    Resampled to a compact 0.35-5.0 um grid (~4000 pts) and stored compressed (<2 MB!)."""
    print("[5/6] Fetching compact SVO BT-Settl synthetic spectra (CIFIST solar + AGSS [M/H]=0, -0.5)...")
    out_npz = SPEC_DIR / "btsettl_grid.npz"
    out_meta = SPEC_DIR / "btsettl_grid_meta.csv"
    if out_npz.exists() and out_meta.exists():
        print("  Cached btsettl_grid.npz already exists.")
        PROVENANCE_LOG.append({
            "label": "svo_btsettl_grid",
            "url": "http://svo2.cab.inta-csic.es/theory/newov2/ssap.php",
            "path": str(out_npz.relative_to(ROOT)),
            "bytes": int(out_npz.stat().st_size),
            "sha256": sha256_file(out_npz),
            "cached": True,
        })
        return

    import xml.etree.ElementTree as ET

    # Log-spaced wavelength grid from 3300 A to 55000 A (R ~ 1000, 2800 pts -> preserves all passbands & broad molecular bands cleanly)
    # Plus high-res 6000-9200 A (2 A step) inside LAMOST/optical range for exact spectral index & pixel comparison!
    w_blue = np.geomspace(3300.0, 6000.0, 500, endpoint=False)
    w_opt = np.arange(6000.0, 9200.0, 2.0)  # 1600 pts at 2 A
    w_nir = np.geomspace(9200.0, 55000.0, 1400)
    w_grid = np.concatenate([w_blue, w_opt, w_nir])

    def query_ssap(model, tmin, tmax, gmin=5.0, gmax=5.5, mh_min=None, mh_max=None):
        params = f"model={model}&T_min={tmin}&T_max={tmax}&logg_min={gmin}&logg_max={gmax}"
        if mh_min is not None:
            params += f"&meta_min={mh_min}&meta_max={mh_max}"
        url = f"http://svo2.cab.inta-csic.es/theory/newov2/ssap.php?{params}"
        r = SESSION.get(url, timeout=30)
        r.raise_for_status()
        root = ET.fromstring(r.content)
        fields = [f.get("name") for f in root.findall(".//{*}FIELD")]
        rows = []
        for tr in root.findall(".//{*}TR"):
            vals = [td.text for td in tr.findall("{*}TD")]
            if len(vals) == len(fields):
                rows.append(dict(zip(fields, vals)))
        time.sleep(0.3)
        return pd.DataFrame(rows)

    def fetch_spec_ascii(spec_url):
        # Request ASCII format directly from SVO if votable URL
        if "format=" not in spec_url:
            sep = "&" if "?" in spec_url else "?"
            u = spec_url + sep + "format=ascii"
        else:
            u = re.sub(r"format=[^&]+", "format=ascii", spec_url)
        r = SESSION.get(u, timeout=45)
        r.raise_for_status()
        # Parse two-column ASCII (wavelength A, flux erg/cm2/s/A)
        ws, fs = [], []
        for line in r.text.splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 2:
                try:
                    w = float(parts[0])
                    if 3200.0 <= w <= 56000.0:
                        ws.append(w)
                        fs.append(float(parts[1]))
                except ValueError:
                    continue
        return np.array(ws, dtype=float), np.array(fs, dtype=float)

    def bin_to_grid(ws, fs, wg):
        # Bin-average flux in each cell around wg (preserves integrated passband flux without aliasing!)
        edges = np.empty(len(wg) + 1)
        edges[1:-1] = 0.5 * (wg[:-1] + wg[1:])
        edges[0] = wg[0] - 0.5 * (wg[1] - wg[0])
        edges[-1] = wg[-1] + 0.5 * (wg[-1] - wg[-2])
        idx = np.searchsorted(edges, ws) - 1
        ok = (idx >= 0) & (idx < len(wg)) & np.isfinite(fs)
        sums = np.bincount(idx[ok], weights=fs[ok], minlength=len(wg))
        cnts = np.bincount(idx[ok], minlength=len(wg))
        out = np.where(cnts > 0, sums / np.maximum(cnts, 1), np.nan)
        # Fill any sparse bins by linear interpolation
        good = np.isfinite(out)
        if good.sum() > 10 and not np.all(good):
            out = np.interp(wg, wg[good], out[good])
        return out

    # Desired Teff ladder covering 0.055 Msun (1300 K) to M3V primary (3600 K)
    teff_targets_cifist = [1300, 1400, 1500, 1600, 1700, 1800, 1900, 2000, 2100, 2200, 2300, 2400, 2500, 2600, 2700, 2800, 2900, 3000, 3200, 3400, 3500, 3600]
    teff_targets_agss = [1500, 1700, 1900, 2100, 2300, 2500, 2700, 2900, 3200, 3500]

    # 1) BT-Settl CIFIST (solar, standard for BHAC15!)
    df_cif = query_ssap("bt-settl-cifist", 1300, 3600, 5.0, 5.5)
    # 2) BT-Settl AGSS (has [M/H] = 0.0 and -0.5!)
    df_agss = query_ssap("bt-settl-agss", 1500, 3600, 5.0, 5.5, -0.5, 0.0)
    # Inspect column names dynamically
    print("  SVO CIFIST cols:", list(df_cif.columns)[:12], "rows:", len(df_cif))
    print("  SVO AGSS   cols:", list(df_agss.columns)[:12], "rows:", len(df_agss))

    def select_rows(df, targets, model_label, mh_vals=(0.0,), alpha_val=0.0):
        # Identify Teff, logg, meta, alpha, url columns
        tcol = [c for c in df.columns if c.lower() in ("teff", "t_eff", "t")][0]
        gcol = [c for c in df.columns if "logg" in c.lower()][0]
        mcol = [c for c in df.columns if "meta" in c.lower() or "mh" in c.lower() or "feh" in c.lower()]
        mcol = mcol[0] if mcol else None
        acol = [c for c in df.columns if "alpha" in c.lower()]
        acol = acol[0] if acol else None
        ucol = [c for c in df.columns if "url" in c.lower() or "access" in c.lower() or "fid" in c.lower()][0]
        for c in [tcol, gcol] + ([mcol] if mcol else []) + ([acol] if acol else []):
            df[c] = pd.to_numeric(df[c], errors="coerce")
        picked = []
        for mh in mh_vals:
            sub = df.copy()
            if mcol:
                sub = sub[np.isclose(sub[mcol], mh, atol=0.05)]
            if acol and np.isfinite(sub[acol]).any():
                # Prefer alpha=0.0 (or +0.2 if mh=-0.5 and alpha=0 absent)
                s0 = sub[np.isclose(sub[acol], alpha_val, atol=0.05)]
                if len(s0) > 0:
                    sub = s0
            for te in targets:
                # Choose logg closest to 5.0 (or 5.25 for ultracool < 2300 K if available, and also 5.5 at key points)
                g_want = 5.0 if te >= 2500 else 5.25
                s_t = sub[np.isclose(sub[tcol], te, atol=25)]
                if len(s_t) == 0:
                    continue
                i_best = (s_t[gcol] - g_want).abs().idxmin()
                row = s_t.loc[i_best]
                picked.append({
                    "model": model_label,
                    "teff": float(row[tcol]),
                    "logg": float(row[gcol]),
                    "mh": float(row[mcol]) if mcol else 0.0,
                    "alpha": float(row[acol]) if acol and np.isfinite(row[acol]) else 0.0,
                    "url": str(row[ucol]),
                })
                # Also grab logg=5.5 for grav-sensitivity check at key UCD Teffs in CIFIST
                if model_label == "bt-settl-cifist" and te in (1600, 2000, 2400, 2800):
                    s_hi = s_t[np.isclose(s_t[gcol], 5.5, atol=0.05)]
                    if len(s_hi) > 0 and abs(float(row[gcol]) - 5.5) > 0.1:
                        r2 = s_hi.iloc[0]
                        picked.append({
                            "model": model_label,
                            "teff": float(r2[tcol]),
                            "logg": float(r2[gcol]),
                            "mh": float(r2[mcol]) if mcol else 0.0,
                            "alpha": float(r2[acol]) if acol and np.isfinite(r2[acol]) else 0.0,
                            "url": str(r2[ucol]),
                        })
        return picked

    picked = []
    if len(df_cif) > 0:
        picked.extend(select_rows(df_cif, teff_targets_cifist, "bt-settl-cifist", mh_vals=(0.0,)))
    if len(df_agss) > 0:
        picked.extend(select_rows(df_agss, teff_targets_agss, "bt-settl-agss", mh_vals=(0.0, -0.5)))

    print(f"  Downloading {len(picked)} selected BT-Settl spectra from SVO...")
    specs = []
    meta_ok = []
    for k, rec in enumerate(picked):
        try:
            ws, fs = fetch_spec_ascii(rec["url"])
            if len(ws) < 200:
                print(f"    SKIP {rec['model']} T={rec['teff']} (len={len(ws)})")
                continue
            fb = bin_to_grid(ws, fs, w_grid)
            specs.append(fb.astype(np.float32))
            meta_ok.append(rec)
            if (k + 1) % 10 == 0:
                print(f"    ... {k+1}/{len(picked)} done")
        except Exception as e:
            print(f"    ERR {rec['model']} T={rec['teff']} mh={rec['mh']}: {e}")
        time.sleep(0.25)

    np.savez_compressed(out_npz, wave_A=w_grid.astype(np.float32), flux=np.array(specs))
    pd.DataFrame(meta_ok).to_csv(out_meta, index=False)
    PROVENANCE_LOG.append({
        "label": "svo_btsettl_grid",
        "url": "http://svo2.cab.inta-csic.es/theory/newov2/ssap.php",
        "path": str(out_npz.relative_to(ROOT)),
        "bytes": int(out_npz.stat().st_size),
        "sha256": sha256_file(out_npz),
        "n_spectra": len(meta_ok),
        "utc": datetime.now(timezone.utc).isoformat(),
    })
    print(f"  Saved {len(meta_ok)} BT-Settl spectra -> {out_npz.name} ({out_npz.stat().st_size/1e6:.2f} MB)")


def fetch_target_static_xp_and_ps1():
    """Fetch static Pan-STARRS DR2 mean photometry & Gaia DR3 GSPC synthetic photometry for EPIC 211904757
    (strictly static mean products, ZERO epoch/time-series/astrometric multiplicity)."""
    print("[6/6] Fetching static PS1 DR2 and Gaia DR3 GSPC photometry for EPIC 211904757...")
    gspc_q = urllib.parse.quote("SELECT * FROM gaiadr3.synthetic_photometry_gspc WHERE source_id = 660995883467817472")
    gspc_url = f"https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY={gspc_q}"
    download_file(gspc_url, CAT_DIR / "target_gaia_gspc.csv", "gaia_dr3_target_gspc", timeout=30, sleep_s=0.4, retries=2, optional=True)

    ps1_url = (
        "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
        "?ra=130.14671082&dec=18.79649230&radius=0.002"
        "&columns=%5BobjID,raMean,decMean,gMeanPSFMag,gMeanPSFMagErr,rMeanPSFMag,rMeanPSFMagErr,"
        "iMeanPSFMag,iMeanPSFMagErr,zMeanPSFMag,zMeanPSFMagErr,yMeanPSFMag,yMeanPSFMagErr,nDetections%5D"
    )
    download_file(ps1_url, CAT_DIR / "target_ps1_dr2_mean.csv", "mast_target_ps1_dr2", timeout=30, sleep_s=0.4, retries=2, optional=True)
    print("  Done static target PS1 DR2 + Gaia GSPC fetch.")


def main():
    fetch_svo_filters()
    fetch_ultracoolsheet_and_vizier()
    fetch_evolutionary_models()
    fetch_pyhammer_templates()
    fetch_svo_btsettl_spectra()
    fetch_target_static_xp_and_ps1()

    # Record disk usage & provenance
    total_bytes = sum(p.stat().st_size for p in ROOT.rglob("*") if p.is_file())
    st = os.statvfs(ROOT)
    free_gib = (st.f_bavail * st.f_frsize) / (1024 ** 3)
    prov = {
        "utc_generated": datetime.now(timezone.utc).isoformat(),
        "ultra211_total_mib": round(total_bytes / (1024 ** 2), 2),
        "disk_free_gib": round(free_gib, 2),
        "downloads": PROVENANCE_LOG,
    }
    (DATA / "acquire_provenance.json").write_text(json.dumps(prov, indent=2) + "\n")
    print(f"\nALL STEP 1 ACQUISITIONS COMPLETE! ultra211 size = {prov['ultra211_total_mib']:.2f} MiB, disk free = {free_gib:.2f} GiB")


if __name__ == "__main__":
    main()
