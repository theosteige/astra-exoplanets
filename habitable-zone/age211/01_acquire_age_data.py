#!/usr/bin/env python3
"""
01_acquire_age_data.py
Acquire strictly public, static, untimed catalog metadata and independent
age-tagged calibration samples for EPIC 211904757 / Gaia DR4 660995883467817472.

Policy compliance:
- Relative paths only; all writes strictly inside ./age211/
- Allowed public endpoints only: CfA VizieR (vizier.cfa.harvard.edu) and
  Harvard SIMBAD (simbad.cfa.harvard.edu). Zero ESA TAP, MAST, NEA, ExoFOP,
  IRSA, DataLink, arxiv.org, or OpenAlex requests.
- Rate limited <= 0.8 req/s (>= 1.3 s between requests), single worker.
- Read-only local workspace inputs restricted strictly to static catalog
  summaries (no time series, light curves, RV lists, spectra, or pixel data).
"""
import gzip
import hashlib
import io
import json
import os
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

# Enforce execution relative to project root or ./age211
BASE_DIR = Path("age211") if Path("age211").is_dir() else Path(".")
ROOT_DIR = Path(".") if Path("age211").is_dir() else Path("..")
DATA_DIR = BASE_DIR / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

VIZ_TSV = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"

TARGET_GAIA_ID = "660995883467817472"
TARGET_RA = 130.14671082072243
TARGET_DEC = 18.796492301973693

TRANSFER_BYTES = 0
QUERY_LOG = []
LAST_REQ_TIME = 0.0
MIN_INTERVAL_S = 1.35


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def polite_get(url: str, params: dict, label: str, timeout: int = 90) -> str:
    global TRANSFER_BYTES, LAST_REQ_TIME
    dt = time.time() - LAST_REQ_TIME
    if dt < MIN_INTERVAL_S:
        time.sleep(MIN_INTERVAL_S - dt)
    t0 = time.time()
    r = requests.get(url, params=params, timeout=timeout)
    LAST_REQ_TIME = time.time()
    r.raise_for_status()
    nbytes = len(r.content)
    TRANSFER_BYTES += nbytes
    QUERY_LOG.append({
        "label": label,
        "endpoint": url,
        "params": params,
        "utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - t0, 2),
        "bytes": nbytes,
    })
    return r.text


def polite_post(url: str, data: dict, label: str, timeout: int = 60) -> dict:
    global TRANSFER_BYTES, LAST_REQ_TIME
    dt = time.time() - LAST_REQ_TIME
    if dt < MIN_INTERVAL_S:
        time.sleep(MIN_INTERVAL_S - dt)
    t0 = time.time()
    r = requests.post(url, data=data, timeout=timeout)
    LAST_REQ_TIME = time.time()
    r.raise_for_status()
    nbytes = len(r.content)
    TRANSFER_BYTES += nbytes
    QUERY_LOG.append({
        "label": label,
        "endpoint": url,
        "query": data.get("QUERY", "")[:300],
        "utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - t0, 2),
        "bytes": nbytes,
    })
    return r.json()


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse first VizieR TSV table cleanly (skipping comments, units, dashes)."""
    lines = text.splitlines()
    data_lines = []
    header = None
    skip_next = 0
    for line in lines:
        if not line.strip() or line.startswith("#"):
            if header is not None and data_lines:
                # End of first table
                break
            continue
        if header is None:
            header = [c.strip() for c in line.split("\t")]
            skip_next = 2  # unit line + separator dashes line
            continue
        if skip_next > 0:
            skip_next -= 1
            continue
        data_lines.append(line)
    if header is None or not data_lines:
        return pd.DataFrame()
    buf = io.StringIO("\n".join(["\t".join(header)] + data_lines))
    df = pd.read_csv(buf, sep="\t", dtype=str, low_memory=False)
    for col in df.columns:
        df[col] = df[col].astype(str).str.strip()
        df.loc[df[col].isin(["", "nan", "None"]), col] = pd.NA
    return df


def fetch_vizier_table(source: str, out_path: Path, params_extra: dict = None,
                       max_rows: int = 25000, force: bool = False) -> pd.DataFrame:
    if out_path.exists() and not force:
        df = pd.read_csv(out_path, low_memory=False)
        QUERY_LOG.append({
            "label": out_path.name,
            "source": source,
            "cached": True,
            "rows": len(df),
            "sha256": sha256_file(out_path),
        })
        return df
    params = {
        "-source": source,
        "-out.all": "1",
        "-out.max": str(max_rows),
    }
    if params_extra:
        params.update(params_extra)
    txt = polite_get(VIZ_TSV, params, label=f"vizier:{source}")
    df = parse_vizier_tsv(txt)
    df.to_csv(out_path, index=False, compression="gzip" if out_path.suffix == ".gz" else None)
    print(f"  saved {out_path.name}: {len(df)} rows, {len(df.columns)} cols ({out_path.stat().st_size/1024:.1f} KB)")
    return df


def extract_local_static_target() -> dict:
    """Read strictly static target summaries from local read-only files."""
    out = {"readonly_sha256": {}}

    def track(rel_path: str) -> Path:
        p = ROOT_DIR / rel_path
        out["readonly_sha256"][rel_path] = sha256_file(p)
        return p

    # 1. Gaia DR4 static catalog row
    p_dr4 = track("refs/gaia_fields/211904757/sources.csv")
    g4 = pd.read_csv(p_dr4)
    r4 = g4[g4["source_id"].astype(str) == TARGET_GAIA_ID].iloc[0].to_dict()
    out["gaia_dr4_static"] = {k: (None if pd.isna(v) else v) for k, v in r4.items()}

    # 2. Gaia DR3 static catalog row
    p_dr3 = track("refs/fields/211904757/gaia.csv")
    g3 = pd.read_csv(p_dr3)
    r3 = g3[g3["Source"].astype(str) == TARGET_GAIA_ID].iloc[0].to_dict()
    out["gaia_dr3_local_static"] = {k: (None if pd.isna(v) else v) for k, v in r3.items()}

    # 3. Gaia DR4 astrophysical parameters (GSP-Phot / FLAME / ESP-ELS static summary)
    p_ap = track("external_pixels/211904757/extra/esa/ap_xp.csv")
    ap = pd.read_csv(p_ap).iloc[0].to_dict()
    out["gaia_dr4_ap_static"] = {k: (None if pd.isna(v) else v) for k, v in ap.items()}

    # 4. Static stellar inputs summary
    p_st = track("astra-exoplanets/habitable-zone/reports/epic211904757/physical/stellar_inputs.json")
    with open(p_st) as f:
        out["stellar_inputs_static"] = json.load(f)

    # 5. Track read-only calibration catalogs from sed211 (static Gaia+LAMOST+2MASS+WISE)
    for rel in [
        "sed211/data/gaia_lamost_2mass_wise.csv.gz",
        "sed211/data/gaia_dr3_nearby_raw.csv.gz",
        "sed211/data/birky20_table6.csv",
        "sed211/results/step2_calibration.json",
        "sed211/REPORT.md",
        "ultra211/REPORT.md",
    ]:
        p = ROOT_DIR / rel
        if p.exists():
            out["readonly_sha256"][rel] = sha256_file(p)
    return out


def main():
    print("[01] Acquiring static target metadata and independent age-calibration samples...")

    # Step A: Target static metadata
    target_json = DATA_DIR / "target_static_catalogs.json"
    local_info = extract_local_static_target()

    if target_json.exists():
        with open(target_json) as f:
            target_data = json.load(f)
        target_data["local_static"] = local_info
        print("  loaded cached target_static_catalogs.json")
    else:
        target_data = {"local_static": local_info}

        # A1. VizieR Gaia DR3 full astrometric covariance + RV quality fields
        txt = polite_get(VIZ_TSV, {
            "-source": "I/355/gaiadr3",
            "-c": f"{TARGET_RA:.6f} {TARGET_DEC:+.6f}",
            "-c.rs": "5",
            "-out.all": "1",
            "-out.max": "5",
        }, label="target:I/355/gaiadr3")
        df_g3 = parse_vizier_tsv(txt)
        df_g3 = df_g3[df_g3["Source"].astype(str) == TARGET_GAIA_ID]
        target_data["vizier_gaia_dr3"] = df_g3.iloc[0].to_dict() if len(df_g3) else {}

        # A2. VizieR LAMOST DR7 LRS published static catalog entries
        txt = polite_get(VIZ_TSV, {
            "-source": "V/156/dr7lrs",
            "-c": f"{TARGET_RA:.6f} {TARGET_DEC:+.6f}",
            "-c.rs": "10",
            "-out.all": "1",
            "-out.max": "10",
        }, label="target:V/156/dr7lrs")
        df_lam7 = parse_vizier_tsv(txt)
        target_data["vizier_lamost_dr7"] = df_lam7.to_dict(orient="records") if len(df_lam7) else []

        # A3. SIMBAD Harvard static entry
        sim = polite_post(SIMBAD_TAP, {
            "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json",
            "QUERY": (
                "SELECT main_id, ra, dec, otype, sp_type, rvz_radvel, rvz_err, "
                "rvz_type, rvz_bibcode, pmra, pmdec, plx_value, plx_err "
                f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), "
                f"CIRCLE('ICRS', {TARGET_RA:.6f}, {TARGET_DEC:.6f}, 0.005)) = 1"
            ),
        }, label="target:simbad_harvard")
        cols = [m["name"] for m in sim["metadata"]]
        target_data["simbad_static"] = [dict(zip(cols, row)) for row in sim["data"]]

        # A4. eROSITA eRASS1 local footprint & sensitivity check (within 60 arcmin)
        txt = polite_get(VIZ_TSV, {
            "-source": "J/A+A/682/A34/erass1-m",
            "-c": f"{TARGET_RA:.6f} {TARGET_DEC:+.6f}",
            "-c.rm": "60",
            "-out": "_r,IAUName,RA_ICRS,DE_ICRS,MLFlux1,e_MLFlux1,MLExp1,DetLike0,Ext",
            "-out.max": "200",
        }, label="target:erass1_footprint_60arcmin")
        df_er = parse_vizier_tsv(txt)
        target_data["erass1_60arcmin_count"] = int(len(df_er))
        if len(df_er):
            df_er.to_csv(DATA_DIR / "erass1_local_60arcmin.csv.gz", index=False, compression="gzip")
            flx = pd.to_numeric(df_er["MLFlux1"], errors="coerce").dropna()
            exp = pd.to_numeric(df_er["MLExp1"], errors="coerce").dropna()
            rsep = pd.to_numeric(df_er["_r"], errors="coerce").dropna()
            target_data["erass1_summary"] = {
                "n_sources_60arcmin": int(len(df_er)),
                "nearest_arcsec": float(rsep.min() * 60.0) if len(rsep) else None,
                "flux_p05_cgs": float(flx.quantile(0.05)) if len(flx) else None,
                "flux_p10_cgs": float(flx.quantile(0.10)) if len(flx) else None,
                "flux_median_cgs": float(flx.median()) if len(flx) else None,
                "exp_median_s": float(exp.median()) if len(exp) else None,
            }

        # A5. ROSAT 2RXS local footprint check (within 90 arcmin)
        txt = polite_get(VIZ_TSV, {
            "-source": "J/A+A/588/A103/cat2rxs",
            "-c": f"{TARGET_RA:.6f} {TARGET_DEC:+.6f}",
            "-c.rm": "90",
            "-out": "_r,2RXS,Cts,e_Cts,RAJ2000,DEJ2000",
            "-out.max": "100",
        }, label="target:2rxs_footprint_90arcmin")
        df_rx = parse_vizier_tsv(txt)
        rsep = pd.to_numeric(df_rx["_r"], errors="coerce").dropna() if len(df_rx) else pd.Series(dtype=float)
        target_data["rosat_2rxs_summary"] = {
            "n_sources_90arcmin": int(len(df_rx)),
            "nearest_arcsec": float(rsep.min() * 60.0) if len(rsep) else None,
        }

        # A6. GALEX AIS/MIS/GR5 footprint verification (confirm absence of UV coverage)
        galex_counts = {}
        for gcat in ["II/335/galex_ais", "II/335/galex_mis", "II/312/ais"]:
            txt = polite_get(VIZ_TSV, {
                "-source": gcat,
                "-c": f"{TARGET_RA:.6f} {TARGET_DEC:+.6f}",
                "-c.rm": "60",
                "-out.max": "5",
            }, label=f"target:{gcat}_60arcmin")
            df_gx = parse_vizier_tsv(txt)
            galex_counts[gcat] = int(len(df_gx))
        target_data["galex_footprint_60arcmin"] = galex_counts

        with open(target_json, "w") as f:
            json.dump(target_data, f, indent=2)
        print(f"  saved {target_json.name}")

    # Step B: Independent age-tagged literature populations
    catalogs = [
        # 1. Bensby+14: 714 F/G solar-neighborhood dwarfs with high-res [Fe/H], [alpha/Fe], Age, UVW, Zmax
        ("J/A+A/562/A71/tablec3", DATA_DIR / "bensby14_tablec3.csv.gz", 2000, None),
        # 2. Casagrande+11 GCS: ~16,682 F/G dwarfs with BASTI/Padova ages, [Fe/H], [alpha/Fe], RV, UVW
        ("J/A+A/530/A138/catalog", DATA_DIR / "casagrande11_gcs.csv.gz", 20000, None),
        # 3. Holmberg+09 GCS III: UVW, Rmin, Rmax, e, Zmax, age, [Fe/H]
        ("V/130/gcs3", DATA_DIR / "holmberg09_gcs3.csv.gz", 20000, None),
        # 4. Heintz+22: Wide WD+MS/WD binaries with WD cooling + total ages
        ("J/ApJ/934/148/tablea1", DATA_DIR / "heintz22_wd_binaries.csv.gz", 5000, None),
        # 5. Raddi+22: Wide WD+MS binaries with Gaia kinematics, [Fe/H], [alpha/Fe], RV & WD ages
        ("J/A+A/658/A22/table2", DATA_DIR / "raddi22_table2.csv.gz", 5000, None),
        ("J/A+A/658/A22/table4", DATA_DIR / "raddi22_table4.csv.gz", 5000, None),
        ("J/A+A/658/A22/table5", DATA_DIR / "raddi22_table5.csv.gz", 5000, None),
        ("J/A+A/658/A22/table6", DATA_DIR / "raddi22_table6.csv.gz", 5000, None),
        # 6. Fouesneau+19: Wide WD+MS binaries with ages & [Fe/H]
        ("J/ApJ/870/9/table1", DATA_DIR / "fouesneau19_wdms.csv.gz", 5000, None),
        # 7. Medina+22: Volume-complete mid-M dwarfs (0.1-0.3 Msun) with EWHa, flares, UVW
        ("J/ApJ/935/104/table1", DATA_DIR / "medina22_mdwarfs.csv.gz", 2000, None),
        # 8. Kiman+21: M-dwarf Halpha activity catalog
        ("J/AJ/161/277/table3", DATA_DIR / "kiman21_halpha.csv.gz", 5000, None),
        # 9. Gagne+18 BANYAN Sigma young moving-group members (non-coeval control)
        ("J/ApJ/856/23/members", DATA_DIR / "gagne18_banyan_members.csv.gz", 5000, None),
        # 10. Cantat-Gaudin+20 Open Clusters (non-coeval control, incl. Praesepe/Hyades/Pleiades)
        ("J/A+A/640/A1/table1", DATA_DIR / "cantatgaudin20_clusters.csv.gz", 3000, None),
        # 11. Newton+17 M-dwarf Halpha / activity benchmark
        ("J/ApJ/834/85/table1", DATA_DIR / "newton17_mdwarfs.csv.gz", 2000, None),
    ]

    for src, path, max_r, extra in catalogs:
        try:
            fetch_vizier_table(src, path, params_extra=extra, max_rows=max_r)
        except Exception as e:
            print(f"  WARNING failed {src}: {e}")
            QUERY_LOG.append({"label": path.name, "source": src, "error": str(e)})

    prov = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "total_transfer_bytes": TRANSFER_BYTES,
        "total_transfer_mib": round(TRANSFER_BYTES / (1024 * 1024), 3),
        "queries": QUERY_LOG,
    }
    with open(DATA_DIR / "acquire_provenance.json", "w") as f:
        json.dump(prov, f, indent=2)
    print(f"[01] Done. Total network transfer: {prov['total_transfer_mib']:.3f} MiB")


if __name__ == "__main__":
    main()
