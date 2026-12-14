"""Step 1: Acquire empirical nearby M-dwarf calibration data (Gaia DR3 + LAMOST DR12 + 2MASS + AllWISE + Mann+15/19).

Strictly static archival catalog data only. No epoch/time-series/RV data for EPIC 211904757.
All outputs written exclusively inside ./sed211/data/.
"""
import hashlib
import io
import json
import pathlib
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import requests

OUT_DIR = pathlib.Path("sed211/data")
OUT_DIR.mkdir(parents=True, exist_ok=True)

GAIA_TAP_ASYNC = "https://gea.esac.esa.int/tap-server/tap/async"
LAMOST_TAP = "https://www.lamost.org/dr12/v2.0/voservice/tap/sync"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
IRSA_TAP_ASYNC = "https://irsa.ipac.caltech.edu/TAP/async"
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/votable"

PROVENANCE = []


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def parse_votable(xml_bytes: bytes):
    root = ET.fromstring(xml_bytes)
    tables = {}
    for idx, tab in enumerate(root.findall(".//{*}TABLE")):
        name = tab.get("name") or f"table_{idx}"
        fields = [f.get("name") for f in tab.findall("{*}FIELD")]
        rows = []
        for tr in tab.findall(".//{*}TR"):
            vals = [td.text for td in tr.findall("{*}TD")]
            if len(vals) == len(fields):
                rows.append(vals)
        tables[name] = pd.DataFrame(rows, columns=fields)
    return tables


def query_gaia_async_csv(adql: str, label: str, timeout: int = 240) -> pd.DataFrame:
    t0 = time.time()
    r = requests.post(
        GAIA_TAP_ASYNC,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": adql},
        allow_redirects=False,
        timeout=60,
    )
    if r.status_code not in (200, 303):
        r.raise_for_status()
    job_url = r.headers["Location"]
    print(f"[Gaia] {label}: submitted {job_url}", flush=True)
    phase = "QUEUED"
    while time.time() - t0 < timeout:
        time.sleep(3.5)
        phase = requests.get(f"{job_url}/phase", timeout=30).text.strip()
        if phase == "COMPLETED":
            break
        if phase in ("ERROR", "ABORTED"):
            err = requests.get(f"{job_url}/error", timeout=30).text
            raise RuntimeError(f"Gaia async {phase}: {err[:600]}")
    if phase != "COMPLETED":
        raise TimeoutError(f"Gaia async timeout in {phase}")
    res = requests.get(f"{job_url}/results/result", timeout=120)
    res.raise_for_status()
    df = pd.read_csv(io.BytesIO(res.content), low_memory=False)
    PROVENANCE.append({
        "label": label,
        "endpoint": GAIA_TAP_ASYNC,
        "job_url": job_url,
        "utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - t0, 2),
        "rows": int(len(df)),
        "bytes": int(len(res.content)),
        "sha256_raw": sha256_bytes(res.content),
        "query": " ".join(adql.split()),
    })
    print(f"[Gaia] {label}: {len(df)} rows ({len(res.content)/1e6:.2f} MB) in {time.time()-t0:.1f}s", flush=True)
    return df


def query_lamost_vot(adql: str, label: str, timeout: int = 120) -> pd.DataFrame:
    t0 = time.time()
    r = requests.post(
        LAMOST_TAP,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": adql},
        timeout=timeout,
    )
    r.raise_for_status()
    tabs = parse_votable(r.content)
    df = next(iter(tabs.values())) if tabs else pd.DataFrame()
    PROVENANCE.append({
        "label": label,
        "endpoint": LAMOST_TAP,
        "utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - t0, 2),
        "rows": int(len(df)),
        "bytes": int(len(r.content)),
        "sha256_raw": sha256_bytes(r.content),
        "query": " ".join(adql.split()),
    })
    print(f"[LAMOST] {label}: {len(df)} rows ({len(r.content)/1e6:.2f} MB) in {time.time()-t0:.1f}s", flush=True)
    return df


def make_pos_votable(df: pd.DataFrame, id_col: str, ra_col: str, dec_col: str) -> bytes:
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">',
        '<RESOURCE><TABLE name="src">',
        '<FIELD name="source_id" datatype="long"/>',
        '<FIELD name="ra" datatype="double"/>',
        '<FIELD name="dec" datatype="double"/>',
        '<DATA><TABLEDATA>',
    ]
    for sid, ra, dec in zip(df[id_col].values, df[ra_col].values, df[dec_col].values):
        lines.append(f"<TR><TD>{int(sid)}</TD><TD>{ra:.7f}</TD><TD>{dec:.7f}</TD></TR>")
    lines.append("</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>")
    return "\n".join(lines).encode("utf-8")


def irsa_upload_xmatch(df_pos: pd.DataFrame, ra_col: str, dec_col: str, table: str, cols: str, radius_deg: float, label: str, chunk_size: int = 2500) -> pd.DataFrame:
    """Chunked polite IRSA TAP UPLOAD spatial crossmatch."""
    parts = []
    t_all = time.time()
    n = len(df_pos)
    for start in range(0, n, chunk_size):
        sub = df_pos.iloc[start : start + chunk_size].copy()
        vot = make_pos_votable(sub, "source_id", ra_col, dec_col)
        col_sql = ", ".join(f"t.{c.strip()}" for c in cols.split(","))
        q = (
            f"SELECT u.source_id, t.ra AS cat_ra, t.dec AS cat_dec, {col_sql} "
            f"FROM {table} AS t, TAP_UPLOAD.src AS u "
            f"WHERE 1=CONTAINS(POINT('ICRS', t.ra, t.dec), CIRCLE('ICRS', u.ra, u.dec, {radius_deg:.6f}))"
        )
        t0 = time.time()
        r = requests.post(
            IRSA_TAP,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "src,param:src", "QUERY": q},
            files={"src": ("src.vot", vot, "application/x-votable+xml")},
            timeout=120,
        )
        r.raise_for_status()
        if r.text.lstrip().startswith("<"):
            raise RuntimeError(f"IRSA error on {table}: {r.text[:600]}")
        df_c = pd.read_csv(io.BytesIO(r.content), low_memory=False)
        # Compute angular separation in arcsec locally
        df_c = df_c.merge(sub[["source_id", ra_col, dec_col]], on="source_id", how="left")
        cosd = np.cos(np.deg2rad(df_c[dec_col].values))
        dra = (df_c["cat_ra"].values - df_c[ra_col].values) * cosd * 3600.0
        ddec = (df_c["cat_dec"].values - df_c[dec_col].values) * 3600.0
        df_c["sep_arcsec"] = np.hypot(dra, ddec)
        df_c = df_c.drop(columns=[ra_col, dec_col, "cat_ra", "cat_dec"])
        parts.append(df_c)
        print(f"  [IRSA {table}] chunk {start}-{start+len(sub)}/{n}: {len(df_c)} matches in {time.time()-t0:.1f}s", flush=True)
        time.sleep(1.0)
    df_out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if len(df_out):
        df_out = df_out.sort_values("sep_arcsec").drop_duplicates("source_id", keep="first")
    PROVENANCE.append({
        "label": label,
        "endpoint": IRSA_TAP,
        "table": table,
        "radius_arcsec": round(radius_deg * 3600.0, 2),
        "utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - t_all, 2),
        "input_rows": int(n),
        "matched_rows": int(len(df_out)),
    })
    return df_out


def main():
    # Record already-cached VizieR static files
    for fn in ["target_static_vizier.json", "mann15_stars.csv", "mann19_table1.csv", "mann19_table2.csv", "mann19_table5.csv"]:
        p = OUT_DIR / fn
        if p.exists():
            PROVENANCE.append({"label": fn, "cached": True, "sha256_file": sha256_bytes(p.read_bytes())})

    # 1. Gaia DR3 single-table nearby M-dwarf query (two clean parallax slices to stay well below 50k cap)
    gaia_cache = OUT_DIR / "gaia_dr3_nearby_raw.csv.gz"
    if not gaia_cache.exists():
        gaia_cols = (
            "source_id, ra, dec, l, b, parallax, parallax_error, pmra, pmdec, "
            "phot_g_mean_mag, phot_g_mean_flux_over_error, "
            "phot_bp_mean_mag, phot_bp_mean_flux_over_error, "
            "phot_rp_mean_mag, phot_rp_mean_flux_over_error, "
            "bp_rp, phot_bp_rp_excess_factor, "
            "ruwe, ipd_frac_multi_peak, astrometric_excess_noise, "
            "non_single_star, radial_velocity, radial_velocity_error, rv_renormalised_gof"
        )
        g_slices = [
            (
                "gaia_dr3_plx_ge14",
                f"SELECT {gaia_cols} FROM gaiadr3.gaia_source "
                "WHERE parallax >= 14.0 AND parallax_over_error >= 40.0 "
                "AND dec > -10.0 AND ABS(b) >= 20.0 AND bp_rp BETWEEN 1.5 AND 4.4 AND phot_g_mean_mag < 17.5",
            ),
            (
                "gaia_dr3_plx_10_14",
                f"SELECT {gaia_cols} FROM gaiadr3.gaia_source "
                "WHERE parallax >= 10.0 AND parallax < 14.0 AND parallax_over_error >= 40.0 "
                "AND dec > -10.0 AND ABS(b) >= 20.0 AND bp_rp BETWEEN 1.5 AND 4.4 AND phot_g_mean_mag < 16.0",
            ),
        ]
        g_dfs = []
        for label, adql in g_slices:
            g_dfs.append(query_gaia_async_csv(adql, label=label))
            time.sleep(2.0)
        df_gaia = pd.concat(g_dfs, ignore_index=True).drop_duplicates("source_id")
        df_gaia.to_csv(gaia_cache, index=False, compression="gzip")
        print(f"[Gaia] Total unique nearby stars saved: {len(df_gaia)}", flush=True)
    else:
        df_gaia = pd.read_csv(gaia_cache, low_memory=False)
        print(f"[Gaia] Loaded cached {len(df_gaia)} stars", flush=True)

    # 2. LAMOST DR12 mstellar slices
    lam_cache = OUT_DIR / "lamost_mstellar_raw.csv.gz"
    if not lam_cache.exists():
        lam_cols = (
            "obsid, gaia_source_id, uid, ra, dec, subclass, snrg, snrr, snri, snrz, "
            "gaia_g_mean_mag, teff, teff_err, logg, logg_err, m_h, m_h_err, "
            "tio1, tio2, tio3, tio4, tio5, tio5_err, "
            "cah1, cah2, cah3, cah2_err, cah3_err, caoh, zeta, zeta_err, na, ewha, ewha_err"
        )
        lam_slices = [
            (
                "lamost_dm01",
                f'SELECT {lam_cols} FROM "public".mstellar '
                "WHERE subclass IN ('dM0','dM1') AND snri >= 80 AND gaia_source_id IS NOT NULL AND gaia_g_mean_mag < 14.8",
            ),
            (
                "lamost_dm2",
                f'SELECT {lam_cols} FROM "public".mstellar '
                "WHERE subclass = 'dM2' AND snri >= 60 AND gaia_source_id IS NOT NULL AND gaia_g_mean_mag < 15.5",
            ),
            (
                "lamost_dm3",
                f'SELECT {lam_cols} FROM "public".mstellar '
                "WHERE subclass = 'dM3' AND snri >= 60 AND gaia_source_id IS NOT NULL AND gaia_g_mean_mag < 15.8",
            ),
            (
                "lamost_dm4",
                f'SELECT {lam_cols} FROM "public".mstellar '
                "WHERE subclass = 'dM4' AND snri >= 40 AND gaia_source_id IS NOT NULL AND gaia_g_mean_mag < 16.5",
            ),
            (
                "lamost_dm567",
                f'SELECT {lam_cols} FROM "public".mstellar '
                "WHERE subclass IN ('dM5','dM6','dM7') AND snri >= 25 AND gaia_source_id IS NOT NULL AND gaia_g_mean_mag < 17.5",
            ),
            (
                "lamost_sdm",
                f'SELECT {lam_cols} FROM "public".mstellar '
                "WHERE subclass LIKE 'sdM%' AND snri >= 25 AND gaia_source_id IS NOT NULL AND gaia_g_mean_mag < 17.0",
            ),
        ]
        lam_dfs = []
        for label, adql in lam_slices:
            lam_dfs.append(query_lamost_vot(adql, label=label))
            time.sleep(1.5)
        df_lam = pd.concat(lam_dfs, ignore_index=True)
        for c in df_lam.columns:
            if c not in ("obsid", "gaia_source_id", "uid", "subclass"):
                df_lam[c] = pd.to_numeric(df_lam[c], errors="coerce")
        df_lam["gaia_source_id"] = df_lam["gaia_source_id"].astype(str).str.strip()
        df_lam["obsid"] = df_lam["obsid"].astype(str).str.strip()
        df_lam["n_lamost_visits"] = df_lam.groupby("gaia_source_id")["obsid"].transform("count")
        df_lam = df_lam.sort_values("snri", ascending=False).drop_duplicates("gaia_source_id", keep="first")
        df_lam.to_csv(lam_cache, index=False, compression="gzip")
        print(f"[LAMOST] Total unique stars saved: {len(df_lam)}", flush=True)
    else:
        df_lam = pd.read_csv(lam_cache, low_memory=False)
        df_lam["gaia_source_id"] = df_lam["gaia_source_id"].astype(str).str.strip()
        print(f"[LAMOST] Loaded cached {len(df_lam)} unique stars", flush=True)

    # 3. Inner join Gaia nearby x LAMOST unique on source_id
    df_gaia["source_id_str"] = df_gaia["source_id"].astype(str).str.strip()
    df_gl = df_gaia.merge(df_lam, left_on="source_id_str", right_on="gaia_source_id", how="inner", suffixes=("_gaia", "_lamost"))
    print(f"\n[Join] Gaia nearby ({len(df_gaia)}) x LAMOST ({len(df_lam)}) -> {len(df_gl)} stars!", flush=True)
    print("Subclass breakdown:\n", df_gl["subclass"].value_counts().to_string(), flush=True)

    # 4. Propagate Gaia J2016.0 coordinates to J2000.0 (2MASS) and J2010.5 (AllWISE) and crossmatch on IRSA
    cosd = np.cos(np.deg2rad(df_gl["dec_gaia"].values))
    dt_2mass = -16.0  # 2000.0 - 2016.0
    dt_wise = -5.5    # 2010.5 - 2016.0
    df_gl["ra_2000"] = df_gl["ra_gaia"] + (df_gl["pmra"] / (3600000.0 * cosd)) * dt_2mass
    df_gl["dec_2000"] = df_gl["dec_gaia"] + (df_gl["pmdec"] / 3600000.0) * dt_2mass
    df_gl["ra_2010"] = df_gl["ra_gaia"] + (df_gl["pmra"] / (3600000.0 * cosd)) * dt_wise
    df_gl["dec_2010"] = df_gl["dec_gaia"] + (df_gl["pmdec"] / 3600000.0) * dt_wise

    df_2m = irsa_upload_xmatch(
        df_gl[["source_id", "ra_2000", "dec_2000"]],
        "ra_2000",
        "dec_2000",
        table="fp_psc",
        cols="designation, j_m, j_msigcom, h_m, h_msigcom, k_m, k_msigcom, ph_qual, cc_flg, bl_flg",
        radius_deg=3.0 / 3600.0,
        label="irsa_2mass_xmatch",
        chunk_size=2500,
    )
    df_2m = df_2m.rename(columns={"designation": "tmass_desig", "sep_arcsec": "sep_2mass", "ph_qual": "tmass_qual"})

    df_aw = irsa_upload_xmatch(
        df_gl[["source_id", "ra_2010", "dec_2010"]],
        "ra_2010",
        "dec_2010",
        table="allwise_p3as_psd",
        cols="designation, w1mpro, w1sigmpro, w2mpro, w2sigmpro, ph_qual, cc_flags, ext_flg",
        radius_deg=3.0 / 3600.0,
        label="irsa_allwise_xmatch",
        chunk_size=2500,
    )
    df_aw = df_aw.rename(columns={"designation": "wise_desig", "sep_arcsec": "sep_wise", "ph_qual": "wise_qual"})

    df_final = df_gl.merge(df_2m, on="source_id", how="left").merge(df_aw, on="source_id", how="left")
    df_final.to_csv(OUT_DIR / "gaia_lamost_2mass_wise.csv.gz", index=False, compression="gzip")
    print(f"\n[Final] Saved gaia_lamost_2mass_wise.csv.gz: {len(df_final)} stars, "
          f"2MASS AAA={(df_final['tmass_qual']=='AAA').sum()}, "
          f"AllWISE matched={df_final['w1mpro'].notna().sum()}, "
          f"Gaia NSS>0={(df_final['non_single_star']>0).sum()}", flush=True)

    # Also crossmatch Mann+15 benchmark stars against LAMOST (by RA/Dec from mann15_stars.csv if available)
    # Remove intermediate raw cache files if we want to stay extra compact? Actually check sizes first (~5 MB total).
    (OUT_DIR / "acquire_provenance.json").write_text(json.dumps(PROVENANCE, indent=2))
    print("Saved acquire_provenance.json", flush=True)


if __name__ == "__main__":
    main()
