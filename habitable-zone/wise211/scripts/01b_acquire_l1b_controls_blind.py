#!/usr/bin/env python3
"""
Step 1b (BLIND CONTROL-ONLY L1b ACQUISITION via IRSA Gator Batch Upload):
Fetch official IRSA L1b single-exposure astrometry for our 57 stratified
same-field blind control stars:
  - neowiser_p1bs_psd (2014-2024, ~21 epochs)
  - allsky_4band_p1bs_psd (2010 cryo)
  - allsky_2band_p1bs_psd (2010 post-cryo)

HARD BLINDING GUARD: Every uploaded star is asserted > 32" from target;
every returned row is asserted > 25" from EPIC 211904757.
"""
import os
import sys
import io
import json
import time
import datetime
import numpy as np
import pandas as pd
import requests
from astropy.table import Table

TARGET_RA = 130.14671082072243
TARGET_DEC = 18.796492301973693
MIN_QUERY_SEP_ARCSEC = 32.0
MIN_ROW_SEP_ARCSEC = 25.0

GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
SELCOLS = (
    "ra,dec,sigra,sigdec,sigradec,w1x,w1y,w2x,w2y,mjd,scan_id,frame_num,"
    "qual_frame,qi_fact,saa_sep,moon_masked,w1mpro,w1sigmpro,w1snr,w1rchi2,"
    "w2mpro,w2sigmpro,w2snr,w2rchi2,nb,na,w1sat,w2sat,cc_flags,ph_qual"
)

NET_LOG = []
LAST_REQ = 0.0
MIN_INTERVAL = 1.0


def rate_limit():
    global LAST_REQ
    dt = time.time() - LAST_REQ
    if dt < MIN_INTERVAL:
        time.sleep(MIN_INTERVAL - dt)
    LAST_REQ = time.time()


def sep_tgt_arcsec(ra, dec):
    cosd = np.cos(np.deg2rad(TARGET_DEC))
    return np.hypot((np.asarray(ra) - TARGET_RA) * cosd, np.asarray(dec) - TARGET_DEC) * 3600.0


def parse_ipac_table(text: str) -> pd.DataFrame:
    lines = text.splitlines()
    header_cols = None
    data_lines = []
    for l in lines:
        if l.startswith("|") and header_cols is None:
            header_cols = [c.strip() for c in l.strip().strip("|").split("|")]
        elif not l.startswith("\\") and not l.startswith("|") and l.strip():
            data_lines.append(l)
    if not header_cols or not data_lines:
        return pd.DataFrame()
    ncols = len(header_cols)
    rows = [l.split() for l in data_lines if len(l.split()) == ncols]
    if not rows:
        return pd.DataFrame(columns=header_cols)
    df = pd.DataFrame(rows, columns=header_cols)
    str_cols = {"scan_id", "cc_flags", "ph_qual", "moon_masked", "clon", "clat"}
    for c in df.columns:
        if c not in str_cols:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def gator_upload(catalog: str, chunk_df: pd.DataFrame, radius_arcsec: float, label: str) -> pd.DataFrame:
    min_q = float(np.nanmin(sep_tgt_arcsec(chunk_df["ra"].values, chunk_df["dec"].values)))
    if min_q < MIN_QUERY_SEP_ARCSEC:
        raise AssertionError(f"BLINDING VIOLATION: upload table has star at {min_q:.1f}\" from target!")

    t = Table({"ra": chunk_df["ra"].values, "dec": chunk_df["dec"].values})
    buf = io.StringIO()
    t.write(buf, format="ipac")
    tbl_txt = buf.getvalue()

    for attempt in range(3):
        rate_limit()
        t0 = time.time()
        try:
            r = requests.post(
                GATOR_URL,
                data={
                    "catalog": catalog,
                    "spatial": "Upload",
                    "radius": str(radius_arcsec),
                    "radunits": "arcsec",
                    "outfmt": "1",
                    "selcols": SELCOLS,
                },
                files={"filename": ("controls.tbl", tbl_txt, "text/plain")},
                timeout=150,
            )
            dt = time.time() - t0
            r.raise_for_status()
            if '[struct stat="ERROR"' in r.text:
                raise RuntimeError(r.text[:300])
            df = parse_ipac_table(r.text)
            NET_LOG.append({
                "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                "label": label,
                "catalog": catalog,
                "n_stars": int(len(chunk_df)),
                "status": r.status_code,
                "bytes": len(r.content),
                "rows": int(len(df)),
                "elapsed_s": round(dt, 3),
            })
            if len(df) > 0:
                min_s = float(np.nanmin(sep_tgt_arcsec(df["ra"].values, df["dec"].values)))
                if min_s < MIN_ROW_SEP_ARCSEC:
                    raise AssertionError(f"BLINDING VIOLATION in {label}: row at {min_s:.2f}\" from target!")
                # Map cntr_01 (1-based) back to source_id and l1b_group
                sids = chunk_df["source_id"].values
                grps = chunk_df["l1b_group"].values
                idx0 = df["cntr_01"].astype(int).values - 1
                df["source_id"] = sids[idx0]
                df["l1b_group"] = grps[idx0]
                df["l1b_catalog"] = catalog
            print(f"  [BLIND OK] {label}: {len(df)} rows across {len(chunk_df)} stars in {dt:.1f}s ({len(r.content)/1e6:.2f} MB)", flush=True)
            return df
        except Exception as e:
            if attempt == 2:
                raise
            print(f"  [RETRY {attempt+1}] {label}: {e}", flush=True)
            time.sleep(3.0 * (attempt + 1))


def main():
    sel = pd.read_parquet("./wise211/data/l1b_selected_controls_blind.parquet").reset_index(drop=True)
    print(f"Loaded {len(sel)} blind control stars: {sel['l1b_group'].value_counts().to_dict()}", flush=True)

    frames = []
    # 1. AllSky 4-band & 2-band (fast: do all 57 stars in 1 batch each!)
    for cat in ["allsky_4band_p1bs_psd", "allsky_2band_p1bs_psd"]:
        df = gator_upload(cat, sel, 4.5, f"{cat}_all57")
        if len(df) > 0:
            frames.append(df)

    # 2. NEOWISE-R L1b in 4 polite chunks of ~15 stars each
    chunk_size = 15
    for i in range(0, len(sel), chunk_size):
        ch = sel.iloc[i:i + chunk_size].reset_index(drop=True)
        df = gator_upload("neowiser_p1bs_psd", ch, 4.5, f"neowiser_chunk_{i}_{i+len(ch)}")
        if len(df) > 0:
            frames.append(df)

    full = pd.concat(frames, ignore_index=True)
    min_s = float(np.nanmin(sep_tgt_arcsec(full["ra"].values, full["dec"].values)))
    assert min_s >= MIN_ROW_SEP_ARCSEC, f"BLINDING VIOLATION: min sep = {min_s}\""

    out_path = "./wise211/data/l1b_controls_all_epochs_blind.parquet"
    full.to_parquet(out_path, index=False)
    print(f"\nSaved {out_path}: {len(full)} total L1b rows across {full['source_id'].nunique()} stars, min sep from target = {min_s:.2f}\"", flush=True)
    print("Catalog breakdown:", full["l1b_catalog"].value_counts().to_dict(), flush=True)
    print(f"MJD range: {full['mjd'].min():.2f} .. {full['mjd'].max():.2f}", flush=True)

    with open("./wise211/raw_meta/network_log_step1b.json", "w") as f:
        json.dump(NET_LOG, f, indent=2)
    print("Network log saved to ./wise211/raw_meta/network_log_step1b.json", flush=True)


if __name__ == "__main__":
    main()
