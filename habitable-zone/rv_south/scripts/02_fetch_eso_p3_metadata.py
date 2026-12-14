#!/usr/bin/env python3
"""
Step 2A: Fetch complete, untruncated metadata-only inventory of released public
ESO Phase 3 HARPS (post-2022, MJD >= 59580) and NIRPS (2023-2026) spectra
via ESO ObsCore TAP (year-sliced, rate-limited <= 1 req/s).

Zero spectra or RV values are fetched here (metadata only).
Outputs:
  - ./rv_south/catalog/eso_p3_harps_post2022_meta.parquet
  - ./rv_south/catalog/eso_p3_nirps_meta.parquet
  - ./rv_south/catalog/eso_p3_fetch_log.json
"""

import io
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

OUT_DIR = Path("rv_south/catalog")
OUT_DIR.mkdir(parents=True, exist_ok=True)
TAP_URL = "https://archive.eso.org/tap_obs/sync"
RELEASE_CUTOFF = "2026-12-14T00:00:00Z"

# MJD boundaries for calendar years 2022..2027
YEAR_SLICES = [
    ("2022", 59580.0, 59945.0),
    ("2023", 59945.0, 60310.0),
    ("2024", 60310.0, 60676.0),
    ("2025", 60676.0, 61041.0),
    ("2026", 61041.0, 61450.0),
]

COLS = (
    "dp_id, target_name, s_ra, s_dec, t_min, t_max, t_exptime, snr, "
    "em_min, em_max, proposal_id, obs_release_date, dataproduct_subtype, "
    "access_estsize"
)


def fetch_slice(inst: str, label: str, mjd0: float, mjd1: float, log: list) -> pd.DataFrame:
    adql = (
        f"SELECT {COLS} FROM ivoa.ObsCore "
        f"WHERE instrument_name='{inst}' "
        f"AND t_min >= {mjd0} AND t_min < {mjd1} "
        f"AND obs_release_date <= '{RELEASE_CUTOFF}'"
    )
    t0 = time.time()
    for attempt in range(3):
        try:
            r = requests.post(
                TAP_URL,
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "MAXREC": "200000",
                    "QUERY": adql,
                },
                timeout=120,
            )
            dt = time.time() - t0
            if r.status_code == 200:
                df = pd.read_csv(io.StringIO(r.text))
                log.append({
                    "inst": inst,
                    "slice": label,
                    "status": 200,
                    "n_rows": int(len(df)),
                    "bytes": len(r.content),
                    "elapsed_s": round(dt, 2),
                    "utc": datetime.now(timezone.utc).isoformat(),
                })
                print(f"[{inst} {label}] {len(df)} rows ({len(r.content)/1e6:.2f} MB) in {dt:.1f}s")
                return df
            else:
                print(f"[{inst} {label}] HTTP {r.status_code} attempt {attempt+1}: {r.text[:200]}")
        except Exception as e:
            print(f"[{inst} {label}] error attempt {attempt+1}: {e}")
        time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {inst} {label}")


def main():
    log = []
    for inst, slices, out_name in [
        ("HARPS", YEAR_SLICES, "eso_p3_harps_post2022_meta.parquet"),
        ("NIRPS", YEAR_SLICES[1:], "eso_p3_nirps_meta.parquet"),
    ]:
        dfs = []
        for label, m0, m1 in slices:
            df = fetch_slice(inst, label, m0, m1, log)
            if len(df):
                dfs.append(df)
            time.sleep(1.0)
        full = pd.concat(dfs, ignore_index=True).drop_duplicates(subset=["dp_id"])
        full["instrument_name"] = inst
        full["night"] = (full["t_min"].astype(float) + 0.5).astype(int)
        out_path = OUT_DIR / out_name
        full.to_parquet(out_path, index=False)
        print(f"Saved {out_path}: {len(full)} unique dp_ids, MJD {full['t_min'].min():.2f}..{full['t_min'].max():.2f}")

    with open(OUT_DIR / "eso_p3_fetch_log.json", "w") as f:
        json.dump(log, f, indent=2)


if __name__ == "__main__":
    main()
