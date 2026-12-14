#!/usr/bin/env python3
"""
Step 01:
1) Fetch PURE METADATA ONLY (zero RV/drift/CCF columns) of all public Sci rows in IPAC NEID neidl2 TAP.
2) Build a comprehensive read-only guard audit of all prior RV campaigns and signed lists across:
   ./outer (kpf, north, quiet, pfs, cheops/rv, coralie, etc.), ./rv_south, ./rv_neon,
   ./rv_coord, ./rv_infrared, and $PREV.
   - Identifies all targets with unspent reserved RV measurements (hard-blocked at <=300 arcsec).
   - Identifies any prior exact NEID science sources (must exclude).
   - Records all prior non-NEID RV targets explored (kept NEID exposure-based disjoint).
No personal paths written to any output. Single-threaded, low RSS.
"""
import csv
import gzip
import hashlib
import io
import json
import os
import re
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent          # ./rv_neid
WS = ROOT.parent                                       # workspace root
PREV = Path(os.environ["PREV"]).resolve()
AUDIT_DIR = ROOT / "audit"
CAT_DIR = ROOT / "catalog"
AUDIT_DIR.mkdir(parents=True, exist_ok=True)
CAT_DIR.mkdir(parents=True, exist_ok=True)

NEID_TAP = "https://neid.ipac.caltech.edu/TAP/sync"

# STRICTLY PURE METADATA COLUMNS ONLY — ZERO RV/CCF/DRIFT COLUMNS!
META_COLS = [
    "cntr", "expid", "l2pid", "l2filename", "l2procversion", "swversion",
    "obsdate", "obsmjd", "nightdate", "exptime", "qexptime",
    "obstype", "obsmode", "fiberapr", "object", "qobject", "sciobj",
    "simbadmainid", "qrad", "qdecd", "tcsrad", "tcsdecd",
    "qplx", "qpmra", "qpmdec", "qsnr", "extsnr", "seeing", "airmass",
    "program", "calobj", "skyobj", "flagged", "rejected", "l2infobits",
]

FORBIDDEN_RV_COLS = {
    "ccfrvmod", "ccfrvsum", "ccfnoise", "ccfjdsum", "ccflines", "driftval", "dvrms"
}
assert not (set(META_COLS) & FORBIDDEN_RV_COLS), "Forbidden RV column in metadata query!"


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def norm_name(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "", str(s or "")).upper()


def radec_to_vec(ra_deg: float, dec_deg: float):
    r = np.radians(ra_deg)
    d = np.radians(dec_deg)
    return np.array([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], dtype=float)


def parse_float(val):
    try:
        v = float(val)
        return v if np.isfinite(v) else np.nan
    except Exception:
        return np.nan


def extract_radec(row: dict):
    for a_k, d_k in [
        ("ra", "dec"), ("ra_deg", "dec_deg"), ("RA", "DEC"), ("RAJ2000", "DEJ2000"),
        ("s_ra", "s_dec"), ("mean_ra", "mean_de"), ("ra16", "dec16"), ("_RA", "_DE"),
        ("qrad", "qdecd"), ("tcsrad", "tcsdecd"), ("ra_simbad", "dec_simbad"),
    ]:
        a = parse_float(row.get(a_k))
        d = parse_float(row.get(d_k))
        if np.isfinite(a) and np.isfinite(d) and 0.0 <= a <= 360.0 and -90.0 <= d <= 90.0:
            return a, d
    return np.nan, np.nan


def extract_names(row: dict):
    out = set()
    for k in (
        "target_name", "host", "hostname", "star", "name", "alias", "aliases",
        "object", "qobject", "sciobj", "simbadmainid", "main_id", "harps_name",
        "carmenes_id", "karmn", "tic", "tic_id", "hd_name", "hip_name", "label",
        "Target", "Name", "SName", "CPS", "TOI", "TKS", "targname",
    ):
        v = row.get(k)
        if v is not None and str(v).strip() and str(v).strip().lower() not in {"nan", "none"}:
            for part in re.split(r"[|,;]", str(v)):
                nn = norm_name(part)
                if len(nn) >= 3:
                    out.add(nn)
    return sorted(out)


def read_csv_rows(path: Path):
    if not path.exists():
        return []
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", errors="replace") as f:
        return list(csv.DictReader(f))


def read_parquet_rows(path: Path, cols=None):
    if not path.exists():
        return []
    df = pd.read_parquet(path, columns=cols) if cols else pd.read_parquet(path)
    return df.to_dict(orient="records")


def fetch_neid_public_metadata():
    """Query ALL public Sci exposures in neidl2 with pure metadata columns only."""
    ledger_path = AUDIT_DIR / "network_budget_ledger.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.exists() else {
        "created_utc": utc_now(), "total_bytes": 0, "requests": []
    }

    out_pq = CAT_DIR / "neidl2_public_sci_meta.parquet"
    if out_pq.exists():
        df = pd.read_parquet(out_pq)
        print(f"[NEID META] Loaded cached {out_pq.name}: {len(df)} rows", flush=True)
        return df

    cols_sql = ", ".join(META_COLS)
    q = f"SELECT {cols_sql} FROM neidl2 WHERE obstype='Sci' ORDER BY obsmjd ASC"
    print(f"[NEID META] Querying IPAC NEID TAP (pure metadata, {len(META_COLS)} cols, ZERO RV cols)...", flush=True)
    t0 = time.time()
    r = requests.get(
        NEID_TAP,
        params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
        timeout=120,
    )
    r.raise_for_status()
    raw = r.content
    dt = time.time() - t0
    digest = sha256_bytes(raw)
    df = pd.read_csv(io.BytesIO(raw), low_memory=False)
    df.to_parquet(out_pq, index=False)

    ledger["total_bytes"] += len(raw)
    ledger["requests"].append({
        "utc": utc_now(),
        "label": "neidl2_public_sci_meta",
        "url": NEID_TAP,
        "query_summary": f"SELECT {len(META_COLS)} pure-metadata cols FROM neidl2 WHERE obstype='Sci'",
        "bytes": len(raw),
        "rows": len(df),
        "elapsed_s": round(dt, 2),
        "response_sha256": digest,
        "saved_rel": "catalog/neidl2_public_sci_meta.parquet",
        "saved_sha256": sha256_file(out_pq),
    })
    ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")
    print(f"[NEID META] Fetched {len(df)} Sci rows ({len(raw)/1e6:.2f} MB) in {dt:.1f}s -> {out_pq.name}", flush=True)
    return df


def build_guard_catalog():
    """
    Collect all guarded/prior targets from ./outer, ./rv_south, ./rv_neon, ./rv_coord, ./rv_infrared, $PREV.
    Distinguishes:
      - tier='HARD_BLOCK_UNSPENT_RV': targets with unspent reserved RV measurements (must exclude at <=300 arcsec!)
      - tier='PRIOR_EXACT_NEID': targets with any prior exact NEID science exposure reference (must exclude!)
      - tier='PRIOR_NON_NEID_RV': targets whose non-NEID RVs were previously explored (record & keep NEID disjoint)
      - tier='PRIOR_TRANSIT_LIST': prior photometry/transit target lists (record for transparency)
    """
    records = []
    source_summary = []

    def add_source(src_name: str, tier: str, rel_label: str, rows: list):
        h = hashlib.sha256()
        n_pos = 0
        for r in rows:
            ra, dec = extract_radec(r)
            names = extract_names(r)
            if np.isfinite(ra) and np.isfinite(dec):
                n_pos += 1
            h.update(json.dumps([names, round(ra, 5) if np.isfinite(ra) else None, round(dec, 5) if np.isfinite(dec) else None]).encode())
            if names or (np.isfinite(ra) and np.isfinite(dec)):
                records.append({
                    "source": src_name,
                    "tier": tier,
                    "ra": ra,
                    "dec": dec,
                    "names": "|".join(names),
                    "primary_name": names[0] if names else "",
                })
        source_summary.append({
            "source": src_name,
            "tier": tier,
            "rel_path": rel_label,
            "n_rows": len(rows),
            "n_with_pos": n_pos,
            "projection_sha256": h.hexdigest(),
        })

    # === 1. HARD_BLOCK_UNSPENT_RV (<= 300 arcsec hard exclusion) ===
    # 1a. rv_south protocol lock (20 of 34 stars never opened Ep2; block ALL 34 + 13 pre-RV exclusions conservatively)
    p_south = WS / "rv_south/protocol/protocol_and_split_lock.json"
    if p_south.exists():
        d = json.loads(p_south.read_bytes())
        add_source("rv_south_lock", "HARD_BLOCK_UNSPENT_RV", "rv_south/protocol/protocol_and_split_lock.json",
                   d.get("targets", []) + d.get("exclusions_pre_rv", []))

    # 1b. outer/kpf (hosts + controls — active/reserved KPF campaign)
    add_source("outer_kpf_hosts", "HARD_BLOCK_UNSPENT_RV", "outer/kpf/hosts.csv",
               read_csv_rows(WS / "outer/kpf/hosts.csv"))
    add_source("outer_kpf_controls", "HARD_BLOCK_UNSPENT_RV", "outer/kpf/controls.csv",
               read_csv_rows(WS / "outer/kpf/controls.csv"))

    # 1c. outer/north (tables.csv + exclusions.json — reserved VizieR/northern RVs)
    add_source("outer_north_tables", "HARD_BLOCK_UNSPENT_RV", "outer/north/tables.csv",
               read_csv_rows(WS / "outer/north/tables.csv"))
    p_nexcl = WS / "outer/north/exclusions.json"
    if p_nexcl.exists():
        d = json.loads(p_nexcl.read_bytes())
        # Add TOI-1450 A exact coords too
        add_source("outer_north_exclusions", "HARD_BLOCK_UNSPENT_RV", "outer/north/exclusions.json",
                   [{"name": d.get("target", "TOI-1450 A"), "tic": d.get("tic", "377293776"), "ra": 286.8540627, "dec": 59.0866254}])

    # 1d. outer/quiet (tables.csv matched to hosts.csv — reserved quiet RV rows)
    q_tab = read_csv_rows(WS / "outer/quiet/tables.csv")
    q_hosts_set = {r.get("host", "") for r in q_tab}
    q_hosts = [r for r in read_csv_rows(WS / "outer/quiet/hosts.csv") if r.get("host", "") in q_hosts_set]
    add_source("outer_quiet", "HARD_BLOCK_UNSPENT_RV", "outer/quiet/tables.csv+hosts.csv", q_hosts)

    # 1e. outer/pfs (hosts.csv — reserved PFS RV campaign)
    add_source("outer_pfs", "HARD_BLOCK_UNSPENT_RV", "outer/pfs/hosts.csv",
               read_csv_rows(WS / "outer/pfs/hosts.csv"))

    # 1f. outer/cheops/rv (exposures.csv — reserved CHEOPS RV campaign)
    add_source("outer_cheops_rv", "HARD_BLOCK_UNSPENT_RV", "outer/cheops/rv/exposures.csv",
               read_csv_rows(WS / "outer/cheops/rv/exposures.csv"))

    # 1g. rv_coord Prong E (never sealed/opened Ep2!)
    p_pe = WS / "rv_coord/locks/prongE_espresso_ext_lock.json"
    if p_pe.exists():
        d = json.loads(p_pe.read_bytes())
        add_source("rv_coord_prongE_unspent", "HARD_BLOCK_UNSPENT_RV", "rv_coord/locks/prongE_espresso_ext_lock.json",
                   d.get("stars", []))

    # 1h. Active special guards from outer/kp_guard.py (GJ 4333 / LP 462-27 & TOI-1450 A)
    add_source("active_special_guards", "HARD_BLOCK_UNSPENT_RV", "outer/kp_guard.py#active", [
        {"name": "GJ 4333", "alias": "LP 462-27", "ra": 350.41, "dec": 17.30},
        {"name": "TOI-1450 A", "alias": "TIC 377293776", "ra": 286.8540627, "dec": 59.0866254},
    ])

    # === 2. PRIOR_EXACT_NEID ===
    # Check $PREV/data/hip8152/observations/spectra/neidl2.csv (0 rows, recorded conservatively)
    add_source("prev_hip8152_neid_probe", "PRIOR_EXACT_NEID", "$PREV/data/hip8152/observations/spectra/neidl2.csv", [
        {"name": "HIP 8152", "alias": "TOI-266", "ra": 26.2450, "dec": -18.4077},
    ])

    # === 3. PRIOR_NON_NEID_RV (record & keep NEID exposure-based disjoint) ===
    for lp in sorted((WS / "rv_coord/locks").glob("*.json")):
        if lp.name == "prongE_espresso_ext_lock.json":
            continue
        d = json.loads(lp.read_bytes())
        add_source(f"rv_coord_{lp.stem}", "PRIOR_NON_NEID_RV", f"rv_coord/locks/{lp.name}", d.get("stars", []))

    p_inf = WS / "rv_infrared/locks/prong2b_spirou_temporal_lock.json"
    if p_inf.exists():
        d = json.loads(p_inf.read_bytes())
        add_source("rv_infrared_prong2b", "PRIOR_NON_NEID_RV", "rv_infrared/locks/prong2b_spirou_temporal_lock.json",
                   d.get("targets", []))
    add_source("rv_infrared_pool", "PRIOR_NON_NEID_RV", "rv_infrared/reports/prong2_spirou_mdwarf_metadata_pool.csv",
               read_csv_rows(WS / "rv_infrared/reports/prong2_spirou_mdwarf_metadata_pool.csv"))

    add_source("rv_neon_carmenes_cat", "PRIOR_NON_NEID_RV", "rv_neon/data/carmenes_catalog_hz.parquet",
               read_parquet_rows(WS / "rv_neon/data/carmenes_catalog_hz.parquet",
                                 cols=["carmenes_id", "name", "ra", "dec"]))
    add_source("rv_neon_carmenes_cands", "PRIOR_NON_NEID_RV", "rv_neon/reports/carmenes_hz_candidates_all.csv",
               read_csv_rows(WS / "rv_neon/reports/carmenes_hz_candidates_all.csv"))

    # $PREV RV campaigns
    add_source("prev_rv_targets", "PRIOR_NON_NEID_RV", "$PREV/results/rv_targets.csv",
               read_csv_rows(PREV / "results/rv_targets.csv"))
    add_source("prev_rv_stars", "PRIOR_NON_NEID_RV", "$PREV/data/rv/stars.parquet",
               read_parquet_rows(PREV / "data/rv/stars.parquet", cols=["name", "ra", "dec", "survey"]))
    if (PREV / "data/rv/rvbank2/table1.parquet").exists():
        add_source("prev_rvbank2", "PRIOR_NON_NEID_RV", "$PREV/data/rv/rvbank2/table1.parquet",
                   read_parquet_rows(PREV / "data/rv/rvbank2/table1.parquet", cols=["Target", "RAJ2000", "DEJ2000"]))
    if (PREV / "data/rv/tks20_s.parquet").exists():
        add_source("prev_tks20", "PRIOR_NON_NEID_RV", "$PREV/data/rv/tks20_s.parquet",
                   read_parquet_rows(PREV / "data/rv/tks20_s.parquet", cols=["TOI", "TKS", "_RA", "_DE"]))

    # === 4. PRIOR_TRANSIT_LIST (transparency record — NOT unspent RV holds) ===
    for label, rel in [
        ("outer_target_list", "outer/target_list.csv"),
        ("outer_mearth_stars", "outer/mearth/stars.csv.gz"),
        ("outer_mearth_active", "outer/mearth/active.csv.gz"),
        ("outer_kbridge", "outer/kbridge/eligible.csv"),
        ("outer_cheops_hosts", "outer/cheops/hosts.csv"),
    ]:
        p = WS / rel
        if p.exists():
            add_source(label, "PRIOR_TRANSIT_LIST", rel, read_csv_rows(p))

    guard_df = pd.DataFrame(records)
    guard_df.to_parquet(AUDIT_DIR / "guard_catalog.parquet", index=False)
    summ_df = pd.DataFrame(source_summary)
    summ_df.to_csv(AUDIT_DIR / "guard_sources_summary.csv", index=False)

    print("\n=== GUARD SOURCES SUMMARY ===", flush=True)
    print(summ_df[["source", "tier", "n_rows", "n_with_pos"]].to_string(index=False), flush=True)
    return guard_df, summ_df


def summarize_neid_archive(df: pd.DataFrame):
    print("\n=== PUBLIC NEID L2 SCIENCE METADATA SUMMARY ===", flush=True)
    print(f"Total public Sci rows: {len(df)}", flush=True)
    print(f"ObsMJD range: {df['obsmjd'].min():.3f} .. {df['obsmjd'].max():.3f} "
          f"({df['obsdate'].min()} .. {df['obsdate'].max()})", flush=True)
    print("ObsMode breakdown:", df["obsmode"].fillna("NULL").value_counts().to_dict(), flush=True)
    print("SWVersion breakdown:", df["swversion"].fillna("NULL").value_counts().head(10).to_dict(), flush=True)
    print("CalObj breakdown:", df["calobj"].fillna("NULL").value_counts().head(10).to_dict(), flush=True)
    print("Flagged breakdown:", df["flagged"].fillna(-1).value_counts().to_dict(), flush=True)
    print("Rejected breakdown:", df["rejected"].fillna(-1).value_counts().to_dict(), flush=True)
    print("Non-null qrad:", int(df["qrad"].notna().sum()), "| Non-null tcsrad:", int(df["tcsrad"].notna().sum()), flush=True)
    print("Non-null object:", int(df["object"].notna().sum()), "| qobject:", int(df["qobject"].notna().sum()),
          "| sciobj:", int(df["sciobj"].notna().sum()), "| simbadmainid:", int(df["simbadmainid"].notna().sum()), flush=True)

    # Quick preview of top object names by unique nights
    df_tmp = df.copy()
    df_tmp["ra_use"] = df_tmp["qrad"].fillna(df_tmp["tcsrad"])
    df_tmp["dec_use"] = df_tmp["qdecd"].fillna(df_tmp["tcsdecd"])
    df_tmp["best_name"] = (
        df_tmp["simbadmainid"].fillna(df_tmp["qobject"]).fillna(df_tmp["object"]).fillna(df_tmp["sciobj"]).fillna("UNKNOWN")
    )
    df_tmp["night_int"] = np.floor(df_tmp["obsmjd"].astype(float)).astype("Int64")
    grp = df_tmp.groupby("best_name").agg(
        n_exp=("cntr", "count"),
        n_nights=("night_int", "nunique"),
        mjd_min=("obsmjd", "min"),
        mjd_max=("obsmjd", "max"),
        ra=("ra_use", "median"),
        dec=("dec_use", "median"),
        med_extsnr=("extsnr", "median"),
        med_exptime=("exptime", "median"),
    ).reset_index()
    grp["span_d"] = grp["mjd_max"] - grp["mjd_min"]
    grp = grp.sort_values("n_nights", ascending=False)
    print("\n=== TOP 35 PUBLIC NEID TARGETS BY UNIQUE NIGHTS (raw name grouping) ===", flush=True)
    print(grp.head(35).to_string(index=False), flush=True)
    print(f"\nTargets with >=20 nights: {int((grp['n_nights']>=20).sum())} | >=30 nights: {int((grp['n_nights']>=30).sum())} | >=50 nights: {int((grp['n_nights']>=50).sum())}", flush=True)


def main():
    df = fetch_neid_public_metadata()
    build_guard_catalog()
    summarize_neid_archive(df)


if __name__ == "__main__":
    main()
