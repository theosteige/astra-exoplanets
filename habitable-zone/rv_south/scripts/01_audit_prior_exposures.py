#!/usr/bin/env python3
"""
Step 1: Strict read-only audit of all previously opened RV exposures across:
  - ./rv_neon
  - ./rv_coord
  - ./rv_infrared
  - $PREV (previous cached exoplanet workspace)

No code in those directories is executed; only data/provenance files are read.
Outputs compact audit tables under ./rv_south/audit/.
"""

import csv
import glob
import json
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(".").resolve()
PREV = Path(os.environ["PREV"]).resolve()
OUT_DIR = ROOT / "rv_south" / "audit"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def to_mjd(arr):
    vals = pd.to_numeric(pd.Series(arr), errors="coerce").dropna().to_numpy(dtype=float)
    vals = vals[np.isfinite(vals) & (vals > 10000)]
    if len(vals) == 0:
        return np.array([], dtype=float)
    out = np.where(vals > 2400000.0, vals - 2400000.5, vals)
    # RJD (JD - 2400000) vs MJD (JD - 2400000.5) differ by 0.5 d; filter sane range 45000..65000
    out = out[(out > 45000.0) & (out < 65000.0)]
    return out


def infer_time_col(cols):
    priority = [
        "mjd", "mjd_obs", "t_min", "bjd", "bjd_tdb", "bjd_utc", "rjd",
        "jdb", "jd", "time", "t", "date_bjd", "mjd_bjd", "eso_qc_ccf_bjd",
        "bjd_mid", "mjdate", "bjd_drs", "drs_bjd",
    ]
    low = {c.lower(): c for c in cols}
    for p in priority:
        if p in low:
            return low[p]
    for c in cols:
        cl = c.lower()
        if any(k in cl for k in ["bjd", "mjd", "rjd", "jdb", "t_min"]):
            return c
    return None


def infer_inst_from_path(path_str):
    s = path_str.lower()
    if "nirps" in s:
        return "NIRPS"
    if "spirou" in s:
        return "SPIROU"
    if "espresso" in s or "espr" in s:
        return "ESPRESSO"
    if "harpn" in s or "hades" in s:
        return "HARPS-N"
    if "harps" in s:
        return "HARPS"
    if "carmenes" in s or "cab_vet" in s:
        return "CARMENES"
    if "hires" in s or "talor" in s:
        return "HIRES"
    if "cls" in s:
        return "HIRES_APF_CLS"
    if "apf" in s:
        return "APF"
    if "dace" in s:
        return "DACE_MIXED"
    if "esop3" in s:
        return "ESO_P3_ESPRESSO"
    return "UNKNOWN"


def read_table_safe(path: Path):
    try:
        if path.suffix == ".parquet":
            return pd.read_parquet(path)
        elif path.suffix == ".csv":
            return pd.read_csv(path, low_memory=False)
        elif path.suffix == ".tsv" or path.name.endswith(".tsv.gz"):
            return pd.read_csv(path, sep="\t", low_memory=False)
    except Exception as e:
        return None
    return None


def summarize_mjd_series(mjds):
    if len(mjds) == 0:
        return None
    nights = np.unique(np.floor(mjds + 0.5).astype(int))
    return {
        "n_rows": int(len(mjds)),
        "n_nights": int(len(nights)),
        "min_mjd": round(float(np.min(mjds)), 4),
        "max_mjd": round(float(np.max(mjds)), 4),
        "n_post2022": int(np.sum(mjds >= 59580.0)),
        "n_nights_post2022": int(len(np.unique(np.floor(mjds[mjds >= 59580.0] + 0.5).astype(int)))) if np.any(mjds >= 59580.0) else 0,
    }


def audit_per_star_files(base_dir: Path, source_label: str, records: list):
    if not base_dir.exists():
        return
    for p in sorted(base_dir.rglob("*")):
        if not p.is_file():
            continue
        if p.suffix not in {".csv", ".parquet"}:
            continue
        rel = str(p.relative_to(ROOT)) if str(p).startswith(str(ROOT)) else str(p.relative_to(PREV))
        name_low = p.name.lower()
        # Skip pure catalog/metadata tables here (handled separately)
        if any(k in name_low for k in [
            "catalog", "objects", "nea_planets", "meta", "targets", "enriched",
            "stellar_params", "strict_known", "carmenes_rvs", "harps.parquet",
            "cls6.parquet", "stars.parquet",
        ]):
            continue
        df = read_table_safe(p)
        if df is None or len(df) == 0:
            continue
        tcol = infer_time_col(df.columns)
        if tcol is None:
            continue
        # Check if multi-instrument column exists
        inst_col = None
        for c in df.columns:
            if c.lower() in {"ins_name", "instrument", "instrument_name", "inst", "tel", "spectrograph"}:
                inst_col = c
                break
        star_guess = p.stem
        for suffix in [
            "_dace_ep1", "_dace_ep2", "_esop3_ep1", "_esop3_ep2", "_esop3_postdace",
            "_harpn_ep1", "_hades_ep1", "_harps21_dace", "_harps21", "_talor19",
            "_nirps", "_dace", "_spirou_vfits_headers", "_headers", "_lbl",
        ]:
            if star_guess.endswith(suffix):
                star_guess = star_guess[: -len(suffix)]
        star_guess = star_guess.replace("__", " ").replace("_", " ").strip()

        if inst_col is not None and df[inst_col].dropna().nunique() > 0:
            for inst_val, sub in df.groupby(df[inst_col].fillna("UNKNOWN").astype(str)):
                mjds = to_mjd(sub[tcol])
                summ = summarize_mjd_series(mjds)
                if summ is None:
                    continue
                records.append({
                    "source": source_label,
                    "star": star_guess,
                    "instrument": inst_val.upper(),
                    "file": rel,
                    "category": "opened_rv_file",
                    **summ,
                })
        else:
            mjds = to_mjd(df[tcol])
            summ = summarize_mjd_series(mjds)
            if summ is None:
                continue
            records.append({
                "source": source_label,
                "star": star_guess,
                "instrument": infer_inst_from_path(rel),
                "file": rel,
                "category": "opened_rv_file",
                **summ,
            })


def main():
    records = []
    bulk_summaries = {}

    # 1. Audit per-star opened RV files in rv_neon, rv_coord, rv_infrared
    audit_per_star_files(ROOT / "rv_neon" / "data", "rv_neon", records)
    audit_per_star_files(ROOT / "rv_coord" / "data", "rv_coord", records)
    audit_per_star_files(ROOT / "rv_infrared" / "data", "rv_infrared", records)

    # 2. Audit CARMENES bulk RVs in rv_neon
    carm_path = ROOT / "rv_neon" / "data" / "carmenes_rvs.parquet"
    if carm_path.exists():
        cdf = pd.read_parquet(carm_path)
        tcol = infer_time_col(cdf.columns)
        scol = [c for c in cdf.columns if c.lower() in {"object", "karmn", "obj_id", "target", "star", "name"}][0]
        mjds_all = to_mjd(cdf[tcol])
        bulk_summaries["rv_neon_carmenes_dr1"] = {
            "n_stars": int(cdf[scol].nunique()),
            **summarize_mjd_series(mjds_all),
        }
        for star, sub in cdf.groupby(scol):
            summ = summarize_mjd_series(to_mjd(sub[tcol]))
            if summ:
                records.append({
                    "source": "rv_neon",
                    "star": str(star),
                    "instrument": "CARMENES",
                    "file": "rv_neon/data/carmenes_rvs.parquet",
                    "category": "bulk_opened_rv",
                    **summ,
                })

    # 3. Audit $PREV RV files (read-only!)
    prev_rv_nights = PREV / "results" / "rv_search" / "rv_nights.parquet"
    if prev_rv_nights.exists():
        pdf = pd.read_parquet(prev_rv_nights)
        # In $PREV rv_nights.parquet, t is BJD - 2457000 and night is integer JD
        pdf_mjd = pdf["t"].astype(float) + 2457000.0 - 2400000.5
        pdf = pdf.assign(_mjd=pdf_mjd)
        scol = "tic"
        icol = "source"
        mjds_all = to_mjd(pdf["_mjd"])
        bulk_summaries["PREV_rv_nights"] = {
            "n_stars": int(pdf[scol].nunique()),
            "sources": pdf["source"].value_counts().to_dict(),
            "columns": list(pdf.columns),
            **(summarize_mjd_series(mjds_all) or {}),
        }
        for (tic, src), sub in pdf.groupby([scol, icol]):
            summ = summarize_mjd_series(to_mjd(sub["_mjd"]))
            if summ:
                records.append({
                    "source": "PREV",
                    "star": f"TIC {tic}",
                    "instrument": str(src).upper(),
                    "file": "$PREV/results/rv_search/rv_nights.parquet",
                    "category": "prev_searched_rv",
                    **summ,
                })

    # $PREV/data/rv/followup (these are post-MJD 59620 holdout ESO & DACE files opened in $PREV!)
    followup_dir = PREV / "data" / "rv" / "followup"
    tic_coords = {}
    rv_targets_csv = PREV / "results" / "rv_targets.csv"
    if rv_targets_csv.exists():
        tdf = pd.read_csv(rv_targets_csv, usecols=["tic", "ra", "dec", "harps_name"])
        for _, r in tdf.iterrows():
            tic_coords[str(int(r["tic"]))] = (float(r["ra"]), float(r["dec"]), str(r["harps_name"]))

    from astropy.time import Time

    for inst_sub in ["harps", "espresso"]:
        sub_dir = followup_dir / inst_sub
        if not sub_dir.exists():
            continue
        for tic_dir in sorted(sub_dir.iterdir()):
            if not tic_dir.is_dir():
                continue
            tic_str = tic_dir.name
            hdr_files = sorted(tic_dir.glob("ADP.*.hdr.gz"))
            if not hdr_files:
                continue
            iso_dates = []
            for hf in hdr_files:
                m = re.match(r"ADP\.(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d+)", hf.name)
                if m:
                    iso_dates.append(m.group(1))
            if not iso_dates:
                continue
            mjds = Time(iso_dates, format="isot", scale="utc").mjd
            summ = summarize_mjd_series(mjds)
            if summ:
                ra, dec, hname = tic_coords.get(tic_str, (np.nan, np.nan, ""))
                records.append({
                    "source": "PREV_followup",
                    "star": f"TIC {tic_str}" + (f" ({hname})" if hname and hname != "nan" else ""),
                    "instrument": inst_sub.upper(),
                    "file": f"$PREV/data/rv/followup/{inst_sub}/{tic_str}/ ({len(hdr_files)} hdr.gz)",
                    "category": "opened_eso_hdr",
                    "ra_deg": ra,
                    "dec_deg": dec,
                    **summ,
                })

    dace_sub = followup_dir / "dace"
    if dace_sub.exists():
        for fp in sorted(dace_sub.glob("*.csv.gz")):
            try:
                df = pd.read_csv(fp, low_memory=False)
            except Exception:
                continue
            if len(df) == 0:
                continue
            tcol = infer_time_col(df.columns)
            if tcol is None:
                continue
            tic_str = fp.name.replace(".csv.gz", "")
            ra, dec, hname = tic_coords.get(tic_str, (np.nan, np.nan, ""))
            icol = next((c for c in df.columns if c.lower() in {"ins_name", "instrument", "instrument_name", "inst"}), None)
            if icol and df[icol].dropna().nunique() > 0:
                for iv, sub in df.groupby(df[icol].fillna("UNKNOWN").astype(str)):
                    summ = summarize_mjd_series(to_mjd(sub[tcol]))
                    if summ:
                        records.append({
                            "source": "PREV_followup_dace",
                            "star": f"TIC {tic_str}" + (f" ({hname})" if hname and hname != "nan" else ""),
                            "instrument": iv.upper(),
                            "file": f"$PREV/data/rv/followup/dace/{fp.name}",
                            "category": "opened_dace_rv",
                            "ra_deg": ra,
                            "dec_deg": dec,
                            **summ,
                        })
            else:
                summ = summarize_mjd_series(to_mjd(df[tcol]))
                if summ:
                    records.append({
                        "source": "PREV_followup_dace",
                        "star": f"TIC {tic_str}" + (f" ({hname})" if hname and hname != "nan" else ""),
                        "instrument": "DACE_MIXED",
                        "file": f"$PREV/data/rv/followup/dace/{fp.name}",
                        "category": "opened_dace_rv",
                        "ra_deg": ra,
                        "dec_deg": dec,
                        **summ,
                    })

    # $PREV/data/rv/harps.parquet summary (2003-2016 ESO QI 416)
    prev_harps = PREV / "data" / "rv" / "harps.parquet"
    if prev_harps.exists():
        hdf = pd.read_parquet(prev_harps, columns=[c for c in pd.read_parquet(prev_harps, columns=None).columns[:6]] if False else None)
        tcol = infer_time_col(hdf.columns)
        mjds = to_mjd(hdf[tcol]) if tcol else np.array([])
        bulk_summaries["PREV_harps_qi416_catalog"] = {
            "n_rows": int(len(hdf)),
            "columns": list(hdf.columns),
            **(summarize_mjd_series(mjds) or {}),
        }

    # $PREV/results/rv_search/later_eso.csv (metadata/followup index)
    later_eso = PREV / "results" / "rv_search" / "later_eso.csv"
    if later_eso.exists():
        ldf = pd.read_csv(later_eso)
        bulk_summaries["PREV_later_eso_index"] = {
            "n_rows": int(len(ldf)),
            "n_tics": int(ldf["tic"].nunique()) if "tic" in ldf.columns else 0,
            "instruments": ldf["instrument_name"].value_counts().to_dict() if "instrument_name" in ldf.columns else {},
            **(summarize_mjd_series(to_mjd(ldf["t_min"])) if "t_min" in ldf.columns else {}),
        }

    # $PREV/provenance/eso-s1d-cache.csv
    s1d_cache = PREV / "provenance" / "eso-s1d-cache.csv"
    if s1d_cache.exists():
        sdf = pd.read_csv(s1d_cache)
        bulk_summaries["PREV_eso_s1d_cache"] = {
            "n_rows": int(len(sdf)),
            "targets_hint": sorted(set(str(x).split("/")[1] for x in sdf.iloc[:, 0].dropna() if "/" in str(x))),
        }

    out_df = pd.DataFrame(records)
    out_csv = OUT_DIR / "prior_opened_exposures.csv"
    out_df.to_csv(out_csv, index=False)

    # Specifically summarize ALL previously opened post-2022 HARPS and ALL NIRPS rows
    post2022_harps = out_df[
        (out_df["instrument"].str.contains("HARPS", na=False))
        & (~out_df["instrument"].str.contains("HARPS-N|HARPN", na=False))
        & (out_df["n_post2022"] > 0)
    ].copy()
    all_nirps = out_df[out_df["instrument"].str.contains("NIRPS", na=False)].copy()
    post2022_all = out_df[out_df["n_post2022"] > 0].copy()

    post2022_harps.to_csv(OUT_DIR / "prior_opened_harps_post2022.csv", index=False)
    all_nirps.to_csv(OUT_DIR / "prior_opened_nirps.csv", index=False)

    summary = {
        "total_opened_series_rows": int(len(out_df)),
        "by_source": out_df["source"].value_counts().to_dict() if len(out_df) else {},
        "by_instrument": out_df["instrument"].value_counts().to_dict() if len(out_df) else {},
        "post2022_total_series": int(len(post2022_all)),
        "post2022_harps_series": int(len(post2022_harps)),
        "post2022_harps_stars": sorted(post2022_harps["star"].unique().tolist()),
        "nirps_opened_series": int(len(all_nirps)),
        "nirps_opened_stars": sorted(all_nirps["star"].unique().tolist()),
        "bulk_summaries": bulk_summaries,
    }
    with open(OUT_DIR / "prior_opened_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("=== PRIOR EXPOSURE AUDIT COMPLETE ===")
    print(json.dumps(summary, indent=2))
    print("\n--- Previously Opened Post-2022 HARPS ---")
    if len(post2022_harps):
        print(post2022_harps[["source", "star", "instrument", "n_nights", "min_mjd", "max_mjd", "n_nights_post2022", "file"]].to_string(index=False))
    else:
        print("NONE")
    print("\n--- Previously Opened NIRPS ---")
    if len(all_nirps):
        print(all_nirps[["source", "star", "instrument", "n_nights", "min_mjd", "max_mjd", "n_nights_post2022", "file"]].to_string(index=False))
    else:
        print("NONE")


if __name__ == "__main__":
    main()
