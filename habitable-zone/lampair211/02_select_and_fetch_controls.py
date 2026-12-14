"""Step 2: Deterministically select same-plate non-target dwarf controls by metadata only and fetch FITS.

Selection uses ONLY non-RV metadata from lampair211/cache/four_plates_catalogue_meta.csv.gz:
- Cohort A (P1-P2 same-spectrograph SPID=6 repeats): all repeats with min(snri) >= 18
- Cohort B1 (P3-P4 same-spectrograph SPID=2 dM repeats): all dM repeats with min(snri) >= 35
- Cohort B2 (P3-P4 same-spectrograph SPID=2 K-dwarf repeats): top 10 K dwarfs (min snri >= 80) nearest fiber 189
- Cohort C (Cross-field KII<->HD multi-plate repeats): all 3-plate and 4-plate repeats with min(snri) >= 20,
  plus any 4-plate dM repeat with min(snri) >= 10
- Cohort D (P1-P2 all-SPID dM repeats): all dM repeats with min(snri) >= 25

Strictly enforces sep_arcsec > 360.0, uid != target, obsid not in target.
Rate-limited to <= 0.90 req/s (1.12 s delay), gzipped cache well below 80 MB.
"""
import gzip
import hashlib
import io
import json
import shutil
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

OUT_DIR = Path("lampair211")
CACHE_DIR = OUT_DIR / "cache"
FITS_DIR = CACHE_DIR / "fits"
FITS_DIR.mkdir(parents=True, exist_ok=True)

TARGET_UID = "G16333774512303"
TARGET_OBSIDS = {627806052, 714406052, 980002189, 995602189}
BASE_URL = "https://www.lamost.org/dr12/v2.0/spectrum/fits/{obsid}"


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def select_controls(cat: pd.DataFrame) -> pd.DataFrame:
    assert (cat["sep_arcsec"] > 360.0).all()
    assert not (cat["uid"] == TARGET_UID).any()
    assert not cat["obsid"].isin(TARGET_OBSIDS).any()

    p1 = cat[cat["plate_tag"] == "P1"]
    p2 = cat[cat["plate_tag"] == "P2"]
    p3 = cat[cat["plate_tag"] == "P3"]
    p4 = cat[cat["plate_tag"] == "P4"]

    selected_roles: dict[int, set[str]] = {}

    def add_obsids(obsids, role):
        for o in obsids:
            o = int(o)
            selected_roles.setdefault(o, set()).add(role)

    # Cohort A: P1-P2 SPID=6 repeats, min snri >= 18
    m12 = p1.merge(p2, on="uid", suffixes=("_1", "_2"))
    sp6 = m12[(m12["spid_1"] == 6) & (m12["spid_2"] == 6) & (m12[["snri_1", "snri_2"]].min(axis=1) >= 18.0)]
    add_obsids(sp6["obsid_1"], "A_P1P2_sp6")
    add_obsids(sp6["obsid_2"], "A_P1P2_sp6")

    # Cohort B1: P3-P4 SPID=2 dM repeats, min snri >= 35
    m34 = p3.merge(p4, on="uid", suffixes=("_3", "_4"))
    sp2_dm = m34[
        (m34["spid_3"] == 2)
        & (m34["spid_4"] == 2)
        & m34["subclass_3"].astype(str).str.startswith("dM")
        & (m34[["snri_3", "snri_4"]].min(axis=1) >= 35.0)
    ]
    add_obsids(sp2_dm["obsid_3"], "B1_P3P4_sp2_dM")
    add_obsids(sp2_dm["obsid_4"], "B1_P3P4_sp2_dM")

    # Cohort B2: P3-P4 SPID=2 K-dwarf repeats, min snri >= 80, top 10 nearest fiber 189
    sp2_k = m34[
        (m34["spid_3"] == 2)
        & (m34["spid_4"] == 2)
        & m34["subclass_3"].astype(str).str.startswith("K")
        & (m34[["snri_3", "snri_4"]].min(axis=1) >= 80.0)
    ].copy()
    sp2_k["dfib"] = np.abs(sp2_k["fiberid_3"] - 189)
    sp2_k = sp2_k.sort_values(["dfib", "snri_3"], ascending=[True, False]).head(10)
    add_obsids(sp2_k["obsid_3"], "B2_P3P4_sp2_K")
    add_obsids(sp2_k["obsid_4"], "B2_P3P4_sp2_K")

    # Cohort C: Cross-field (KII & HD) 3-plate and 4-plate repeats (min snri >= 20, or 4-plate dM >= 10)
    piv = cat.pivot_table(index="uid", columns="plate_tag", values="obsid", aggfunc="count", fill_value=0)
    for t in ["P1", "P2", "P3", "P4"]:
        if t not in piv.columns:
            piv[t] = 0
    has = (piv > 0).astype(int)
    n_plates = has[["P1", "P2", "P3", "P4"]].sum(axis=1)
    is_cross = ((has["P1"] + has["P2"]) > 0) & ((has["P3"] + has["P4"]) > 0)
    cross_uids = has[is_cross & (n_plates >= 3)].index
    sub_c = cat[cat["uid"].isin(cross_uids)]
    agg_c = sub_c.groupby("uid").agg(
        n=("plate_tag", "nunique"),
        min_snri=("snri", "min"),
        is_dm=("subclass", lambda s: any(str(x).startswith("dM") for x in s)),
    )
    keep_c = agg_c[(agg_c["min_snri"] >= 20.0) | ((agg_c["n"] == 4) & agg_c["is_dm"] & (agg_c["min_snri"] >= 10.0))].index
    add_obsids(cat[cat["uid"].isin(keep_c)]["obsid"], "C_cross_3or4plate")

    # Cohort D: All remaining P1-P2 dM repeats with min snri >= 25
    m12_dm = m12[
        m12["subclass_1"].astype(str).str.startswith("dM")
        & (m12[["snri_1", "snri_2"]].min(axis=1) >= 25.0)
    ]
    add_obsids(m12_dm["obsid_1"], "D_P1P2_allsp_dM")
    add_obsids(m12_dm["obsid_2"], "D_P1P2_allsp_dM")

    sel = cat[cat["obsid"].isin(selected_roles.keys())].copy()
    sel["cohorts"] = [",".join(sorted(selected_roles[int(o)])) for o in sel["obsid"]]
    sel = sel.sort_values(["plate_tag", "spid", "fiberid", "obsid"]).reset_index(drop=True)
    return sel


def _f(val):
    try:
        return float(val)
    except (TypeError, ValueError):
        return np.nan


def _i(val):
    try:
        return int(val)
    except (TypeError, ValueError):
        return -1


def extract_header_fields(fits_bytes: bytes) -> dict:
    with fits.open(io.BytesIO(fits_bytes)) as hdul:
        h = hdul[0].header
        return {
            "hdr_obsid": _i(h.get("OBSID", -1)),
            "hdr_planid": str(h.get("PLANID", "")),
            "hdr_lmjd": _i(h.get("LMJD", -1)),
            "hdr_spid": _i(h.get("SPID", -1)),
            "hdr_fiberid": _i(h.get("FIBERID", -1)),
            "date_obs": str(h.get("DATE-OBS", "")),
            "date_beg": str(h.get("DATE-BEG", "")),
            "date_end": str(h.get("DATE-END", "")),
            "exptime": _f(h.get("EXPTIME", np.nan)),
            "helio": bool(h.get("HELIO", False)),
            "helio_rv": _f(h.get("HELIO_RV", np.nan)),
            "vacuum": bool(h.get("VACUUM", False)),
            "z_hdr": _f(h.get("Z", np.nan)),
            "z_err_hdr": _f(h.get("Z_ERR", np.nan)),
            "seeing": _f(h.get("SEEING", np.nan)),
            "temp_fp": _f(h.get("TEMP_FP", np.nan)),
            "tempccdr": _f(h.get("TEMPCCDR", np.nan)),
            "tempccdb": _f(h.get("TEMPCCDB", np.nan)),
            "skychi2": _f(h.get("SKYCHI2", np.nan)),
            "slit_mod": str(h.get("SLIT_MOD", "")),
            "fib_mask_hdr": _i(h.get("FIB_MASK", -1)),
            "naxis1": _i(h.get("NAXIS1", -1)),
        }


def main():
    cat = pd.read_csv(CACHE_DIR / "four_plates_catalogue_meta.csv.gz")
    sel = select_controls(cat)
    print(f"Selected {len(sel)} unique control spectra across {sel['uid'].nunique()} unique stars", flush=True)
    print(sel.groupby("plate_tag").size().to_string(), flush=True)

    receipts = []
    hdr_rows = []
    total_bytes = 0

    with requests.Session() as sess:
        sess.headers["User-Agent"] = "lampair211-calibrator/1.0 (scientific-research)"
        last_req_t = 0.0
        for idx, row in sel.iterrows():
            obsid = int(row["obsid"])
            assert obsid not in TARGET_OBSIDS
            gz_path = FITS_DIR / f"{obsid}.fits.gz"
            url = BASE_URL.format(obsid=obsid)

            if gz_path.exists():
                raw_fits = gzip.decompress(gz_path.read_bytes())
                rec = {
                    "obsid": obsid,
                    "url": url,
                    "cached": True,
                    "bytes_fits": len(raw_fits),
                    "sha256_fits": sha256_bytes(raw_fits),
                    "sha256_gz": sha256_bytes(gz_path.read_bytes()),
                }
            else:
                # Enforce <= 0.89 req/s (>= 1.12 s between requests)
                dt = time.monotonic() - last_req_t
                if last_req_t > 0 and dt < 1.12:
                    time.sleep(1.12 - dt)
                t0 = datetime.now(timezone.utc).isoformat()
                last_req_t = time.monotonic()
                resp = sess.get(url, timeout=60)
                resp.raise_for_status()
                payload = resp.content
                t1 = datetime.now(timezone.utc).isoformat()
                # LAMOST spectrum/fits endpoint returns gzipped or plain FITS
                if payload[:2] == b"\x1f\x8b":
                    raw_fits = gzip.decompress(payload)
                    gz_bytes = payload
                else:
                    raw_fits = payload
                    gz_bytes = gzip.compress(raw_fits, compresslevel=6)
                gz_path.write_bytes(gz_bytes)
                total_bytes += len(payload)
                rec = {
                    "obsid": obsid,
                    "url": url,
                    "cached": False,
                    "http_status": resp.status_code,
                    "bytes_transfer": len(payload),
                    "bytes_fits": len(raw_fits),
                    "sha256_fits": sha256_bytes(raw_fits),
                    "sha256_gz": sha256_bytes(gz_bytes),
                    "utc_start": t0,
                    "utc_end": t1,
                }
                if (idx + 1) % 20 == 0 or (idx + 1) == len(sel):
                    print(f"  Fetched {idx + 1}/{len(sel)} (transfer {total_bytes / 1e6:.2f} MB)", flush=True)

            hinfo = extract_header_fields(raw_fits)
            assert hinfo["hdr_obsid"] == obsid, f"OBSID mismatch {obsid} vs {hinfo['hdr_obsid']}"
            assert hinfo["hdr_planid"] == row["planid"]
            assert hinfo["hdr_lmjd"] == int(row["lmjd"])
            hdr_rows.append(hinfo)
            receipts.append(rec)

    hdr_df = pd.DataFrame(hdr_rows)
    manifest = pd.concat([sel.reset_index(drop=True), hdr_df.reset_index(drop=True)], axis=1)
    manifest["sha256_fits"] = [r["sha256_fits"] for r in receipts]
    manifest.to_csv(CACHE_DIR / "control_manifest.csv", index=False)

    # Verify cache size < 80 MB and free disk >= 12.3 GiB
    cache_bytes = sum(p.stat().st_size for p in CACHE_DIR.rglob("*") if p.is_file())
    free_gib = shutil.disk_usage(".").free / (1024**3)

    meta_out = {
        "n_spectra": len(manifest),
        "n_unique_stars": int(manifest["uid"].nunique()),
        "total_transfer_bytes": int(total_bytes),
        "cache_total_bytes": int(cache_bytes),
        "cache_total_mb": round(cache_bytes / (1024**2), 3),
        "disk_free_gib": round(free_gib, 3),
        "min_sep_target_arcsec": float(manifest["sep_arcsec"].min()),
        "selection_rules": {
            "A_P1P2_sp6": "P1 & P2 repeats with spid=6 on both plates, min(snri) >= 18",
            "B1_P3P4_sp2_dM": "P3 & P4 repeats with spid=2 on both plates, subclass startswith dM, min(snri) >= 35",
            "B2_P3P4_sp2_K": "P3 & P4 repeats with spid=2 on both plates, subclass startswith K, min(snri) >= 80, top 10 nearest fiber 189",
            "C_cross_3or4plate": "Cross-field (KII & HD) 3- or 4-plate repeats with min(snri) >= 20 (or 4-plate dM >= 10)",
            "D_P1P2_allsp_dM": "P1 & P2 dM repeats across any spid with min(snri) >= 25",
            "exclusion": "Strict sep > 360 arcsec from target, uid != target, obsid not in target; NO RV/z used in selection",
        },
        "receipts": receipts,
    }
    (CACHE_DIR / "fetch_receipts.json").write_text(json.dumps(meta_out, indent=2) + "\n")

    print(f"\nDONE: {len(manifest)} spectra ({manifest['uid'].nunique()} stars)")
    print(f"Transfer: {total_bytes/1e6:.2f} MB | Cache: {cache_bytes/1e6:.2f} MB (< 80 MB) | Disk free: {free_gib:.2f} GiB (>= 12.3 GiB)")
    assert cache_bytes < 80 * 1024 * 1024, "Cache exceeded 80 MB!"
    assert free_gib >= 12.3, "Disk free fell below 12.3 GiB!"


if __name__ == "__main__":
    main()
