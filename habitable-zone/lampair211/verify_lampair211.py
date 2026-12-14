"""Standalone verification suite for ./lampair211/.

Checks:
1. Frozen design_log.json and lamost_engine.py SHA-256 seals.
2. Read-only target FITS SHA-256 match against .fits.meta receipts.
3. Strict control exclusion (> 360 arcsec, zero target UID/OBSID leakage).
4. Exact 1-to-1 match of values_lampair211.parquet on (group, seed, sample) with
   src/epic211_sb_physics.posterior(), zero NaNs/infs.
5. Resource compliance (cache < 80 MB, free disk >= 12.3 GiB).
6. SHA256SUMS.txt integrity across all deliverables.
7. Zero machine-specific paths in all documented scripts, markdown, JSON, and text files.
"""
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path("src").resolve()))
import epic211_sb_physics as sbp

ROOT = Path("lampair211")
CACHE = ROOT / "cache"
RES = ROOT / "results"
LAM_DIR = Path("external_pixels/211904757/extra/lamost")
TARGET_OBSIDS = {627806052, 714406052, 980002189, 995602189}
TARGET_UID = "G16333774512303"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    # 1. Design & engine seals
    seal = (ROOT / "design_log.sha256").read_text().split()[0]
    assert sha256_file(ROOT / "design_log.json") == seal, "design_log.json seal mismatch!"
    design = json.loads((ROOT / "design_log.json").read_text())
    assert sha256_file(Path(design["engine_file"])) == design["engine_sha256"], "lamost_engine.py seal mismatch!"
    print("[PASS] Frozen design_log.json & lamost_engine.py seals verified.")

    # 2. Target FITS hashes vs .fits.meta
    tsum = json.loads((RES / "target_measurement_summary.json").read_text())
    for o in sorted(TARGET_OBSIDS):
        meta = json.loads((LAM_DIR / f"{o}.fits.meta").read_text())
        h = sha256_file(LAM_DIR / f"{o}.fits")
        assert h == meta["sha256"] == tsum["target_fits_sha256"][str(o)]
    print("[PASS] All 4 read-only target FITS SHA-256 hashes verified.")

    # 3. Control exclusion check
    for csv_name in ["four_plates_catalogue_meta.csv.gz", "four_plates_mstellar_meta.csv.gz", "control_manifest.csv"]:
        df = pd.read_csv(CACHE / csv_name)
        assert (df["sep_arcsec"] > 360.0).all(), f"Proximity violation in {csv_name}"
        assert not (df["uid"] == TARGET_UID).any(), f"Target UID in {csv_name}"
        assert not df["obsid"].isin(TARGET_OBSIDS).any(), f"Target OBSID in {csv_name}"
    print("[PASS] All control catalogs & manifests strictly > 360 arcsec from target with zero target leakage.")

    # 4. Exact 1-to-1 parquet match
    z = sbp.posterior()
    pq = pd.read_parquet(RES / "values_lampair211.parquet")
    assert len(pq) == len(z) == 267022
    assert (pq["group"].values == z["group"].values).all()
    assert (pq["seed"].values == z["seed"].values).all()
    assert (pq["sample"].values == z["sample"].values).all()
    num_cols = [c for c in pq.columns if c not in ("group", "seed", "sample")]
    for c in num_cols:
        assert np.all(np.isfinite(pq[c].to_numpy())), f"Non-finite values in {c}"
    print(f"[PASS] values_lampair211.parquet matches posterior 1-to-1 ({len(pq)} rows, {len(num_cols)} finite numeric cols).")

    # 5. Resource compliance
    cache_mb = sum(p.stat().st_size for p in CACHE.rglob("*") if p.is_file()) / (1024 ** 2)
    free_gib = shutil.disk_usage(".").free / (1024 ** 3)
    assert cache_mb < 80.0, f"Cache {cache_mb:.2f} MB >= 80 MB"
    assert free_gib >= 12.3, f"Disk free {free_gib:.2f} GiB < 12.3 GiB"
    print(f"[PASS] Resource limits: cache={cache_mb:.2f} MB (< 80 MB), disk free={free_gib:.2f} GiB (>= 12.3 GiB).")

    # 6. SHA256SUMS.txt
    lines = [ln.strip() for ln in (ROOT / "SHA256SUMS.txt").read_text().splitlines() if ln.strip()]
    for ln in lines:
        h_exp, rel = ln.split("  ", 1)
        assert sha256_file(Path(rel)) == h_exp, f"SHA256 mismatch for {rel}"
    print(f"[PASS] SHA256SUMS.txt verified ({len(lines)} files).")

    # 7. Zero machine paths in text deliverables
    bad_pat = re.compile(r"(/Users/|/home/|/System/|/Volumes/|theosteiger)")
    hits = []
    for p in ROOT.rglob("*"):
        if p.is_file() and p.suffix in {".md", ".json", ".py", ".txt", ".csv", ".sha256"}:
            if p.name == "verify_lampair211.py":
                continue
            txt = p.read_text(errors="ignore")
            if bad_pat.search(txt):
                hits.append(p.as_posix())
    assert not hits, f"Machine path found in: {hits}"
    print("[PASS] Zero machine paths found in all lampair211 text/code/metadata files.")
    print("ALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
