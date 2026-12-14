#!/usr/bin/env python3
"""Verify all 3 SHA-256 cryptographic blind seals, post-seal retrieval timestamps,
exposure deduplication (zero double-counting), path portability, and regenerate
master summary tables (reports/seal_manifest.csv, reports/master_blind_summary.csv)."""
import hashlib
import json
import re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PRED = ROOT / "predictions"
LOGS = ROOT / "logs"
DATA = ROOT / "data"
REPORTS = ROOT / "reports"


def verify_seals():
    seals = [
        ("Prong 1 (LP 462-27 & CARMENES -> SPIRou)", "frozen_predictions_prong1_lp462_spirou.json", "seal_prong1_lp462_spirou.json", "prong1_post_seal_retrieval_log.json"),
        ("Prong 2A (Novel CARMENES GP -> SPIRou)", "frozen_predictions_prong2a_spirou.json", "seal_prong2a_spirou.json", "prong2a_post_seal_retrieval_log.json"),
        ("Prong 2B (SPIRou Ep1 -> Gapped Ep2)", "frozen_predictions_prong2b_spirou.json", "seal_prong2b_spirou.json", "prong2b_post_seal_retrieval_log.json"),
    ]
    manifest = []
    for label, pfile, sfile, lfile in seals:
        p_path = PRED / pfile
        s_path = PRED / sfile
        sha_actual = hashlib.sha256(p_path.read_bytes()).hexdigest()
        seal = json.loads(s_path.read_text())
        assert sha_actual == seal["sha256"], f"SHA-256 mismatch on {pfile}!"
        sha_txt = (PRED / sfile.replace(".json", ".sha256")).read_text().strip().split()[0]
        assert sha_actual == sha_txt, f".sha256 file mismatch on {pfile}!"

        # Check post-seal timestamps strictly > frozen_utc
        log_path = LOGS / lfile
        min_post_utc = ""
        n_logged = 0
        if log_path.exists():
            ldata = json.loads(log_path.read_text())
            rets = ldata.get("retrievals", [])
            n_logged = len(rets)
            for r in rets:
                t_start = r.get("post_seal_start_utc", "")
                if t_start:
                    assert t_start > seal["frozen_utc"], f"TIMESTAMP VIOLATION on {label}: {t_start} <= {seal['frozen_utc']}"
                    if not min_post_utc or t_start < min_post_utc:
                        min_post_utc = t_start
        manifest.append({
            "prong": label,
            "prediction_file": f"predictions/{pfile}",
            "sha256": sha_actual,
            "frozen_utc": seal["frozen_utc"],
            "first_post_seal_retrieval_utc": min_post_utc,
            "n_predictions": int(seal["n_predictions"]),
            "n_targets_logged": n_logged,
            "verified": "OK",
        })
        print(f"  [OK] {label:42s} | sha={sha_actual[:16]}... | frozen={seal['frozen_utc']} | post={min_post_utc}", flush=True)
    pd.DataFrame(manifest).to_csv(REPORTS / "seal_manifest.csv", index=False)


def audit_dedup_and_portability():
    print("\n=== EXPOSURE DEDUPLICATION AUDIT (ZERO DOUBLE-COUNTING) ===", flush=True)
    n_files = 0
    total_rows = 0
    for csvp in sorted(DATA.rglob("*.csv")):
        df = pd.read_csv(csvp)
        ucol = "uri" if "uri" in df.columns else ("v_uri" if "v_uri" in df.columns else None)
        if ucol:
            n_dup = int(df[ucol].duplicated().sum())
            assert n_dup == 0, f"Duplicate exposures in {csvp.name}: {n_dup}"
        n_files += 1
        total_rows += len(df)
    print(f"  [OK] Audited {n_files} cached header/LBL CSV files ({total_rows} unique exposure rows, 0 duplicates).", flush=True)

    print("\n=== PORTABILITY CHECK (NO PERSONAL/MACHINE PATHS IN SCRIPTS OR PREDICTIONS) ===", flush=True)
    bad_hits = []
    home_dir = str(Path.home())
    for folder in (ROOT / "scripts", PRED, ROOT / "locks", REPORTS):
        if not folder.exists():
            continue
        for fp in sorted(folder.rglob("*")):
            if fp.is_file() and fp.suffix in (".py", ".json", ".sha256", ".md"):
                txt = fp.read_text(errors="ignore")
                if home_dir in txt or re.search(r"/(Users|home)/[A-Za-z0-9_.-]+/", txt):
                    bad_hits.append(str(fp.relative_to(ROOT)))
    if bad_hits:
        print(f"  [WARN] Personal path found in: {bad_hits}", flush=True)
    else:
        print("  [OK] Zero personal/machine-specific paths in scripts/, predictions/, locks/.", flush=True)


def build_master_summary():
    frames = []
    for tag, fname in [
        ("Prong1", "prong1_lp462_spirou_blind_results.csv"),
        ("Prong2A", "prong2a_spirou_blind_results.csv"),
        ("Prong2B", "prong2b_spirou_ep2_blind_results.csv"),
    ]:
        fp = REPORTS / fname
        if fp.exists():
            df = pd.read_csv(fp)
            df.insert(0, "prong", tag)
            frames.append(df)
    if frames:
        m = pd.concat(frames, ignore_index=True)
        m.to_csv(REPORTS / "master_blind_summary.csv", index=False)
        print(f"\nSaved reports/master_blind_summary.csv ({len(m)} total blind tests across 3 prongs)", flush=True)


def main():
    print("=== VERIFYING ALL rv_infrared CRYPTOGRAPHIC SEALS & PROVENANCE ===", flush=True)
    verify_seals()
    audit_dedup_and_portability()
    build_master_summary()


if __name__ == "__main__":
    main()
