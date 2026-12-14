#!/usr/bin/env python3
"""
Compact relative-path replay runner for the EPIC 212609826 static imaging audit.

Usage:
  python3 replay.py           # Offline deterministic replay from saved raw_data/
  python3 replay.py --fetch   # Full online re-query & cutout download + analysis
  python3 replay.py --verify  # Verify registration & output SHA-256 checksums only
"""
import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent


def verify_sha256(manifest_path: Path) -> bool:
    ok = True
    n = 0
    for line in manifest_path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        expected, rel = line.split(None, 1)
        fp = BASE_DIR / rel
        if not fp.exists():
            print(f"[MISSING] {rel}")
            ok = False
            continue
        got = hashlib.sha256(fp.read_bytes()).hexdigest()
        if got != expected:
            print(f"[MISMATCH] {rel}: expected {expected[:12]} got {got[:12]}")
            ok = False
        n += 1
    if ok:
        print(f"[OK] Verified {n} files in {manifest_path.name}")
    return ok


def run_step(script_rel: str):
    cmd = [sys.executable, str(BASE_DIR / script_rel)]
    print(f"\n>>> Running {script_rel}")
    subprocess.run(cmd, cwd=str(BASE_DIR), check=True)


def main():
    ap = argparse.ArgumentParser(description="Replay EPIC 212609826 static imaging audit.")
    ap.add_argument("--fetch", action="store_true", help="Re-query public static archives and re-download cutouts")
    ap.add_argument("--verify", action="store_true", help="Verify SHA-256 manifests without re-running")
    args = ap.parse_args()

    # Always verify pre-registration lock first
    if not verify_sha256(BASE_DIR / "registration.sha256"):
        sys.exit(1)

    if args.verify:
        if not verify_sha256(BASE_DIR / "SHA256SUMS.txt"):
            sys.exit(1)
        return

    if args.fetch:
        run_step("scripts/01_query_archives_and_catalogs.py")
        run_step("scripts/01b_complete_catalog_queries.py")
        run_step("scripts/02_fetch_static_cutouts.py")
        run_step("scripts/02b_fetch_2mass_cutouts.py")

    run_step("scripts/03_empirical_psf_and_residuals.py")
    run_step("scripts/04_psf_injection_recovery.py")
    run_step("scripts/04b_subfwhm_psf_mismatch_stress.py")
    run_step("scripts/05_multiepoch_gaia_sed_audit.py")
    run_step("scripts/06_generate_plots_and_manifest.py")
    verify_sha256(BASE_DIR / "SHA256SUMS.txt")


if __name__ == "__main__":
    main()
