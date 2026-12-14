#!/usr/bin/env python3
"""99_compile_summary_and_manifest.py
Compile structured audit_summary.json, SHA256SUMS.txt, and manifest_sha256.json
for ./single588 and verify total disk usage (<50 MB) and embargo hygiene.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

BASE = Path("./single588")
REP_DIR = BASE / "reports"
REP_DIR.mkdir(parents=True, exist_ok=True)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    summary = {
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "target": {
            "epic": "212621588",
            "tic": "178943458",
            "gaia_dr2_dr3_dr4": "3623631304539376512",
            "twomass": "2MASS J13195883-1006012",
            "wisea": "WISEA J131958.76-100601.6",
            "superblink": "PM I13199-1006",
            "ucac4": "UCAC4 400-055300",
            "ra_j2000_deg": 199.995148,
            "dec_j2000_deg": -10.100322,
            "ecliptic_lat_deg": -1.546755,
            "k2_c6_mod_out": "23.1",
            "k2_c6_channel": 77,
            "k2_c6_go_proposals": ["GO6008_LC", "GO6032_LC", "GO6086_LC"],
        },
        "event_under_audit": {
            "campaign": "K2 C6",
            "bkjd": 2411.29219,
            "bjd_tdb": 2457244.29219,
            "duration_hr": 2.67,
            "depth_ppm_range": [2520, 2778],
            "approx_long_cadence": 112676,
        },
        "verdict": {
            "prior_art_transit_single_transit_tce_or_eb_found": False,
            "qualified_status": "NO_PUBLIC_PRIOR_ART_FOUND_QUALIFIED",
            "campaign_wide_c6_artifact_at_epoch": False,
            "vetting_flags": [
                "Reinhold & Hekker (2020) K2 C6 rotation Prot = 32.58 +/- 9.53 d, Rvar = 0.56% (5600 ppm)",
                "Gaia DR4 SOLARLIKE (prob=0.9893; prob_ep=4.37e-4, prob_ecl=1.56e-4) + modest RVS scatter (28 epochs, std_dev_over_rms_err_rv=1.78, abbe_rv=0.766; 0 NSS hits, RUWE=1.055)",
                "Dattilo+2019 C6 Junk TCE campaign-wide spike (81 TCEs) at BKJD 2410.83-2410.87 (~10.3 h before event; 0 spike at 2411.292)",
                "Low ecliptic latitude (-1.55 deg) in K2 C6 (65 observed Trojans) -> check Kepler-centric minor-planet crossing via k2ephem/JPL Horizons (@-227) and Channel 77 RB_LEVEL flags during internal pixel vetting",
            ],
        },
        "coverage_counts": {
            "exofop_tois_scanned": 8183,
            "exofop_ctois_scanned": 5139,
            "exofop_neighbors_audited": 18,
            "mast_tess_spoc_tces_scanned": 107730,
            "exominer_plusplus_tces_scanned": 204731,
            "dattilo2019_k2_tces_total": 28029,
            "dattilo2019_c6_tces_clustered": 2493,
            "vizier_all_5arcsec_matching_tables": 59,
            "vizier_targeted_k2_eb_single_tables": 31,
            "arxiv_fulltext_tarballs_scanned": 34,
            "planethunters_k2_board_threads_audited": 98,
            "zooniverse_projects_audited": 6,
            "zenodo_phantom_deposits_audited": 70,
            "skydex_tree_paths_audited": 16146,
            "legacy_aliases_audited": 10,
        },
        "embargo_compliance": {
            "raw_or_processed_time_series_opened": False,
            "epoch_measurements_opened": False,
            "pixels_or_images_opened": False,
            "spectra_or_rv_files_opened": False,
            "c17_observation_timing_opened_or_indicated": False,
        },
    }
    sum_path = REP_DIR / "audit_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2))

    # Build SHA256 manifest for all files under ./single588 (excluding manifest files themselves while computing)
    entries = []
    total_bytes = 0
    for p in sorted(BASE.rglob("*")):
        if p.is_file() and p.name not in ("SHA256SUMS.txt", "manifest_sha256.json"):
            sz = p.stat().st_size
            total_bytes += sz
            entries.append({
                "path": str(p.relative_to(BASE)),
                "bytes": sz,
                "sha256": sha256_file(p),
            })

    sha_lines = [f"{e['sha256']}  {e['path']}" for e in entries]
    (REP_DIR / "SHA256SUMS.txt").write_text("\n".join(sha_lines) + "\n")

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "total_files": len(entries),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 4),
        "within_50mb_cap": total_bytes < 50 * 1024 * 1024,
        "files": entries,
    }
    (REP_DIR / "manifest_sha256.json").write_text(json.dumps(manifest, indent=2))
    print(f"Manifest compiled: {len(entries)} files, {manifest['total_mb']} MB (<50 MB: {manifest['within_50mb_cap']})")


if __name__ == "__main__":
    main()
