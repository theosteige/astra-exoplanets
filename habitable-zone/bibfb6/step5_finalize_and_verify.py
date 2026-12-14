#!/usr/bin/env python3
"""Step 5: Purge non-static table2 flare-timing files, write machine-readable audit_summary.json, compute & verify SHA-256 hashes."""
import glob
import hashlib
import json
import os
import shutil
from datetime import datetime, timezone
from audit_client import FORBIDDEN_SUBSTRINGS, TARGETS


def sha256_file(relpath):
    h = hashlib.sha256()
    with open(relpath, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    # 1. Purge J/ApJS/241/29/table2 individual flare timing files (non-static)
    purged = []
    for p in sorted(glob.glob("bibfb6/raw/vizier/J_ApJS_241_29_table2__*.tsv")):
        os.remove(p)
        purged.append(p)
    # Also remove temp test file if present
    for p in ("bibfb6/raw/vizier/test_get_single.tsv", "bibfb6/raw/vizier/test_heredoc.tsv", "bibfb6/raw/vizier/kic.tsv"):
        if os.path.exists(p):
            os.remove(p)
            purged.append(p)

    # Strip table2 from parsed/step4c_lamman_extra.json
    with open("bibfb6/parsed/step4c_lamman_extra.json") as f:
        s4c = json.load(f)
    for kic, tbls in list(s4c.get("yang_liu_2019", {}).items()):
        tbls.pop("J/ApJS/241/29/table2", None)
    with open("bibfb6/parsed/step4c_lamman_extra.json", "w") as f:
        json.dump(s4c, f, indent=2)

    # 2. Audit receipts.jsonl for compliance (hosts, rate limits, 429 handling, network bytes)
    receipts = []
    with open("bibfb6/receipts.jsonl") as f:
        for line in f:
            if line.strip():
                receipts.append(json.loads(line))

    hosts = {}
    status_counts = {}
    total_bytes = 0
    forbidden_hits = []
    http_429_hosts = set()
    retried_after_429 = False
    for r in receipts:
        h = r.get("host")
        u = (r.get("url") or "").lower()
        st = str(r.get("status"))
        hosts[h] = hosts.get(h, 0) + 1
        status_counts[st] = status_counts.get(st, 0) + 1
        total_bytes += int(r.get("bytes") or 0)
        for bad in FORBIDDEN_SUBSTRINGS:
            if bad in u:
                forbidden_hits.append((r.get("label"), r.get("url")))
        if st == "429":
            http_429_hosts.add(h)
        elif h in http_429_hosts and st != "SKIPPED_PRIOR_429":
            retried_after_429 = True

    # Verify latest saved_path hashes match receipts
    latest_receipt_by_path = {}
    for r in receipts:
        sp = r.get("saved_path")
        if sp:
            latest_receipt_by_path[sp] = r["sha256"]

    receipt_hash_checked = 0
    receipt_hash_mismatches = []
    for sp, expected_sha in sorted(latest_receipt_by_path.items()):
        if not os.path.exists(sp):
            continue  # purged non-static or scratch test file
        actual_sha = sha256_file(sp)
        receipt_hash_checked += 1
        if actual_sha != expected_sha:
            receipt_hash_mismatches.append({"path": sp, "expected": expected_sha, "actual": actual_sha})

    # 3. Build structured machine-readable audit_summary.json
    target_summaries = [
        {
            "kic": "9991488",
            "tic": "123227386",
            "gaia_dr3": "2119212833229703936",
            "tm": "2MASS J18441633+4658288",
            "hyp_periods_d": [58.063, 68.447],
            "hard_veto": False,
            "risk_tier": "HIGH",
            "prior_public_reports": [
                {
                    "source": "Zooniverse Planet Hunters TESS (project-7929)",
                    "identifier": "Subject 80964635 / Discussion 2630784 / Comment 4304570",
                    "created_utc": "2022-10-07T19:39:56.518Z",
                    "user": "safitoledo",
                    "summary": "Community single-dip note explicitly referencing TIC 123227386 / KIC 9991488 (No TOI).",
                    "evidence_path": "bibfb6/raw/zooniverse/planet-hunters-tess__TIC123227386.json",
                }
            ],
            "catalog_eb_koi_toi": {"kepler_eb": False, "koi": False, "toi": False, "gaia_eb": False, "dr25_ninv": 1, "dr25_fp": 0},
            "rotation_d": {"santos2019": 21.81, "santos2019_err": 1.61, "sph_ppm": 3519.7, "mcquillan2014": 22.084, "vsx_by": 21.997, "reinhold2023_acf": 22.21, "reinhold2023_gps": 27.76},
            "harmonic_flags": ["68.447 d is within 1-sigma of 3x Prot (65.43 +/- 4.83 d, Santos+2019; 3x ProtACF = 66.63 d)", "58.063 d is ~2.09x ProtGPS (27.76 d)"],
            "activity_flags": ["SIMBAD Er*/Ro*", "VSX BY", "Gaia DR3 VARIABLE (SOLAR_LIKE)", "117 flares in Yang+2017 (Amp=6448 ppm)", "39 flares in Yang&Liu2019"],
            "crowding": {"gaia_30arcsec_count": 5, "nearest_neighbor_arcsec": 13.53, "nearest_dG": 4.59, "tic_rcont": 0.0204},
            "multiplicity": {"ruwe": 1.039, "ipdfmp": 0, "nss": 0, "berger2020_ncomp": 0, "mathur2023_flbin": 0, "gcns_bin": 0, "robo_ao": "not_in_lamman2020"},
        },
        {
            "kic": "5442725",
            "tic": "122295332",
            "gaia_dr3": "2101386730386703104",
            "tm": "2MASS J19200933+4039453",
            "hyp_periods_d": [32.035],
            "hard_veto": False,
            "risk_tier": "MODERATE-HIGH",
            "prior_public_reports": [],
            "catalog_eb_koi_toi": {"kepler_eb": False, "koi": False, "toi": False, "gaia_eb": False, "dr25_ninv": 3, "dr25_fp": 0},
            "rotation_d": {"santos2019": 52.96, "santos2019_err": 4.74, "sph_ppm": 1461.4, "yangliu2019": 26.74, "reinhold2023_acf": 55.06, "reinhold2023_gps": 7.90},
            "harmonic_flags": ["4x ProtGPS (7.90 d) = 31.60 d (1.4% from 32.035 d); not a low harmonic of 52.96 d or 26.74 d"],
            "activity_flags": ["SIMBAD Er*/Ro*/PM*", "VSX ROT", "Gaia DR3 VARIABLE (SOLAR_LIKE)", "14 flares in Yang&Liu2019", "DR25 Ninv=3 inverted-LC false-alarm entries"],
            "crowding": {"gaia_30arcsec_count": 8, "nearest_neighbor_arcsec": 10.75, "nearest_dG": 6.12, "tic_rcont": 0.1428},
            "multiplicity": {"ruwe": 1.038, "ipdfmp": 0, "nss": 0, "berger2020_ncomp": 0, "mathur2023_flbin": 0, "gcns_bin": 0, "robo_ao": "Lamman+2020 NAO=0, NGaia=0"},
        },
        {
            "kic": "5002836",
            "tic": "121947405",
            "gaia_dr3": "2101253861280035200",
            "tm": "2MASS J19170558+4007235",
            "hyp_periods_d": [58.827],
            "hard_veto": False,
            "risk_tier": "MODERATE",
            "prior_public_reports": [],
            "catalog_eb_koi_toi": {"kepler_eb": False, "koi": False, "toi": False, "gaia_eb": False, "boyle2021_disk_echo_pval": 0.502},
            "rotation_d": {"santos2019": 23.56, "santos2019_err": 2.41, "sph_ppm": 364.3, "reinhold2023_acf": 52.18, "reinhold2023_gps": 30.27},
            "harmonic_flags": ["2x ProtGPS (30.27 d) = 60.54 d (2.9% from 58.827 d)", "2.5x ProtS19 (23.56 d) = 58.90 d (0.12% from 58.827 d)"],
            "activity_flags": ["SIMBAD Er*/Ro*/PM*", "102 flares in Boyle+2021", "44 flares in Yang&Liu2019", "Low spot Sph=364.3 ppm"],
            "crowding": {"gaia_30arcsec_count": 9, "nearest_neighbor_arcsec": 15.55, "nearest_dG": 7.18, "tic_rcont": 0.0455},
            "multiplicity": {"ruwe": 0.992, "ipdfmp": 0, "nss": 0, "berger2020_ncomp": 0, "mathur2023_flbin": 0, "gcns_bin": 0, "robo_ao": "Lamman+2020 NAO=0, NGaia=0", "note": "Gaia DR2->DR3 ID change (high PM 210 mas/yr)"},
        },
        {
            "kic": "7298281",
            "tic": "272374497",
            "gaia_dr3": "2077257054367690496",
            "tm": "2MASS J19451708+4251208",
            "hyp_periods_d": [42.874],
            "hard_veto": False,
            "risk_tier": "HIGH",
            "prior_public_reports": [],
            "catalog_eb_koi_toi": {"kepler_eb": False, "koi": False, "toi": False, "gaia_eb": False},
            "rotation_d": {"mcquillan2014": 49.092, "mcquillan2014_err": 11.233, "rper_ppm": 2837.8, "santos2019": 99.96, "sph_ppm": 2350.2, "reinhold2023_acf": 46.25, "reinhold2023_gps": 34.47},
            "harmonic_flags": ["42.874 d lies inside 1-sigma of McQuillan+2014 Prot (49.09 +/- 11.23 d) and between ProtGPS (34.47 d) and ProtACF (46.25 d)"],
            "activity_flags": ["SIMBAD PM*/Ro*", "Legacy V/133/kic erroneously listed giant (R*=117 R_sun); Gaia parallax proves M3.5-4 dwarf (R*=0.33 R_sun)", "Mathur+2023 flag=1 (grid-edge age)"],
            "crowding": {"gaia_30arcsec_count": 15, "nearest_neighbor_arcsec": 9.15, "nearest_dG": 1.60, "brighter_neighbors": ["KIC 7298300 at 24.85\" (dG=-0.72, RUWE=1.428)", "KIC 7298286 at 27.45\" (dG=-1.63, SIMBAD V* delta Sct)"], "uncal_kic_artifact": "KIC 7298273 at 4.97\" (absent in Gaia DR3/TIC/2MASS)", "tic_rcont": 0.4037},
            "multiplicity": {"ruwe": 1.091, "ipdfmp": 0, "nss": 0, "berger2020_ncomp": 0, "mathur2023_flbin": 0, "gcns_bin": 0, "robo_ao": "not_in_lamman2020", "note": "El-Badry+2021 row at 9.46\" belongs to background star KIC 7298291 (R=1.039 chance align)"},
        },
        {
            "kic": "10426116",
            "tic": "268384686",
            "gaia_dr3": "2085700165490356864",
            "tm": "2MASS J19555189+4733046",
            "hyp_periods_d": [90.335],
            "hard_veto": False,
            "risk_tier": "MODERATE-HIGH",
            "prior_public_reports": [],
            "catalog_eb_koi_toi": {"kepler_eb": False, "koi": False, "toi": False, "gaia_eb": False},
            "rotation_d": {"mcquillan2014": 41.289, "mcquillan2014_err": 0.712, "rper_ppm": 7509.5, "santos2019": 40.98, "santos2019_err": 3.97, "sph_ppm": 2058.8, "reinhold2013": 44.502, "reinhold2023_acf": 41.60, "reinhold2023_gps": 36.79},
            "harmonic_flags": ["2x Reinhold+2013 (44.502 d) = 89.004 d (1.5% from 90.335 d)", "2x Santos+2019 (40.98 +/- 3.97 d) = 81.96 +/- 7.94 d (~1.05 sigma)"],
            "activity_flags": ["SIMBAD Ro*", "VSX ROT (41.289 d)", "High spot amplitude Rper=7509 ppm"],
            "crowding": {"gaia_30arcsec_count": 15, "nearest_neighbor_arcsec": 9.09, "nearest_dG": 1.84, "tic_rcont": 0.1904},
            "multiplicity": {"ruwe": 0.972, "ipdfmp": 1, "nss": 0, "berger2020_ncomp": 0, "mathur2023_flbin": 0, "robo_ao": "not_in_lamman2020"},
        },
        {
            "kic": "11013072",
            "tic": "48031679",
            "gaia_dr3": "2119766853947817856",
            "tm": "2MASS J18474004+4833009",
            "hyp_periods_d": [113.459],
            "hard_veto": False,
            "risk_tier": "HIGH (SOFT VETO: 3x ROTATION HARMONIC)",
            "prior_public_reports": [],
            "catalog_eb_koi_toi": {"kepler_eb": False, "koi": False, "toi": False, "gaia_eb": False},
            "rotation_d": {"reinhold2023_acf": 37.87, "reinhold2023_gps": 42.81, "santos2019": 38.24, "santos2019_err": 2.47, "sph_ppm": 746.1, "mcquillan2014": 38.419, "reinhold2013": 37.085},
            "harmonic_flags": ["CRITICAL: 113.459 / 3 = 37.820 d matches 3x ProtACF (37.87 d -> 113.61 d) to 0.13% and sits inside 1-sigma of 3x Santos+2019 (114.72 +/- 7.41 d)"],
            "activity_flags": ["SIMBAD Ro*", "Moderate spot Sph=746.1 ppm"],
            "crowding": {"gaia_30arcsec_count": 3, "nearest_neighbor_arcsec": 11.63, "nearest_dG": 4.28, "tic_rcont": 0.0381},
            "multiplicity": {"ruwe": 1.004, "ipdfmp": 0, "nss": 0, "berger2020_ncomp": 0, "mathur2023_flbin": 0, "robo_ao": "not_in_lamman2020"},
        },
    ]

    # Disk usage & free space check
    dir_bytes = 0
    for root, dirs, files in os.walk("bibfb6"):
        for fn in files:
            dir_bytes += os.path.getsize(os.path.join(root, fn))
    free_bytes = shutil.disk_usage(".").free

    audit_summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "discovery_claim": False,
        "workspace_relpath": "bibfb6",
        "deliverables": {
            "report": "bibfb6/report.md",
            "summary": "bibfb6/audit_summary.json",
            "receipts": "bibfb6/receipts.jsonl",
            "checksums": "bibfb6/sha256sums.txt",
        },
        "compliance": {
            "forbidden_host_hits": forbidden_hits,
            "hosts_contacted": hosts,
            "http_status_counts": status_counts,
            "http_429_hosts": sorted(http_429_hosts),
            "retried_after_429": retried_after_429,
            "purged_non_static_files": purged,
            "network_bytes_total": total_bytes,
            "network_mb_total": round(total_bytes / (1024 * 1024), 3),
            "network_cap_mb": 180.0,
            "disk_bytes_bibfb6": dir_bytes,
            "disk_mb_bibfb6": round(dir_bytes / (1024 * 1024), 3),
            "disk_cap_mb": 15.0,
            "disk_free_gib": round(free_bytes / (1024 ** 3), 3),
            "disk_free_min_gib": 11.0,
            "receipt_files_hash_verified": receipt_hash_checked,
            "receipt_hash_mismatches": receipt_hash_mismatches,
        },
        "targets": target_summaries,
    }

    with open("bibfb6/audit_summary.json", "w") as f:
        json.dump(audit_summary, f, indent=2)

    # 4. Generate sha256sums.txt with strictly relative paths for ALL files in bibfb6/
    all_files = []
    for root, dirs, files in os.walk("bibfb6"):
        dirs.sort()
        for fn in sorted(files):
            rel = os.path.join(root, fn)
            if rel in ("bibfb6/sha256sums.txt", "bibfb6/.net_state.json"):
                continue
            all_files.append(rel)

    lines = []
    for rel in all_files:
        lines.append(f"{sha256_file(rel)}  {rel}")
    with open("bibfb6/sha256sums.txt", "w") as f:
        f.write("\n".join(lines) + "\n")

    # 5. Independently verify every single line in bibfb6/sha256sums.txt
    verified_ok = 0
    verified_fail = 0
    with open("bibfb6/sha256sums.txt") as f:
        for line in f:
            expected, rel = line.strip().split("  ", 1)
            assert not os.path.isabs(rel), f"Non-relative path in sha256sums.txt: {rel}"
            if sha256_file(rel) == expected:
                verified_ok += 1
            else:
                verified_fail += 1

    print(json.dumps({
        "forbidden_hits": len(forbidden_hits),
        "retried_after_429": retried_after_429,
        "network_mb": audit_summary["compliance"]["network_mb_total"],
        "disk_mb": audit_summary["compliance"]["disk_mb_bibfb6"],
        "disk_free_gib": audit_summary["compliance"]["disk_free_gib"],
        "receipt_files_verified": receipt_hash_checked,
        "receipt_mismatches": len(receipt_hash_mismatches),
        "sha256sums_verified_ok": verified_ok,
        "sha256sums_verified_fail": verified_fail,
        "purged_count": len(purged),
    }, indent=2))


if __name__ == "__main__":
    main()
