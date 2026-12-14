#!/usr/bin/env python3
"""
Step 99 for ./bib771/:
1. Compile compact ./bib771/reports/audit_summary.json.
2. Verify zero bytecode, disk budget <= 40 MB, and C16-blind hygiene across ./bib771/data and ./bib771/reports.
3. Generate portable relative-path SHA256SUMS.txt and manifest_sha256.json under ./bib771/reports/.
"""
import hashlib
import json
import os
import re
from datetime import datetime, timezone

ROOT = "bib771"
REPORTS = os.path.join(ROOT, "reports")
os.makedirs(REPORTS, exist_ok=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_c16_hygiene():
    """Verify no C16 target coverage, GO16 proposals, or C16 BKJD epochs (3255-3355) leaked into data/reports."""
    c16_bkjd_re = re.compile(r"\b3(?:2[6-9]\d|3[0-4]\d)\.\d+")
    go16_re = re.compile(r"\bGO16\d{3}\b", re.I)
    camp16_cov_re = re.compile(r'"k2_campaign"\s*:\s*"[^"]*16[^"]*"', re.I)
    findings = []
    for sub in ("data", "reports"):
        sdir = os.path.join(ROOT, sub)
        if not os.path.isdir(sdir):
            continue
        for fn in sorted(os.listdir(sdir)):
            if fn in ("SHA256SUMS.txt", "manifest_sha256.json"):
                continue
            fp = os.path.join(sdir, fn)
            if not os.path.isfile(fp):
                continue
            txt = open(fp, errors="replace").read()
            if go16_re.search(txt):
                findings.append({"file": fp, "issue": "GO16_match", "matches": go16_re.findall(txt)[:5]})
            if camp16_cov_re.search(txt):
                findings.append({"file": fp, "issue": "k2_campaign_16_coverage"})
            # Ignore Gaia DR4 segments_end_time / Gaia BJD (Gaia uses JD-2455197.5, e.g. 3626.7, not 3260-3349)
            bk_hits = [m.group(0) for m in c16_bkjd_re.finditer(txt)]
            if bk_hits:
                findings.append({"file": fp, "issue": "possible_c16_bkjd_num", "matches": bk_hits[:5]})
    return findings


def build_summary():
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": {
            "epic": "211410771",
            "tic": "443965408",
            "gaia_dr2_dr3_dr4": "602102879587825536",
            "twomass": "2MASS J08400985+1148136",
            "simbad_main_id": "LP 485-39",
            "simbad_oid": 4002366,
            "other_aliases": [
                "NLTT 20009",
                "LSPM J0840+1148",
                "PM I08401+1148",
                "USNO-B1.0 1018-00173404",
                "AP J08400985+1148136",
                "LAMOST J084009.85+114813.5",
                "UCAC4 510-047878",
                "APASS 41723581",
                "SDSS DR9 1237670595477045332",
                "WISE J084009.73+114812.8",
                "Sp0840+1148",
                "ATO J130.0403+11.8034",
            ],
        },
        "evaluated_hypothesis": {
            "campaigns": ["C5", "C18"],
            "period_d": 35.21527764,
            "epoch_bkjd": 2329.472774,
            "epoch_btjd": 162.472774,
            "depth_ppm": 380.0,
            "c5_epochs_bkjd": [2329.472774, 2364.688052],
            "c18_epochs_bkjd": [3421.146381, 3456.361658],
        },
        "policy": "Strictly C16-blind, no arxiv.org, no MAST, no light curves/flux/images/spectra/RV/Gaia epochs, no validation claims.",
        "prior_art_verdict": {
            "k2_prior_art_matching_hypothesis": False,
            "c16_publication_prior_disclosure_encountered": False,
            "unrelated_tess_prior_records_found": [
                {
                    "type": "rejected_tess_spoc_tce",
                    "source": "ExoMiner++ (Valizadegan et al. 2025, J/AJ/170/287 & Zenodo 10.5281/zenodo.15466293)",
                    "uid": "443965408-1-S1-46",
                    "period_d": 47.36786652,
                    "epoch_btjd": 1499.003,
                    "duration_hr": 1.488,
                    "depth_ppm": 6269.547,
                    "n_transits": 2,
                    "exominer_plusplus_escore": 0.00704,
                    "exominer_plusplus_label": "FP",
                    "compatible_with_k2_hypothesis": False,
                },
                {
                    "type": "forum_single_event",
                    "source": "Zooniverse Planet Hunters TESS (discussion_id=2293422, Subject 71602205, Sector 45)",
                    "posted_utc": "2022-01-05T19:42:28Z",
                    "users": ["plphy", "spalfrenb"],
                    "reported_day_s45": 15.6,
                    "estimated_btjd": 2541.1027,
                    "identified_as": "Transit #2 (N=22, offset 9.6 min) of rejected TESS SPOC TCE 443965408-1-S1-46",
                    "compatible_with_k2_hypothesis": False,
                },
            ],
            "stellar_rotation_context_non_transit": {
                "reinhold_hekker_2020_c5_prot_d": 29.53,
                "reinhold_hekker_2020_c5_e_prot_d": 6.56,
                "gaia_dr4_vari_rotation_period_d": 37.439884,
                "gaia_dr4_vari_class": "SOLARLIKE (prob=0.9974)",
            },
            "k2_go_proposals_c5_c18_only": {
                "C5": ["GO5006", "GO5011", "GO5020", "GO5060", "GO5097"],
                "C18": ["GO18063", "GO18067", "GO18068"],
            },
        },
        "c16_hygiene_audit_findings": check_c16_hygiene(),
    }
    return summary


def main():
    summary = build_summary()
    with open(os.path.join(REPORTS, "audit_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    files = []
    total_bytes = 0
    bytecode_found = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames.sort()
        for fn in sorted(filenames):
            fp = os.path.join(dirpath, fn)
            rel = os.path.relpath(fp, ROOT)
            if fn.endswith((".pyc", ".pyo")) or "__pycache__" in fp:
                bytecode_found.append(rel)
            if rel in ("reports/SHA256SUMS.txt", "reports/manifest_sha256.json"):
                continue
            sz = os.path.getsize(fp)
            total_bytes += sz
            files.append({
                "path": rel,
                "bytes": sz,
                "sha256": sha256_file(fp),
            })

    mb = total_bytes / (1024 * 1024)
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "root": ROOT,
        "file_count": len(files),
        "total_bytes": total_bytes,
        "total_mb": round(mb, 4),
        "within_40mb_limit": mb <= 40.0,
        "bytecode_files_found": bytecode_found,
        "c16_hygiene_findings": summary["c16_hygiene_audit_findings"],
        "files": files,
    }

    with open(os.path.join(REPORTS, "manifest_sha256.json"), "w") as f:
        json.dump(manifest, f, indent=2)

    with open(os.path.join(REPORTS, "SHA256SUMS.txt"), "w") as f:
        for entry in files:
            f.write(f"{entry['sha256']}  {entry['path']}\n")

    print(
        f"Manifest generated: {len(files)} files, {mb:.3f} MB (<=40 MB: {mb <= 40.0}), "
        f"bytecode: {len(bytecode_found)}, c16_hygiene_findings: {len(summary['c16_hygiene_audit_findings'])}"
    )
    if summary["c16_hygiene_audit_findings"]:
        print("HYGIENE FINDINGS:", json.dumps(summary["c16_hygiene_audit_findings"], indent=2))


if __name__ == "__main__":
    main()
