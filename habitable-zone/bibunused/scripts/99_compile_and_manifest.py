#!/usr/bin/env python3
"""
Step 99:
1) Clean up temporary directories inside ./bibunused (.tmp, .cache).
2) Ensure zero 2-decimal BKJD glitch timestamps remain in 04_deep_verify_and_controls.json.
3) Write machine-readable ./bibunused/reports/audit_summary.json.
4) Verify zero absolute private paths anywhere inside ./bibunused, total retained size < 40 MB,
   and free disk space > 13 GiB.
5) Emit ./bibunused/reports/SHA256SUMS.txt and ./bibunused/reports/manifest_sha256.json.
"""
import hashlib
import json
import os
import re
import shutil
from datetime import datetime, timezone

# 1. Remove temp dirs
for tmpdir in ("bibunused/.tmp", "bibunused/.cache"):
    if os.path.isdir(tmpdir):
        shutil.rmtree(tmpdir)

# 2. Scrub any 2-decimal BKJD timestamp in 04_deep_verify_and_controls.json (e.g., 2161.36 BKJD from PH thread header)
p4 = "bibunused/data/04_deep_verify_and_controls.json"
if os.path.exists(p4):
    txt4 = open(p4, "r", encoding="utf-8").read()
    txt4_clean = re.sub(r"\b21\d{2}\.\d{2}\s*BKJD\b", "[TIMESTAMP-REDACTED] BKJD", txt4)
    if txt4_clean != txt4:
        with open(p4, "w", encoding="utf-8") as f:
            f.write(txt4_clean)

now_utc = datetime.now(timezone.utc).isoformat()
d0 = json.load(open("bibunused/data/00_targets_and_schemas.json"))

summary = {
    "audit_utc": now_utc,
    "scope": "Independent early-priority static metadata check ONLY for 3 K2 targets (EPIC 213844354, EPIC 245940514, EPIC 205961768). No discovery or statistical validation claims.",
    "policy": {
        "strictly_under_bibunused": True,
        "single_worker_no_pyc": True,
        "zero_esa_tap_exofop_mast_arxiv_openalex": True,
        "zero_lightcurves_flux_images_pixels_rv_epochs_coverage_c19": True,
        "vizier_zero_row_schema_gated": True,
        "timestamps_redacted": True,
        "strictly_relative_paths": True,
    },
    "sample_csv_relpath": d0["sample_csv_relpath"],
    "sample_csv_sha256": d0["sample_csv_sha256"],
    "overall_verdict": "NO_PUBLISHED_PLANET_PERIOD_CONFLICT_ON_ANY_OF_3_TARGETS; HIGH_EB_AND_ROTATION_PRIOR_FLAG_ON_EPIC_205961768; CROWDING_FLAG_ON_EPIC_213844354; CLEAN_ISOLATED_ON_EPIC_245940514",
    "targets": {
        "T1_213844354": {
            "epic": "213844354",
            "tic": "169683404",
            "gaia_dr3": "6765045873182592256",
            "twomass": "2MASS J19334255-2806252",
            "aliases": ["Gaia DR3 6765045873182592256", "WISEA J193342.60-280626.4"],
            "primary_campaign": "C7",
            "period_d": 10.4435906874,
            "radius_re": 1.509,
            "direct_planet_period_conflict": False,
            "prior_eb_or_var_flag": False,
            "risk_level": "LOW_MODERATE_CROWDING",
            "ruwe_dr3": 0.999,
            "ipdfmp_dr3": 1,
            "nss_dr3": 0,
            "tic82_rcont": 0.1030,
            "gaia_neighbors_30arcsec_count": 11,
            "closest_neighbor_arcsec": 6.51,
            "closest_neighbor_dG": 3.45,
            "comoving_neighbors_60arcsec": 0,
            "neighbor_period_alias_match_300arcsec": False,
            "flags": [
                "0 planet/EB/var/citizen-science/Zenodo/Skydex/Exofinder/H-Company hits",
                "Nearby single astrometric M dwarf (d=53.7 pc, G=15.70, RUWE=0.999, NSS=0; 1 SIMBAD GCNS ref)",
                "Crowded Sgr field: 11 Gaia DR3 background neighbors <=30\" (closest 6.51\" dG=+3.45), TIC82 Rcont=0.1030",
                "Dismissed non-astro GitHub numeric collision: oppia/oppia#16630",
            ],
        },
        "T2_245940514": {
            "epic": "245940514",
            "tic": "49710644",
            "gaia_dr3": "2436606380916952704",
            "twomass": "2MASS J23283383-1112007",
            "aliases": ["LP 762-78", "NLTT 56981", "Gaia DR2 2436606380916952704"],
            "primary_campaign": "C12",
            "period_d": 15.721180021,
            "radius_re": 1.805,
            "direct_planet_period_conflict": False,
            "prior_eb_or_var_flag": False,
            "risk_level": "LOW",
            "ruwe_dr3": 1.048,
            "ipdfmp_dr3": 0,
            "nss_dr3": 0,
            "tic82_rcont": 0.0012,
            "gaia_neighbors_30arcsec_count": 0,
            "closest_neighbor_arcsec": None,
            "comoving_neighbors_60arcsec": 0,
            "neighbor_period_alias_match_300arcsec": False,
            "flags": [
                "0 planet/EB/var/citizen-science/Zenodo/GitHub/Skydex/Exofinder/H-Company hits",
                "Cleanest target: isolated high-PM M dwarf (d=75.7 pc, G=15.38, RUWE=1.048, IPDfmp=0, NSS=0, Rcont=0.0012, 0 Gaia neighbors <=30\")",
                "SIMBAD 4 PM/nearby-star refs (Bioverse, GCNS, Salim+03, NLTT); ZTF Arevalo+2026 nonvar-star (0.547)",
            ],
        },
        "T3_205961768": {
            "epic": "205961768",
            "tic": "240625745",
            "gaia_dr3": "2596630265296144384",
            "twomass": "2MASS J22371271-1559139",
            "aliases": ["SIPS J2237-1559", "AP J22371271-1559139", "Gaia DR2 2596630265296144384"],
            "primary_campaign": "C3",
            "period_d": 8.292694225,
            "radius_re": 2.323,
            "direct_planet_period_conflict": False,
            "prior_eb_or_var_flag": True,
            "risk_level": "HIGH_PRIOR_EB_AND_FAST_ROTATOR",
            "ruwe_dr3": 1.070,
            "ipdfmp_dr3": 0,
            "nss_dr3": 0,
            "tic82_rcont": 0.0418,
            "gaia_neighbors_30arcsec_count": 2,
            "closest_neighbor_arcsec": 5.40,
            "closest_neighbor_dG": 3.34,
            "comoving_neighbors_60arcsec": 0,
            "neighbor_period_alias_match_300arcsec": False,
            "prior_classifications": [
                {
                    "source": "Planet Hunters Talk DPH0000nvq (C3 K2 Finds, Martti_Holst_Kristiansen)",
                    "classification": "Eclipsing Binary Candidate",
                    "period_d": None,
                    "timestamps_redacted": True,
                },
                {
                    "source": "Armstrong+2016 (J/MNRAS/456/2260/table5,6,7, C3) & AAVSO VSX OID 691025",
                    "classification": "OTHPER (POTHPER=0.915, PEB=0.040) / VSX VAR",
                    "period_d": 0.768461,
                    "amplitude_frac": 0.0323,
                    "secondary_period_d": 13.300284,
                    "period_ratio_P_over_Per1": 10.791,
                    "timestamps_redacted": True,
                },
            ],
            "flags": [
                "PRIOR CITIZEN-SCIENCE EB FLAG: listed under 'Eclipsing Binary Candidates' in Planet Hunters Talk DPH0000nvq (C3 K2 Finds, Martti_Holst_Kristiansen)",
                "PUBLISHED PERIODIC VARIABLE: Armstrong+2016 C3 & AAVSO VSX OID 691025 (Per1=0.768461 d, Amp=3.23% / 0.032 Kp, Class=OTHPER/VAR; non-harmonic to P=8.2927 d)",
                "0 published K2/TESS planet catalog hits; 0 Zooniverse/Zenodo/Skydex/Exofinder/H-Company hits",
                "Faint background Gaia neighbor at 5.40\" (G=20.10, dG=+3.34), TIC82 Rcont=0.0418; dismissed GitHub collision elastic/kibana#147120",
            ],
        },
    },
    "novel_catalogs": {
        "H_Company": "CHECKED (hcompany.ai/blog/a-thousand-pairs-of-eyes + HF Hcompany): 3 candidates TOI-2215 (2.22 d), TOI-2289 (TIC 82452140, 14.68 d), TOI-6871 (17.47 d); 0 overlap",
        "Skydex": "CHECKED (macrogrants/skydex: 966 findings filenames, 100 PRs, repo issue/PR search; skydex.org sitemap 1094 URLs): 0 hits",
        "Exofinder": "CHECKED (colindm/exofinder: 7690 file paths, 25 text files, 100 PRs, repo issue/PR search; exofinder.com): 0 hits",
        "PHANTOM_Zenodo": "CHECKED (70 live PHANTOM records; per-target Zenodo ID+alias queries): 0 hits",
    },
    "gaps": [
        "Intentional exclusions: ExoFOP/NEA/SciX (parent), ESA TAP, MAST, arxiv.org, OpenAlex (cooldown), light curves/flux/images/pixels/RVs/epochs/coverage/C19.",
        "Non-VizieR K2 catalogs (Adams+16/21, Heller+19, Christiansen+22, Hirano+18, Gordon+21, LaCourse+19, Incha+23) absent from CDS/VizieR; indirectly covered via SIMBAD/Crossref/DataCite/Zenodo/PH and parent SciX/NEA.",
        "Skydex full-body text of 966 finding files not bulk-downloaded (filenames, 1094 sitemap URLs, 100 PRs, and repo issue/PR searches checked with 0 hits).",
        "Zooniverse /tags ignores unmatched tag names; relied on exact /searches (positive control K2-138 PASS with 5 hits; 0 target hits across 6 projects).",
        "Transient VizieR error on J/MNRAS/456/2260/table4 for EPIC 205961768 (table5, table6, table7 all succeeded and returned full C3 classification & periods).",
    ],
}

with open("bibunused/reports/audit_summary.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# 4. Scan all files under bibunused for accidental absolute private paths (e.g., /Users/ or /home/)
abs_leaks = []
entries = []
total_bytes = 0
for root, dirs, files in os.walk("bibunused"):
    dirs.sort()
    for fn in sorted(files):
        rel = os.path.join(root, fn).replace("\\", "/")
        if rel in ("bibunused/reports/SHA256SUMS.txt", "bibunused/reports/manifest_sha256.json"):
            continue
        sz = os.path.getsize(rel)
        total_bytes += sz
        if not rel.endswith(".py"):
            content = open(rel, "r", encoding="utf-8", errors="ignore").read()
            if re.search(r"/Users/|/home/|/Volumes/", content):
                abs_leaks.append(rel)
        entries.append({"path": rel, "bytes": sz, "sha256": sha256_file(rel)})

if abs_leaks:
    raise RuntimeError(f"Absolute private path leak detected in: {abs_leaks}")

# Check retained size < 40 MB and free disk > 13 GiB
total_mib = total_bytes / (1024 * 1024)
free_gib = shutil.disk_usage(".").free / (1024 ** 3)
assert total_mib < 40.0, f"Retained size {total_mib:.2f} MiB exceeds 40 MiB cap!"
assert free_gib >= 13.0, f"Free disk {free_gib:.2f} GiB below 13 GiB threshold!"

with open("bibunused/reports/SHA256SUMS.txt", "w", encoding="utf-8") as f:
    for e in entries:
        f.write(f"{e['sha256']}  {e['path']}\n")

manifest = {
    "generated_utc": now_utc,
    "root": "bibunused",
    "total_files": len(entries),
    "total_bytes": total_bytes,
    "total_mib": round(total_mib, 4),
    "free_disk_gib": round(free_gib, 2),
    "abs_path_leaks": 0,
    "files": entries,
}
with open("bibunused/reports/manifest_sha256.json", "w", encoding="utf-8") as f:
    json.dump(manifest, f, indent=2)

print(f"Manifest OK | UTC={now_utc} | files={len(entries)} | total={total_bytes} B ({manifest['total_mib']} MiB) | free={manifest['free_disk_gib']} GiB | abs_leaks=0")
for e in entries:
    print(f"  {e['sha256']}  {e['bytes']:8d}  {e['path']}")
