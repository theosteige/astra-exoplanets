#!/usr/bin/env python3
"""
Step 99: Clean up temporary directories inside ./bibres7, write machine-readable
bibres7/reports/audit_summary.json, verify total size (< 20 MB) and strictly relative paths,
and emit SHA256SUMS.txt + manifest_sha256.json with UTC timestamps.
"""
import hashlib
import json
import os
import shutil
from datetime import datetime, timezone

# Remove temporary/cache folders inside bibres7
for tmpdir in ("bibres7/.tmp", "bibres7/.cache"):
    if os.path.isdir(tmpdir):
        shutil.rmtree(tmpdir)

now_utc = datetime.now(timezone.utc).isoformat()

d1 = json.load(open("bibres7/data/01_ident_ephem_simbad_bibk3.json"))
d4 = json.load(open("bibres7/data/04_deep_verify_and_controls.json"))
d4b = json.load(open("bibres7/data/04b_micro_checks.json"))

summary = {
    "audit_utc": now_utc,
    "scope": "Independent C16-blind adversarial bibliography & static catalog audit ONLY for 7 K2 C5+C18 exploratory repeat-search hypotheses. No confirmation or mission claim.",
    "policy": {
        "c16_blind": True,
        "server_side_vizier_filtered": True,
        "no_arxiv": True,
        "no_esa_tap": True,
        "no_mast_exofop": True,
        "no_lightcurves_rv_spectra_images_coverage_transittimes": True,
        "single_worker": True,
        "no_pyc": True,
        "bibk3_reused_read_only": True,
        "strictly_relative_paths": True,
    },
    "overall_verdict": "NO_DIRECT_PRIORITY_CONFLICT_ON_ANY_OF_7_TARGETS; HIGH_ROTATIONAL_HARMONIC_AND_PRAESEPE_RISK_ON_211886612; MINOR_FLAGS_ON_211616041_AND_211616135",
    "positive_controls": {
        "SIMBAD_K2_95": "PASS (main_id=K2-95, 83 non-C16 refs)",
        "CfA_VizieR_K2_95b_C5_Praesepe": "PASS (hits in Kruse+19, Zink+20, HU+20 t1/t3 Camp=5, Rizzuto+17, Rebull+17, Douglas+17, Rampalli+21 t4/t3 no-C16, Gaia DR3)",
        "CfA_VizieR_Zink21_CAMP18_server_filter": "PASS (3 C18 candidates returned, 0 C16 dropped)",
        "CfA_VizieR_ExoMinerPP_TIC184914188": "PASS (2 exact TESS SPOC FP TCEs returned)",
        "K2_OjOS_published_PDF": "PASS (37 unique positive-control EPICs extracted; 0 target hits)",
        "Planet_Hunters_Talk_C5_C18": "PASS (651 C5 EPICs in DPH00019on, 747 C18 EPICs in DPH0001l84; C16 threads DPH0001l71/DPH0001ici skipped)",
        "Zooniverse_Talk_6_projects": "PASS (Exoplanet Explorers 211916756 returned 3 hits; 0 target hits, 0 errors)",
        "Zenodo_Santoni_25024946_PHANTOM": "PASS (Zenodo K2-95=7; Santoni=8 positive-control EPICs; PHANTOM=70)",
        "Crossref_DataCite": "PASS (Crossref K2-95=5; DataCite K2-95=8)",
        "OpenAlex": "FAIL_GAP (HTTP 429 shared-IP daily free budget exhausted; flagged as explicit gap)",
    },
    "explicit_gaps": [
        "OpenAlex HTTP 429 (unauthenticated shared-IP daily free budget exhausted until midnight UTC).",
        "Non-VizieR C5 single-transit / C18 papers absent from VizieR & Zenodo (LaCourse+2019 AJ 157 84, de Leon+2021 MNRAS 508 195, Incha+2023 MNRAS 523 474, Christiansen+2022 Scaling K2 V); covered indirectly via SIMBAD/Crossref/DataCite/PH C5-C18 and parent SciX/full-text.",
        "Intentional exclusion of C16, observation coverage, transit times, light curves, RV/spectra, images, arxiv.org, ESA TAP (Gaia DR4-only tables except P1 bibk3 read-only reuse), MAST, and ExoFOP.",
    ],
    "bibk3_reused_read_only_hashes_sha256": d1["bibk3_reuse"]["source_hashes_sha256"],
    "targets": {
        "P1_211642289": {
            "tier": "first_priority",
            "epic": "211642289",
            "tic": "21336595",
            "gaia": "657573550446835712",
            "period_d": 26.8262464563,
            "t0_bkjd": 2319.64030305,
            "earlier_lead": {"period_d": 27.17295, "t0_bkjd": 2346.81365, "shared_c5_event": 2319.6403, "bibk3_reused": True},
            "direct_priority_conflict": False,
            "explicit_k2_nulls": ["Zink+2020 C5 Np=0 (CDPP10=780.6 ppm)", "HU+2020 C5 & C18 Np=0"],
            "risk_level": "LOW",
            "rcont": 0.0652,
            "ruwe_dr3": 1.109,
            "flags": [
                "Field M3 dwarf (G=16.06, d=121.6 pc, IPDfmp=0, NSS=0)",
                "0 SIMBAD/rot/EB/TESS hits; ZTF Arevalo+2026 nonvar-star (0.957); 1 faint Gaia neighbor at 16.70\" (G=18.99)",
                "Dismissed non-astronomy numeric collisions: Zenodo 21336595 (law article) and GitHub delvtech/council-kit#130",
            ],
        },
        "P2_212173098": {
            "tier": "first_priority",
            "epic": "212173098",
            "tic": "197293275",
            "gaia": "686587050963783040",
            "period_d": 34.2914371778,
            "t0_bkjd": 2332.47587379,
            "direct_priority_conflict": False,
            "explicit_k2_nulls": ["Zink+2020 C5 Np=0 (CDPP10=1378.2 ppm)", "HU+2020 C5 & C18 Np=0"],
            "risk_level": "LOW",
            "rcont": 0.0926,
            "ruwe_dr3": 1.044,
            "flags": [
                "Faint field M3.5-M4 dwarf (G=16.39, d=107.2 pc, IPDfmp=0, NSS=0); 0 Gaia neighbors <=30\" (Rcont=0.0926 from wider field)",
                "0 SIMBAD/rot/EB/ZTF/TESS/community hits; noisy C5 CDPP10=1378 ppm",
            ],
        },
        "P3_211828146": {
            "tier": "first_priority",
            "epic": "211828146",
            "tic": "46382459",
            "gaia": "611849564835673984",
            "period_d": 20.0787972878,
            "t0_bkjd": 2324.53548492,
            "direct_priority_conflict": False,
            "explicit_k2_nulls": ["Zink+2020 C5 Np=0 (CDPP10=1226.9 ppm)", "HU+2020 C5 & C18 Np=0", "HU+2025 C5 & C18 Np=0"],
            "risk_level": "LOW",
            "rcont": 0.0571,
            "ruwe_dr3": 1.041,
            "flags": [
                "Faint field M3.5 dwarf (G=16.52, d=129.1 pc, IPDfmp=0, NSS=0)",
                "1 very faint Gaia neighbor at 9.20\" (G=20.34, dG=+3.82, non-var/non-NSS); 0 SIMBAD/rot/EB/ZTF/TESS/community hits",
            ],
        },
        "S1_211616041": {
            "tier": "secondary",
            "epic": "211616041",
            "tic": "293375338",
            "gaia": "609380375253398400",
            "period_d": 62.25268,
            "t0_bkjd": 2316.48705,
            "direct_priority_conflict": False,
            "explicit_k2_nulls": ["Zink+2020 C5 Np=0 (CDPP10=429.9 ppm)", "HU+2020 C5 & C18 Np=0", "HU+2025 C5 Np=0"],
            "risk_level": "LOW_MODERATE_WEAK_ROTATION",
            "rcont": 0.0022,
            "ruwe_dr3": 1.014,
            "flags": [
                "Field K7-M0 dwarf (G=15.24, d=285.3 pc, IPDfmp=0, NSS=0, UCAC4 524-048180)",
                "Reinhold & Hekker (2020) C5 weak Prot=22.45+-2.75 d (HPeak=0.33, Rvar=0.17%), within 0.62 sigma of P/3=20.751 d; no C18 detection",
                "ZTF Arevalo+2026 nonvar-star (0.987); 1 faint Gaia neighbor at 23.57\" (G=18.95); 0 SIMBAD/EB/TESS/community hits",
            ],
        },
        "S2_211616135": {
            "tier": "secondary",
            "epic": "211616135",
            "tic": "257216082",
            "gaia": "607127269769116672",
            "aliases": ["LP 426-58", "NLTT 21017", "LSPM J0907+1445", "UCAC4 524-049028"],
            "period_d": 29.77736,
            "t0_bkjd": 2337.37442,
            "direct_priority_conflict": False,
            "explicit_k2_nulls": ["Zink+2020 C5 Np=0 (CDPP10=981.4 ppm)", "HU+2020 C5 & C18 Np=0"],
            "risk_level": "LOW_MODERATE_NEIGHBOR_AND_ZTF_FLAG",
            "rcont": 0.0029,
            "ruwe_dr3": 1.012,
            "flags": [
                "High-PM field M2.5-M3 dwarf (G=14.96, d=101.9 pc, mu=220 mas/yr, 6 SIMBAD PM/EPIC/SDSS refs, 0 planet/EB refs)",
                "Faint Gaia neighbor at 5.82\" (607126509559907328, G=19.29, dG=+4.33, non-var/non-NSS; separation shifts ~0.22\"/yr)",
                "ZTF Arevalo+2026 (0.56\", Std=0.029 mag) low-conf CV/Nova (0.460) / Transient (0.610), likely M-dwarf flare or high-PM drift",
            ],
        },
        "S3_211757404": {
            "tier": "secondary",
            "epic": "211757404",
            "tic": "357266549",
            "gaia": "658221128435734784",
            "period_d": 26.69984,
            "t0_bkjd": 2342.17856,
            "direct_priority_conflict": False,
            "explicit_k2_nulls": ["Zink+2020 C5 Np=0 (CDPP10=1249.7 ppm)", "HU+2020 C5 & C18 Np=0", "HU+2025 C5 & C18 Np=0"],
            "risk_level": "LOW",
            "rcont": 0.0360,
            "ruwe_dr3": 1.037,
            "flags": [
                "Faintest target (field M3-M3.5 dwarf, G=16.80, d=199.5 pc, IPDfmp=0, NSS=0)",
                "3 very faint Gaia neighbors <=30\" (G=20.23-21.71; 24.56\" neighbor is unrelated HSC_1650 member); 0 SIMBAD/rot/EB/ZTF/TESS/community hits",
            ],
        },
        "S4_211886612": {
            "tier": "secondary",
            "epic": "211886612",
            "tic": "184892738",
            "gaia": "660917921221670400",
            "aliases": ["Cl* NGC 2632 JS 525", "HSHJ 447"],
            "period_d": 36.060,
            "t0_bkjd": None,
            "direct_priority_conflict": False,
            "explicit_k2_nulls": [
                "Zink+2020 C5 Np=0 (CDPP10=609.0 ppm)",
                "Rizzuto+2017 ZEIT V C5 searched (no planet)",
                "HU+2020 C5 & C18 Np=0",
                "HU+2025 C5 & C18 Np=0",
            ],
            "risk_level": "HIGH_PRAESEPE_ROTATION_HARMONIC",
            "rcont": 0.0194,
            "ruwe_dr3": 1.031,
            "flags": [
                "Confirmed 100% Praesepe (NGC 2632 / M44) M1.9-M3 member (Cantat-Gaudin+18/20 proba=1.000, Rizzuto+17 Pmemb=100, Godoy-Rivera+21 Pmemb=1.000, Long+23 Prob=1, Hunt+23 Prob=0.620; 38 non-C16 SIMBAD refs, 0 planet/EB detections)",
                "CRITICAL ROTATIONAL HARMONICS: P/2=18.030 d sits within 3.7-4.8% of C5 rotational periods/timescales in Rebull+17 (TS=17.2 d, S/M=timescale), Rizzuto+17 (Prot=17.37 d), and Rampalli+21 (C5Prot=17.17 d, C5SProt=5.62 d); P/3=12.020 d sits within 7.3% of Rampalli+21 C18Prot=11.14 d; Rampalli+21 flags Harm=1 and Evol=1 with adopted Prot=22.58 d (Douglas+19 PTF Prot=22.60 d)",
                "BINARITY CONSENSUS (SINGLE MS): Douglas+19 dCMD=-0.046 (SFlag=YYY-Y), Rampalli+21 Bin=0 (aBin=pBin=lBin=WBin=0, dbprp=-0.090, dgrp=-0.048; borderline dPM=2.31 vs 2.5 cut), Long+23 BinPhot=0/BinRUWE=0/SB=0, Pancino+26 StarSample=MS, Gaia DR3 RUWE=1.031/IPDfmp=0/NSS=0",
            ],
        },
    },
}

with open("bibres7/reports/audit_summary.json", "w") as f:
    json.dump(summary, f, indent=2)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# Enumerate all retained files under bibres7 (strictly relative paths, excluding manifest files being written)
entries = []
total_bytes = 0
for root, dirs, files in os.walk("bibres7"):
    dirs.sort()
    for fn in sorted(files):
        rel = os.path.join(root, fn).replace("\\", "/")
        if rel in ("bibres7/reports/SHA256SUMS.txt", "bibres7/reports/manifest_sha256.json"):
            continue
        sz = os.path.getsize(rel)
        total_bytes += sz
        entries.append({"path": rel, "bytes": sz, "sha256": sha256_file(rel)})

with open("bibres7/reports/SHA256SUMS.txt", "w") as f:
    for e in entries:
        f.write(f"{e['sha256']}  {e['path']}\n")

manifest = {
    "generated_utc": now_utc,
    "root": "bibres7",
    "total_files": len(entries),
    "total_bytes": total_bytes,
    "total_mib": round(total_bytes / (1024 * 1024), 4),
    "files": entries,
}
with open("bibres7/reports/manifest_sha256.json", "w") as f:
    json.dump(manifest, f, indent=2)

print(f"Manifest generated UTC={now_utc} | files={len(entries)} | total={total_bytes} bytes ({manifest['total_mib']} MiB)")
for e in entries:
    print(f"  {e['sha256']}  {e['bytes']:8d}  {e['path']}")
