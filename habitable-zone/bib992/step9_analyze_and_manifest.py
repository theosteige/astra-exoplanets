#!/usr/bin/env python3
"""Step 9: Quantitative synthesis, compliance audit, report generation, citations, and SHA-256 checksums.

All paths are strictly relative to the workspace root (./bib992/...).
Strictly static metadata/literature only; zero timing/ephemeris(except period)/quarter/TTV/flux/RV data.
"""
import hashlib
import json
import math
import os
import shutil
from pathlib import Path

OUT_DIR = Path("./bib992")

# Provisional outer signal periods (days) and known inner planet b period (days)
P_PROVISIONAL = 134.816294
P_HALF = 67.408147
P_DOUBLE = 269.6326
P_INNER_B = 20.16034

FORBIDDEN_DOMAINS = (
    "adsabs.harvard.edu",
    "scixplorer.org",
    "exoplanetarchive.ipac.caltech.edu",
    "irsa.ipac.caltech.edu",
    "exofop.ipac.caltech.edu",
    "mast.stsci.edu",
    "archive.stsci.edu",
    "gea.esac.esa.int",
    "esa.int",
    "arxiv.org",
    "openalex.org",
)


def load_json(rel_path: str) -> dict:
    return json.loads(Path(rel_path).read_text())


def nearest_harmonic(p_sig: float, p_ref: float) -> dict:
    ratio = p_sig / p_ref
    k = max(1, round(ratio))
    pct_off = 100.0 * (p_sig - k * p_ref) / (k * p_ref)
    return {
        "ratio": round(ratio, 4),
        "nearest_k": k,
        "k_times_pref": round(k * p_ref, 4),
        "pct_offset": round(pct_off, 3),
    }


def main():
    simbad = load_json("./bib992/simbad_static.json")
    viz_schemas = load_json("./bib992/vizier_schemas.json")
    viz_res = load_json("./bib992/vizier_static_results.json")
    viz_fu = load_json("./bib992/vizier_static_followup.json")
    step4 = load_json("./bib992/priority_channels.json")
    step5 = load_json("./bib992/step5_priority_and_readmes.json")
    step6 = load_json("./bib992/step6_verify_details.json")
    step7 = load_json("./bib992/step7_zooniverse_and_readmes.json")
    step8 = load_json("./bib992/step8_final_checks.json")

    # 1. Aggregate network log and audit forbidden domains
    all_net_logs = []
    for name, obj in [
        ("simbad_static.json", simbad),
        ("vizier_schemas.json", viz_schemas),
        ("vizier_static_results.json", viz_res),
        ("vizier_static_followup.json", viz_fu),
        ("priority_channels.json", step4),
        ("step5_priority_and_readmes.json", step5),
        ("step6_verify_details.json", step6),
        ("step7_zooniverse_and_readmes.json", step7),
        ("step8_final_checks.json", step8),
    ]:
        for entry in obj.get("network_log", []):
            url = entry.get("url", "")
            for dom in FORBIDDEN_DOMAINS:
                if dom in url.lower():
                    raise RuntimeError(f"COMPLIANCE VIOLATION: forbidden domain {dom} in {name}: {url}")
            all_net_logs.append({"source_file": f"./bib992/{name}", **entry})

    total_net_bytes = sum(int(x.get("bytes", 0)) for x in all_net_logs)

    # 2. Rotation & inner-planet alias analysis
    rot_refs = {
        "Kepler-992_b_inner_planet": P_INNER_B,
        "Santos2019_Prot": 25.58,
        "Reinhold2023_ProtACF": 25.71,
        "Mazeh2015_Prot": 25.77,
        "Walkowicz2013_Prot": 25.82,
        "McQuillan2013_Prot": 25.953,
        "Angus2018_ProtGP": 26.1265,
        "Reinhold2023_ProtGPS": 23.85,
        "Reinhold2013_P1_half": 13.3841,
        "Reinhold2013_P2_half": 12.0276,
    }
    alias_table = {}
    for ref_name, p_ref in rot_refs.items():
        alias_table[ref_name] = {
            "p_ref_days": p_ref,
            "vs_134.816d": nearest_harmonic(P_PROVISIONAL, p_ref),
            "vs_67.408d_half": nearest_harmonic(P_HALF, p_ref),
            "vs_269.633d_double": nearest_harmonic(P_DOUBLE, p_ref),
        }

    # 3. Crowded-neighbor dilution & BEB risk budget (Gaia DR3 60" cone)
    gaia_rows = viz_res["results"]["gaia_dr3_neighbors_60arcsec"]["rows"]
    target_g = float(viz_res["results"]["gaia_dr3_target"]["rows"][0]["Gmag"])
    target_plx = float(viz_res["results"]["gaia_dr3_target"]["rows"][0]["Plx"])
    target_pmra = float(viz_res["results"]["gaia_dr3_target"]["rows"][0]["pmRA"])
    target_pmde = float(viz_res["results"]["gaia_dr3_target"]["rows"][0]["pmDE"])
    dist_pc = float(viz_res["results"]["bailer_jones_2021"]["rows"][0]["rgeo"])

    neighbors = []
    for r in gaia_rows:
        if r["Source"] == "2131432706679279104":
            continue
        sep = float(r["_r"])
        gmag = float(r["Gmag"])
        dg = gmag - target_g
        flux_ratio = 10.0 ** (-0.4 * dg)
        max_depth_50pct_beb_ppm = 1e6 * (0.5 * flux_ratio) / (1.0 + flux_ratio)
        max_depth_100pct_beb_ppm = 1e6 * flux_ratio / (1.0 + flux_ratio)
        plx_val = float(r["Plx"]) if r["Plx"] else None
        pmra_val = float(r["pmRA"]) if r["pmRA"] else None
        pmde_val = float(r["pmDE"]) if r["pmDE"] else None
        comoving_plx = (plx_val is not None and abs(plx_val - target_plx) < 0.5)
        comoving_pm = (
            pmra_val is not None and pmde_val is not None
            and math.hypot(pmra_val - target_pmra, pmde_val - target_pmde) < 5.0
        )
        neighbors.append({
            "source_id": r["Source"],
            "sep_arcsec": round(sep, 3),
            "Gmag": round(gmag, 3),
            "delta_G": round(dg, 3),
            "BP_RP": r["BP-RP"],
            "flux_ratio": round(flux_ratio, 6),
            "max_diluted_50pct_beb_ppm": round(max_depth_50pct_beb_ppm, 1),
            "max_diluted_100pct_beb_ppm": round(max_depth_100pct_beb_ppm, 1),
            "plx_mas": plx_val,
            "pmRA": pmra_val,
            "pmDE": pmde_val,
            "RUWE": r["RUWE"],
            "NSS": r["NSS"],
            "comoving_candidate": bool(comoving_plx and comoving_pm),
        })

    dilution_summary = {}
    for rad in (6.0, 10.0, 15.0, 20.0, 30.0, 60.0):
        sub = [n for n in neighbors if n["sep_arcsec"] <= rad]
        tot_fr = sum(n["flux_ratio"] for n in sub)
        dilution_summary[f"within_{int(rad)}arcsec"] = {
            "count": len(sub),
            "sum_flux_ratio": round(tot_fr, 6),
            "sum_flux_pct": round(100.0 * tot_fr, 4),
            "radius_dilution_factor": round(math.sqrt(1.0 + tot_fr), 6),
        }

    # 4. High-resolution imaging physical separations at d = 259.83 pc
    nrm_row = viz_fu["results"]["kraus2016_t2_koi1877"]["rows"][0]
    ao_row = viz_fu["results"]["kraus2016_t4_1877"]["rows"][0]
    imaging_curve = [
        {"method": "Keck/NIRC2 NRM (Kp)", "sep_mas": 15, "sep_au": round(0.015 * dist_pc, 1), "dmag": float(nrm_row["L15"])},
        {"method": "Keck/NIRC2 NRM (Kp)", "sep_mas": 20, "sep_au": round(0.020 * dist_pc, 1), "dmag": float(nrm_row["L20"])},
        {"method": "Keck/NIRC2 NRM (Kp)", "sep_mas": 30, "sep_au": round(0.030 * dist_pc, 1), "dmag": float(nrm_row["L30"])},
        {"method": "Keck/NIRC2 NRM (Kp)", "sep_mas": 40, "sep_au": round(0.040 * dist_pc, 1), "dmag": float(nrm_row["L40-160"])},
        {"method": "Keck/NIRC2 NRM (Kp)", "sep_mas": 160, "sep_au": round(0.160 * dist_pc, 1), "dmag": float(nrm_row["L40-160"])},
        {"method": "Keck/NIRC2 AO (Kp)", "sep_mas": 150, "sep_au": round(0.150 * dist_pc, 1), "dmag": float(ao_row["L150"])},
        {"method": "Keck/NIRC2 AO (Kp)", "sep_mas": 200, "sep_au": round(0.200 * dist_pc, 1), "dmag": float(ao_row["L200"])},
        {"method": "Keck/NIRC2 AO (Kp)", "sep_mas": 300, "sep_au": round(0.300 * dist_pc, 1), "dmag": float(ao_row["L300"])},
        {"method": "Keck/NIRC2 AO (Kp)", "sep_mas": 500, "sep_au": round(0.500 * dist_pc, 1), "dmag": float(ao_row["L500"])},
        {"method": "Keck/NIRC2 AO (Kp)", "sep_mas": 1000, "sep_au": round(1.000 * dist_pc, 1), "dmag": float(ao_row["L1000"])},
        {"method": "Keck/NIRC2 AO (Kp)", "sep_mas": 2000, "sep_au": round(2.000 * dist_pc, 1), "dmag": float(ao_row["L2000"])},
    ]

    # 5. Static orbital scale estimate from P, M* (~0.77 Msun), R* (~0.73 Rsun), Teff (~4890 K)
    m_star = 0.77
    r_star = 0.73
    teff = 4890.0
    orbital_scales = {}
    for lbl, p_d in [("half_67.408d", P_HALF), ("nominal_134.816d", P_PROVISIONAL), ("double_269.633d", P_DOUBLE)]:
        a_au = (m_star * (p_d / 365.25) ** 2) ** (1.0 / 3.0)
        a_over_r = (a_au * 215.032) / r_star
        t14_central_hr = (p_d * 24.0 / math.pi) * (1.0 / a_over_r)
        teq_k = teff * math.sqrt(1.0 / (2.0 * a_over_r))  # Bond albedo = 0, full redistribution
        orbital_scales[lbl] = {
            "period_days": p_d,
            "a_au": round(a_au, 4),
            "a_over_Rstar": round(a_over_r, 1),
            "central_circular_T14_hr": round(t14_central_hr, 2),
            "Teq_A0_K": round(teq_k, 1),
        }

    # 6. Build structured citations catalog
    citations = [
        {"channel": "CfA SIMBAD TAP", "endpoint": "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", "scope": "Static identifiers, h_link, otypes, mesFe_h, mesRot, mesVar, 61 unique bibliographic references, 60\" cone", "file": "./bib992/simbad_static.json"},
        {"channel": "CfA VizieR VOTable (-out.max=0)", "endpoint": "https://vizier.cfa.harvard.edu/viz-bin/votable", "scope": "Schema verification (0 rows) across 185 tables in 64 catalogs", "file": "./bib992/vizier_schemas.json"},
        {"channel": "CfA VizieR ASU-TSV (allowlisted static columns)", "endpoint": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", "scope": "146 static queries across Gaia DR3 (I/355/gaiadr3), Gaia DR3 NSS (I/357/*), Bailer-Jones+ 2021 (I/352/gedr3dis), TIC v8.2 (IV/39/tic82), KIC (V/133/kic), 2MASS (II/246/out), Kepler KOI/TCE/FPP/ExoMiner/EB/single-transit/rotation/imaging/spectroscopy catalogs", "files": ["./bib992/vizier_static_results.json", "./bib992/vizier_static_followup.json"]},
        {"channel": "Zooniverse Talk API & Panoptes", "endpoint": "https://talk.zooniverse.org/searches", "scope": "Sanitized ID checks across Planet Hunters (project-26), Planet Hunters TESS (project-7929), Exoplanet Explorers (project-4605), and PHT discussion 2169555", "files": ["./bib992/step6_verify_details.json", "./bib992/step7_zooniverse_and_readmes.json", "./bib992/step8_final_checks.json"]},
        {"channel": "Crossref Works API", "endpoint": "https://api.crossref.org/works", "scope": "Journal title/abstract priority checks for Kepler-992 / KOI-1877 / KIC 10454632 and DOIs of unindexed single-transit/ML papers", "files": ["./bib992/step5_priority_and_readmes.json", "./bib992/step6_verify_details.json"]},
        {"channel": "Open Exoplanet Catalogue (static XML)", "endpoint": "https://raw.githubusercontent.com/OpenExoplanetCatalogue/open_exoplanet_catalogue/master/systems/Kepler-992.xml", "scope": "Public planet inventory check (Kepler-992 b only)", "file": "./bib992/priority_channels.json"},
        {"channel": "Foreman-Mackey+ 2016 & Uehara+ 2016 static tables (dfm/peerless GitHub)", "endpoint": "https://api.github.com/repos/dfm/peerless", "scope": "Static ID check on long-period/single-transit candidate, rejected, EB, and uehara.csv tables", "file": "./bib992/step8_final_checks.json"},
        # Key literature references cited from SIMBAD/VizieR
        {"bibcode": "2016ApJ...822...86M", "doi": "10.3847/0004-637X/822/2/86", "vizier": "J/ApJ/822/86", "note": "Morton et al. 2016 — validated Kepler-992 b (KOI-1877.01, P=20.160 d, FPP=2e-5); Np=1"},
        {"bibcode": "2016AJ....152..158T", "doi": "10.3847/0004-6256/152/6/158", "vizier": "J/AJ/152/158", "note": "Twicken et al. 2016 — DR25 TPS: Ntce=1 for KIC 10454632, matching KOI-1877.01"},
        {"bibcode": "2016ApJS..224...12C", "doi": "10.3847/0067-0049/224/1/12", "vizier": "J/ApJS/224/12", "note": "Coughlin et al. 2016 — DR24 TCE/KOI: only KOI-1877.01 (P=20.16031 d)"},
        {"bibcode": "2023AJ....166...28V", "doi": "10.3847/1538-3881/acd344", "vizier": "J/AJ/166/28", "note": "Valizadegan et al. 2023 — ExoMiner V1.2: only TCE 1 / K01877.01 (P=20.1603 d)"},
        {"bibcode": "2019AJ....157..218K", "doi": "10.3847/1538-3881/ab1013", "vizier": "J/AJ/157/218", "note": "Kawahara & Masuda 2019 — long-period/single-transit Kepler catalog: 0 hits on KIC 10454632 or 15\" cone"},
        {"bibcode": "2020AJ....159..124K", "doi": "10.3847/1538-3881/ab6a12", "vizier": "J/AJ/159/124", "note": "Kunimoto et al. 2020 — Kepler search: 0 hits on KIC 10454632"},
        {"bibcode": "2016AJ....152....8K", "doi": "10.3847/0004-6256/152/1/8", "vizier": "J/AJ/152/8", "note": "Kraus et al. 2016 — Keck NIRC2 NRM + AO imaging of KOI-1877: 0 companions, dK'=2.71..4.68 (15-160 mas), 4.9..8.0 (150-2000 mas)"},
        {"bibcode": "2016AJ....152...18B", "doi": "10.3847/0004-6256/152/1/18", "vizier": "J/AJ/152/18", "note": "Baranec et al. 2016 — Robo-AO II imaging of KOI-1877.01: 0 companions"},
        {"bibcode": "2017AJ....153...71F", "doi": "10.3847/1538-3881/153/2/71", "vizier": "J/AJ/153/71", "note": "Furlan et al. 2017 — KFOP I compilation: Nobs=4 (Keck NIRC2 Kp + Robo-AO i'/LP600), Nc=0"},
        {"bibcode": "2017AJ....154..107P", "doi": "10.3847/1538-3881/aa80de", "vizier": "J/AJ/154/107", "note": "Petigura et al. 2017 — CKS I Keck-HIRES spectroscopy: Teff=4914 K, logg=4.63, [Fe/H]=+0.016, vsini=2.8 km/s"},
        {"bibcode": "2018AJ....156..264F", "doi": "10.3847/1538-3881/aae828", "vizier": "J/AJ/156/264", "note": "Fulton & Petigura 2018 — CKS VII Gaia-updated: M=0.784 Msun, R=0.719-0.727 Rsun, RCF=1.002"},
        {"bibcode": "2022AJ....163..179P", "doi": "10.3847/1538-3881/ac51e3", "vizier": "J/AJ/163/179", "note": "Petigura et al. 2022 — CKS X: M=0.77 Msun, R=0.75 Rsun, SB2=1 (clean single star, 1669/1715), CXM=1"},
        {"bibcode": "2024ApJ...961...85I", "doi": "10.3847/1538-4357/ad077b", "vizier": "J/ApJ/961/85", "note": "Isaacson et al. 2024 — CKS XI: S=0.476, logR'HK=-4.548, Protph=26.13 d"},
        {"bibcode": "2020AJ....159..280B", "doi": "10.3847/1538-3881/ab8235", "vizier": "J/AJ/159/280", "note": "Berger et al. 2020 — GKSPC I: Teff=4762 K, M=0.752 Msun, R=0.735 Rsun, RUWE=0.9489, Ncomp=0"},
        {"bibcode": "2024A&A...691A..53S", "doi": "10.1051/0004-6361/202451704", "vizier": "J/A+A/691/A53", "note": "SWEET-Cat 2024: Teff=4913 K, logg=4.63, [Fe/H]=+0.02, M=0.744 Msun, R=0.718 Rsun"},
        {"bibcode": "2025AJ....169..234J", "doi": "10.3847/1538-3881/adbe30", "vizier": "J/AJ/169/234", "note": "2025 Bayesian SED: Kepler-992 b only (P=20.16034 d, Rp=1.44 REarth, Ms=0.80 Msun)"},
        {"bibcode": "2019ApJS..244...21S", "doi": "10.3847/1538-4365/ab3b56", "vizier": "J/ApJS/244/21", "note": "Santos et al. 2019 — Prot=25.58+/-1.85 d, Sph=3402+/-89 ppm"},
        {"bibcode": "2015ApJ...801....3M", "doi": "10.1088/0004-637X/801/1/3", "vizier": "J/ApJ/801/3", "note": "Mazeh et al. 2015 — Prot=25.77+/-0.25 d, Rvar=12413 ppm"},
        {"bibcode": "2013A&A...560A...4R", "doi": "10.1051/0004-6361/201321970", "vizier": "J/A+A/560/A4", "note": "Reinhold et al. 2013 — differential rotation half-harmonics P1=13.3841 d, P2=12.0276 d"},
        {"bibcode": "2023A&A...678A..24R", "doi": "10.1051/0004-6361/202346789", "vizier": "J/A+A/678/A24", "note": "Reinhold et al. 2023 — ProtACF=25.71 d, ProtGPS=23.85 d, Rvar6h=1.231%"},
        {"bibcode": "2023ApJ...952..131M", "doi": "10.3847/1538-4357/acd118", "vizier": "J/ApJ/952/131", "note": "Mathur et al. 2023 — Sph-Age=2.60-3.79 Gyr, flBin=0"},
        {"bibcode": "2024MNRAS.533.1290S", "doi": "10.1093/mnras/stae1828", "vizier": "J/MNRAS/533/1290", "note": "See et al. 2024 — gyro-kinematic Age=4.05 Gyr, Prot=25.58 d"},
        {"bibcode": "2018ApJ...855..115B", "doi": "10.3847/1538-4357/aab154", "vizier": "J/ApJ/855/115", "note": "Berger et al. 2018 — Keck-HIRES Li: EW(Li)=3.5+/-4.1 mA, A(Li)<0.09 (Li-depleted mature dwarf)"},
        {"bibcode": "2021MNRAS.506.2269E", "doi": "10.1093/mnras/stab1778", "vizier": "J/MNRAS/506/2269", "note": "El-Badry et al. 2021 — Gaia eDR3 wide binaries: 0 matches within 30\""},
        {"bibcode": "2016AJ....151...68K", "doi": "10.3847/0004-6256/151/3/68", "vizier": "J/AJ/151/68", "note": "Kirk et al. 2016 — Kepler Eclipsing Binaries: 0 matches on KIC 10454632 or within 15\""},
    ]

    summary = {
        "target": {
            "name": "Kepler-992",
            "kic": 10454632,
            "koi": "KOI-1877",
            "tic": 164723619,
            "gaia_dr3": "2131432706679279104",
            "twomass": "2MASS J18574326+4738304",
            "known_inner_planet": {"name": "Kepler-992 b (KOI-1877.01)", "period_days": P_INNER_B},
            "provisional_outer_signal_periods_days": {
                "nominal": P_PROVISIONAL,
                "half": P_HALF,
                "double": P_DOUBLE,
            },
        },
        "priority_verdict": {
            "public_kepler_992_c_exists": False,
            "public_koi_1877_02_exists": False,
            "prior_claim_for_134_67_269d_found": False,
            "single_dip_or_single_transit_mention_found": False,
            "segregates_from_known_b": True,
            "notes": (
                "No public claim for Kepler-992 c, KOI-1877.02, a ~134.816/67.408/269.633 d signal, "
                "or any single-transit/single-dip event at KIC 10454632 / KOI-1877 / TIC 164723619 was "
                "found across CfA SIMBAD (61 refs, 1 child Kepler-992b), CfA VizieR Kepler KOI/TCE/FPP/"
                "ExoMiner/single-transit/EB catalogs (DR25 TPS Ntce=1; ExoMiner V1.2 TCE=1 only), "
                "Open Exoplanet Catalogue, Crossref, Foreman-Mackey+ 2016 & Uehara+ 2016 static tables, "
                "or Zooniverse Planet Hunters / PHT Talk (the sole PHT mention, discussion 2169555, "
                "references only confirmed inner planet Kepler-992 b / KOI 1877.01). "
                "Caveat: full machine-readable tables of Herman+ 2019, Wang+ 2015, Schmitt+ 2014, "
                "Kunimoto+ 2020 (AJ 159, 248), Armstrong+ 2021, and Valizadegan+ 2022 were not indexed "
                "in VizieR and publisher HTML pages blocked automated fetches; only their Crossref metadata/abstracts "
                "(and Valizadegan+ 2023 ExoMiner V1.2 in VizieR) were verified here."
            ),
        },
        "alias_analysis": alias_table,
        "orbital_scales_static": orbital_scales,
        "high_res_imaging_curve": imaging_curve,
        "gaia_dr3_neighbors_60arcsec": neighbors,
        "dilution_summary": dilution_summary,
        "compliance_audit": {
            "forbidden_domains_contacted": 0,
            "total_network_bytes": total_net_bytes,
            "total_network_mb": round(total_net_bytes / (1024 * 1024), 3),
            "network_budget_mb": 200.0,
            "free_disk_gib": round(shutil.disk_usage(".").free / (1024 ** 3), 2),
            "reserve_disk_gib": 11.5,
        },
    }

    (OUT_DIR / "analysis_summary.json").write_text(json.dumps(summary, indent=2))
    (OUT_DIR / "citations.json").write_text(json.dumps({"citations": citations, "network_requests_count": len(all_net_logs)}, indent=2))

    # 7. Write concise Markdown report with relative paths only
    md_lines = [
        "# Independent Static Metadata & Literature Audit: Kepler-992 (KIC 10454632 / KOI-1877)",
        "",
        "**Scope:** Static metadata and literature-only check for a provisional outer signal at `P = 134.816294 d` (half `67.408147 d`, double `269.6326 d`) around **Kepler-992** (`KIC 10454632`, `KOI-1877`, `TIC 164723619`, `Gaia DR3 2131432706679279104`, `2MASS J18574326+4738304`), with known inner planet **Kepler-992 b** (`KOI-1877.01`, `P = 20.16034 d`). Strictly no timing information, epochs, numerical event dates, observing windows, quarter lists, light curves, TTVs, fluxes, pixels, spectra, or RVs were used or stored.",
        "",
        "## 1. Public Priority & Segregation from Known Planet b",
        "- **No prior public claim found** for `Kepler-992 c`, `KOI-1877.02`, a `134.816 / 67.408 / 269.633 d` periodicity, or any single-dip/single-transit event at this star across all queried channels:",
        "  - **CfA SIMBAD** (`./bib992/simbad_static.json`): `Kepler-992` has only **one** hierarchical child (`Kepler-992b` = `KOI-1877.01`); 61 unique indexed references through 2025 include `2023A&A...679L..12G` (which explicitly includes Kepler-992 in the confirmed **single-exoplanet** sample) and `2025AJ....169..234J` (only `Kepler-992 b`).",
        "  - **CfA VizieR Kepler/KOI/TCE/FPP/ExoMiner catalogs** (`./bib992/vizier_static_results.json`, `./bib992/vizier_static_followup.json`): DR25 TPS (`J/AJ/152/158/table1`) reports **`Ntce = 1`** (matched solely to `KOI-1877.01`, `P = 20.1603 d`); DR24 (`J/ApJS/224/12`), Q1–Q12 (`J/ApJS/217/16`), Q1–Q8 (`J/ApJS/210/19`), Q1–Q6 (`J/ApJS/204/24`), Morton+ 2016 (`J/ApJ/822/86`, `Np = 1`, `KOI-1877.01 FPP = 2e-5 ± 5e-6`), Berger+ 2018/2020 (`Np = 1`), CKS I/II/VII/X (`Npl = 1`), and ExoMiner V1.2 (`J/AJ/166/28/table9`, `TCE = 1`, `K01877.01`, `Prob = 1.0`) all list **only** `KOI-1877.01`.",
        "  - **Single-transit / long-period / EB / contamination catalogs**: Zero hits on `KIC 10454632` (or within 15\") in Kawahara & Masuda 2019 (`J/AJ/157/218`), Foreman-Mackey+ 2016 & Uehara+ 2016 static tables (`dfm/peerless`, including `uehara.csv`, `lpebs.csv`, `ms.tex`, `rejecttab.tex`), Kunimoto+ 2020 (`J/AJ/159/124`), Ofir & Dreizler 2013 (`J/A+A/555/A58`), Huang+ 2013 (`J/MNRAS/429/2001`, only `.01`), Kirk+ 2016 Kepler EB (`J/AJ/151/68`), and Coughlin+ 2014 contamination (`J/AJ/147/119/table2`, 0 contamination parent/child matches).",
        "  - **Public catalogs & citizen science**: Open Exoplanet Catalogue (`./bib992/priority_channels.json`) lists only `Kepler-992 b`. Zooniverse Talk across Planet Hunters (`project-26`), Exoplanet Explorers (`project-4605`), and Planet Hunters TESS (`project-7929`) yields **1 total post** (`discussion_id 2169555`, 1 comment), which cites only the confirmed inner planet `Kepler-992 b / KOI 1877.01` (`./bib992/step8_final_checks.json`). Crossref title/abstract searches found zero `Kepler-992 c` / `KOI-1877.02` claims.",
        "  - **Coverage caveat**: Full supplementary tables of Herman+ 2019 (`AJ 157, 248`), Wang+ 2015 (`ApJ 815, 127`), Schmitt+ 2014 (`AJ 148, 28`), Kunimoto+ 2020 (`AJ 159, 248`), Armstrong+ 2021 (`MNRAS 504, 5327`, indexed in SIMBAD for Kepler-992 as a training/already-validated KOI), and Valizadegan+ 2022 (`ApJ 926, 120`) are not hosted in VizieR and publisher HTML blocked automated access; parent-owned channels (ADS/NASA archive/arXiv) should cross-check those 6 tables if not already covered.",
        "- **Clean segregation from known planet b:** `P_0 / P_b = 6.6872` (half: `3.3436`, double: `13.3744`), far from any integer alias or 1:1/2:1/3:1 harmonic of `Kepler-992 b` (`20.16034 d`).",
        "",
        "## 2. Host Star Parameters (Consensus Static Values)",
        "| Source | Teff (K) | log g (cgs) | [Fe/H] (dex) | M* (Msun) | R* (Rsun) | Dist (pc) | Age (Gyr) | Notes |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
        "| Gaia DR3 (`I/355/gaiadr3`) & BJ21 (`I/352/gedr3dis`) | 4769 | 4.56 | +0.02 | — | — | 259.8 ± 0.8 | — | `Plx = 3.8227 ± 0.0112 mas`, `G = 13.378`, `BP-RP = 1.205`, `RUWE = 1.011`, `NSS = 0` |",
        "| TIC v8.2 (`IV/39/tic82`) | 4773 ± 107 | 4.56 ± 0.08 | -0.05 ± 0.04 | 0.769 ± 0.088 | 0.759 ± 0.046 | 259.6 ± 1.1 | — | `LClass = DWARF`, `Rcont = 0.0413` |",
        "| Berger+ 2020 GKSPC (`J/AJ/159/280`) | 4762 | 4.58 | +0.01 | 0.752 | 0.735 | 259.3 | 8.29* | `RUWE = 0.949`, `Ncomp = 0`, `GOF = 1.0` |",
        "| CKS I/VII/X (`J/AJ/154/107`, `156/264`, `163/179`) | 4890–4914 | 4.63 | +0.02–+0.03 | 0.77–0.78 | 0.72–0.75 | 259.6 | 2.2–6.6 | Keck-HIRES; `vsini = 2.8 km/s`, `RCF = 1.002`, `SB2 = 1` (clean), `CXM = 1` |",
        "| SWEET-Cat 2024 (`J/A+A/691/A53`) | 4913 | 4.63 | +0.02 | 0.744 | 0.718 | 261.6 | — | Homogeneous spectroscopic compilation |",
        "| Mathur+ 2023 / See+ 2024 / Berger+ 2018 Li | 4773–4914 | 4.63–4.66 | -0.05 to +0.02 | 0.77–0.79 | 0.72 | — | 2.6–4.1 | `EW(Li) = 3.5 ± 4.1 mÅ` (`A(Li) < 0.09`, Li-depleted mature K3V); thin disk (`TD/D = 0.042`) |",
        "",
        "- **Static orbital scale** (for `M* ≈ 0.77 Msun`, `R* ≈ 0.73 Rsun`, `Teff ≈ 4890 K`): `P = 134.816 d` corresponds to `a ≈ 0.473 AU`, `a/R* ≈ 139`, circular central transit duration `T14 ≈ 7.4 hr`, `Teq(A=0) ≈ 293 K` (half `67.408 d`: `0.298 AU`, `T14 ≈ 5.9 hr`, `369 K`; double `269.633 d`: `0.751 AU`, `T14 ≈ 9.3 hr`, `233 K`).",
        "",
        "## 3. Multiplicity & High-Resolution Imaging",
        "- **No stellar companion detected across imaging, spectroscopy, or astrometry:**",
        "  - **Keck II / NIRC2 NRM + AO (`K'` band, Kraus+ 2016 `J/AJ/152/8`, Furlan+ 2017 `J/AJ/153/71`)**: `0` companions (`Nc = 0`, `I/PSF = 0`, `NRMc = ''`). Deep contrast limits:",
        "    - NRM: `ΔK' = 2.71` (15 mas / 3.9 AU), `3.45` (20 mas / 5.2 AU), `4.39` (30 mas / 7.8 AU), `4.68` (40–160 mas / 10–42 AU).",
        "    - Direct AO: `ΔK' = 4.9` (150 mas / 39 AU), `5.9` (200 mas), `6.4` (300 mas), `7.5` (500 mas / 130 AU), `8.0` (1000–2000 mas / 260–520 AU).",
        "  - **Robo-AO (`i'`, `LP600`, Baranec+ 2016 `J/AJ/152/18`, Furlan+ 2017)**: PSF `0.12\"`, `0` companions (`Comp = ''`, `B16 = 0`).",
        "  - **High-resolution spectroscopy (CKS X `J/AJ/163/179`)**: `SB2 = 1` (clean single-star code shared by 1,669/1,715 stars; no secondary spectrum detected in Keck-HIRES ReaMatch).",
        "  - **Gaia DR3 astrometry & wide binaries**: `RUWE = 1.011`, `NSS = 0` (0 hits across all 9 `I/357/*` tables), `0` matches in El-Badry+ 2021 wide-binary catalog (`J/MNRAS/506/2269` within 30\"), and `0` comoving companions in the 60\" Gaia DR3 cone.",
        "- **Residual multiplicity blind spot**: Very faint M-dwarf companions (`ΔK' > 4.7` inside 0.15\" or close unresolved binaries `< 15 mas ≈ 3.9 AU` with low mass ratio / small flux ratio `< 1%` below HIRES ReaMatch and Gaia RUWE sensitivity) are not fully excluded by static metadata alone.",
        "",
        "## 4. Stellar Rotation & Activity Alias Risks",
        "- **Strong, well-established K3V spot modulation:** `Prot = 25.58–26.13 d` across 6 catalogs (`Santos+ 2019: 25.58 ± 1.85 d`, `Reinhold+ 2023 ACF: 25.71 d / GPS: 23.85 d`, `Mazeh+ 2015: 25.77 ± 0.25 d`, `Walkowicz+ 2013: 25.82 d`, `McQuillan+ 2013: 25.953 ± 0.023 d`, `Angus+ 2018 GP: 26.127 d`), plus differential-rotation half-harmonics in `Reinhold+ 2013` (`P1 = 13.3841 ± 0.0975 d`, `P2 = 12.0276 ± 0.0484 d`).",
        "- **High photometric & chromospheric activity:** `Rvar = 1.16–1.24%` (`12,413 ppm`, Mazeh+ 2015; `Rvar6h = 1.231%`, Reinhold+ 2023), `Sph = 3,402 ± 89 ppm` (Santos+ 2019), `S = 0.476` and `log R'_HK = -4.548` (Isaacson+ 2024 CKS XI).",
        "- **Harmonic / alias check vs `134.816294 d` (half `67.408147 d`, double `269.6326 d`):**",
        "  - Against fundamental `Prot ≈ 25.58–26.13 d`: `134.816 / Prot = 5.16–5.27` (+3.2% to +5.4% off `5×Prot`), half `67.408 / Prot = 2.58–2.64` (non-integer), double `269.633 / Prot = 10.32–10.54` (non-integer). **Not an exact fundamental rotation harmonic.**",
        "  - **Watch item (differential-rotation half-harmonic & spot noise):** `134.816 / 13.3841 = 10.073` (+0.73% from `10×P1`), and `67.408 / 13.3841 = 5.036` (+0.73% from `5×P1`). More importantly, `~1.2%` starspot variability (`~12,000 ppm`) is ~10–50× larger than typical small-planet transits, posing a significant risk of **detrending residuals, spot-crossing distortions, or active-region evolution mimics** for a long-period few-event signal.",
        "",
        "## 5. Crowded-Neighbor & Background Eclipsing Binary (BEB) Risks",
        "- **Very clean immediate field (low dilution):** Zero Gaia DR3 neighbors within `6.0\"`; total Gaia flux ratio from all neighbors within `20\"` is only **`0.49%`** (`radius dilution factor = 1.0025`, matching CKS VII `RCF = 1.002` and TIC v8.2 `Rcont = 0.0413` for TESS's 21\" pixels).",
        "- **Specific faint-neighbor BEB risk budget (within 30\"):**",
        "| Gaia DR3 Source | Sep (\") | Gmag | ΔG | Flux Ratio | Max 50% BEB Depth (ppm) | Max 100% BEB Depth (ppm) | Plx (mas) | Comoving? |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for n in neighbors:
        if n["sep_arcsec"] <= 30.0:
            plx_s = f"{n['plx_mas']:.3f}" if n["plx_mas"] is not None else "—"
            md_lines.append(
                f"| `{n['source_id']}` | {n['sep_arcsec']:.2f} | {n['Gmag']:.2f} | +{n['delta_G']:.2f} | "
                f"{n['flux_ratio']:.5f} | {n['max_diluted_50pct_beb_ppm']:.0f} | {n['max_diluted_100pct_beb_ppm']:.0f} | "
                f"{plx_s} | {'Yes' if n['comoving_candidate'] else 'No'} |"
            )
    md_lines += [
        "",
        "- **KIC note:** `KIC 10454640` (`r = 7.74\"`, `Kp = 19.04`, `ΔKp = +5.65`, flux ratio `0.0055`) lies between the two faint Gaia DR3 background stars at `6.19\"` (`G = 20.11`, `ΔG = +6.73`) and `8.78\"` (`G = 19.92`, `ΔG = +6.54`). Neither star is in Kirk+ 2016 Kepler EB (`0` hits within 15\"), but **if the provisional outer signal has depth ≤ ~1,000–1,200 ppm, either of those two background stars at 6.2\"–8.8\" (1.5–2.2 Kepler pixels) could energetically host a deep BEB** unless ruled out by pixel/centroid vetting (outside this static scope). Brighter neighbors (`G = 17.32` at `29.3\"`, `G = 15.16` at `40.2\"`, `G = 14.86` at `51.4\"`) lie well outside typical Kepler apertures but enter TESS apertures.",
        "",
        "## 6. Retained Files & Resource Audit",
        f"- **Network used:** `{total_net_bytes:,}` bytes (`{total_net_bytes / (1024*1024):.3f} MB` << 200 MB limit), 0 forbidden domains contacted.",
        f"- **Free disk space:** `{summary['compliance_audit']['free_disk_gib']:.2f} GiB` (>= 11.5 GiB reserve).",
        "- **Retained artifacts (relative paths):** `./bib992/report.md`, `./bib992/analysis_summary.json`, `./bib992/citations.json`, `./bib992/checksums.sha256`, `./bib992/simbad_static.json`, `./bib992/vizier_schemas.json`, `./bib992/vizier_static_results.json`, `./bib992/vizier_static_followup.json`, `./bib992/priority_channels.json`, `./bib992/step5_priority_and_readmes.json`, `./bib992/step6_verify_details.json`, `./bib992/step7_zooniverse_and_readmes.json`, `./bib992/step8_final_checks.json`, and scripts `./bib992/step*.py`.",
        "",
        "*Note: This static metadata/literature review makes no validation or mission-completion claims.*",
    ]
    (OUT_DIR / "report.md").write_text("\n".join(md_lines) + "\n")

    # 8. Compute SHA-256 checksums of all retained files in ./bib992 (relative paths) and check total retained < 15 MB
    files = sorted(p for p in OUT_DIR.iterdir() if p.is_file() and p.name != "checksums.sha256")
    total_disk_bytes = 0
    checksum_lines = []
    for p in files:
        data = p.read_bytes()
        total_disk_bytes += len(data)
        h = hashlib.sha256(data).hexdigest()
        checksum_lines.append(f"{h}  ./bib992/{p.name}")
    checksum_path = OUT_DIR / "checksums.sha256"
    checksum_path.write_text("\n".join(checksum_lines) + "\n")
    total_disk_bytes += checksum_path.stat().st_size

    assert total_disk_bytes < 15 * 1024 * 1024, f"Exceeded 15 MB retained limit: {total_disk_bytes}"
    assert total_net_bytes < 200 * 1024 * 1024, f"Exceeded 200 MB network limit: {total_net_bytes}"
    assert summary["compliance_audit"]["free_disk_gib"] >= 11.5, "Free disk space below 11.5 GiB reserve!"

    print(f"Report written: ./bib992/report.md")
    print(f"Summary written: ./bib992/analysis_summary.json")
    print(f"Citations written: ./bib992/citations.json")
    print(f"Checksums written: ./bib992/checksums.sha256 ({len(checksum_lines)} files)")
    print(f"Total retained in ./bib992: {total_disk_bytes:,} bytes ({total_disk_bytes / (1024*1024):.3f} MB < 15 MB)")
    print(f"Total network bytes: {total_net_bytes:,} bytes ({total_net_bytes / (1024*1024):.3f} MB < 200 MB)")
    print(f"Free disk space: {summary['compliance_audit']['free_disk_gib']:.2f} GiB (>= 11.5 GiB)")


if __name__ == "__main__":
    main()
