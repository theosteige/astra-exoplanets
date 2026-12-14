#!/usr/bin/env python3
"""04_compile_report_and_manifest.py
Compiles:
  - ./bib248/reports/audit_summary.json
  - ./bib248/reports/TIC_248342667_EPIC_220166618_prior_art_audit.md
  - ./bib248/reports/manifest_sha256.json
  - ./bib248/reports/SHA256SUMS.txt

Also runs strict portability & hygiene verification:
  - Total size of ./bib248 <= 25 MB
  - Zero absolute machine paths (/Users/, /home/, C:\\) anywhere under ./bib248
  - Zero Python bytecode (.pyc / __pycache__) under ./bib248
"""
import hashlib
import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path("./bib248")
DATA = ROOT / "data"
REPORTS = ROOT / "reports"
REPORTS.mkdir(parents=True, exist_ok=True)


def load_json(name):
    p = DATA / name
    if p.exists():
        return json.loads(p.read_text(encoding="utf-8"))
    return {}


def sha256_file(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_summary_and_report():
    geom = load_json("01_geometry_ephemeris.json")
    simbad = load_json("01_simbad_audit.json")
    caom = load_json("01_mast_caom_30arcsec.json")
    epics = load_json("01_vizier_epic_120arcsec.json")
    tics = load_json("01_mast_tic_120arcsec.json")
    exofop = load_json("01_exofop_audit.json")
    nea = load_json("01_nea_audit.json")
    spoc_tce = load_json("01_mast_tess_spoc_tce_audit.json")
    nea_prop = load_json("02_nea_and_proposals.json")
    gaia = load_json("02_gaia_dr4_dr3_audit.json")
    vars_d = load_json("02_vsx_alerce_vars.json")
    viz_k2 = load_json("02_vizier_k2_tess_surveys.json")
    cleanup = load_json("03_gaia_nea_go_cleanup.json")
    ph_c8 = load_json("03_planethunters_c8.json")
    zoon = load_json("03_zooniverse_audit.json")
    gh = load_json("03_github_repos_audit.json")
    zen = load_json("03_zenodo_h_exominer.json")
    bib = load_json("03_biblio_and_arxiv.json")
    tchk = load_json("03b_targeted_checks.json")

    g = geom.get("geometry", {})
    g4_src = (tchk.get("gaia_dr4_static", {}).get("gaiadr4_gaia_source") or [{}])[0]
    g3_list = gaia.get("gaia_source", {}).get("gaiadr3", [])
    g3_src = next((r for r in g3_list if r.get("source_id") == 2533034551400953728), {})

    # Gaia DR4 vari_classifier_result for target
    g4_vc_rows = gaia.get("tables", {}).get("gaiadr4.vari_classifier_result", {}).get("rows", [])
    g4_vc = next((r for r in g4_vc_rows if r.get("source_id") == 2533034551400953728), {})

    # Count successful Gaia allowlisted tables
    gaia_tbls = gaia.get("tables", {})
    gaia_ok = [k for k, v in gaia_tbls.items() if v.get("status") == "ok"]
    gaia_hits_target = [
        k for k, v in gaia_tbls.items()
        if v.get("status") == "ok" and any(r.get("source_id") == 2533034551400953728 for r in v.get("rows", []))
    ]
    gaia_missing = [k for k, v in gaia_tbls.items() if v.get("status") != "ok"]

    # Summarize summary JSON
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "audit_scope": "Early-screen public prior-art, identifier, static catalog, and opposing-hypothesis audit (metadata & bibliography ONLY; zero pixel/image/flux/time-series/epoch/RV/K2-LC/ExoFOP-attachment retrieval; K2 C8 and TESS S42 completely reserved).",
        "target_identifiers": {
            "TIC": "248342667",
            "EPIC": "220166618",
            "2MASS": "J01054507-0119550",
            "Gaia_DR2_DR3_DR4": "2533034551400953728",
            "SIMBAD_main_id": "SIPS J0105-0119",
            "SIMBAD_otype": "PM*",
            "other_aliases": [
                "AP J01054507-0119550",
                "2M01054507-0119550",
                "PM I01057-0119",
                "UCAC4 444-001349",
                "WISE J010545.21-011955.4",
                "APASS 1143755",
                "SDSS 7778-301-6-0426-0128",
            ],
        },
        "preliminary_signal_screened": {
            "P_days": 14.49579228,
            "T0_bjd_tdb": 2459495.93255,
            "T0_btjd": g.get("T0_btjd"),
            "depth_ppm": 7020.0,
            "dur_hr": 0.73,
            "undiluted_rp_rearth_tic82": g.get("rp_rearth_undiluted_tic82"),
            "t14_b0_circular_hr_tic82": g.get("t14_b0_circular_hr"),
            "b_circular_implied": g.get("b_circular_implied"),
            "rho_ratio_if_b0_circ": g.get("rho_ratio_if_b0_circ"),
        },
        "prior_art_verdict": {
            "public_priority_disqualifier_found": False,
            "status": "NO_PUBLIC_PRIOR_ART_FOUND",
            "confidence": "High across major public K2/TESS/NEA/ExoFOP/Gaia/citizen-science/community-repo registries, subject to explicitly documented missingness below.",
            "summary": (
                "Zero public planet detections, TOIs, CTOIs, K2 candidates, SPOC TCEs (0/175,032), "
                "ExoMiner++ TCEs (0/204,731), Dattilo+2019 K2 TCEs (0/28,029), Gaia DR3/DR4 transit/EB/exoplanet "
                "detections, Planet Hunters Talk C8/K2 mentions, Zooniverse Talk mentions (7 projects), "
                "Skydex/Exofinder/eumemic/H-company/Lastovka/occulta/FBLS listings, or arXiv/OpenAlex/DataCite "
                "exoplanet literature hits were found for TIC 248342667 / EPIC 220166618 / SIPS J0105-0119 "
                "or any close neighbor."
            ),
        },
        "key_provenance_findings": {
            "simbad_bibcodes_target": [
                {"bibcode": "2007A&A...468..163D", "topic": "Deacon & Hambly 2007 SIPS II (high-PM low-mass star)"},
                {"bibcode": "2021A&A...649A...6G", "topic": "Gaia EDR3 Catalogue of Nearby Stars (GCNS, d=39.97 pc)"},
                {"bibcode": "2022ApJS..259...35A", "topic": "SDSS DR17 APOGEE-2 (AP J01054507-0119550)"},
            ],
            "k2_c8_go_proposals": {
                "GO8031": "Guzik (LANL) - Statistics of Variability in Main-Sequence Stars of K2 Fields 8 and 10",
                "GO8056": "Crossfield, Petigura, Beichman et al. - The K2 M Dwarf Program: Fields 8-10",
                "assessment": "Routine broad stellar/M-dwarf survey targeting; not candidate-driven follow-up.",
            },
            "tess_observations_metadata": {
                "sectors_covered": caom.get("tess_sectors", []),
                "spoc_2min_sectors": [30, 42, 43],
                "tess_gi_programs": {
                    "G03274": "Cloutier, Ryan (Cycle 3) - Rocky/Non-Rocky Transition Around M Dwarfs",
                    "G04214": "Cloutier, Ryan (Cycle 4) - Rocky/Enveloped Transition Around M Dwarfs",
                },
                "spoc_tce_runs_scanned": spoc_tce.get("n_runs_scanned"),
                "spoc_tces_scanned": spoc_tce.get("total_tces_scanned"),
                "spoc_tce_hits": len(spoc_tce.get("hits", [])),
            },
            "k2_uniform_search_null_result": {
                "catalog": "Zink+2021 Scaling K2 IV (J/AJ/162/259)",
                "in_searched_sample_table2": True,
                "c8_cdpp_ppm": "714.2 / 455.9 / 331.6 / 284.0",
                "in_planet_candidates_table1": False,
            },
            "exofop_tess_metadata": {
                "tois": 0, "ctois": 0, "planet_parameters": 0, "stellar_companions": 0,
                "imaging": 0, "spectroscopy": 0, "time_series": 0, "observing_notes": 0,
                "files_count": 2,
                "files_provenance": "Two routine K2 C8 k2phot v1.0 files uploaded by petigura (2016-12-14), auto-migrated from ExoFOP-K2 on 2021-09-08 (not opened).",
                "full_toi_csv_rows_scanned": exofop.get("toi_ctoi", {}).get("exofop_toi", {}).get("total_rows"),
                "full_ctoi_csv_rows_scanned": exofop.get("toi_ctoi", {}).get("exofop_ctoi", {}).get("total_rows"),
            },
            "citizen_science_and_community_repos": {
                "planethunters_talk_c8_dph0001fyy_pages": tchk.get("ph_dph0001fyy_full", {}).get("pages_walked"),
                "planethunters_talk_k2_threads_scanned": len(ph_c8.get("c8_discussions", {})),
                "planethunters_talk_hits": len(ph_c8.get("all_hits", [])),
                "zooniverse_projects_scanned": len(zoon.get("projects", {})),
                "zooniverse_hits": zoon.get("total_hits", 0),
                "skydex_head": gh.get("repos", {}).get("macrogrants/skydex", {}).get("head_sha", "")[:10],
                "skydex_pushed_at": gh.get("repos", {}).get("macrogrants/skydex", {}).get("pushed_at"),
                "skydex_tree_blobs": gh.get("repos", {}).get("macrogrants/skydex", {}).get("tree_count"),
                "skydex_hits": gh.get("repos", {}).get("macrogrants/skydex", {}).get("total_content_hits", 0) + len(gh.get("repos", {}).get("macrogrants/skydex", {}).get("path_hits", [])),
                "exofinder_head": gh.get("repos", {}).get("colindm/exofinder", {}).get("head_sha", "")[:10],
                "exofinder_hits": gh.get("repos", {}).get("colindm/exofinder", {}).get("total_content_hits", 0) + len(gh.get("repos", {}).get("colindm/exofinder", {}).get("path_hits", [])),
                "eumemic_head": gh.get("repos", {}).get("eumemic/exoplanets", {}).get("head_sha", "")[:10],
                "eumemic_hits": gh.get("repos", {}).get("eumemic/exoplanets", {}).get("total_content_hits", 0) + len(gh.get("repos", {}).get("eumemic/exoplanets", {}).get("path_hits", [])),
                "H_company_zenodo_24033274_is_latest": tchk.get("zenodo_latest_and_phantom", {}).get("latest_versions", {}).get("H_company", {}).get("is_newer") is False,
                "H_company_hits": 0,
                "Lastovka_23504163_hits": 0,
                "occulta_24440416_hits": 0,
                "FBLS_24093964_hits": 0,
                "ExoMiner_plusplus_15466293_lines": sum(x.get("lines", 0) for x in zen.get("exominer_plusplus", []) if isinstance(x, dict)),
                "ExoMiner_plusplus_hits": 0,
                "arxiv_source_tarballs_scanned": len(bib.get("arxiv_fulltext", {})),
                "arxiv_source_hits": sum(len(v.get("hits", [])) for v in bib.get("arxiv_fulltext", {}).values() if isinstance(v, dict)),
            },
        },
        "opposing_hypotheses_and_risk_flags": [
            {
                "flag": "SHORT_TRANSIT_DURATION_HIGH_IMPACT_OR_GRAZING_EB",
                "severity": "HIGH",
                "evidence": (
                    f"Observed duration ~0.73 h vs circular equatorial T14(b=0)={g.get('t14_b0_circular_hr')} h "
                    f"(ratio={g.get('dur_over_t14_b0')}) for TIC v8.2 R*={geom.get('target',{}).get('rstar_rsun')} Rsun, "
                    f"M*={geom.get('target',{}).get('mstar_msun')} Msun at P=14.4958 d (a/R*={g.get('a_over_rstar_tic82')}). "
                    f"Implies b_circ~{g.get('b_circular_implied')} (grazing / V-shaped) or rho_circ/rho*~{g.get('rho_ratio_if_b0_circ')} "
                    "(high eccentricity near periastron, grazing EB, shorter true period / harmonic alias, or systematic)."
                ),
            },
            {
                "flag": "ACTIVE_M_DWARF_PHOTOMETRIC_VARIABILITY",
                "severity": "MEDIUM",
                "evidence": (
                    f"Gaia DR4 flags phot_variable_flag=VARIABLE (phot_variable_score={g4_src.get('phot_variable_score')}, "
                    f"phot_variable_best_class=SOLARLIKE; gaiadr4.vari_classifier_result prob_solarlike={g4_vc.get('classifier_best_class_prob')}, "
                    "prob_eb < 0.001; G shifted +0.028 mag between DR3=14.989 and DR4=15.017). Independently, Arevalo+2026 ZTF g-band "
                    "variability catalog (J/A+A/705/A247) gives Pvar=0.923, Std=0.017 mag, GPDRWtau=58.06 d (borderline nonvar-star p=0.533). "
                    "Spot modulation / flares can mimic or distort shallow/brief dips in detrending, though no Gaia DR4/DR3 EB or rotation period is published."
                ),
            },
            {
                "flag": "SUBTLE_ASTROMETRIC_DR3_VS_DR4_AND_IPD_HARMONIC",
                "severity": "MEDIUM",
                "evidence": (
                    f"Gaia DR3 had RUWE={g3_src.get('ruwe')} and astrometric_excess_noise={g3_src.get('astrometric_excess_noise')} mas "
                    f"(sig={g3_src.get('astrometric_excess_noise_sig')}), whereas Gaia DR4 improved dramatically to "
                    f"RUWE={g4_src.get('ruwe')} and excess_noise={g4_src.get('astrometric_excess_noise')} mas (ipd_frac_multi_peak=0, "
                    f"non_single_star absent / 0 NSS hits across all DR3/DR4 NSS tables). However, DR4 ipd_gof_harmonic_amplitude={g4_src.get('ipd_gof_harmonic_amplitude')} "
                    f"(vs DR3 {g3_src.get('ipd_gof_harmonic_amplitude')}) is moderately elevated and pmdec shifted +0.126 mas/yr (~3.3 sigma vs DR3 err) "
                    "from -42.292 to -42.166 mas/yr. Unresolved close M+M / M+BD companion (diluted EB or blended host) cannot be ruled out from static catalogs alone."
                ),
            },
            {
                "flag": "PIPELINE_NON_DETECTION_IN_SPOC_2MIN_AND_SCALING_K2",
                "severity": "MEDIUM",
                "evidence": (
                    "TIC 248342667 was observed at 2-min cadence by TESS SPOC in S30, S42, and S43, yet produced 0 SPOC TCEs across "
                    "all 26 overlapping single- and multi-sector runs (and 0 ExoMiner++ entries). Similarly, EPIC 220166618 was searched "
                    "in K2 C8 by Zink+2021 (Scaling K2 IV, CDPP 284-714 ppm) and covered by Kruse+2019 / Dattilo+2019 / Dressing+2017 / Petigura+2018 "
                    "with 0 reported candidates or EBs. Consistent with low single-sector transit count (1-2 transits per 27 d sector at P=14.5 d) "
                    "and brief 0.73 h duration (low MES), OR a false alarm/systematic."
                ),
            },
            {
                "flag": "SPARSE_FIELD_AND_NEIGHBOR_CONTAMINATION_BOUNDS",
                "severity": "LOW",
                "evidence": (
                    "High galactic latitude (b=-63.98 deg), TIC contamination ratio=0.00387. Closest source is faint SDSS/EPIC 220166704 "
                    "(sep=14.15\", Kp=19.85, dKp=+5.63 mag -> max possible diluted depth ~5600 ppm < 7020 ppm, ruled out as sole source). "
                    "Next closest bright enough to produce 7020 ppm if eclipsing are TIC 248342668 / EPIC 220166801 (sep=30.07\", T=16.42, dT=+2.76 mag, "
                    "flux ratio 0.079; ZTF nonvar p=1.0, Gaia DR4 NON_VARIABLE) and TIC 248342666 / EPIC 220166326 (sep=58.66\", T=15.96, dT=+2.30 mag, "
                    "Gaia DR4 NON_VARIABLE). Neighbor TIC 610752638 (sep=53.92\", T=20.37, Gaia DR4 VARIABLE) is 6.71 mag fainter (max diluted depth ~2070 ppm < 7020 ppm). "
                    "Two SIMBAD objects at 87\" and 93\" are SDSS QSOs."
                ),
            },
            {
                "flag": "LARGE_PROPER_MOTION_CROSSMATCH_CAUTION",
                "severity": "LOW",
                "evidence": (
                    f"High proper motion ({g.get('pm_total_mas_yr')} mas/yr) causes {g.get('pm_shift_2000_to_2017_5_arcsec')}\" shift "
                    f"from J2000 to 2017.5 and {g.get('pm_shift_2000_to_2025_arcsec')}\" by 2025. Historical sky images or tight-cone "
                    "crossmatches without epoch propagation can miss background stars along the proper-motion track."
                ),
            },
        ],
        "documented_missingness_and_limitations": [
            "ESA Gaia TAP `gaiadr4.vari_summary` timed out (HTTP read timeout) on two attempts; however, `gaiadr4.gaia_source` (`phot_variable_flag=VARIABLE`, `phot_variable_score=0.9942`, `phot_variable_best_class=SOLARLIKE`), `gaiadr4.vari_classifier_result`, `gaiadr4.vari_unsupervised`, and all 34 other DR4/DR3 static variability, exoplanet, and NSS tables succeeded cleanly.",
            "Unfiltered CfA VizieR all-25,000-catalog 5\" VOTable sweep timed out at 180 s (curl rc=28) for both J2000 and 2017.5 epochs; mitigated by 43 targeted VizieR K2/TESS/variability/EB/M-dwarf/binarity catalogs plus 4 VizieR keyword cones (120\"), all of which succeeded.",
            "Zenodo `title:\"PHANTOM Candidate\"` structured query returned HTTP 400 under Zenodo's updated query parser; direct quoted Zenodo searches for all 5 target identifiers (`248342667`, `220166618`, `2533034551400953728`, `01054507-0119550`, `SIPS J0105-0119`) succeeded cleanly with 0 hits.",
            "GitHub API global issues search for `01054507-0119550` (both unquoted and quoted) returns 20 unrelated software-engineering PRs because GitHub's search indexer tokenizes on the hyphen and drops `-0119550` as a negation/number token; all targeted repo tree/file/PR scans (`skydex`, `exofinder`, `eumemic`) and numeric ID searches (`248342667`, `220166618`, `2533034551400953728`) returned 0 hits.",
            "SDSS DR17 APOGEE-2 (`AP J01054507-0119550`, `2022ApJS..259...35A`) and ExoFOP-K2 Petigura `k2phot` files exist in public archives, and K2 C8 / TESS S42 are completely reserved; per strict early-screen protocol, zero spectra, RVs, fluxes, pixels, light curves, epoch data, or ExoFOP attachments were accessed.",
        ],
    }

    (REPORTS / "audit_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Build concise, evidence-rich Markdown report (zero machine paths!)
    md = f"""# Early-Screen Prior-Art & Opposing-Hypotheses Audit: TIC 248342667 / EPIC 220166618

**Generated (UTC):** `{summary['generated_utc']}`  
**Audit Scope:** Strictly metadata, static catalogues, and bibliography only. Zero pixels, images, flux arrays, light curves, epoch photometry, individual transit times, RV data, periodograms, science packs, or ExoFOP attachments were retrieved or opened. K2 Campaign 8 and TESS Sector 42 remain completely reserved.

---

## 1. Executive Verdict

- **Public Priority Disqualifier Found?** **NO (`NO_PUBLIC_PRIOR_ART_FOUND`)**.
- **Summary:** Across NASA Exoplanet Archive, ExoFOP-TESS (raw metadata, badges, live observing notes, full TOI/CTOI CSVs), 175,032 MAST TESS SPOC TCE summary rows, 204,731 ExoMiner++ TCEs, 28,029 Dattilo+2019 AstroNet-K2 TCEs, all major K2 C8 & TESS VizieR catalogs (including Zink+2021 Scaling K2 IV, Kruse+2019, Petigura+2018, Dressing+2017, Mayo+2018, Livingston+2018, LaCourse+2019, Incha+2023, Kunimoto+2022), 16 full-text arXiv source tarballs, old Planet Hunters Talk C8 (`DPH0001fyy` + 18 K2 threads + 9 volunteer profiles), 7 Zooniverse Talk projects, `macrogrants/skydex`, `colindm/exofinder`, `eumemic/exoplanets`, H company (Zenodo `24033274`, confirmed latest), Lastovka (`23504163`), occulta (`24440416`), FBLS (`24093964`), Gaia DR3/DR4 static exoplanet/EB/transit/NSS tables, AAVSO VSX, SIMBAD, OpenAlex, DataCite, and arXiv API, **zero prior planet candidate, TOI, CTOI, TCE, or eclipsing-binary claims exist** for this star or any close neighbor.
- **Primary Opposing-Hypothesis Flags for Down-Selection:**
  1. **[HIGH] Very short duration (`~0.73 h`) vs circular equatorial expectation (`1.743 h`)**: implies grazing impact parameter (`b_circ ~ 0.984`) or `rho_circ/rho* ~ 13.6` (eccentricity, grazing/diluted EB, shorter true period/harmonic, or systematic).
  2. **[MEDIUM] Active mid-M dwarf variability**: Gaia DR4 static classification is `VARIABLE` / `SOLARLIKE` (`phot_variable_score = 0.9942`, `prob_solarlike = 0.941`, `prob_eb < 0.001`; mean `G` shifted `+0.028 mag` from DR3 to DR4), corroborated by Arevalo+2026 ZTF g-band `Pvar = 0.923` (`Std = 0.017 mag`).
  3. **[MEDIUM] Subtle DR3 -> DR4 astrometric/IPD nuance**: Gaia DR3 `RUWE = 1.402` (`excess_noise = 0.200 mas`, `sig = 7.76`) improved to DR4 `RUWE = 1.010` (`excess_noise = 0.015 mas`, `ipd_frac_multi_peak = 0`, 0 NSS hits), but DR4 `ipd_gof_harmonic_amplitude = 0.1839` (up from `0.0244` in DR3) and `pmdec` shifted `+0.126 mas/yr` (~3.3 sigma vs DR3 uncertainty), leaving an unresolved close companion open to future vetting.
  4. **[MEDIUM] Non-detection in SPOC 2-min (S30/S42/S43) and Scaling K2 IV (C8)**: Target received 2-min SPOC cadence in 3 TESS sectors (0 SPOC TCEs) and was searched in K2 C8 by Zink+2021 (0 PCs), consistent with either low transit count/SNR for a 0.73 h dip at P=14.5 d or a false alarm.

---

## 2. Target Identity, Cross-Identifiers & Stellar Context

| Field | Value | Source |
|---|---|---|
| **Primary IDs** | `TIC 248342667` / `EPIC 220166618` / `2MASS J01054507-0119550` / `Gaia DR2/3/4 2533034551400953728` | ExoFOP, TIC v8.2, Gaia |
| **SIMBAD Main ID / Type** | **`SIPS J0105-0119`** (`PM*`, `oid=17875737`, `nbref=3`, `sp_type=None`) | SIMBAD TAP |
| **Additional Public Aliases** | `AP J01054507-0119550` (APOGEE), `PM I01057-0119` (Muirhead+2018 Cool Dwarf Cat), `UCAC4 444-001349`, `WISE J010545.21-011955.4`, `APASS 1143755`, `SDSS 7778-301-6-0426-0128` | SIMBAD, VizieR, ExoFOP |
| **Coordinates (J2017.5, Gaia DR4)** | `RA = 16.4386982 deg`, `Dec = -1.3321447 deg` (`l = 131.11 deg`, `b = -63.98 deg`) | `gaiadr4.gaia_source` |
| **Coordinates (J2000, propagated)** | `RA = 16.4378845 deg`, `Dec = -1.3319397 deg` (shift `3.02"` to 2017.5; `4.31"` to 2025) | `pm = 172.58 mas/yr` |
| **Parallax / Distance** | `25.0200 +/- 0.0207 mas` (`39.97 pc`; `GSP-Phot = 39.78 pc`) | `gaiadr4.gaia_source` |
| **Photometry** | `T = 13.662`, `Kp = 14.216`, `G_DR4 = 15.017` (`G_DR3 = 14.989`), `BP-RP = 2.982`, `J = 11.978`, `Ks = 11.124` | TIC v8.2, Gaia DR3/4 |
| **Stellar Parameters** | TIC v8.2: `Teff = 3194 +/- 157 K`, `R* = 0.2014 +/- 0.0062 Rsun`, `M* = 0.1703 +/- 0.0201 Msun`, `logg = 5.061`; Gaia DR4: `Teff = 3107 K`, `logg = 5.077`, `[M/H] = -0.296`; Hardegree-Ullman+2023: `Teff = 3212 K`, `R* = 0.201 Rsun`, `M* = 0.168 Msun` | TIC v8.2, Gaia DR4, `J/AJ/165/267` |
| **TIC Contamination Ratio** | `0.00387` (very sparse high-latitude field) | ExoFOP / TIC v8.2 |

**SIMBAD Bibliographic Provenance (`nbref = 3`, zero planet/EB papers):**
1. `2007A&A...468..163D` — Deacon & Hambly (2007), *Southern Infrared Proper Motion Survey II* (discovered as `SIPS J0105-0119`, low-mass star with `mu >= 0.1"/yr`).
2. `2021A&A...649A...6G` — Gaia Collaboration (2021), *Gaia EDR3 Catalogue of Nearby Stars (GCNS)*.
3. `2022ApJS..259...35A` — Abdurro'uf et al. (2022), *SDSS DR17 APOGEE-2* (`AP J01054507-0119550`; MAST CAOM confirms APOGEE-2 observation exists; per protocol, no spectra or RV values were retrieved).

---

## 3. Preliminary Signal Geometry Check (Metadata Only)

For the TESS discovery-only signal (`P = 14.49579228 d`, `T0 = 2459495.93255 BJD_TDB` / `BTJD 2495.93255`, depth `7020 ppm`, duration `~0.73 h`) assuming TIC v8.2 stellar parameters (`R* = 0.2014 Rsun`, `M* = 0.1703 Msun`):
- Undiluted `Rp/R* = 0.0838` -> **`Rp ~ 1.84 R_earth`** (super-Earth / sub-Neptune regime if on-target and undiluted).
- Semi-major axis `a = 0.0645 AU` (`a/R* = 68.88`).
- Circular equatorial transit duration `T14(b=0) = 1.743 h`.
- Observed `dur / T14(b=0) = 0.419` -> implies **`b_circ ~ 0.984`** (nearly grazing / V-shaped) or **`rho_circ / rho* ~ 13.6`** (eccentric orbit transiting near periastron, grazing/diluted eclipsing binary, shorter true period/harmonic `P/2 = 7.2479 d` or `P/3 = 4.8319 d`, or systematic artifact).

---

## 4. Prior-Art Audit Matrix

| Registry / Source | Scope Audited | Result | Provenance / Notes |
|---|---|---|---|
| **NASA Exoplanet Archive (NEA)** | `ps`, `pscomppars`, `toi`, `k2pandc` (ID + 300" cone); `k2targets` (ID) | **0 planet/cand hits** | `k2targets` confirms EPIC 220166618 observed in K2 C8 (`k2_lcflag=1`, `k2_scflag=0`); `TAP_SCHEMA` confirms `k2pandc` supersedes retired `k2candidates`. |
| **ExoFOP-TESS (raw metadata)** | Target JSON, HTML badges, live `edit_obsnotes.php`, full TOI CSV (8,183 rows), full CTOI CSV (5,139 rows), 10 neighbors <120" | **0 TOIs, 0 CTOIs, 0 notes** | Badges: `0` TOIs, `0` CTOIs, `0` Planet Params, `0` Companions, `0` Imaging, `0` Spec, `0` TS, `0` Obs Notes, `2` Files (routine `k2phot v1.0` uploaded by `petigura` 2016-12-14, migrated from ExoFOP-K2 2021-09-08; not opened). All 10 neighbors also have 0 TOIs/CTOIs/files. |
| **MAST CAOM & GO/GI Programs** | 30" CAOM cone; K2 GO8031/GO8056 abstracts; TESS GI G03274/G04214 | **Survey-selected only** | K2 C8: `GO8031` (Guzik, MS variability) & `GO8056` (Crossfield/Petigura, K2 M Dwarf Program). TESS coverage: FFI in S3, S30, S42, S43, S70, S97; 2-min SPOC in S30 (`G03274`), S42 & S43 (`G04214`, Cloutier M-dwarf rocky/enveloped transition). HLSPs exist (EVEREST, K2SC, K2SFF, QLP, TESS-SPOC, TARS, TGLC, TASOC, ELEANOR); none downloaded. |
| **MAST TESS SPOC TCEs** | All 26 single- & multi-sector TCE CSVs overlapping S3, S30, S42, S43, S70, S97 | **0 / 175,032 TCEs** | Zero SPOC TCEs for TIC 248342667 or any neighbor TIC within 120". |
| **ExoMiner++ (Zenodo `15466293`)** | Full stream-scan of labeled + unknown S1-S67 SPOC 2-min TCE CSVs | **0 / 204,731 lines** | Zero hits for target or neighbor TICs. |
| **VizieR K2 C8 & TESS Surveys** | 26 cone catalogs (120-180") + 15 exact-EPIC ID tables (target + 5 neighbors) + 4 keyword cones | **0 PC/EB/TCE hits** | Positive controls hit: Huber+2016 (`J/ApJS/224/2`), Deacon+2007 (`J/A+A/468/163`), GCNS (`J/A+A/649/A6`), Muirhead+2018 (`J/AJ/155/180`), Hardegree-Ullman+2023 (`J/AJ/165/267`, `Any-bin=F`), Kervella+2022 (`J/A+A/657/A7`, `N=0` CPM companions), **Zink+2021 `table2` (`J/AJ/162/259`, searched in K2 C8, 0 PCs in `table1`)**. Zero hits in Dattilo+2019 (28,029 TCEs), Kruse+2019 (C0-C8 PCs/EBs), Petigura+2018, Dressing+2017, Mayo+2018, Livingston+2018, LaCourse+2019, Incha+2023, Adams+2021, Cloutier & Menou 2020, del Ser+2020/2022, Guerrero+2021, Kunimoto+2022, Prsa+2022, Kirk+2016. |
| **Old Planet Hunters Talk (C8)** | `talk.planethunters.org`: `DPH0001fyy` (C8 K2 finds, all pages) + 18 K2 threads + 9 K2 volunteer profiles | **0 hits** | 104 threads discovered on `BPH0000007` + volunteer profiles; 19 C8/K2 threads scanned; 0 mentions of `220166618`, `248342667`, or neighbors. |
| **Zooniverse Talk** | 7 projects (Exoplanet Explorers, Planet Hunters TESS, EB Patrol, Planet Patrol, SuperWASP, PH NGTS, BH Hunters) + global tags | **0 hits** | Searched all primary IDs, `SIPS J0105-0119`, and closest neighbors. |
| **Skydex / Exofinder / eumemic** | `macrogrants/skydex` (`89370847`, pushed 2026-12-14, 16,182 blobs), `colindm/exofinder` (`076f4e38`, 8,312 blobs), `eumemic/exoplanets` (`e2eee928`, 8,223 blobs) + global GitHub search | **0 hits** | Full recursive trees, safe index/README/web/results files, and 50 recent issues/PRs checked per repo (0 hits). |
| **H Company & Zenodo Catalogs** | H (`24033274`, confirmed latest 2026-11-07), Lastovka (`23504163`, latest), occulta (`24440416`, latest), FBLS (`24093964`, latest), `23609657`, `15660705`, + direct Zenodo ID queries | **0 hits** | All safe tabular/ZIP catalogs scanned in memory (H `exoplanets_zenodo.zip`: 19 tabular files; FBLS `candidates.csv`: 7,692 lines; Lastovka `tce_table.txt`: 1,412 lines; occulta: 671 lines; 0 hits). |
| **Gaia DR4 & DR3 Static Tables** | `gaia_source` + 35 allowlisted static vari/exoplanet/NSS tables (target + 13 neighbors) | **0 transit/EB/NSS hits** | Target hits ONLY `gaiadr4.vari_classifier_result` (`SOLARLIKE`, `p=0.941`, `prob_eb < 0.001`) and `gaiadr4.vari_unsupervised` (`VADE_FAINT`). Zero hits in `gaia_exoplanet_candidates`, `vari_eclipsing_binary`, `vari_planetary_transit`, `vari_rotation_modulation`, `vari_flaring_star`, or any DR3/DR4 `nss_*` table. |
| **Public Variability / EB / Alerts** | AAVSO VSX live + VizieR, GCVS, CzeV, ASAS-SN, ZTF Chen+2020, ATLAS, CRTS, Arevalo+2026 ZTF, Reinhold+2020, Armstrong+2016, Stelzer+2016, Raetz+2020, Prsa+2022, Kirk+2016, KELT, SuperWASP, ALeRCE ZTF (60"), Gaia Alerts (180") | **0 EB/VSX hits** | Target appears only in Arevalo+2026 ZTF (`J/A+A/705/A247`, `sep=3.24"`, `magMean=17.41`, `Pvar=0.923`, `Std=0.017`, `nonvar-star p=0.533`). ALeRCE has 7 single-detection (`ndet=1`, `stellar=False`) off-target entries within 60". |
| **Bibliographic APIs & arXiv Full-Text** | OpenAlex, Crossref, DataCite, arXiv API (all aliases), Vanderburg K2 page, + 16 K2 C8 / TESS arXiv source tarballs | **0 exoplanet hits** | Zero matches in 16 arXiv source tarballs (Dressing+2017/2019, Petigura+2018, Mayo+2018, Livingston+2018, LaCourse+2019, Dattilo+2019, Kruse+2019, Cloutier & Menou 2020, TFAW I, Eisner+2021, Zink+2021, Kunimoto+2022, Christiansen+2022, Kristiansen+2022, Incha+2023). |

---

## 5. Neighboring Source Identity (within 120")

Field is unusually clean (`b = -63.98 deg`, TIC contamination ratio `0.00387`):

| Sep (") | TIC ID | EPIC ID | Gaia DR3/4 Source ID | Mag (`T` / `Kp` / `G`) | ΔMag vs Target | Max Diluted Depth (100% ecl, 100% blend) | Public Status / Notes |
|---:|---|---|---|---|---:|---:|---|
| 0.00 | `248342667` | `220166618` | `2533034551400953728` | `13.66 / 14.22 / 15.02` | `0.00` | — | **Target** (`SIPS J0105-0119`); Gaia DR4 `VARIABLE/SOLARLIKE`. |
| 14.15 | — | `220166704` | — | `— / 19.85 / —` | `+5.63 (Kp)` | `~5,600 ppm` | Faint SDSS source (`7778-301-6-0426-0129`); too faint to explain 7020 ppm even at 100% eclipse. |
| 30.05 | `610752644` | — | `2533034615827160192` | `20.12 / — / 20.86` | `+6.45 (T)` | `~2,600 ppm` | Gaia DR4 `NON_VARIABLE`; too faint. |
| 30.07 | `248342668` | `220166801` | `2533034615824916736` | `16.42 / 17.58 / 17.55` | `+2.76 (T)` | `~78,700 ppm` | Closest star bright enough to cause 7020 ppm if eclipsing (~1.4 TESS pix); Gaia DR4 `NON_VARIABLE`, ZTF `nonvar-star p=1.0`, 0 ExoFOP/TCE hits. |
| 53.92 | `610752638` | — | `2533034173443732736` | `20.37 / — / 20.80` | `+6.71 (T)` | `~2,070 ppm` | Gaia DR4 `VARIABLE` (unclassified); far too faint to produce 7020 ppm. |
| 58.66 | `248342666` | `220166326` | `2533033795486710144` | `15.96 / 16.92 / 16.89` | `+2.30 (T)` | `~120,000 ppm` | ~2.8 TESS pixels away; Gaia DR4 `NON_VARIABLE`, 0 ExoFOP/TCE hits. |
| 67.80 | `610752643` | `220166847` | `2533034581465179008` | `17.99 / 18.54 / 18.58` | `+4.32 (T)` | `~18,700 ppm` | Gaia DR4 `NON_VARIABLE`; SIMBAD `*` (Ibata+2020). |
| 87.04 | — | — | — | — | — | — | `SDSS J010541.39-011847.9` (QSO). |
| 92.72 | `610752637` | — | `2533034169148566784` | `20.38 / — / —` | `+6.72 (T)` | `~2,050 ppm` | `SDSS J010539.63-012038.3` (QSO; Gaia DR4 `AGN`, `p=0.99999`). |

---

## 6. Documented Missingness & Audit Limitations

1. **`gaiadr4.vari_summary` timeout:** ESA Gaia TAP timed out on `gaiadr4.vari_summary` twice; however, `gaiadr4.gaia_source` (`phot_variable_flag=VARIABLE`, `phot_variable_score=0.9942`, `phot_variable_best_class=SOLARLIKE`), `gaiadr4.vari_classifier_result`, `gaiadr4.vari_unsupervised`, and all 34 other DR4/DR3 static variability, exoplanet, and NSS tables completed with 0 transit/EB/NSS hits.
2. **Unfiltered VizieR all-table 5" timeout:** CfA VizieR's full ~25,000-table VOTable sweep timed out at 180 s (`curl rc=28`) for both J2000 and 2017.5; mitigated by 43 targeted VizieR catalogs and 4 keyword cones (all succeeded).
3. **Zenodo `PHANTOM` structured query syntax:** `title:"PHANTOM Candidate"` returned HTTP 400 on Zenodo's updated search API; direct quoted Zenodo searches for all 5 target identifiers succeeded with 0 hits.
4. **GitHub hyphen tokenization:** GitHub's global issues search for `01054507-0119550` returns 20 unrelated software PRs due to hyphen tokenization; all targeted astronomy repo audits (`skydex`, `exofinder`, `eumemic`) and numeric ID searches returned 0 hits.
5. **Reserved/excluded products:** Per strict early-screen protocol, K2 Campaign 8 data, TESS Sector 42 data, SDSS DR17 APOGEE-2 spectra/RVs, ExoFOP-K2 Petigura `k2phot` files, and all epoch photometry / pixel / light-curve / periodogram products were intentionally not accessed.

---

## 7. Evidence Directory Structure

- `./bib248/scripts/`: Portable single-threaded audit scripts (`01` through `04`).
- `./bib248/data/`: Raw JSON evidence outputs from every queried API and static catalog.
- `./bib248/reports/`: `TIC_248342667_EPIC_220166618_prior_art_audit.md`, `audit_summary.json`, `manifest_sha256.json`, `SHA256SUMS.txt`.
"""

    (REPORTS / "TIC_248342667_EPIC_220166618_prior_art_audit.md").write_text(md, encoding="utf-8")
    return summary


def build_manifest_and_verify():
    files = []
    total_bytes = 0
    bad_paths = []
    bytecode_files = []
    path_pat = re.compile(r"(/Users/[A-Za-z0-9._-]+|/home/[A-Za-z0-9._-]+|[A-Za-z]:\\\\Users\\\\)")

    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = "./" + p.as_posix()
        if p.name in ("manifest_sha256.json", "SHA256SUMS.txt"):
            continue
        if p.suffix == ".pyc" or "__pycache__" in p.parts:
            bytecode_files.append(rel)
        sz = p.stat().st_size
        total_bytes += sz
        # Check for leaked machine paths in text files
        if p.suffix in (".py", ".json", ".md", ".txt", ".csv", ".tsv"):
            txt = p.read_text(encoding="utf-8", errors="replace")
            if path_pat.search(txt):
                bad_paths.append(rel)
        files.append({"path": rel, "bytes": sz, "sha256": sha256_file(p)})

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "root": "./bib248",
        "file_count": len(files),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 4),
        "under_25mb_limit": total_bytes <= 25 * 1024 * 1024,
        "machine_path_leaks": bad_paths,
        "bytecode_files": bytecode_files,
        "files": files,
    }
    (REPORTS / "manifest_sha256.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    sha_lines = [f"{f['sha256']}  {f['path']}" for f in files]
    (REPORTS / "SHA256SUMS.txt").write_text("\n".join(sha_lines) + "\n", encoding="utf-8")

    print(f"Compiled report & manifest: {len(files)} files, {manifest['total_mb']} MB (<=25 MB: {manifest['under_25mb_limit']})")
    print(f"Machine path leaks: {bad_paths}")
    print(f"Bytecode files: {bytecode_files}")
    if bad_paths or bytecode_files or not manifest["under_25mb_limit"]:
        raise SystemExit("HYGIENE CHECK FAILED!")


def main():
    build_summary_and_report()
    build_manifest_and_verify()


if __name__ == "__main__":
    main()
