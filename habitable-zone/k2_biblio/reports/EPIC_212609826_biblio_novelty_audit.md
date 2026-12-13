# Independent Bibliographic & Catalogue Novelty Audit: EPIC 212609826 / TIC 178927572

- **Audit Date (UTC):** 2026-12-13
- **Audit Scope:** Strict metadata, bibliographic, and prior-art catalog table audit only. **Zero** flux, light-curve, target-pixel/FFI/image, epoch-photometry, or radial-velocity time-series files were downloaded from any archive (including K2, TESS Sectors 46 & 91, Gaia, ASAS-SN, or ZTF).
- **Status:** No discovery claim. K2 Campaigns 6 and 17 data are discovery-only context; this audit independently challenges whether any prior public source identifies a periodic dip, transit, eclipsing binary, or single-transit event at this star or its neighboring sources.

---

## Executive Verdict

**NO PUBLIC PRIOR-ART TRANSIT, PERIODIC DIP, SINGLE-TRANSIT, OR ECLIPSING-BINARY REPORT FOUND** across all major and secondary astronomical catalogs, K2 Campaign 6 & 17 survey tables, TESS TCE/TOI/CTOI/ExoMiner++ catalogs, Gaia DR3 & DR4 variability/NSS/exoplanet catalogs, variable-star registries (VSX, GCVS, ASAS-SN, ZTF, ATLAS, CRTS), citizen-science Talk archives (Zooniverse), and 2020–2026 Zenodo/arXiv/OpenAlex/DataCite supplements.

### Key Positive Context Findings (Non-Transit / Null-Detection Evidence)

1. **Zink et al. (2021, *Scaling K2 IV*, `J/AJ/162/259/table2`) explicitly searched `EPIC 212609826` in BOTH K2 Campaigns 6 and 17 and recorded NO planet candidate (`planet` flag blank; positive control `EPIC 201155177` shows `*`).**
   - Campaign 6 CDPP (10–100 cadences): `79,886.9 – 60,617.8 ppm` (very elevated single-campaign noise/systematics, explaining why automated C6 pipelines missed a ~5,000 ppm signal).
   - Campaign 17 CDPP (10–100 cadences): `9,615.8 – 1,926.9 ppm`.
2. **Gaia DR4 (`gaiadr4`, released Dec 2026) flags `Gaia DR4 3623596635563322112` as `phot_variable_flag = "VARIABLE"` in `gaiadr4.gaia_source` (`ruwe = 0.997`, `astrometric_excess_noise = 0.0`, `ipd_frac_multi_peak = 0`, `parallax = 14.723 ± 0.035 mas`, `RV = -39.79 ± 9.64 km/s`), but NOT as a transit or eclipsing binary:**
   - `gaiadr4.vari_classifier_result` (1 row, `classifier_name = "Ovr"`): `classifier_best_class_name = null`, `prob_solarlike = 0.9096` (M-dwarf rotational/magnetic activity), `prob_other = 0.5543`, `prob_yso = 0.0099`, whereas **`prob_ep` (exoplanet transit) = `8.75 × 10⁻⁵`**, **`prob_ecl` (eclipsing binary) = `2.09 × 10⁻⁴`**, `prob_ea_eb = 7.67 × 10⁻⁵`.
   - **0 rows** in `gaiadr4.gaia_exoplanet_candidates`, `gaiadr4.vari_planetary_transit`, `gaiadr4.vari_eclipsing_binary`, `gaiadr4.vari_rotation_modulation`, `gaiadr4.vari_flaring_star`, `gaiadr4.vari_short_timescale`, `gaiadr4.vari_compact_companion`, `gaiadr4.vari_yso`, `gaiadr4.vari_long_period_variable`, `gaiadr4.vari_pms_oscillator`, `gaiadr4.vari_rrlyrae`, `gaiadr4.vari_cepheid`, `gaiadr4.vari_rad_vel_statistics`, `gaiadr4.nss_two_body_orbit`, `gaiadr4.nss_multiple_orbits`, `gaiadr4.nss_multiplicity`, `gaiadr4.nss_non_linear_spectro`, `gaiadr4.nss_resolved_pair`. (One row in `gaiadr4.vari_unsupervised`, `model_name = "VADE_FAINT"`, contains purely unsupervised latent-space coordinates with no period, transit, or EB class.)
   - Gaia DR3 (`gaiadr3.gaia_source` + VizieR `I/358` & `I/357`): `phot_variable_flag = "NOT_AVAILABLE"`, `non_single_star = 0`, 0 rows in all DR3 variability & NSS tables within 60″.
3. **Hardegree-Ullman et al. (2020, `J/ApJS/247/28/table1`)** lists `EPIC 212609826` in both Campaigns 6 and 17 as an M4 dwarf (`Teff = 3435 K`, `R★ = 0.218 R☉`, `M★ = 0.183 M☉`, `d = 68.17 pc`) with **`Np = 0`**.
4. **Arevalo et al. (2026, `J/A+A/705/A247/catalog`)** analyzed 87 ZTF *g*-band epochs over 1559.84 d (`OID 692_000373_zg_c08_q2`, `Std = 0.026 mag`) and classified the star as **`predClass = "nonvar-star"`** (`predVarClass = "None"`).
5. **Zinn et al. (2022, `J/ApJ/926/191/table6`, K2 GAP DR3)** includes `212609826_17` solely because it entered Dennis Stello's Campaign 17 red-giant proposal (`GO17068_LC`) prior to Gaia parallaxes; it has no evolutionary state (`EV = ""`) and only automated spurious high-frequency raw `numax` values (`~26.1–26.4 μHz`, i.e. ~0.44 d, unrelated to 17.95 d).
6. **Pristine DR1 (Martin et al. 2024, `J/A+A/692/A115/pristine_ca`)** reports generic Gaia-scatter variability probability `Pvar = 0.886` with no period, transit, or variability class.
7. **Binarity / Companion Checks:** Kervella et al. (2022, `J/A+A/657/A7/tablea3`) lists `N = 0` common-proper-motion companions; Hardegree-Ullman et al. (2023, `J/AJ/165/267/table1`) lists all binary flags false (`Gaiabin=F, AObin=F, DR3bin=F, SIMBADbin=F, Any-bin=F`).

---

## 1. Target Identity, Aliases & Archival Provenance

- **Tentative Signal Under Audit:** $P = 17.95124\text{ d}$, $T_0 = \text{BKJD } 2387.43759$ ($\text{BJD}_{\text{TDB}} = 2457220.43759$), depth $\approx 0.005$ (~5,000 ppm), harmonics checked: $P/3 = 5.98375\text{ d}$, $P/2 = 8.97562\text{ d}$, $2P = 35.90248\text{ d}$, $3P = 53.85372\text{ d}$.
- **Coordinates (ICRS / J2000):** $\alpha = 199.67312^\circ$, $\delta = -10.36740^\circ$ ($13^{\text{h}}18^{\text{m}}41.55^{\text{s}}, -10^\circ22'02.6''$; constellation Virgo; $b = +51.93^\circ$, sparse high-latitude field).
- **Host Properties (TIC v8.2 / Gaia DR4 / Hardegree-Ullman+2023):** M4 dwarf, $K_p = 14.978$, $T = 14.669$, $G = 16.019$ (DR3) / $16.052$ (DR4), $J = 12.901$, $K_s = 12.095$, $T_{\text{eff}} \approx 3158\text{–}3182\text{ K}$, $R_\star \approx 0.217\,R_\odot$, $M_\star \approx 0.186\,M_\odot$, $d \approx 68.0\text{ pc}$, TIC contamination ratio `0.003636`.

### Complete Cross-Identification & Alias Table (Audited Across All Databases)

| Catalog / Survey | Identifier | Source |
|---|---|---|
| K2 EPIC (unique within 40″) | `EPIC 212609826` | MAST EPIC / NEA `k2targets` |
| TESS Input Catalog v8.2 | `TIC 178927572` | MAST TIC / VizieR `IV/39/tic82` |
| Gaia DR2 / EDR3 / DR3 / DR4 | `3623596635563322112` | ESA Gaia TAP / VizieR `I/355/gaiadr3` |
| 2MASS PSC | `2MASS J13184159-1022026` | VizieR `II/246/out` |
| WISE / AllWISE | `WISE J131841.56-102202.6` | VizieR `II/328/allwise` |
| Pan-STARRS DR2 | `PS1 95551996731719522` | VizieR `II/389/ps1_dr2` |
| USNO-B1.0 / USNO-A2.0 / USNO-A1.0 | `0796-0243830` / `0750-08095729` / `0750-08120344` | VizieR `I/284`, `I/252`, `I/243` |
| NOMAD-1 | `NOMAD1 0796-0249019` | VizieR `I/297/out` |
| GSC 2.3.2 | `GSC2.3 S6ZU000899` | VizieR `I/305/out` |
| CMC14 / CMC15 | `CMC15 131841.5-102202` | VizieR `I/304`, `I/327` |
| URAT1 | `URAT1-399073760` | VizieR `I/355/gaiadr3` crossmatch |
| SkyMapper DR2 | `SKYM2 107218157` | VizieR `I/355/gaiadr3` crossmatch |
| VST-ATLAS DR3/DR4 | `VST-ATLAS J131841.57-102202.59` | VizieR `II/350`, `II/385` |
| ZTF Custom Photometry (Arevalo+2026) | `692_000373_zg_c08_q2` | VizieR `J/A+A/705/A247/catalog` |

- **No EPIC aliases:** MAST official K2 EPIC cone search (`mast_epic_cone_120arcsec.csv`) confirms `EPIC 212609826` is the sole EPIC entry within 40″ and the sole observed (`Data Availability = 1`) EPIC target within 120″.
- **K2 Guest Observer Proposals & HLSP Inventory (MAST CAOM metadata only):**
  - Campaign 6: `GO6016_LC` (PI Joyce Guzik, *"Statistics of Variability in Main-Sequence Stars of Kepler 2 Fields 6 and 7"*).
  - Campaign 17: `GO17011_LC` (PI Joyce Guzik, *"Revisiting Main-Sequence Stars Observed in K2 Campaigns 5, 6 and 12"*) and `GO17068_LC` (PI Dennis Stello, *"Galactic archaeology on a grand scale - C17-19"*).
  - Processed K2 HLSP pipelines present in MAST metadata: `K2SFF` (C6 & C17), `EVEREST` (C6 & C17), `K2SC` (C6), `hlsp_polar` (C6).
  - TESS metadata present: `TESS/SPOC` (2 sectors), `HLSP/TESS-SPOC`, `HLSP/TICA`, `HLSP/TARS`.

---

## 2. Neighboring-Source & Contamination Audit (Within 120″–300″)

All Gaia DR3/DR4, TIC v8.2, and EPIC sources within 60″–126″ were independently checked in SIMBAD, ExoFOP-TESS, NEA, Gaia DR3/DR4 variability/NSS tables, VSX, Zooniverse, TESS SPOC TCEs, and K2 survey catalogs:

| Neighbor ID | Sep | Mag | K2 Obs? | Variability / ExoFOP / Catalog Status |
|---|---|---|---|---|
| `TIC 952846215` / `Gaia 3623596631267533952` | 37.0″ SE | $G=19.28$, $T=18.47$ | No | Gaia DR4 `NON_VARIABLE`, DR3 `NOT_AVAILABLE`, 0 TOI/CTOI/TCE/files |
| `TIC 178927571` / `EPIC 212610175` / `Gaia 3623599590500822016` | 40.3″ NW | $G=17.50$, $T=16.56$ | No (`Data=0`) | Gaia DR4 `NON_VARIABLE`, DR3 `NOT_AVAILABLE`, 0 TOI/CTOI/TCE/files |
| `EPIC 212610565` / `212609647` / `212610513` / `212610837` | 63″–107″ | $K_p=15.8\text{–}18.3$ | No (`Data=0`) | Unobserved by K2; 0 hits in all K2/TESS/VSX catalogs |
| `EPIC 212608294` / `TIC 178927576` | 126.2″ S | $K_p=18.16$ | Yes (C6 only) | Zink+2021 `planet=''`, 0 TOI/CTOI/TCE/K2 candidate hits |
| `ATOID J199.6355-10.4110` (ATLAS Heinze+2018) | 207″ SW | $o\approx 15.5$ | No | Distant unrelated variable ($P=155.12\text{ d}$, 3.45′ away) |

---

## 3. Comprehensive Audit Matrix (Catalogs, TCE Lists, Archives & Literature)

### A. Core Archives, Registries & Variable-Star Catalogs

| Source / Archive | Query Scope | Rows / Items Scanned | Prior-Art Transit/EB Hits | Evidence File |
|---|---|---|---|---|
| **SIMBAD TAP (CfA)** | 120″ cone + direct IDs (target & neighbors) | All SIMBAD objects | **0** (target not in SIMBAD) | [simbad_cone_120arcsec.json](../data/simbad_cone_120arcsec.json), [simbad_direct_id_audit.json](../data/simbad_direct_id_audit.json) |
| **VizieR Unfiltered (All ~25,000+ tables)** | 5″ cone across entire VizieR catalog archive | 40 matching tables (all astrometry/photometry/stellar params; 0 transit/EB) | **0** | [vizier_cfa_all_5arcsec_parsed.json](../data/vizier_cfa_all_5arcsec_parsed.json) |
| **VizieR Keyword Cones (`K2`, `exoplanet transit`, `eclipsing`, `variable`, `TESS`)** | 120″–180″ cones | All matching VizieR tables | **0** | [vizier_cfa_keywords_120arcsec.json](../data/vizier_cfa_keywords_120arcsec.json), [vsg_and_extra_vizier_audit.json](../data/vsg_and_extra_vizier_audit.json) |
| **NASA Exoplanet Archive TAP** | `ps`, `pscomppars`, `k2pandc`, `toi`, `k2names` (exact IDs, 300″–600″ cones, & C6/C17 period harmonics) | Full archive tables | **0** (`k2targets` lists C6+C17 target rows only) | [nea_audit.json](../data/nea_audit.json), [nea_extended_audit.json](../data/nea_extended_audit.json) |
| **ExoFOP-TESS (incl. migrated ExoFOP-K2)** | Target JSON + full TOI & CTOI CSV scans (exact ID + 300″ cone) + neighbor JSONs | 8,183 TOIs + 5,139 CTOIs | **0** (sole file on TIC 178927572 is bulk `k2phot` CSV from Crossfield 2018-05-24) | [exofop_tess_tic178927572.json](../data/exofop_tess_tic178927572.json), [exofop_toi_ctoi_scan.json](../data/exofop_toi_ctoi_scan.json), [neighbors_guzik_exominer_audit.json](../data/neighbors_guzik_exominer_audit.json) |
| **MAST TESS SPOC TCE Catalogs** | All 14 `dvr-tcestats.csv` runs spanning Sector 46 or 91 (incl. `s0046-s0046`, `s0091-s0091`, `s0042-s0046`, & 11 multi-sector runs up to `s0001-s0096`) | **127,937 TCEs** | **0** | [mast_tess_spoc_tce_audit.json](../data/mast_tess_spoc_tce_audit.json) |
| **ExoMiner++ TESS SPOC 2-min S1–S67 Catalogs** (Martinho & Valizadegan 2025, AJ, `10.5281/zenodo.15466293`) | Full labeled + unlabeled TCE vetting CSVs (covers Sector 46) | **204,731 TCEs** (57,163 labeled + 147,568 unlabeled) | **0** | [exominer_tfaw_jointk2_audit.json](../data/exominer_tfaw_jointk2_audit.json) |
| **Gaia DR3 (`I/355`, `I/357`, `I/358`, ESA TAP)** | Target + 60″ neighbors across `gaia_source` + all DR3 variability/NSS catalogs | 3 sources, all DR3 vari/NSS | **0** (`NOT_AVAILABLE`, `nss=0`) | [vizier_cfa_all_5arcsec_parsed.json](../data/vizier_cfa_all_5arcsec_parsed.json), [gaia_dr4_target_vari_nss.json](../data/gaia_dr4_target_vari_nss.json) |
| **Gaia DR4 (ESA TAP, Dec 2026)** | Target + neighbors across `gaia_source`, `gaia_exoplanet_candidates`, `vari_*`, `nss_*` | DR4 exoplanet, EB, transit, rot, flare, compact, RV-stat, NSS tables | **0 transit/EB/NSS** (`vari_classifier_result`: `prob_solarlike=0.91`, `prob_ep=8.75e-5`, `prob_ecl=2.09e-4`; `vari_unsupervised`: `VADE_FAINT` embedding only) | [gaia_dr4_target_vari_nss.json](../data/gaia_dr4_target_vari_nss.json) |
| **AAVSO VSX (Live API + VizieR `B/vsx/vsx`)** | 300″ cone + exact EPIC/TIC/2MASS queries | Full VSX catalog | **0** | [vsx_live_audit.json](../data/vsx_live_audit.json), [vizier_cfa_targeted_catalogs.json](../data/vizier_cfa_targeted_catalogs.json) |
| **GCVS (`B/gcvs/gcvs_cat`), ASAS-SN (`II/366/catalog`), ZTF Periodic (`J/ApJS/249/18`), CRTS (`J/ApJS/213/9`, `J/MNRAS/469/3688`), ATLAS (`J/AJ/156/241`)** | 300″ cones | Full VizieR variable catalogs | **0** (1 ATLAS var at 207″, $P=155\text{ d}$) | [vizier_cfa_targeted_catalogs.json](../data/vizier_cfa_targeted_catalogs.json) |
| **ALeRCE ZTF Broker (object metadata only)** | 60″ cone | 5 single-epoch (`ndet=1`) unclassified alerts (closest 18.3″ away) | **0** at target | [gaia_alerts_alerce_audit.json](../data/gaia_alerts_alerce_audit.json) |

### B. Published K2 Campaign 6, Campaign 17, All-Campaign, Single-Transit, EB & M-Dwarf Surveys

Every survey below was audited by **full-table scan** (verifying exact IDs, neighbor IDs, and period-harmonic + epoch alignment for $P/3, P/2, P, 2P, 3P$ at $T_0 = \text{BKJD } 2387.43759$) and/or **full arXiv LaTeX/table source tarball scan**:

| Survey / Paper | Campaigns / Scope | Audit Method & Rows Verified | Hits (ID / Neighbor / P+T0) |
|---|---|---|---|
| **Pope et al. (2016)**, MNRAS 461, 3399 (`arXiv:1606.01264`) | K2 C5–C6 planet candidates (K2SC) | Full arXiv source scan (2 tex/tbl files) | **0** |
| **Barros et al. (2016)**, A&A 594, A100 (`J/A+A/594/A100`, `arXiv:1607.01899`) | K2 C1–C6 planet candidates & EBs | Full VizieR `table3` (177) + `table5` (351) + arXiv source | **0** |
| **Crossfield et al. (2018)**, ApJS 239, 5 (`J/ApJS/239/5`, `arXiv:1806.03127`) | **K2 C17** candidates, EBs & periodic variables | Full VizieR `table1` (47), `table2` (34), `table3` (184 EBs), `table4` (222 vars) + arXiv source (6 files) | **0** |
| **Dressing et al. (2017, 2019)**, AJ 154, 207 & AJ 158, 25 (`J/AJ/154/207`, `J/AJ/158/25`) | K2 C1–C8 M-dwarf candidates & characterization | Full VizieR `table1` (98), `table3` (79), `table4` (79), `table2` (288) | **0** |
| **Petigura et al. (2018)**, AJ 155, 21 (`J/AJ/155/21`) | K2 C5–C8 planet candidates | Full VizieR `table1` (167), `table2` (143) | **0** |
| **Mayo et al. (2018)**, AJ 155, 136 (`J/AJ/155/136`) | K2 C0–C10 planet candidates | Full VizieR `table1` (428), `Planets` (275), `table3` (233), `table4` (28) | **0** |
| **Livingston et al. (2018)**, AJ 156, 277 (`J/AJ/156/277`) | K2 C5–C8 validated planets & candidates | Full VizieR `table1` (141), `table23` (155), `table4` (32), `table5` (11) | **0** |
| **Kruse et al. (2019)**, ApJS 244, 11 (`J/ApJS/244/11`, `arXiv:1907.10806`) | K2 C0–C8 candidates & EBs (EVEREST) | Full VizieR `stars` (1,276), `table7` (818 PCs), `table9` (1,060 EBs) + arXiv source (7 files) | **0** |
| **Dattilo et al. (2019)**, AJ 157, 169 (`J/AJ/157/169`, `arXiv:1901.07072`) | AstroNet-K2 candidates & TCEs | Full VizieR `table1` (14) + **`table3` (28,029 K2 TCEs)** + arXiv source | **0** |
| **Heller et al. (2019)**, A&A 625, A31 (`arXiv:1902.07853`) | K2 TLS transit search | Full arXiv source scan | **0** |
| **Zink et al. (2020, 2021)**, Scaling K2 II & IV (`J/AJ/159/154`, `J/AJ/162/259`, `arXiv:2108.05900`) | **K2 C1–C18** uniform planet sample & EDI-Vetter | Full `table1` (806 PCs) + targeted **`table2` (C6 & C17 rows confirmed `planet=''`)** + `159/154` (50,135 rows) + arXiv source | **0** |
| **Christiansen et al. (2022)**, Scaling K2 V (`arXiv:2203.02087`) | K2 C2–C18 validated & candidates | Full arXiv source scan (3 tex/tbl files) | **0** |
| **Adams et al. (2021)**, AJ 161, 231 (`J/AJ/161/231/table1`) | K2 USP search | Full VizieR `table1` (328,196 rows) | **0** |
| **Cloutier & Menou (2020)**, AJ 159, 211 (`J/AJ/159/211`) | K2 M-dwarf planets | Full VizieR `table1` (275), `table2` (53), `table3` (20) | **0** |
| **del Ser et al. (2020, 2022, 2026)**, TFAW Survey I–III (`arXiv:2008.05749`, `2210.12141`, `10.1093/mnras/stag2346`) | K2 wavelet-denoised transit search | Full arXiv I & II source scans; Survey III targets distinct `EPIC 212700926` | **0** |
| **Castro González et al. (2022)**, K2-OjOS (`arXiv:2108.11127`) | K2 C5, C16, C18 | Full arXiv source scan (12 tex/tbl files) | **0** |
| **Osborn et al. (2016)** (`arXiv:1512.03722`), **LaCourse et al. (2018, 2019)** (`arXiv:1802.01563`, `1810.02350`), **Kristiansen et al. (2022)** (`arXiv:2204.07065`), **Incha et al. (2023)** (`J/MNRAS/523/3069`, `arXiv:2305.13426`) | K2 single/duo transits & Visual Survey Group | Full arXiv source scans (incl. 43 files in Incha+2023) + VizieR tables | **0** |
| **Reinhold & Hekker (2020)** (`J/A+A/635/A43`), **Stelzer+2016** (`J/MNRAS/463/1844`), **Raetz+2020** (`J/A+A/637/A22`), **Ilin+2021** (`J/A+A/645/A42`) | K2 C0–C18 rotation & M-dwarf flare catalogs | Full VizieR `table2` (32,387 stars), `stars`/`flares` (5,977 rows), M-dwarf tables | **0** |
| **Kunimoto et al. (2022)** (`J/ApJS/259/33/table1`), **Prsa et al. (2022)** (`J/ApJS/258/16/tess-ebs`), **Eisner et al. (2021)** (`arXiv:2010.02944`) | TESS Faint-Star Search (1,617), TESS EBs (4,584), Planet Hunters TESS II | Full VizieR tables + arXiv source | **0** |
| **Positive Control:** Huber et al. (2016) (`J/ApJS/224/2/table5`) | K2 EPIC stellar properties (138,600 rows) | Full VizieR table scan | **1** (`EPIC 212609826` recovered, validating pipeline) |

### C. Zenodo, Citizen Science, Literature & Community Audits

| Channel | Scope | Volume Audited | Hits | Evidence File |
|---|---|---|---|---|
| **Zenodo Sweep 1 (K2/TESS/EB/Scaling K2)** | REST API discovery + tabular file downloads (<20 MB, strictly no flux/FITS) | 207 records discovered; **158 tabular files (879,830 lines)** scanned — incl. `occulta` (`10.5281/zenodo.24440416`, 671 lines), `FBLS` (`10.5281/zenodo.24093964`, 7,743 lines), `10.5281/zenodo.23504163` (1,629 lines), `10.5281/zenodo.23609657` (224,882 lines) | **0** | [zenodo_k2_catalog_scan.json](../data/zenodo_k2_catalog_scan.json) |
| **Zenodo Sweep 2 (2024–2026 Automated & ZIPs)** | Targeted queries for `PHANTOM`, `occulta`, `FBLS`, `ExoMiner`, `Gaia DR4`, `Sector 46/91`, `17.951`, `2387.43`, joint K2 searches (`10.5281/zenodo.25024946` is C5/16/18, not C6/17) | 109 records; 33 files/ZIPs scanned in memory (tabular entries only) | **0** | [zenodo_recent_and_zips_audit.json](../data/zenodo_recent_and_zips_audit.json), [exominer_tfaw_jointk2_audit.json](../data/exominer_tfaw_jointk2_audit.json) |
| **Zooniverse Talk (Project-Scoped API)** | `Exoplanet Explorers` (id 3757), `Planet Hunters TESS` (id 7929), `Eclipsing Binary Patrol` (id 22939), `SuperWASP Variable Stars` (id 6767), `Planet Hunters NGTS` (id 11435) | All primary + neighbor IDs across discussions & comments | **0** | [zooniverse_scoped_audit.json](../data/zooniverse_scoped_audit.json) |
| **OpenAlex / DataCite / Crossref / arXiv / GitHub** | Primary IDs + all 11 legacy aliases (USNO, NOMAD, GSC2.3, CMC15, PS1, URAT1, SKYM2, VST-ATLAS) + all 7 neighbor IDs | Global academic, institutional & non-English repositories | **0** | [arxiv_zenodo_openalex_audit.json](../data/arxiv_zenodo_openalex_audit.json), [datacite_crossref_audit.json](../data/datacite_crossref_audit.json), [legacy_and_neighbor_aliases_audit.json](../data/legacy_and_neighbor_aliases_audit.json), [github_k2_repos_audit.json](../data/github_k2_repos_audit.json) |
| **Web & Community Checks** | `iopscience.iop.org`, `zooniverse.org`, `zenodo.org`, RNAAS/ATel/CBET/IAUC/TNS/GaiaAlerts, Vanderburg K2 page, CzeV (`B/czev` VizieR) | Direct search & HTTP metadata checks | **0** | [community_non_english_audit.json](../data/community_non_english_audit.json), [mast_k2_catalogs_index.json](../data/mast_k2_catalogs_index.json) |

---

## 4. Known Residual Blind Spots & Limitations

1. **Private/unindexed spreadsheets or closed forums:** Non-indexed Google Sheets, Discord servers, private Slack channels, or unindexed amateur email lists cannot be crawled without login (excluded per policy).
2. **Offline / 404 legacy amateur portals:** Direct bulk export URLs for CzeV (`var.astro.cz`), ETD (`var2.astro.cz/ETD`), O-C Gateway, and Villanova's legacy Kepler/K2 EB web form returned HTTP 400/404; however, VizieR's `B/vsx/vsx`, `B/gcvs/gcvs_cat`, `B/czev`, `J/ApJS/258/16` (TESS EBs), and `J/MNRAS/452/3561` (Kepler/K2 EBs VI) mirrors and AAVSO's live VSX API all returned 0 hits.
3. **Gaia DR4 `vari_summary` TAP load:** Under heavy post-release traffic on 2026-12-13, ESA Gaia TAP intermittently timed out on `gaiadr4.vari_summary`, though `gaiadr4.gaia_source`, `gaiadr4.vari_classifier_result`, `gaiadr4.gaia_exoplanet_candidates`, `gaiadr4.vari_planetary_transit`, `gaiadr4.vari_eclipsing_binary`, `gaiadr4.vari_rotation_modulation`, `gaiadr4.vari_flaring_star`, and `gaiadr4.vari_short_timescale` all returned definitive results.
4. **ASAS-SN live portal (HTTP 500):** Covered via VizieR `II/366/catalog` (300″ cone = 0 hits).

---

## 5. Reproducibility, Scripts & Integrity Manifest

All scripts in `k2_biblio/scripts/` use **Python 3 standard library only** (zero third-party dependencies), enforce metadata/catalog-only access, and are cryptographically hashed in [SHA256SUMS.txt](SHA256SUMS.txt) and [manifest_sha256.json](manifest_sha256.json). Total `./k2_biblio` workspace size is **< 3 MB** (far under the 0.5 GB cap).
