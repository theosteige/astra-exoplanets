# Independent Bibliographic & Catalogue Novelty Audit: EPIC 211904757 / TIC 175264879

- **Audit Date (UTC):** 2026-12-14
- **Audit Scope:** Strict public metadata, catalog-table, and bibliographic prior-art audit only. **Zero** flux/time-series files, target-pixel/FFI/image files, epoch photometry, spectra, radial-velocity time series, transit light-curve files, or unreleased private assessments were fetched or inspected. ExoFOP-TESS/K2 records were inspected by metadata and file descriptions only (no image or photometry content downloaded).
- **Status:** **No scientific or discovery claim.** Internal K2 C16 testing is context only; this audit independently tests whether any public prior source reports a periodic transit/dip, eclipsing binary, single-transit event, stellar rotation modulation, or contaminating neighbor signal at `EPIC 211904757` (`TIC 175264879` / `Gaia DR2/DR3/DR4 660995883467817472`) or its nearby field stars.

---

## Executive Verdict

**NO PUBLIC PRIOR-ART REPORT OF THE $P = 26.6714961\text{ d}$ (~1000 ppm) PERIODIC SIGNAL OR ANY MATCHING TRANSIT / ECLIPSING-BINARY EPHEMERIS WAS FOUND** across NASA Exoplanet Archive, ExoFOP-TESS/K2, MAST TESS SPOC TCE catalogs, ExoMiner++, Gaia DR3/DR4 exoplanet/transit/EB/NSS catalogs, VizieR K2 C5/C16/C18 & Praesepe surveys, 37 arXiv full-text LaTeX/table source tarballs, AAVSO VSX / variable registries, Zooniverse Talk, Zenodo supplements (including Santoni `10.5281/zenodo.25024946`, all 70 PHANTOM Candidate deposits, `occulta`, `FBLS`, `Lastovka`, `H`), Skydex (through HEAD `4964fa4e`), or Exofinder.

However, this audit identified **five substantive prior public records on `EPIC 211904757` itself** (all distinct in period/ephemeris or non-transit in nature) that MUST be tracked cleanly in vetting and provenance:

1. **Planet Hunters Talk (`DPH0001ici`, *"C5 - C16 overlap targets"*) & Approved K2 Follow-Up Proposals (`GO16015`, `GO18027`) — Single Unrelated C5 Dip Only:**
   - **2016-10-10 (`Dolorous_Edd`)**: Visual sweep of K2 Campaign 5 EVEREST light curves listed `211904757 - single dip at 2318.29` under *"Good looking dips"* (no period, depth, duration, or second dip; not previously mentioned in the C5 K2 Finds thread `DPH00019on`).
   - **Ephemeris Mismatch:** Projecting `P = 26.6714961 d` backward from the C16 forecasts (`BKJD 3268.67879, 3295.35026, 3322.02176`, where $\text{BKJD} = \text{BJD}_{\text{TDB}} - 2454833$) yields C5 forecasts at `BKJD 2308.50493` ($k=-36$), `2335.17643` ($k=-35$), and `2361.84792` ($k=-34$). The Planet Hunters single dip at `BKJD 2318.29` lies **`+9.78507 d` (+0.36687 orbital cycles)** from the nearest forecast (`2308.50493`) and `-16.886 d` from `2335.17643` — incompatible with the `26.6715 d` linear ephemeris (and also off phase 0.50 by `3.55 d`).
   - **2016-12-19 (`Shellface`) & Official K2 GO Provenance:** Carried forward as `211904757 | long | single-transit planet candidate` into the Planet Hunters K2 Cycle 5 proposal, officially approved as **`GO16015`** (*"Extending the K2 Exoplanet Legacy by Re-Observing Previous K2 Targets in Campaigns 15 and 16"*, PI Tabetha Boyajian, 39 targets). The star was subsequently also included in **`GO18027`** (*"Re-observing Known Exoplanets and Candidates from Previous K2 Campaigns"*, PI Andrew Vanderburg, 545 targets) alongside generic M-dwarf (`GO16005`, `GO18063`) and Galactic Archaeology (`GO16052`, `GO18068`) programs.
   - **Zero Follow-Up Citizen-Science Reports:** Complete audit of Planet Hunters Talk `DPH00019on` (C5 K2 Finds, 411 KB), `DPH0001l71` (C16 K2 Finds), `DPH0001l84` (C18 K2 Finds), `DPH0001ien` (C17–C18 overlap), and 16 additional K2 threads returned **0 hits**, and project-scoped Zooniverse Talk searches across 5 projects returned **0 hits**.
2. **Dattilo et al. (2019, AJ 157, 169; VizieR `J/AJ/157/169/table3`, AstroNet-K2 28,029 TCEs) — Rejected C16 TCE Labeled `'J'` (Junk) at Unrelated Ephemeris:**
   - Exact row: `EPIC 211904757`, `Num = 1`, `Camp = 16`, **`Per = 20.852384170 d`**, **`Time = 3281.110189 BKJD`**, `Dur = 1.5873 h`, `Rp/R* = 0.04329`, `IP = 0.48185`, **`Label = 'J'` (Junk)**.
   - Unrelated in both period (`20.852 d` vs `26.6715 d`, non-harmonic ratio `0.7818`) and epoch (`3281.11 / 3301.96 / 3322.815 BKJD` vs `3268.68 / 3295.35 / 3322.02 BKJD`; even the closest C16 epoch differs by `+0.793 d` ≈ 19 h). Rejected as Junk (`J`) and absent from Dattilo+2019 `table1` candidates.
3. **Reinhold & Hekker (2020, A&A 635, A43; VizieR `J/A+A/635/A43/table2`) — K2 C16 Stellar Rotation Report:**
   - Exact row: `EPIC 211904757`, `Campaign = 16`, **`Prot = 31.69 ± 8.54 d`**, `HPeak = 0.32` (near their 0.3 threshold), `Rvar = 0.37%` (~3,700 ppm peak-to-peak), `Teff = 3701 K`, `logg = 4.98`, `Kpmag = 14.06`. Not detected in C5 or C18. Note that the wide 1$\sigma$ interval `[23.15, 40.23] d` spans `P = 26.6715 d` (important vetting context; not a transit report).
4. **Gaia DR4 (`gaiadr4`, released Dec 2026) — `SOLARLIKE` Rotation Modulation at $8.0518\text{ d}$, Zero Transit/EB/NSS Flags:**
   - `gaiadr4.gaia_source`: `phot_variable_flag = "VARIABLE"`, `ruwe = 0.981`, `astrometric_excess_noise = 0.0`, `ipd_frac_multi_peak = 0`, `parallax = 12.5903 ± 0.0204 mas` ($d \approx 79.4\text{ pc}$), `pmra = +48.278 mas/yr`, `pmdec = -92.232 mas/yr`, `RV = -61.61 ± 2.92 km/s` (consistent with DR3 `-63.18 ± 3.16 km/s`).
   - `gaiadr4.vari_classifier_result`: **`classifier_best_class_name = "SOLARLIKE"` (`prob_solarlike = 0.99635`)**, whereas **`prob_ep = 2.16 × 10⁻⁴`** (exoplanet transit) and **`prob_ecl = 5.13 × 10⁻⁵`** (eclipsing binary).
   - `gaiadr4.vari_rotation_modulation`: **`best_rotation_period = 8.05183 ± 0.00004 d`** (`FAP = 2.99 × 10⁻⁵`, `mean_fit_amplitude = 0.01575 mag`, `segments_g_activity_index = 0.0204`, `num_valid_segments = 1`, `num_outliers = 2`).
   - `gaiadr4.vari_rad_vel_statistics`: 16 RVS epochs over 1,871.6 d, `mean_rv = -66.06 km/s`, `std_dev_rv = 17.61 km/s`, `std_dev_over_rms_err_rv = 1.40`, `abbe_rv = 1.16` (consistent with faint $G=14.66$ M-dwarf RVS scatter; no RV period reported).
   - **0 rows** in `gaiadr4.gaia_exoplanet_candidates`, `gaiadr4.vari_planetary_transit`, `gaiadr4.vari_eclipsing_binary`, `gaiadr4.vari_flaring_star`, `gaiadr4.vari_short_timescale`, `gaiadr4.vari_compact_companion`, and **all** Gaia DR4 & DR3 `nss_*` orbit/multiplicity tables.
5. **Explicit Automated K2 Null-Detection & Single-Star Receipts:**
   - **Zink et al. (2020, *Scaling K2 II*, `J/AJ/159/154/table1`)**: explicitly searched `EPIC 211904757` in C5 and recorded **`Np = 0`** (`CDPP10 = 330.0 ppm`, `CDPP100 = 170.4 ppm`).
   - **Zink et al. (2021, *Scaling K2 IV*, `J/AJ/162/259/table2`)**: explicitly searched `EPIC 211904757` in **ALL THREE campaigns (C5, C16, C18)** and recorded **blank `planet` flag** in all three (`C5 CDPP = 15,479.8–15,530.0 ppm`; `C16 CDPP = 432.5–206.6 ppm`; `C18 CDPP = 294.7–136.5 ppm`).
   - **Santoni (2026-12-09, `10.5281/zenodo.25024946`, *"Two new small transiting planet candidates from a joint search of K2 Campaigns 5, 16 and 18"*)**: reports only `EPIC 211754117.02`, `EPIC 211897901.01`, and `EPIC 212021516.01`; **0 hits** for `EPIC 211904757` (or any neighbor) across all safe catalog, code, and vetting-report text files (and 0 hits across all 4 other Giorgio Santoni Zenodo exoplanet deposits).
   - **Binarity Checks:** Hardegree-Ullman et al. (2023, `J/AJ/165/267/table1`) flags `Gaiabin=F, AObin=F, DR3bin=F, SIMBADbin=F, Any-bin=F` (`RUWE = 1.03`); Kervella et al. (2022, `J/A+A/657/A7/tablea3`) lists `N = 0` common-proper-motion companions.
   - **Other Non-Transit Catalog Presence:** `ALeRCE ZTF` lists unclassified alert object `ZTF18aafaztr` at target coordinates (`ndet = 6`, `stellar = True`, `classrf = None`); `Pristine DR1` (Martin+2024, `J/A+A/692/A115/pristine_ca`) lists generic Gaia-scatter `Pvar = 0.748`; `Zinn+2022` (`J/ApJ/926/191/table6`, K2 GAP DR3) lists `211904757_5/_16/_18` with blank asteroseismic parameters (entered via Stello's `GO5020`/`GO16052`/`GO18068` target lists); `Libralato+2016` (`J/MNRAS/463/1780/table3`) lists the star in the M44 input catalog only (`ID = 08223, K2ch = 46` -> MAST alias `m44-ch-46-id-008223`).

---

## 1. Target Identity, Aliases & Archival Provenance

- **Candidate Context Under Audit:** $P = 26.6714961\text{ d}$, forecasts $\text{BKJD } 3268.67879, 3295.35026, 3322.02176$ ($\text{BKJD} = \text{BJD}_{\text{TDB}} - 2454833$), depth $\sim 1000\text{ ppm}$, K2 Campaigns 5, 16, 18. Harmonics audited: $P/3 = 8.89050\text{ d}$, $P/2 = 13.33575\text{ d}$, $P = 26.67150\text{ d}$, $2P = 53.34299\text{ d}$, $3P = 80.01449\text{ d}$.
- **Coordinates & Proper Motion:**
  - Epoch 2017.5 (Gaia DR4): $\alpha = 130.14671082072243^\circ$, $\delta = +18.796492301973693^\circ$ ($\mu_\alpha\cos\delta = +48.278\text{ mas/yr}$, $\mu_\delta = -92.232\text{ mas/yr}$; total PM $\approx 104.1\text{ mas/yr}$, $\sim 3.3''$ shift from J2000).
  - Epoch J2000 (TIC/2MASS): $\alpha = 130.1464639^\circ$, $\delta = +18.7969406^\circ$ ($08^{\text{h}}40^{\text{m}}35.15^{\text{s}}, +18^\circ47'49.0''$; Cancer / foreground to Praesepe/M44; NOT a Praesepe member: $d \approx 79.4\text{ pc}$ and distinct proper motion vs Praesepe $d \approx 185\text{ pc}$, $\mu \approx (-36, -13)\text{ mas/yr}$).
- **Host Properties (TIC v8.2 / Gaia DR4 / Hardegree-Ullman+2023):** Nearby M dwarf ($K_p = 14.058$, $T = 13.484$, $G = 14.660$ [DR4], $J = 12.038$, $K_s = 11.249$, $T_{\text{eff}} \approx 3463\text{–}3522\text{ K}$, $R_\star \approx 0.340\,R_\odot$, $M_\star \approx 0.323\,M_\odot$, $d \approx 79.1\text{–}79.4\text{ pc}$, TIC contamination ratio `0.006881`).

### Complete Cross-Identification & Alias Table

| Catalog / Survey | Identifier | Source |
|---|---|---|
| K2 EPIC (unique within 17.6″) | `EPIC 211904757` | MAST EPIC / NEA `k2targets` |
| TESS Input Catalog v8.2 | `TIC 175264879` | MAST TIC / ExoFOP-TESS |
| Gaia DR2 / EDR3 / DR3 / DR4 | `660995883467817472` | ESA Gaia TAP / SIMBAD (`PM*`, 1 ref: GCNS `2021A&A...649A...6G`) |
| 2MASS PSC | `2MASS J08403514+1847490` | ExoFOP / VizieR `II/246` |
| AllWISE / WISE | `WISE J084035.18+184748.0` | ExoFOP / VizieR `II/328` |
| SUPERBLINK / Cool Dwarf Catalog | `PM I08405+1847` | Muirhead+2018 (`J/AJ/155/180/table1`) |
| UCAC4 | `UCAC4 544-046594` | ExoFOP / MAST EPIC |
| APASS | `APASS 43581339` | ExoFOP |
| SDSS DR9 | `SDSS DR9 1237667106891301002` | ExoFOP |
| MAST HLSP/PSFK2 (Libralato+2016) | `m44-ch-46-id-008223` (`ID=08223, K2ch=46`) | MAST CAOM / VizieR `J/MNRAS/463/1780/table3` |
| ALeRCE ZTF Broker | `ZTF18aafaztr` | ALeRCE API (6 unclassified detections) |

### K2 Guest Observer Proposals & HLSP Inventory (MAST CAOM / NASA K2 Approved Programs Metadata)

| Campaign | Approved GO Proposal IDs | PI & Official Program Title |
|---|---|---|
| **C5** | `GO5006_LC`, `GO5007_LC`, `GO5011_LC`, `GO5020_LC`, `GO5097_LC` | Schlieder (M Dwarf Project C4–C5), Winn (Draft TESS Catalog), Beichman (Bright M Dwarfs), Stello (Galactic Archaeology), Johnson (Mid-M Dwarfs) |
| **C16** | `GO16005_LC`, **`GO16015_LC`**, `GO16052_LC` | Crossfield (M Dwarf Project C14–16), **Boyajian (*"Extending the K2 Exoplanet Legacy by Re-Observing Previous K2 Targets in Campaigns 15 and 16"*, 39 targets — Planet Hunters `DPH0001ici` proposal!)**, Stello (Galactic Archaeology) |
| **C18** | **`GO18027_LC`**, `GO18063_LC`, `GO18068_LC` | **Vanderburg (*"Re-observing Known Exoplanets and Candidates from Previous K2 Campaigns"*, 545 targets)**, Dressing (M Dwarf Project), Stello (Galactic Archaeology C17–19) |

- **MAST K2 HLSP Metadata:** `K2SFF` (C5/C16/C18), `EVEREST` (C5/C16/C18), `K2SC` (C5), `hlsp_polar` (C5), `HLSP/PSFK2` (`m44-ch-46-id-008223`).
- **MAST TESS Metadata:** FFI coverage in Sectors `44, 45, 46, 72` (plus `s1751` calibration/engineering); 2-minute SPOC, QLP, and TESS-SPOC metadata in **Sector 72** (`tess2023315124025-s0072-0000000175264879-0267-s`).
- **ExoFOP-TESS / Migrated ExoFOP-K2 File Descriptions Only (7 files, 0 TOIs, 0 CTOIs, 0 planet params, 0 observing notes):**
  - `lyu` (2018-03-21, tag `185648`): Uncalibrated K2 photometry & pixel-level image (bulk C16 quicklook export).
  - `colon` (2017-09-27, tag `143886`): UKIRT WFCAM K-band image PNG & FITS (bulk K2 export).
  - `petigura` (2016-12-14, tags `114190`, `114191`): `k2phot v1.0` photometry & diagnostic plots (bulk C5 export).
  - `macdougall` (2015-12-02, tag `113781`): VO Analyzer SED fit PNG (bulk C5 export).
  - **Bulk-upload verification:** Adjacent non-planet K2 C5/C16/C18 field stars `TIC 175264872` (`EPIC 211905604`) and `TIC 175264871` (`EPIC 211906187`) carry the exact same 7 bulk-upload files from `lyu`, `colon`, `petigura`, and `macdougall` on identical dates.

---

## 2. Neighboring-Source & Contamination Audit (Within 120″–300″)

All Gaia DR3/DR4, TIC v8.2, and EPIC sources within 120″ were independently checked across SIMBAD, ExoFOP-TESS, NASA Exoplanet Archive, Gaia DR3/DR4 variability/NSS tables, AAVSO VSX, TESS SPOC TCEs, ExoMiner++, Zooniverse, and K2 survey tables:

| Neighbor ID | Sep | Mag | K2 Obs? | Variability / ExoFOP / Catalog Status |
|---|---|---|---|---|
| `TIC 175264881` / `EPIC 211904458` / `Gaia 660995879171405952` | 17.6″ SE | $K_p=17.66$, $T=17.20$ ($\Delta T=3.71$) | No (`Data=0`) | Gaia DR4 `NON_VARIABLE`, 0 TOI/CTOI/TCE/files/VSX |
| `TIC 800891205` / `Gaia 660995707372714624` | 50.5″ E | $T=19.54$, $G=19.95$ | No | Gaia DR4 `NON_VARIABLE`, 0 TOI/CTOI/TCE/files |
| `TIC 175264875` / `EPIC 211905264` / `Gaia 660995917827555584` | 52.3″ NE | $K_p=14.50$, $T=14.05$ | No (`Data=0`) | Gaia DR4 `NON_VARIABLE`, 0 TOI/CTOI/TCE/files |
| `TIC 175264874` / `EPIC 211905295` / `Gaia 660995947890908544` | 59.2″ NW | $K_p=18.23$, $T=18.99$ | No (`Data=0`) | Faint Gaia DR4 `vari_classifier_result` (`best_class=null`), 0 transit/EB/TOI/TCE |
| `TIC 175264883` / `EPIC 211903504` / `Gaia 660995677309460224` | 67.6″ S | $K_p=15.11$, $T=14.63$ | No (`Data=0`) | Gaia DR4 `NON_VARIABLE`, 0 TOI/CTOI/TCE/files |
| `TIC 175264872` / `EPIC 211905604` / `Gaia 660996708101538176` | 70.0″ NW | $K_p=12.89$, $T=12.44$ | Yes (C5/16/18) | Zink+2020/2021 `Np=0`/`planet=''`; Hardegree-Ullman+2020 `Np=0`; 0 TOI/CTOI/TCE/VSX; 7 standard bulk ExoFOP files |
| `TIC 175241705` / `EPIC 211904735` / `Gaia 659494740858299264` | 83.9″ W | $K_p=16.33$, $T=15.69$ | Yes (C16/18) | M3.5 dwarf (`GO16005`/`GO18063`); 0 TOI/CTOI/TCE/VSX/K2 candidates; 4 bulk ExoFOP files |
| `TIC 175264871` / `EPIC 211906187` / `Cl* NGC 2632 JC 219` / `Gaia 660996020906770560` | 98.8″ NE | $K_p=13.68$, $T=12.88$ | Yes (C5/16/18) | Praesepe K7 member; known rotator (`VSX ROT`, Reinhold+2020 $P_{\text{rot}}=13.19\text{–}13.91\text{ d}$, Gaia DR4 $3.314\text{ d}$, Ilin+2021 flares); Zink+2020/2021 `Np=0`; 0 transit/EB hits; 98.8″ away |
| `EPIC 211906801` / `SDSS J084032.91+184939.7` | 115.2″ N | $K_p=17.85$ | Yes (C16) | Extended galaxy; Zink+2021 `planet=''`; 0 hits |
| `Gaia DR3 660996123985984768` / `ATOID J130.1765+18.8295` | 155.9″ NE | $G=14.62$ | No | Distant unrelated VSX `RS` / ATLAS `dubious` variable ($P=1.647\text{ d}$ / $3.294\text{ d}$), 2.6′ away |

---

## 3. Comprehensive Audit Matrix (Catalogs, TCE Lists, Archives & Literature)

### A. Core Archives, Registries & Variable-Star Catalogs

| Source / Archive | Query Scope | Volume Audited | Prior-Art Transit/EB Hits (26.67 d) | Evidence File |
|---|---|---|---|---|
| **SIMBAD TAP (CfA)** | 180″ cone + 8 direct IDs | 9 objs, 39 idents, 73 bibcodes | **0** (target = `PM*`, 1 ref: GCNS `2021A&A...649A...6G`) | [02_simbad_audit.json](../data/02_simbad_audit.json) |
| **NASA Exoplanet Archive TAP** | `k2pandc`, `k2targets`, `ps`, `pscomppars`, `toi`, `k2names` (exact IDs, 300″ cones, & C5/16/18 period harmonics) | Full archive tables | **0** (`k2targets` lists C5/C16/C18 GO proposals only) | [04_nea_audit.json](../data/04_nea_audit.json), [02_nea_k2targets_neighbors.json](../data/02_nea_k2targets_neighbors.json), [06b_phantom_and_nea_tables.json](../data/06b_phantom_and_nea_tables.json) |
| **ExoFOP-TESS (incl. migrated ExoFOP-K2)** | Live target JSON + observing notes + tags + full TOI/CTOI CSV scans (exact + 300″ cone) + 12 neighbor JSONs | **8,183 TOIs + 5,139 CTOIs** | **0** (7 bulk-upload files only; file descriptions audited, zero content downloaded) | [01_critical_leads.json](../data/01_critical_leads.json), [02_exofop_toi_ctoi_neighbors.json](../data/02_exofop_toi_ctoi_neighbors.json) |
| **MAST TESS SPOC TCE Catalogs** | All **16/16** `dvr-tcestats.csv` runs overlapping Sectors `44, 45, 46, 72` (single-sector + multi-sector up to `s0001-s0096`) | **130,372 TCEs** (45,631 + 84,741) | **0** | [02_mast_tess_spoc_tce_audit.json](../data/02_mast_tess_spoc_tce_audit.json), [02d_tess_spoc_tce_remaining6.json](../data/02d_tess_spoc_tce_remaining6.json) |
| **ExoMiner++ TESS SPOC 2-min S1–S67** (Martinho & Valizadegan 2025, `10.5281/zenodo.15466293`) | Full labeled + unlabeled TCE CSVs | **204,731 TCEs** (57,163 + 147,568) | **0** | [05_zenodo_supplements_audit.json](../data/05_zenodo_supplements_audit.json) |
| **Gaia DR3 & DR4 (ESA TAP, Dec 2026)** | Target + 18 neighbors across 39 allowlisted `gaia_source`, `gaia_exoplanet_candidates`, `vari_*`, `nss_*` tables | 39 catalog tables (zero epoch photometry) | **0 transit/EB/NSS** (`DR4 SOLARLIKE`, $P_{\text{rot}}=8.0518\text{ d}$, `prob_ep=2.16e-4`, `prob_ecl=5.13e-5`) | [03_gaia_dr4_dr3_audit.json](../data/03_gaia_dr4_dr3_audit.json) |
| **AAVSO VSX (Live API + VizieR `B/vsx/vsx`)** | 300″ cone + 4 exact target IDs | Full VSX catalog | **0 on target** (closest VSX var at 98.8″ NE) | [03_vsx_and_variables.json](../data/03_vsx_and_variables.json) |
| **GCVS, CzeV, ASAS-SN (`II/366`), ZTF Periodic (`J/ApJS/249/18`), ATLAS (`J/AJ/156/241`), CRTS (`J/ApJS/213/9`), Arevalo+2026 ZTF (`J/A+A/705/A247`)** | 180″–300″ cones | Full VizieR variable registries | **0 on target** (1 ATLAS var at 155.9″ NE) | [03_vsx_and_variables.json](../data/03_vsx_and_variables.json) |
| **ALeRCE ZTF Broker (metadata only)** | 60″ cone | 12 alert objects | **0 classified transit/EB** (`ZTF18aafaztr` at target: `ndet=6`, unclassified) | [03_alerce_ztf_60arcsec.json](../data/03_alerce_ztf_60arcsec.json) |

### B. Published K2 C5, C16, C18, Praesepe, Single-Transit, EB, Rotation & TESS Surveys

Every survey below was audited via VizieR cone/exact-ID/full-table scan and/or **in-memory arXiv full-text LaTeX/table source tarball scan**:

| Survey / Paper | Campaigns / Scope | Audit Method & Rows Verified | Hits (Target / Neighbor) |
|---|---|---|---|
| **Dattilo et al. (2019)**, AJ 157, 169 (`J/AJ/157/169`, `arXiv:1901.07072`) | AstroNet-K2 PCs (`table1`) & **28,029 TCEs (`table3`)** | Full VizieR `table3` (28,029) + `table1` + arXiv source | **1 rejected `'J'` (Junk) C16 TCE on target at unrelated $P=20.852\text{ d}$, $T_0=3281.11$**; **0 in `table1`** |
| **Reinhold & Hekker (2020)**, A&A 635, A43 (`J/A+A/635/A43/table2`, `arXiv:2006.10063`) | K2 C0–C18 rotation periods | Exact ID + 180″ cone + arXiv source | **1 rotation hit on target (C16 $P_{\text{rot}}=31.69\pm8.54\text{ d}$)** + 3 rows on neighbor `211906187` |
| **Zink et al. (2020, 2021)**, Scaling K2 II & IV (`J/AJ/159/154`, `J/AJ/162/259`, `arXiv:2005.00013`, `2108.05900`) | **K2 C5** & **C1–C18** uniform sample & EDI-Vetter | Full `table1` (806 PCs & 25,031 C5 stars) + exact `table2` + arXiv sources | **0 PCs** (explicitly searched C5, C16, C18 with `Np=0` / blank `planet`) |
| **Yu et al. (2018)**, AJ 156, 78 (`J/AJ/156/78`, `arXiv:1803.02858`) | **K2 C16** PCs, EBs & periodic variables | Full VizieR scan (575 lines) + arXiv source (3 files) | **0** |
| **Castro González et al. (2020, 2022)** (`J/A+A/642/A121`, `arXiv:2007.12744`; K2-OjOS `arXiv:2108.11127`) | **K2 C5, C12–C18** candidates & EBs | Full VizieR (114 lines) + arXiv sources (12 + 14 files) | **0** |
| **LaCourse et al. (2018, 2019)** (`arXiv:1802.01563`, `1810.02350`), **Osborn+2016** (`1512.03722`), **Kristiansen+2022** (`2204.07065`), **Incha+2023** (`J/MNRAS/523/3069`, `2305.13426`) | K2 Visual Survey Group & single/duo-transit catalogs | Full VizieR (3,353 lines) + full arXiv sources (incl. 43 files in Incha+2023) | **0** |
| **Pope+2016** (`1606.01264`), **Barros+2016** (`J/A+A/594/A100`, `1607.01899`), **Petigura+2018** (`J/AJ/155/21`, `1710.05400`), **Mayo+2018** (`J/AJ/155/136`, `1802.05277`), **Livingston+2018** (`J/AJ/156/277`, `1810.04074`), **Kruse+2019** (`J/ApJS/244/11`, `1907.10806`) | K2 C0–C10 planet candidates & EBs | Full VizieR tables (3,800+ rows) + all 6 arXiv sources | **0** |
| **Dressing+2017, 2019** (`J/AJ/154/207`, `1703.07416`, `1904.01031`), **Cloutier & Menou (2020)** (`2001.07727`), **Adams+2021** (`2011.11698`), **Heller+2019** (`1902.07853`), **Christiansen+2022** (`2203.02087`), **del Ser+2020, 2022** (TFAW I–II, `2008.05749`, `2210.12141`) | K2 M-dwarfs, USP, TLS, Scaling K2 V, TFAW I–II | VizieR tables + all 9 arXiv sources (35 MB cap) | **0** |
| **Rizzuto+2017, 2018** (`J/AJ/154/224`, `1707.05817`, `1808.07068`), **Mann+2017** (`1610.07668`), **Obermeier+2016** (`1607.01802`), **Pepper+2017** (`1703.05327`), **Libralato+2016** (`J/MNRAS/463/1780`, `1609.05182`), **Douglas+2017/2019** (`1906.03269`), **Rampalli+2021** (`2108.08328`), **Ilin+2021** (`J/A+A/645/A42`) | K2 C5/C16/C18 Praesepe/M44 planet, flare & rotation surveys | VizieR tables (26,152 lines in Libralato+2016) + 8 arXiv sources | **0 on target** (input catalog `ID=08223` only; neighbor `211906187` is Praesepe member) |
| **Prša+2022** (`J/ApJS/258/16/tess-ebs`, 4,584 EBs), **Kunimoto+2022** (`J/ApJS/259/33/table1`, 1,617), **Eisner+2021** (`2010.02944`), **Kirk+2016** (`J/MNRAS/452/3561`) | TESS EBs, TESS Faint-Star Search, PHT II, Kepler/K2 EBs VI | Full VizieR tables + arXiv source | **0** |
| **Positive Control:** Huber et al. (2016, `J/ApJS/224/2/table5`) | K2 EPIC stellar properties | Cone + exact ID | **1** (`EPIC 211904757` recovered, validating pipeline) |

### C. Citizen Science, Zenodo, Public Repositories & Bibliographic Indexes

| Channel | Scope | Volume Audited | Hits | Evidence File |
|---|---|---|---|---|
| **Planet Hunters Talk (`talk.planethunters.org`)** | `DPH0001ici` (35 posts) + `DPH00019on` (C5, 411 KB) + `DPH0001l71` (C16) + `DPH0001l84` (C18) + `DPH0001ien` (C17–18) + 15 other K2 threads | 20 K2 discussion threads | **1 unrelated single-dip C5 mention (`BKJD 2318.29`) + C16 GO proposal list in `DPH0001ici`**; **0 in C5/C16/C18 finds threads** | [01_critical_leads.json](../data/01_critical_leads.json), [01b_planethunters_skydex_phantom.json](../data/01b_planethunters_skydex_phantom.json) |
| **Zooniverse Talk (Project-Scoped API)** | `Exoplanet Explorers` (3757), `Planet Hunters TESS` (7929), `Eclipsing Binary Patrol` (22939), `SuperWASP Variable Stars` (6767), `Planet Hunters NGTS` (11435) | Target + alias + 5 neighbor IDs | **0** | [05_zooniverse_audit.json](../data/05_zooniverse_audit.json) |
| **Santoni Zenodo `10.5281/zenodo.25024946`** (+ 4 other Giorgio Santoni exoplanet deposits) | K2 C5/C16/C18 joint search (2026-12-09) | `README.md`, `K2_candidates_parameters.csv`, `K2_candidates_free_density_fits.csv`, `code.zip`, `vetting_reports.zip` (zero LC/image downloads) | **0** (reports only `211754117.02`, `211897901.01`, `212021516.01`) | [01_critical_leads.json](../data/01_critical_leads.json), [06d_phantom_all70_and_santoni.json](../data/06d_phantom_all70_and_santoni.json) |
| **PHANTOM Candidate Deposits (Zenodo)** | Exhaustive pagination of **all 70/70** `"PHANTOM Candidate"` Zenodo deposits through 2026-12-13 | 70 records (titles, descriptions, filenames) | **0** | [06d_phantom_all70_and_santoni.json](../data/06d_phantom_all70_and_santoni.json) |
| **Skydex, Exofinder, H (`24033274`), Lastovka (`23504163`), `occulta` (`24440416`), `FBLS` (`24093964`), & Zenodo Sweep** | Baseline repo snapshot + GitHub compare on `macrogrants/skydex` (`9a5a2cb7..4964fa4e`) + 50 recent PRs on Skydex & Exofinder + 8 key Zenodo catalog deposits + 150 newly queried Zenodo records | Full safe tabular/ZIP/PR metadata scans | **0** | [01b_planethunters_skydex_phantom.json](../data/01b_planethunters_skydex_phantom.json), [05_zenodo_supplements_audit.json](../data/05_zenodo_supplements_audit.json) |
| **OpenAlex, DataCite, Crossref, arXiv API, ADS/IOP/GitHub Web** | All 11 aliases (incl. `PM I08405+1847`, `m44-ch-46-id-008223`, `UCAC4 544-046594`) + Vanderburg K2 HTML | Global scholarly & repository indexes | **0** | [05_biblio_indexes_audit.json](../data/05_biblio_indexes_audit.json), [06_deep_gaps_and_github.json](../data/06_deep_gaps_and_github.json), [06e_legacy_alias_pm_i08405.json](../data/06e_legacy_alias_pm_i08405.json) |

---

## 4. Honest Limitations & Residual Blind Spots

1. **Private/unindexed forums & linked Dropbox ZIPs:** Closed forums, private spreadsheets, and the user-hosted Dropbox ZIP archives linked in `DPH0001ici` (`KELTP_c5_target_files.zip`, `c5_c16.zip`, etc.) were **not** downloaded because they likely contain light-curve/image products prohibited by the strict metadata-only policy (and unindexed private groups cannot be crawled).
2. **`gaiadr4.vari_summary` TAP HTTP 503:** Under heavy post-release traffic on 2026-12-14, ESA Gaia TAP returned HTTP 503 on `gaiadr4.vari_summary`; however, `gaiadr4.gaia_source`, `gaiadr4.vari_classifier_result`, `gaiadr4.vari_rotation_modulation`, `gaiadr4.vari_rad_vel_statistics`, `gaiadr4.gaia_exoplanet_candidates`, `gaiadr4.vari_planetary_transit`, `gaiadr4.vari_eclipsing_binary`, and all DR4/DR3 `nss_*` tables returned definitive results.
3. **VizieR unfiltered ALL-25,000 streaming truncation:** Unfiltered 3″–5″ VizieR VOTable/TSV queries across all ~25,000+ tables encountered server-side chunked-transfer closure / timeout (`curl rc=18`/`28`) in the crowded Praesepe region; this was mitigated via 120″ keyword cones (`K2`, `exoplanet transit`, `eclipsing`, `TESS`, `Praesepe`), 38 targeted catalog cone queries, 21 unlimited full-table scans, direct Gaia DR2/DR3/DR4 variability checks, and 37 arXiv full-text tarballs.
4. **Offline/rate-limited secondary endpoints:** `gsaweb.ast.cam.ac.uk` (Gaia Photometric Science Alerts) timed out; OpenAlex returned transient HTTP 503 on the secondary `PM I08405+1847` alias (covered by DataCite, arXiv, Zenodo, and web search).

---

## 5. Reproducibility, Scripts & Integrity Manifest

All scripts reside in `scripts/` inside `./bib211`, use Python 3 standard library + `curl` only, enforce strict metadata/catalog-only access, and contain no private absolute paths or secrets. Cryptographic receipts and disk-budget verification (`< 200 MB`) are recorded in [audit_summary.json](audit_summary.json), [SHA256SUMS.txt](SHA256SUMS.txt), and [manifest_sha256.json](manifest_sha256.json).
