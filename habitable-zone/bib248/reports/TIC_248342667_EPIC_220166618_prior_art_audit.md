# Early-Screen Prior-Art & Opposing-Hypotheses Audit: TIC 248342667 / EPIC 220166618

**Generated (UTC):** `2026-12-14T03:51:33.407239+00:00`  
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
