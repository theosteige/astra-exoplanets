# Adversarial Public Prior-Art & Campaign-Wide Artifact Audit: EPIC 212621588 / TIC 178943458

- **Audit Date (UTC):** 2026-12-14
- **Target:** `EPIC 212621588` / `TIC 178943458` / `Gaia DR2/DR3/DR4 3623631304539376512` / `2MASS J13195883-1006012` ($\alpha_{\text{J2000}} = 199.995148^\circ$, $\delta_{\text{J2000}} = -10.100322^\circ$; Virgo, ecliptic latitude $\beta = -1.55^\circ$, galactic latitude $b = +52.13^\circ$).
- **Event Under Audit:** Single K2 Campaign 6 transit-like dip at **$\text{BKJD} = 2411.29219$** ($\text{BJD}_{\text{TDB}} = 2457244.29219$, $\approx \text{2015-08-09 19:00:45 TDB}$, long cadence $\approx 112676$), duration **$2.67\text{ h}$** ($\text{BKJD } 2411.2366\text{–}2411.3478$, $\approx 5.4$ long cadences), depth **$2{,}520\text{–}2{,}778\text{ ppm}$**.
- **Strict Embargo Compliance:** **Zero** raw or processed time series, epoch measurements, light curves, target-pixel/FFI/image files, spectra, or radial-velocity files were fetched or inspected from any archive. **Zero** K2 Campaign 17 observation dates, coverage windows, or archive observation logs for this star were opened or indicated. All new files reside under `./single588` (`< 1 MB` total; `PYTHONDONTWRITEBYTECODE=1`).

---

## Executive Verdict (Qualified)

**NO PUBLIC PRIOR-ART REPORT OF THIS SINGLE-TRANSIT EVENT, ANY CANDIDATE TRANSIT/DIP, ANY REJECTED TCE, OR ANY ECLIPSING BINARY WAS FOUND** for `EPIC 212621588` (`TIC 178943458` / `Gaia 3623631304539376512` / `2MASS J13195883-1006012`), its 10 additional legacy aliases, or its 18 neighboring sources within 120″ across:
- NASA Exoplanet Archive (`k2pandc`, `ps`, `pscomppars`, `toi`), ExoFOP-TESS/K2 (8,183 TOIs + 5,139 CTOIs + local metadata + 18 neighbor JSONs), MAST TESS SPOC TCEs (14 runs covering Sectors 46 & 91; **107,730 TCEs**), and ExoMiner++ (**204,731 TCEs**);
- Dattilo et al. (2019) AstroNet-K2 **28,029 TCEs** (including rejected `'J'` Junk TCEs), global K2 Campaign 6, Campaign 17, all-campaign, and single-transit/Visual Survey Group catalogs (30 VizieR tables + **34/34 arXiv full-text LaTeX/table source tarballs**);
- Unfiltered VizieR ALL (~25,000+ tables within 5″, yielding 59 matching astrometric/photometric/stellar-parameter tables and 0 transit/EB tables), SIMBAD, Gaia DR3 & DR4 exoplanet/transit/EB/NSS catalogs, and variable-star registries (AAVSO VSX, GCVS, CzeV, ASAS-SN, ZTF, ATLAS, CRTS, SuperWASP, KELT, ALeRCE metadata);
- Citizen-science forums (**98/98 Planet Hunters Talk `BPH0000007` K2 threads** including `DPH0001ff3` *C6 K2 Finds* and overlap threads; **6 Zooniverse Talk projects** including *Exoplanet Explorers* and *Planet Hunters TESS*), Zenodo (all **70/70 PHANTOM Candidate** deposits, `occulta`, `FBLS`, `Lastovka`, `H`, `Santoni`, `23609657`), Skydex (16,146 tree paths + last 50 PRs), Vanderburg's public K2 index, and global scholarly indexes (OpenAlex, DataCite, Crossref, arXiv API).

**Qualification:** This verdict establishes *public prior-art novelty* and *absence of a known campaign-wide C6 anomaly directly at `BKJD 2411.29219`*; it is **not** a scientific validation of planetary nature. Because raw/processed light curves, target pixels, and spectra are strictly embargoed, internal pixel-level vetting (centroid motion, rolling-band flags on channel 77, Kepler-centric Solar System body crossing at ecliptic latitude $\beta = -1.55^\circ$, and local thruster-firing flags) remains essential.

---

## Consequential Non-Transit Findings & Vetting Flags

Four substantive prior public records and one contemporaneous C6-artifact proximity flag should be tracked directly in vetting:

1. **Published K2 Campaign 6 Stellar Rotation — Reinhold & Hekker (2020, A&A 635, A43; VizieR `J/A+A/635/A43/table2`):**
   - Exact C6 row: `EPIC 212621588`, `Campaign = 6`, **$P_{\text{rot}} = 32.58 \pm 9.53\text{ d}$**, `HPeak = 0.53`, **$R_{\text{var}} = 0.56\%$ (~5,600 ppm peak-to-peak)**, $T_{\text{eff}} = 3510\text{ K}$, $\log g = 5.02$, $K_p = 14.36$.
   - *Relevance:* Confirms an active, spotted M dwarf whose rotational modulation amplitude (~5,600 ppm) is roughly twice the 2,520–2,778 ppm dip depth (not a transit/dip report).
2. **Gaia DR4 (`gaiadr4`, released Dec 2026) — `SOLARLIKE` Activity Class & Modest RVS Scatter (`abbe_rv = 0.766`), Zero Transit/EB/NSS Hits:**
   - `gaiadr4.gaia_source`: `phot_variable_flag = "VARIABLE"`, $\varpi = 14.0304 \pm 0.0168\text{ mas}$ ($d = 71.27 \pm 0.09\text{ pc}$), $\mu_\alpha\cos\delta = -86.446\text{ mas/yr}$, $\mu_\delta = -46.536\text{ mas/yr}$, **`ruwe = 1.055`**, `astrometric_excess_noise = 0.051 mas`, **`ipd_frac_multi_peak = 0`**, $G = 14.238$, $BP-RP = 2.460$, `radial_velocity = -14.73 ± 1.49 km/s`.
   - `gaiadr4.vari_classifier_result` (`Ovr`): **`classifier_best_class_name = "SOLARLIKE"` (`prob_solarlike = 0.9893`)**, whereas **`prob_ep` (exoplanet transit) = `4.37 × 10⁻⁴`**, **`prob_ecl` (eclipsing binary) = `1.56 × 10⁻⁴`**, `prob_ea_eb = 7.26 × 10⁻⁵`, `prob_ew = 1.30 × 10⁻⁴`.
   - `gaiadr4.vari_rad_vel_statistics`: `num_selected_rv = 28` over `1686.45 d`, `mean_rv = -12.80 km/s`, `median_rv = -10.83 km/s`, `std_dev_rv = 14.47 km/s`, **`std_dev_over_rms_err_rv = 1.779`**, **`abbe_rv = 0.766`**, `range_rv = 66.31 km/s`. *Vetting note:* While faint $G = 14.24$ M-dwarf RVS measurements carry sizable per-epoch noise and **0 rows** exist in any DR4/DR3 `nss_*` orbit/multiplicity table (with `RUWE = 1.055`), `std_dev_over_rms_err_rv = 1.78` and `abbe_rv = 0.766` warrant spectroscopic RV monitoring/vetting to rule out a long-period companion.
   - **0 rows** on target in `gaiadr4.gaia_exoplanet_candidates`, `gaiadr4.vari_planetary_transit`, `gaiadr4.vari_eclipsing_binary`, `gaiadr4.vari_rotation_modulation`, `gaiadr4.vari_flaring_star`, `gaiadr4.vari_short_timescale`, `gaiadr4.vari_compact_companion`, and all DR4 & DR3 `nss_*` tables. (One latent-space embedding row in `gaiadr4.vari_unsupervised`, `model_name = "VADE_BRIGHT"`, with no class or period.)
3. **Explicit K2 C6 Automated Null-Detection & Single-Star Receipts:**
   - **Zink et al. (2021, *Scaling K2 IV*, `J/AJ/162/259/table1` & `table2`):** Explicitly searched `EPIC 212621588` in Campaign 6 with **low photometric noise** (`CDPP10 = 209.53 ppm`, `CDPP30 = 130.07 ppm`, `CDPP70 = 103.58 ppm`, `CDPP100 = 94.56 ppm`) and recorded a **blank `planet` flag** (0 PCs; multi-transit pipelines require $\ge 2\text{–}3$ transits and inherently miss single-transit events).
   - **Hardegree-Ullman et al. (2020, `J/ApJS/247/28/table1`):** Classifies `EPIC 212621588` (C6) as an M2 dwarf ($T_{\text{eff}} = 3613\text{ K}$, $R_\star = 0.374\,R_\odot$, $M_\star = 0.365\,M_\odot$, $d = 70.64\text{ pc}$) with **`Np = 0`**.
   - **Arevalo et al. (2026, `J/A+A/705/A247/catalog`):** 90 ZTF $g$-band epochs over `1559.84 d` (`OID 180_000373_zg_c08_q2`, `Std = 0.017 mag`) classified as **`predClass = "nonvar-star"`** (`predClassProb = 0.857`, `predVarClass = "None"`).
   - **Binarity / Companions:** Hardegree-Ullman et al. (2023, `J/AJ/165/267/table1`) flags **`Gaiabin=F, AObin=F, DR3bin=F, SIMBADbin=F, Any-bin=F`** (`RUWE = 1.08`); Kervella et al. (2022, `J/A+A/657/A7/tablea3`) lists **`N = 0`** common-proper-motion companions.
4. **Nearby Campaign-Wide Junk TCE Spike (~10.3 h Prior) & Low Ecliptic Latitude ($\beta = -1.55^\circ$):**
   - Full epoch-clustering analysis of all **2,493** Dattilo et al. (2019) K2 Campaign 6 TCEs shows **zero spike at `BKJD 2411.29219`** (`bin[2411.2] = 1`, `bin[2411.3] = 0`, vs C6 mean `3.20`/bin), but reveals a sharp **81-TCE campaign-wide Junk spike at `BKJD 2410.83–2410.87`** (**~10.3 hours earlier**) and a **257-TCE spike at `BKJD 2413.7–2413.8`** (+2.5 days later). Additionally, because `EPIC 212621588` sits only $1.55^\circ$ from the ecliptic plane in a campaign that tracked 65 Jupiter Trojans, a Kepler-centric asteroid/minor-planet crossing through background pixels (causing a background-over-subtraction dip) must be tested with `k2ephem` / JPL Horizons (`@-227`) during vetting.

---

## 1. Target Identity, Complete Alias Table & K2 C6 Provenance

- **Host Star Properties (TIC v8.2 / Gaia DR4 / Hardegree-Ullman+2020, 2023):** Nearby M2–M3 dwarf ($K_p = 14.361$, $T = 13.045$, $G = 14.238$ [DR4], $V = 15.341$, $J = 11.556$, $K_s = 10.732$, $T_{\text{eff}} \approx 3429\text{–}3613\text{ K}$, $R_\star \approx 0.375\,R_\odot$, $M_\star \approx 0.365\,M_\odot$, $d = 71.27 \pm 0.09\text{ pc}$, TIC contamination ratio `0.00223`).
- **Proper Motion Verification:** $\mu_\alpha\cos\delta = -86.45\text{ mas/yr}$, $\mu_\delta = -46.54\text{ mas/yr}$ ($\sim 98.2\text{ mas/yr}$), reconciling J2000/EPIC coordinates `(199.995148, -10.100322)` with Gaia DR2/DR4 `(199.994716, -10.100546)`.
- **SIMBAD Record:** `2MASS J13195883-1006012` (`PM*`), 3 references — all astrometric/nearby-star catalogs (`2016ApJS..224...36K` Kirkpatrick+2016 AllWISE motion survey, `2021A&A...649A...6G` GCNS, `2023AJ....165..267H` Hardegree-Ullman+2023).
- **K2 Campaign 6 Approved GO Proposals (`K2Campaign6targets.csv` & `k2-approved-programs.html`):**
  - `GO6008_LC` — Ian Crossfield (*"The K2 M Dwarf Program: Fields 6-7"*, 2,281 targets)
  - `GO6032_LC` — Dennis Stello (*"Galactic Archaeology on a grand scale"*, 8,313 targets; explains entry in Zinn+2022 K2 GAP DR3 `J/ApJ/926/191/table6` with blank asteroseismic parameters in C6)
  - `GO6086_LC` — Susan Thompson (*"Discovery and Vetting of K2 Exoplanets"*, 2,830 targets)
- **ExoFOP-TESS / Migrated ExoFOP-K2 Local Metadata (`./refs/records/178943458/`):** `0` TOIs, `0` CTOIs, `0` planet parameters, `0` observing notes, `0` stellar companions, `0` imaging/spectroscopy/time-series entries; solely 4 bulk `k2phot v1.0` files uploaded by `petigura` (2016-12-14) and `crossfield` (2018-05-23/24) (metadata only; zero files downloaded).

### Complete Cross-Identification & Legacy Alias Table (All Audited)

| Catalog / Survey | Identifier | Source |
|---|---|---|
| K2 EPIC | `EPIC 212621588` | K2 C6 target list / ExoFOP |
| TESS Input Catalog v8.2 | `TIC 178943458` | ExoFOP / VizieR `IV/39/tic82` |
| Gaia DR2 / DR3 / DR4 | `3623631304539376512` | ESA Gaia TAP / VizieR `I/355/gaiadr3` |
| 2MASS PSC | `2MASS J13195883-1006012` | SIMBAD / VizieR `II/246/out` |
| AllWISE / WISEA | `WISEA J131958.76-100601.6` | VizieR `II/328/allwise`, `J/ApJS/224/36` |
| SUPERBLINK / Cool Dwarf Catalog | `PM I13199-1006` (`PM_I13199-1006`) | Muirhead+2018 (`J/AJ/155/180/table1`) |
| UCAC4 | `UCAC4 400-055300` | VizieR `I/322A/out` / ExoFOP |
| APASS | `APASS 6162731` | ExoFOP / VizieR `II/336/apass9` |
| USNO-B1.0 | `USNO-B1.0 0798-0243955` | VizieR `I/284/out` |
| NOMAD-1 | `NOMAD1 0798-0248980` | VizieR `I/297/out` |
| GSC 2.3.2 | `GSC2.3 S6ZU003996` | VizieR `I/305/out` |
| CMC15 | `CMC15 131958.8-100601` | VizieR `I/327/cmc15` |
| Pan-STARRS DR2 | `PS1 95871999948579804` | VizieR `II/389/ps1_dr2` |
| VST-ATLAS DR4 | `VST-ATLAS J131958.75-100601.81` | VizieR `II/385/vst_atlas4` |
| DENIS | `DENIS J131958.8-100600` | VizieR `B/denis/denis` |
| ALeRCE ZTF Alert | `ZTF20aajvbgf` (1.12″, `ndet=2`, unclassified) | ALeRCE API metadata |
| ZTF Custom Photometry (Arevalo+2026) | `180_000373_zg_c08_q2` (`nonvar-star`) | VizieR `J/A+A/705/A247/catalog` |

---

## 2. Neighboring-Source & Contamination Audit (Within 120″)

All **18** neighboring Gaia DR3 / TIC v8.2 sources within 120″ were audited across ESA Gaia DR3/DR4 variability & NSS tables, ExoFOP-TESS metadata JSONs, SIMBAD, NEA, and VizieR variable registries. The field is exceptionally clean (`tic_contamination_ratio = 0.00223`):

| Neighbor ID | Sep | Mag | Variability / ExoFOP / Catalog Status |
|---|---|---|---|
| `TIC 1002041781` / `Gaia 3623631304539386112` | **21.11″** | $G = 21.00$ ($\Delta G = +6.79$) | Sole source within 43″; flux ratio $1.9 \times 10^{-3}$ (cannot produce a 2,520–2,778 ppm dip even at 100% eclipse); 0 Gaia vari/NSS, 0 ExoFOP TOI/CTOI/files |
| `TIC 952846573` / `Gaia 3623631678200874624` | 43.00″ | $G = 20.11$ | 0 Gaia vari/NSS, 0 ExoFOP TOI/CTOI/files |
| `EPIC 212620987` / `TIC 178943456` / `Gaia 3623631201460161152` | **51.10″ S** | $G = 14.57$ (G7) | Closest bright star (~12.8 Kepler px away); Hardegree-Ullman+2020 C6 `Np=0`; Arevalo+2026 ZTF `nonvar-star` (`prob=1.000`, 87 epochs); 0 ExoFOP TOI/CTOI/planet params; Gaia DR4 `nss_acceleration_astro` (`JerkColour`, sig `6.20`) astrometric acceleration only (0 transit/EB flags) |
| `Gaia 3623634323900735616` / `TIC 952846574` | 98.39″ | $G = 20.50$ | Unclassified faint Gaia DR4 `vari_classifier_result` (`best_class = null`, `prob_ep = 1.55e-6`, `prob_ecl = 0.021`); 0 ExoFOP hits; ~24.6 Kepler px away |
| Remaining 14 TIC/Gaia sources (51.6″–116.0″) | 51.6″–116.0″ | $G = 16.20\text{–}20.90$ | 0 Gaia DR3/DR4 transit/EB/NSS hits, 0 ExoFOP TOI/CTOI/planet params, 0 VSX/SIMBAD hits |

---

## 3. Comprehensive Prior-Art Audit Matrix

### A. Core Archives, TCE Catalogs, Gaia DR3/DR4 & Variable-Star Registries

| Source / Archive | Query Scope | Volume Audited | Prior-Art Transit/EB Hits | Evidence File |
|---|---|---|---|---|
| **NASA Exoplanet Archive TAP** | `k2pandc`, `ps`, `pscomppars`, `toi` (exact IDs, 300″–600″ cones, C6 `pl_tranmid` $\pm 0.5\text{ d}$ window, `pl_orbper IS NULL` 5° cone) | Full archive tables | **0** | [01_triage_leads.json](../data/01_triage_leads.json), [02_identity_gaia_neighbors_simbad.json](../data/02_identity_gaia_neighbors_simbad.json) |
| **ExoFOP-TESS (incl. migrated ExoFOP-K2)** | Local target JSON/HTML + live full TOI & CTOI CSV scans (exact + 300″ cone) + 18 neighbor JSONs | **8,183 TOIs + 5,139 CTOIs** + 18 neighbors | **0** (4 bulk `k2phot v1.0` files only; 0 notes/TOIs/CTOIs) | [01_triage_leads.json](../data/01_triage_leads.json), [06_followup_gaia_dr4_aliases_and_neighbors.json](../data/06_followup_gaia_dr4_aliases_and_neighbors.json) |
| **MAST TESS SPOC TCE Catalogs** | All **14/14** `dvr-tcestats.csv` runs spanning Sector 46 or 91 | **107,730 TCEs** | **0** | [03_k2_tess_eb_single_transit_sweep.json](../data/03_k2_tess_eb_single_transit_sweep.json) |
| **ExoMiner++ TESS SPOC 2-min S1–S67** (`10.5281/zenodo.15466293`) | Full stream-scan of labeled + unlabeled CSVs | **204,731 TCEs** (57,163 + 147,568) | **0** | [04_forums_zenodo_lit_sweep.json](../data/04_forums_zenodo_lit_sweep.json) |
| **SIMBAD TAP (CfA)** | 180″ cone + 7 direct IDs + `ident` & `has_ref` | All SIMBAD objects | **0** (target = `PM*`, 3 astrometric/nearby-star refs) | [02_identity_gaia_neighbors_simbad.json](../data/02_identity_gaia_neighbors_simbad.json) |
| **VizieR Unfiltered ALL (~25,000+ tables)** | 5″ cone at J2000 AND Gaia epoch (union) | **59 matching tables** (all astrometry/photometry/params/K2 rot/ZTF nonvar) | **0** | [02_identity_gaia_neighbors_simbad.json](../data/02_identity_gaia_neighbors_simbad.json) |
| **VizieR Keyword Cones (120″)** | `K2`, `exoplanet transit`, `eclipsing`, `TESS`, `single transit`, `rotation`, `flare` | All matching tables | **0** (`Reinhold+2020` C6 rotation only) | [03_k2_tess_eb_single_transit_sweep.json](../data/03_k2_tess_eb_single_transit_sweep.json) |
| **Gaia DR3 & DR4 (ESA TAP, Dec 2026)** | Target + 18 neighbors across 39 allowlisted `gaia_source`, `gaia_exoplanet_candidates`, `vari_*`, `nss_*` tables | 39 catalog tables (zero epoch photometry) | **0 transit/EB/NSS** (`DR4 SOLARLIKE`, `prob_ep=4.37e-4`, `prob_ecl=1.56e-4`; modest RVS scatter `abbe_rv=0.766`) | [02_identity_gaia_neighbors_simbad.json](../data/02_identity_gaia_neighbors_simbad.json), [06_followup_gaia_dr4_aliases_and_neighbors.json](../data/06_followup_gaia_dr4_aliases_and_neighbors.json) |
| **AAVSO VSX (Live + VizieR), GCVS, CzeV, ASAS-SN, ZTF Periodic, ATLAS, CRTS, SuperWASP, KELT, Arevalo+2026 ZTF, ALeRCE** | 60″–300″ cones + exact IDs | Full registries | **0** (Arevalo+2026 ZTF = `nonvar-star`, 90 epochs; ALeRCE `ZTF20aajvbgf` = 2 unclassified alerts) | [02_identity_gaia_neighbors_simbad.json](../data/02_identity_gaia_neighbors_simbad.json) |

### B. Published K2 C6, C17, All-Campaign, Single-Transit, Rejected-TCE, EB & TESS Surveys

| Survey / Paper | Scope | Audit Method & Rows Verified | Hits |
|---|---|---|---|
| **Dattilo et al. (2019)** (`J/AJ/157/169`, `arXiv:1901.07072`) | AstroNet-K2 PCs (`table1`) & **28,029 TCEs (`table3`, incl. rejected `'J'` Junk)** | Exact EPIC + full C6 (2,493 TCEs) + arXiv source | **0 on target** |
| **Osborn+2016** (`1512.03722`), **Wang+2015** (`1512.02559`), **Foreman-Mackey+2016** (`J/ApJ/831/64`, `1607.08237`), **Giles+2018** (`1709.00028`), **LaCourse+2018, 2019** (`1802.01563`, `1810.02350`), **Kawahara & Masuda 2019** (`1904.04980`), **Kristiansen+2022** (`2204.07065`), **Incha+2023** (`J/MNRAS/523/3069`, `2305.13426`) | K2 & Kepler single/duo-transit & Visual Survey Group catalogs | Full VizieR tables + **all 9 arXiv full-text source tarballs** (incl. 43 files in Incha+2023) | **0** |
| **Pope+2016** (`1606.01264`), **Barros+2016** (`J/A+A/594/A100`, `1607.01899`), **Vanderburg+2016** (`1603.06959`), **Crossfield+2016** (`1609.04128`), **Petigura+2018** (`J/AJ/155/21`, `1710.05400`), **Mayo+2018** (`J/AJ/155/136`, `1802.05277`), **Livingston+2018** (`J/AJ/156/277`, `1810.04074`), **Kruse+2019** (`J/ApJS/244/11`, `1907.10806`) | K2 C0–C10 (incl. **C6**) planet candidates & EBs | Full VizieR tables (3,600+ rows) + all 8 arXiv sources | **0** |
| **Crossfield et al. (2018)** (`J/ApJS/239/5`, `arXiv:1806.03127`) | **K2 C17** PCs (`table1`, `table2`), EBs (`table3`, 184), Vars (`table4`, 222) | Full VizieR tables (487 rows) + arXiv source (6 files) | **0** |
| **Zink+2020, 2021** (`J/AJ/159/154`, `J/AJ/162/259`, `2005.00013`, `2108.05900`), **Christiansen+2022** (`2203.02087`), **Heller+2019** (`1902.07853`), **Castro González+2020, 2022** (`2007.12744`, `2108.11127`), **del Ser+2020, 2022** (TFAW I–II, `2008.05749`, `2210.12141`), **Adams+2021** (`J/AJ/161/231/table1`, `2011.11698`) | Global K2 C1–C18 PCs, TLS, TFAW, K2-OjOS, USP | Full VizieR tables (incl. Zink+2021 `table1` 806 PCs & C6 `table2` search receipt `planet=''`) + all 9 arXiv sources | **0 PCs** |
| **Dressing+2017, 2019** (`J/AJ/154/207`, `J/AJ/158/25`, `1703.07416`, `1904.01031`), **Cloutier & Menou 2020** (`J/AJ/159/211`, `2001.07727`), **LaCourse+2015** (`J/MNRAS/452/3561`, `1503.01829`), **Prša+2022** (`J/ApJS/258/16/tess-ebs`, 4,584 EBs), **Kunimoto+2022** (`J/ApJS/259/33/table1`, 1,617), **Eisner+2021** (`2010.02944`) | K2 M-dwarfs, Kepler/K2 & TESS EBs, TESS Faint-Star Search, PHT II | Full VizieR tables + all 6 arXiv sources | **0** |
| **Reinhold & Hekker (2020)** (`J/A+A/635/A43/table2`, `2006.10063`), **Stelzer+2016**, **Raetz+2020**, **Ilin+2021** | K2 rotation & M-dwarf flare catalogs | Exact ID + 120″ cones + arXiv source | **1 C6 rotation row on target** ($P_{\text{rot}}=32.58\pm9.53\text{ d}$); 0 flares |
| **Positive Control:** **Huber et al. (2016)** (`J/ApJS/224/2/table5`) | K2 EPIC stellar properties | Exact EPIC | **1** (`EPIC 212621588` recovered, validating pipeline) |

### C. Citizen Science, Zenodo, Public Repositories & Bibliographic Indexes

| Channel | Scope | Volume Audited | Hits | Evidence File |
|---|---|---|---|---|
| **Planet Hunters Talk (`talk.planethunters.org`)** | **100% (98/98)** of K2 board `BPH0000007` threads (incl. `DPH0001ff3` *C6 K2 Finds*, `DPH0001ien` *C17–C18 overlap*, `DPH0001ici` *C5–C16 overlap*) | 98 threads (multi-page crawled) | **0** | [01_triage_leads.json](../data/01_triage_leads.json), [04_forums_zenodo_lit_sweep.json](../data/04_forums_zenodo_lit_sweep.json) |
| **Zooniverse Talk (Project-Scoped API)** | *Exoplanet Explorers*, *Planet Hunters TESS*, *Eclipsing Binary Patrol*, *SuperWASP Variable Stars*, *Planet Hunters NGTS*, *SuperWASP Black Hole Hunters* | Discussions, comments & tags across primary IDs + `2411.29` | **0** | [04_forums_zenodo_lit_sweep.json](../data/04_forums_zenodo_lit_sweep.json) |
| **Zenodo Deposits (2024–2026 & K2)** | **70/70 PHANTOM Candidate** deposits + `occulta` (`24440416`), `FBLS` (`24093964`), `Lastovka` (`23504163`), `H` (`24033274`), `Santoni` (`25024946`), `23609657`, ExoMiner++ (`15466293`) + targeted REST searches | Tabular/ZIP/metadata scans (zero FITS/flux/images) | **0** | [01_triage_leads.json](../data/01_triage_leads.json), [04_forums_zenodo_lit_sweep.json](../data/04_forums_zenodo_lit_sweep.json) |
| **Skydex (`macrogrants/skydex`) & Vanderburg K2 HTML** | Full HEAD tree (`51d3e7915f`, **16,146 paths**) + last 50 PRs + `lweb.cfa.harvard.edu/~avanderb/k2.html` + GitHub issues search | Full repo index + PRs + static HTML | **0** (1 GitHub search match was an unrelated software repo `Charlie-org146/agent-workflow-template`) | [01_triage_leads.json](../data/01_triage_leads.json), [04_forums_zenodo_lit_sweep.json](../data/04_forums_zenodo_lit_sweep.json) |
| **DataCite, Crossref, arXiv API, OpenAlex, Web Search** | All primary IDs + all 10 legacy aliases (incl. `PM I13199-1006`, `USNO-B1.0 0798-0243955`, `GSC2.3 S6ZU003996`, `PS1 95871999948579804`, `ZTF20aajvbgf`) | Global scholarly & DOI registries | **0** | [04_forums_zenodo_lit_sweep.json](../data/04_forums_zenodo_lit_sweep.json), [06_followup_gaia_dr4_aliases_and_neighbors.json](../data/06_followup_gaia_dr4_aliases_and_neighbors.json) |

---

## 4. K2 Campaign 6 Contemporaneous Campaign-Wide Artifact Audit (`BKJD 2411.29219`)

Event epoch: **$\text{BKJD } 2411.29219$** ($\text{BJD}_{\text{TDB}} = 2457244.29219 \approx \text{2015-08-09 19:00:45 TDB}$, event window `BKJD 2411.2366–2411.3478`, approximately **Long Cadences `112673–112679`**, ~26.84 days after C6 start `LC 111362` at `2015-07-13 22:45:04 UTC`).

| Artifact Mechanism | Audit Evidence (DRN35, DRN8, K2FootprintFiles, Dattilo+2019) | Assessment at `BKJD 2411.29219` |
|---|---|---|
| **C6 Safe Modes / Loss of Fine Point / Pointing Excursions** | Official K2 C6 DRN35 & archived DRN8 document zero safe modes and a single ~6.5-hour pointing excursion at **`LC 113663–113676`** ($\text{BKJD} \approx 2431.47\text{–}2431.74$, `2015-08-29/30`). | **No contemporaneous match** (+20.2 days later). |
| **Campaign-Wide Systematic / Thruster / Roll-Reversal Spikes (Dattilo+2019 C6 TCE Clustering)** | Epoch distribution of all **2,493** Dattilo+2019 (`J/AJ/157/169/table3`) C6 TCEs across 780 0.1-day bins (mean `3.20`, median `0`). Major spikes at `2384.8` (610), `2393.3` (318), `2413.8` (169), `2413.7` (88), **`2410.8` (81)**, `2388.0` (44). | **Zero spike at `2411.292`** (`bin[2411.2]=1`, `bin[2411.3]=0`), **but FLAG nearby 81-TCE campaign-wide spike at `BKJD 2410.83–2410.87` (~10.3 h prior)** for local detrending/quality-flag inspection. |
| **Spica ($\alpha$ Vir) Saturation Bleed, Crosstalk & Schmidt Reflection** | `EPIC 212621588` lies $1.663^\circ$ from Spica (`EPIC 212573842`). Exact polygon mapping via `KeplerGO/K2FootprintFiles` (`json/k2-footprint.json`, C6) places **`EPIC 212621588` on `mod.out 23.1` (`channel 77`)**, while reproducing Spica on **`mod.out 18.3` (`channel 63`)** (positive control). Spica crosstalk affects Module 18 only; Schmidt reflection lies on `mod.out 8.3`. | **Ruled out** (different CCD module: Module 23 vs Module 18 & Module 8). |
| **C6 Variable Guide Star (`Module 25`)** | DRN35 & DRN8 document a 14.5-hour ($0.6046\text{ d}$), 40%-depth contact-binary guide star on Module 25 (`RA 200.6867, Dec -6.0353`) inducing ±10 mas periodic pointing errors and up to ~0.1% (1,000 ppm) periodic PDC/SAP signals. | **Inconsistent in amplitude & periodicity** (14.5 h periodic $\le 1{,}000\text{ ppm}$ vs single 2.67 h 2,520–2,778 ppm dip), though relevant to baseline detrending. |
| **Rolling Band / Moiré on Channel 77 (`mod.out 23.1`)** | Generic Kepler FGS-crosstalk rolling-band artifacts are tracked per-cadence via Dynablack `RB_LEVEL` / quality bits in TPFs (embargoed here). | **Cannot evaluate without TPF quality flags**; check `RB_LEVEL`/Bit 18–19 during internal vetting. |
| **Solar System Body / Asteroid Background-Over-Subtraction Dip** | `EPIC 212621588` has low ecliptic latitude **$\beta = -1.55^\circ$**, and K2 C6 explicitly observed 65 Jupiter Trojans (`200041889–200061149`). IMCCE SkyBoT returned HTTP 403 and is geocentric-only (Kepler trailed Earth by ~0.7–0.8 AU in Aug 2015, creating ~10–30° parallax for main-belt/Trojan bodies). | **Open vetting item** — run Kepler-centric `k2ephem` / JPL Horizons (`@-227`) check at `JD 2457244.292` during pixel vetting. |

---

## 5. Honest Limitations & Residual Blind Spots

1. **Private/unindexed forums & spreadsheets:** Closed Discord/Slack channels, private Google Sheets, and non-indexed amateur groups cannot be crawled.
2. **Intermittent API rate limits / timeouts:** ESA Gaia TAP timed out on `gaiadr4.vari_summary` (mitigated by definitive results from `gaiadr4.gaia_source`, `vari_classifier_result`, `gaia_exoplanet_candidates`, `vari_planetary_transit`, `vari_eclipsing_binary`, `vari_rotation_modulation`, `vari_flaring_star`, `vari_short_timescale`, `vari_rad_vel_statistics`, and all DR4/DR3 `nss_*` tables). Unauthenticated OpenAlex returned HTTP 429 on 9 of 10 secondary legacy aliases after 4 clean 0-hit queries (`212621588`, `178943458`, `13195883-1006012`, `131958.8-100601`); all 10 secondary aliases returned 0 hits in DataCite, Zenodo, and arXiv API. VizieR broad keyword `variable` (120″) timed out at 75 s (fully mitigated by unfiltered VizieR ALL 5″ + 14 dedicated variable-star catalogs within 60″–300″).
3. **Kepler-centric minor-planet ephemeris:** IMCCE SkyBoT returned HTTP 403 and lacks Kepler spacecraft (`@-227`) observer parallax; exact asteroid/Trojan crossing exclusion requires Kepler-centric ephemeris computation during internal vetting.

---

## 6. Reproducibility & Integrity Manifest

All audit scripts reside under `./single588/scripts/`, use Python 3 standard library (+ `curl`) only, enforce strict metadata-only and C17-embargo hygiene, and are cryptographically hashed alongside all JSON receipts and this report in [SHA256SUMS.txt](SHA256SUMS.txt), [manifest_sha256.json](manifest_sha256.json), and [audit_summary.json](audit_summary.json).
