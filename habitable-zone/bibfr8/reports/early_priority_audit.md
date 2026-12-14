# Early Priority Static Metadata & Literature Audit (`bibfr8`)

**Scope:** One bounded early priority audit of 8 provisional exploratory TESS signals around nearby M dwarfs (`d = 33.7–90.9 pc`, `Teff = 3087–3726 K`, `R = 0.18–0.50 Rsun`) using strictly static, non-time-resolved metadata and public literature.  
**Closed-reserve compliance:** No observations, light curves, time series, RVs, spectra, pixels, images, individual timings, epochs, timestamps, observing windows, or coverage tables were opened or used. All timing/phase/RV columns encountered in public catalogs were excluded or redacted. No calls were made to `arxiv.org`, ESA, ExoFOP, OpenAlex, or MAST.  
**Important caveat:** This is an early priority triage audit only—**not** a validation, confirmation, or exhaustive completeness claim.

---

## 1. Executive Summary & Triage Matrix

No prior peer-reviewed planet claim, single-transit discovery paper, published TOI/EB entry on the primary star, Zooniverse Talk discussion (across 12 discovered TESS citizen-science projects), or Zenodo candidate deposit (including the 2026 *PHANTOM Candidate* Zenodo series) was found for any of the 8 targets in the checked sources.

However, static metadata and literature immediately surface **material astrophysical and systematic priority flags**:

| TIC | Gaia DR3 | $P_{\rm prov}$ (d) | $T_{\rm mag}$ / $d$ (pc) | Prior Planet / EB Claim | Published Rotation / Variability (Static) | Astrometric / Photometric Multiplicity Flags | Neighbor / Alias Period Traps |
|---|---|---:|---:|---|---|---|---|
| **10762352** | `2369793495998807296` | 7.958304 | 14.72 / 54.0 | None found | None (`VarFlag=NOT_AVAILABLE`) | **Cleanest:** `RUWE=0.977`, `sepsi=0`, `NSS=0`, `ΔM_G=-0.17`, 0 CPM | **Cleanest:** 0 TIC/Gaia neighbors in 60"; no TESS/lunar harmonic (`0.52%` from 8 d) |
| **165732839** | `1515367408100666624` | 9.356927 | 14.51 / 52.2 | None found | None (`VarFlag=NOT_AVAILABLE`) | **Clean:** `RUWE=1.077`, `sepsi=1.87`, `NSS=0`, `ΔM_G=-0.07`, 0 CPM | **Clean field:** 0 neighbors ≤21" (QSO at 39.4", DA WD at 54.9"); `P` is `2.45%` from `2/3 P_orb` |
| **231951834** | `5567432897396220288` | 57.987269 | 12.39 / 76.1 | None found | **VSX `ROT`** (`OID 4465040`, no $P$, `ΔG≈0.03`); Gaia DR3 `SOLAR_LIKE` | **Clean:** `RUWE=1.067`, `sepsi=0`, `NSS=0`, `ΔM_G=+0.01`, 0 CPM | 0 neighbors ≤21" (2 bright in 21–60"); `P` is `1.82%` from `2×P_syn` (29.53 d) |
| **261419646** | `5206288923044580864` | 43.081046 | 12.63 / 83.5 | None found | **VSX `ROT`** (`OID 4475889`, no $P$, `ΔG≈0.03`); Gaia DR3 `SOLAR_LIKE` | Mild CMD excess (`ΔM_G=+0.35`); `RUWE=1.052`, `sepsi=0.24`, `NSS=0`, 0 CPM | 1 faint neighbor at 2.8" (`ΔT=+7.66`, `fr=0.09%`, ≤432 ppm); 4 in 21–60"; high southern dec (`-83.1°`); no tight harmonic |
| **352956243** | `2278617250180901376` | 84.064815 | 12.95 / 84.6 | None found | **Published $P_{\rm rot}=25.65505$ d** (Lu+2024, `2024NatAs...8..223L`, `Ro=0.184`, `age~1.80 Gyr`) | **Elevated CMD/astrometry:** `ΔM_G=+0.56` (photometric binary hint), `RUWE=1.225`, `sepsi=3.18`, `NSS=0`, 0 CPM | 3 TIC stars ≤21" (`fr_T=4.35%`, led by `TIC 352956241` at 14.2", `ΔT=+3.68`); $P_{\rm prov}/P_{\rm rot}=3.277$ (non-harmonic); `2.27%` from `3×P_sec` |
| **192834177** | `4808853265315801984` | 34.248232 | 12.68 / 90.9 | None found | **VSX `ROT`** (`OID 4296059`, no $P$, `ΔG≈0.04`); Gaia DR3 `SOLAR_LIKE` | Mild excess: `RUWE=1.161`, `sepsi=2.08`, `ΔM_G=+0.40`, `NSS=0`, 0 CPM | **HIGH ALIAS TRAP:** $P_{\rm prov}$ is **`0.0052%` from exact `5/2 × P_orb`** (`2.5 × 13.70 = 34.250 d`); 0 neighbors ≤21" (`TIC 192834178` at 51.6", `ΔT=+1.89`) |
| **401977963** | `5793175966164209536` | 14.991962 | 13.05 / 52.0 | None found | None on primary (`VarFlag=NOT_AVAILABLE`); neighbor VSX `RS` at 80.7" (`G=16.89`) | **Multiplicity flag:** highest `RUWE=1.281`, `sepsi=6.84`, `epsi=0.122 mas`, `ΔM_G=+0.41`, `NSS=0`, 0 CPM | **HEAVY CROWDING:** 7 TIC stars ≤21" (`fr_T=13.34%`, led by `TIC 401977967` at 13.6", `ΔT=+2.62`, `fr=8.94%`), plus `TIC 401977948` at 31.6" (`ΔT=+1.17`, `fr=34.0%`); `P` is `0.054%` from 15.0 d & `1.54%` from `0.5×P_syn` |
| **371085823** | `5900300589486446464` | 25.911728 | 10.95 / 33.7 | None found | **VSX `ROT`** (`OID 5470930`, no $P$, `ΔG≈0.03`); Gaia DR3 `SOLAR_LIKE` | **Strong excess noise:** **`sepsi=21.61`**, `epsi=0.127 mas`, `RUWE=1.196`, `ΔM_G=+0.39`, `NSS=0`, 0 CPM | **EXTREME CROWDING + NEB COINCIDENCE:** 24+ TIC stars ≤21" (`fr_T=12.84%`, `TIC 1150660719` / `Gaia 5900300593813011328` at `~1.4–4"`, `ΔT=+3.27`, `fr=4.92%`, `IPDfmp=1`); Gaia EB `5900297982440652672` at 119.2" has `4×P_EB=25.9189 d` (`0.028%` match), though `ΔG=+7.45` at 5.7 px makes direct flux leakage negligible; bright `ASAS J150556-5227.0` (`V=11.68`, SR/LPV, `P=29.85–30.0 d`) at 98.2" |

*(Note: $\Delta M_G = M_{G,\mathrm{MS}}(\mathrm{BP}-\mathrm{RP}) - M_{G,\mathrm{obs}}$ is positive when brighter than the empirical single-star M-dwarf locus; an equal-mass unresolved binary sits near $+0.75$ mag. `fr_T` is the summed TESS-band neighbor-to-target flux ratio inside 21".)*

---

## 2. Detailed Findings by Audit Dimension

### 2.1 SIMBAD Cross-Matching, Aliases & Literature
- **SIMBAD primary resolution:** 6 of 8 targets resolve in SIMBAD (`TIC 352956243` as `2MASS J20443739+7640463` with aliases `TIC 352956243`, `WISEA J204437.54+764047.5`, `Gaia DR2/DR3 2278617250180901376`; `TIC 401977963`, `10762352`, `261419646`, `371085823` as `Gaia DR3 <id>` `PM*`). `TIC 165732839`, `231951834`, and `192834177` have no SIMBAD primary entry (near `TIC 165732839`, SIMBAD lists only background `SDSS J124740.37+345546.0` [QSO, 39.4"] and `SDSS J124747.41+345537.0` [DA WD, 54.9"]).
- **SIMBAD bibliography:**
  - `TIC 352956243`: **3 papers**—**Lu et al. (2024, *Nature Astronomy*, `2024NatAs...8..223L`, DOI `10.1038/s41550-023-02126-2`)**, GCNS (`2021A&A...649A...6G`), and AllWISE Motion Survey Part 2 (`2016ApJS..224...36K`).
  - `TIC 401977963`, `10762352`, `261419646`, `371085823`: 1 paper each—GCNS (`2021A&A...649A...6G`). All 8 targets are confirmed in GCNS (`J/A+A/649/A6/table1c`) via VizieR.
- **Crossref & Europe PMC:** Zero astronomical papers matched any of the 8 TIC, Gaia DR3, or 2MASS IDs (Crossref returned only unrelated non-astronomy false positives on bare tokens such as `3C TIC` or lattice-physics papers). Note Europe PMC experienced transient timeouts/DNS errors on some queries (see Section 3).
- **Published planet / TOI / TCE / single-transit catalogs (VizieR static checks):** Zero hits across `J/ApJS/254/39` (Guerrero+2021 TOIs), `J/MNRAS/498/1726` (Montalto+2020), `J/AJ/165/265` (Tey+2023), `J/AJ/167/233` (Melton+2024).

### 2.2 Independent Published Stellar Rotation & Variability
- **TIC 352956243 (`2024NatAs...8..223L`, Lu et al. 2024, `MOESM2_ESM.csv`, 6,757 stars):**
  - Independent published ZTF rotation period: **`Prot = 25.65505 d`**, Rossby number `Ro = 0.1837`, gyro-kinematic age `1.805 Gyr`, `Teff_calc = 3535.7 K`, `[M/H]_xgboost = -0.135`, `Mass = 0.414 Msun`.
  - Ratio check: $P_{\rm prov} / P_{\rm rot} = 84.064815 / 25.65505 = 3.2767$ (no low-integer harmonic match within 2.5%; note $P_{\rm rot} \approx 25.7$ d can still create ~1-sector spot-baseline curvature).
- **Gaia DR3 Variability (`I/358/vclassre`, `I/358/varisum`) & AAVSO VSX (`B/vsx/vsx`, Version 2026-10-18):**
  - **Four targets** (`TIC 231951834`, `192834177`, `261419646`, `371085823`) are flagged `VarFlag = VARIABLE`, classified `SOLAR_LIKE` in Gaia DR3 `I/358/vclassre` (`VCR=1, VEB=0, VRM=0`), and cross-listed in **AAVSO VSX** as **`Type = ROT`** (`ΔG ≈ 0.03–0.04 mag`, `Sp = M`, no published period in VSX or Gaia `I/358/vrm`).
  - Zero hits for any of the 8 targets in Gaia `I/358/vrm`, `I/358/veb`, `I/358/vshort`, Prša+2022 TESS EBs (`J/ApJS/258/16/tess-ebs`), IJspeert+2021 TESS EBs (`J/A+A/652/A120`), ASAS-SN (`II/366/catv2021`), ATLAS (`J/AJ/156/241/table4`), Chen+2020 ZTF (`J/ApJS/249/18/table2`), Fetherolf+2023 (`J/ApJS/268/4`), Lu+2022 (`J/AJ/164/251`), Canto Martins+2020 (`J/AJ/160/90`), Colman+2024 (`J/ApJS/272/30`), Pass+2023 (`J/AJ/166/11`), Newton+2016/2018 (`J/ApJ/821/93`, `J/AJ/156/217`), Medina+2020/2022 (`J/ApJ/905/107`, `J/ApJ/935/104`), Magaudda+2022 (`J/A+A/650/A188`), Howard+2021 (`J/ApJS/259/33`), or Shan+2024 (`J/A+A/684/A9`).

### 2.3 Astrometric & Photometric Multiplicity
- **Resolved wide companions:** Zero hits across all 8 targets in Kervella et al. (2022, `J/A+A/657/A7/tablea3`, all 8 listed with `N = 0` CPM companions within 100 pc), El-Badry et al. (2021, `J/MNRAS/506/2269/catalog`), SUPERWIDE (`J/ApJS/247/66`), WDS (`B/wds/wds`), Tokovinin MSC (`J/ApJS/235/6`), Winters+2019 (`J/AJ/157/216`), and our independent Gaia DR3 180-arcsec common-parallax / common-proper-motion scan (0 CPM candidates across all 8 fields).
- **Gaia DR3 NSS (`I/357`):** All 8 targets have `NSS = 0` and `IPDfmp = 0` (`Dup = 0`).
- **Unresolved astrometric / CMD binary hints (static metadata):**
  - **`TIC 371085823`**: **`sepsi = 21.61`**, `epsi = 0.127 mas`, `RUWE = 1.196`, `ΔM_G = +0.39 mag` — strongest unresolved-companion / astrometric-perturbation warning (also highest-PM star near a close background star at `~1.4–4"`).
  - **`TIC 401977963`**: **`RUWE = 1.281`**, `sepsi = 6.84`, `epsi = 0.122 mas`, `ΔM_G = +0.41 mag` — elevated RUWE + excess noise + modest CMD brightening.
  - **`TIC 352956243`**: **`ΔM_G = +0.56 mag`** (strongest photometric CMD elevation toward equal-mass binary sequence), `RUWE = 1.225`, `sepsi = 3.18`.
  - **`TIC 192834177`**: `ΔM_G = +0.40 mag`, `RUWE = 1.161`, `sepsi = 2.08`.
  - **`TIC 10762352`**, **`TIC 165732839`**, **`TIC 231951834`**: astrometrically and photometrically consistent with single M dwarfs (`RUWE ≤ 1.08`, `ΔM_G ∈ [-0.17, +0.01]`).

### 2.4 Independent Citizen Science (Zooniverse Talk) & Zenodo New Releases
- **Zooniverse Talk:** Queried all 8 TIC IDs across 12 discovered TESS citizen-science projects (`7929 Planet Hunters TESS`, `22939 Eclipsing Binary Patrol`, `34264 Hunt for Long-Period Exoplanets in TESS Data`, `18983 Hunt for Binary Systems with TESS`, `7543`, `6587`, `8297`, `8905`, `9222`, `18190`, `33370`, `36287`) — **0 hits** on all 8 targets.
- **Zenodo exact-ID & new releases (2025–2026):**
  - Zero astronomical Zenodo records matched any of the 8 TIC, Gaia DR3, or 2MASS IDs (note `"10762352"` matched only unrelated Zenodo record ID `10762352`, a 1987 genetics paper).
  - Active 2026 Zenodo individual-candidate deposits exist (e.g., 70 records matching `"PHANTOM Candidate"` such as `10.5281/zenodo.24729835`, `25161086`, `24704995`, plus Bruno et al. 2026 flare catalog `10.5281/zenodo.22642554`), and none of our 8 TIC IDs appear among them.

### 2.5 Metadata-Only Neighbor & Alias Period Traps
- **High-priority alias trap (`TIC 192834177`):** $P_{\rm prov} = 34.248232\text{ d}$ sits **`0.0052%` from exact `5/2 × P_orb`** (`2.5 × 13.70 d = 34.2500 d`, or `5/4 × 27.40 d`). Because TESS orbital scattered-light/downlink artifacts repeat at $P_{\rm orb} \approx 13.70\text{ d}$, a half-integer harmonic match to 50 ppm precision is a prime systematic/window-alias trap to rule out before investing follow-up.
- **Moderate period-proximity flags:** `TIC 401977963` (`14.992 d` = `0.054%` from 15.0 d, `1.54%` from `0.5×P_syn`), `TIC 231951834` (`57.987 d` = `1.82%` from `2×P_syn`), `TIC 352956243` (`84.065 d` = `2.27%` from `3×P_sec`, plus generic long-period $P/n$ divisor alias risk), `TIC 165732839` (`9.357 d` = `2.45%` from `2/3×P_orb`).
- **Severe sub-pixel / 1-pixel crowding blend traps:**
  - **`TIC 371085823`**: 24+ TIC stars within 21" (`fr_T = 12.84%`), dominated by **`TIC 1150660719` (`Gaia DR3 5900300593813011328`)** at `1.37"` (J2000; `~3–4"` at J2016 due to target's `169 mas/yr` PM), `T = 14.22` (`ΔT = +3.27`, `fr_T = 4.92%`, `IPDfmp = 1`, capable of injecting up to ~23,400 ppm if a 50% EB!). Additionally, within 120", `Gaia DR3 5900297982440652672` (`119.2"`, `G = 19.52`, `I/358/veb` `TWOGAUSSIANS`) has `P_EB = 6.479727 d` (`4 × P_EB = 25.9189 d`, `0.028%` from `P_prov`), flagged as a notable numerical coincidence whose `ΔG = +7.45` at 5.7 pixels makes direct flux contamination negligible (`<10 ppm` even at 100% eclipse). Bright `ASAS J150556-5227.0` (`V = 11.68`, `SR/LPV`, `P ≈ 29.9–30.0 d`) lies at `98.2"`.
  - **`TIC 401977963`**: 7 TIC stars within 21" (`fr_T = 13.34%`), dominated by **`TIC 401977967`** (`13.56"`, `ΔT = +2.62`, `fr_T = 8.94%`, max 50%-EB dip ~41,000 ppm), `TIC 1004611135` (`8.43"`, `ΔT = +4.56`, ~7,350 ppm), `TIC 1004611134` (`5.01"`, `ΔT = +4.74`, ~6,260 ppm), plus **`TIC 401977948`** at `31.55"` (`ΔT = +1.17`, `fr_T = 34.0%`).
  - **`TIC 352956243`**: 3 TIC stars within 21" (`fr_T = 4.35%`), led by **`TIC 352956241`** (`14.18"`, `ΔT = +3.68`, `fr_T = 3.36%`, max 50%-EB dip ~16,250 ppm) and `TIC 352956244` (`6.90"`, `ΔT = +5.54`, ~3,010 ppm).

---

## 3. Explicit Gaps, Service Limitations & Unchecked Lanes

1. **ADS / SciX inaccessible without credentials:** `api.adsabs.harvard.edu` returned `HTTP 401` (no `ADS_API_TOKEN` in environment); `ui.adsabs.harvard.edu` and `scixplorer.org` returned `HTTP 405`. Full-text ADS/SciX literature search (including non-SIMBAD-indexed papers, tables, and recent 2024–2026 papers citing TIC/Gaia IDs only in electronic tables) remains **unchecked** here.
2. **CDS Strasbourg outage / CfA mirror used:** `simbad.cds.unistra.fr` and `vizier.cds.unistra.fr` returned `HTTP 404` and `tapvizier.cds.unistra.fr` timed out during this audit; all SIMBAD and VizieR queries ran cleanly via the official Harvard CfA mirrors (`simbad.cfa.harvard.edu` and `vizier.cfa.harvard.edu`).
3. **Catalog coverage gaps in VizieR:** Several TESS rotation/planet catalogs were not present under guessed VizieR bibcodes (`Holcomb+2022 J/ApJ/936/138`, `Kounkel+2022 J/ApJ/927/31`, `Claytor+2024 J/ApJ/969/139`, `Pass+2024 J/AJ/168/74`, `Olmschenk+2021 J/AJ/161/147`, `Kunimoto+2022 J/AJ/163/290`, `Eisner+2021 J/MNRAS/501/4669`), and full-archive VizieR wildcard search (`-source=*`) timed out. Unindexed journal tables (e.g., 2024–2026 TESS EB/TCE/single-transit catalogs not yet ingested into VizieR or SIMBAD) may still contain hits.
4. **Transient API timeouts:** Europe PMC (`www.ebi.ac.uk`) experienced intermittent timeouts/DNS failures during Step 3, and 3 broad Zenodo release queries (`TESS AND "planet candidate" AND catalog`, `TESS AND "eclipsing binary" AND catalog`, `TESS AND ("single transit" OR "single-transit")`) timed out at 30 s; however, all 8 targets' exact bare TIC, Gaia DR3, and 2MASS IDs were checked on Zenodo with zero astronomical hits (including retries in Steps 3c and 4).
5. **Excluded/coordinator-owned lanes:** ExoFOP-TESS, NASA Exoplanet Archive (NEA), arXiv API, ESA Gaia Archive, OpenAlex, MAST (including SPOC/QLP TCE tables), and Skydex/Exofinder/H were intentionally excluded per task instructions.
6. **Crowding cap on `TIC 371085823`:** The 25-row cap on the 60" TIC/Gaia query saturated inside 21" for `TIC 371085823` (Galactic plane); additional faint/bright stars between 21" and 60" exist beyond the 24 closest stars listed.
7. **Zooniverse Talk scope:** Searches queried bare TIC IDs across 12 discovered TESS projects; discussions mentioning a star only by coordinates, Gaia ID, or subject ID without a TIC string would not match.

---

## 4. Relative File Inventory (All Inside `./bibfr8`)

- `scripts/01_cds_resolve.py` → `data/01_cds_resolve.json` (CfA SIMBAD TAP + VizieR TIC v8.2 & Gaia DR3 static resolution)
- `scripts/02_vizier_catalogs.py` → `data/02_vizier_catalogs.json` (VizieR 60" variability/EB/NSS, specialized catalogs, 180" Gaia CPM search)
- `scripts/02b_vizier_120as_neighbors.py` → `data/02b_vizier_120as.json` (120" neighbor variable/EB/TOI scan + verified primary catalogs)
- `scripts/03_lit_zenodo_zooniverse.py` → `data/03_lit_zenodo_zooniverse.json` (ADS/SciX probe, Crossref, Europe PMC, Zenodo scan)
- `scripts/03b_zooniverse_zenodo_targeted.py` → `data/03b_zooniverse_zenodo.json` (12 Zooniverse TESS projects + exact-ID Zenodo scan)
- `scripts/03c_followup_lu24_and_retries.py` → `data/03c_followup.json` (SIMBAD static `mes*`, Lu+2022 `J/AJ/164/251`, Zenodo retries)
- `scripts/03d_lu2024_prot.py` → `data/03d_lu2024_prot.json` (Lu+2024 Nature Astronomy `MOESM2_ESM.csv` matched static rotation row)
- `scripts/04_alias_neighbor_traps.py` → `data/04_alias_neighbor_traps.json` (metadata-only alias, crowding, CMD, and neighbor-period trap metrics)
- `scripts/05_verify_and_receipts.py` → `sha256sums.txt`, `reports/receipts.json` (compliance verification & SHA-256 receipts)
- `reports/early_priority_audit.md` (this report)
