# Prior-Art & Bibliographic Novelty Audit: EPIC 211904757 (~75.665 d / 37.8325 d C5–C16–C18 Dip Sequence vs. 26.671524 d Ephemeris)

- **Audit Date (UTC):** 2026-12-14
- **Target:** `EPIC 211904757` = `TIC 175264879` = `Gaia DR2/DR3/DR4 660995883467817472` (`2MASS J08403514+1847490`, `WISE J084035.18+184748.0`, `PM I08405+1847`, `UCAC4 544-046594`, `SDSS DR9 1237667106891301002`, `m44-ch-46-id-008223`, `ZTF18aafaztr`). Nearby M dwarf ($d \approx 79.4\text{ pc}$, foreground to Praesepe/M44); observed by K2 in **C5, C16, C18** and TESS in FFI Sectors `44, 45, 46, 72` (2-min SPOC in Sector `72`).
- **Scope & Policy:** Strictly bibliography, public catalog metadata, raw community notes, Zenodo citizen-science records, public GitHub repositories, and read-only `./bib211` cached evidence. **Zero** time series, flux/light curves, pixels, spectra, images, RVs, Gaia epoch data, or individual measured transit-time lists were downloaded or inspected.
- **Disclaimer:** **No scientific validation or discovery claim is made.** This report strictly separates prior public single-dip notes, an unrelated rejected TCE, stellar-variability records, and public period/epoch novelty.

---

## Executive Verdict

| Question / Ephemeris Component | Public Prior Art? | Exact Attribution & Separation |
|---|---|---|
| **1. C5 Single Dip (`BKJD 2318.29` / `2318.31122`)** | **YES (single dip only)** | Publicly flagged on **2016-10-10** by `Dolorous_Edd` in Planet Hunters Talk `DPH0001ici` (*"C5 - C16 overlap targets"*, comment `57fb7066d55a0c7bbb000a2b`: `211904757 - single dip at 2318.29`) and listed on **2016-12-19** by `Shellface` (Alexander Venner, comment `58585fae95ad3619b80009b3`) as `211904757 \| long \| single-transit planet candidate` for K2 Cycle 5 proposal **`GO16015`** (PI T. Boyajian, CoI A. Vanderburg, 39 targets). Also carried into Cycle 6 proposal **`GO18027`** (PI A. Vanderburg + Visual Survey Group citizen scientists, 545 targets), submitted **prior to C16/C18 data**. No period, depth, duration, or recurrence was ever posted. |
| **2. C16 Epoch (`BKJD 3301.968`) via Dattilo+19 TCE** | **SHARED SINGLE EPOCH IN REJECTED `'J'` (JUNK) TCE AT UNRELATED PERIOD** | **Dattilo et al. (2019, AJ 157, 169; VizieR `J/AJ/157/169/table3`)** lists one rejected C16 TCE on `EPIC 211904757` (`Num=1`, **`Per = 20.852384170 d`**, **`Time = 3281.110189 BKJD`**, `Dur = 1.5873 h`, `Rp/R* = 0.04329`, `IP = 0.48185`, **`Label = 'J'` [Junk]**; absent from `table1` candidates). Its second epoch $T_0 + P = 3301.962573\text{ BKJD}$ matches `3301.968` within **`-0.00543 d` (-7.81 min)**, confirming one shared C16 dip, but its period (`20.852 d`) is unrelated and misses C5 (`2318.31122`) by `-3.59 d` and C18 (`3453.28`) by `+5.35 d`. |
| **3. Recurring `~75.665 d` / `37.8325 d` Period, Aliases, or C18 Event (`BKJD 3453.28`)** | **NO PUBLIC REPORT FOUND** | **Zero** public sources report the C18 event (`BKJD 3453.28`), any multi-campaign linking of C5+C16+C18, or any period matching `75.665 d`, `37.8325 d`, `25.222 d`, `18.916 d`, `15.133 d`, or `151.312 d` on `EPIC 211904757` / `TIC 175264879` or nearby stars. |
| **4. Separate Candidate B (`BKJD 2308.50458 + 26.671524 d`)** | **NO PUBLIC REPORT FOUND (RECHECKED)** | Arithmetically disjoint from Hypothesis A ($P_A/P_B = 2.8369$, non-harmonic; offsets `+9.79 d` from C5 `2318.29`, `+6.62 d` from C16 `3301.968`, `-2.10 d` from C18 `3453.28`, `+12.43 d` / `+6.61 d` from Dattilo+19). **Zero** prior public reports found across all newly checked repositories, papers, archives, and Zenodo deposits through `2026-12-14`. |

---

## 1. Exact Ephemeris & Alias Separation

From [03_ephemeris_arxiv_zenodo_openalex.json](../data/03_ephemeris_arxiv_zenodo_openalex.json) ($\text{BKJD} = \text{BJD}_{\text{TDB}} - 2454833.0$):

1. **Hypothesis A (C5 / C16 / C18 sequence):**
   - Epochs: C5 `2318.29` (PH Talk) / `2318.31122` (internal), C16 `3301.968`, C18 `3453.28` (`BJD_TDB 2457151.311, 2458134.968, 2458286.280`).
   - Intervals: $\Delta t_{5\to 16} = 983.65678\text{ d}$ ($/13 = 75.66591\text{ d}$), $\Delta t_{16\to 18} = 151.312\text{ d}$ ($/2 = 75.6560\text{ d}$), $\Delta t_{5\to 18} = 1134.96878\text{ d}$ ($/15 = 75.66459\text{ d}$).
   - Unweighted OLS linear ephemeris for $(n = 0, 13, 15)$: $T_0 = 2318.312514\text{ BKJD}$, $P = 75.665060\text{ d}$ (residuals `[-0.0013, +0.0097, -0.0084] d`).
   - Common sub-harmonic aliases $P/k$: **`37.83253 d`** ($k=2$), `25.22169 d` ($k=3$), `18.91627 d` ($k=4$), `15.13301 d` ($k=5$), `12.61084 d` ($k=6$). Note $2P = 151.312\text{ d}$ links C16$\to$C18 only and misses C5 by `0.50` cycle.
2. **Dattilo+19 Rejected C16 TCE (Unrelated Period, Shared C16 Epoch Only):**
   - `T0 = 3281.110189 BKJD`, `P = 20.852384170 d`, `Label = 'J'` (Junk), `Camp = 16`.
   - $T_0 + 1P = 3301.962573\text{ BKJD}$ $\Rightarrow$ **`-0.005427 d` (-7.81 min)** from `3301.968` (shared C16 event).
   - Nearest projected epochs to C5 (`2321.901`) and C18 (`3447.929`) miss by **`-3.589 d`** and **`+5.351 d`**.
3. **Separate Candidate B (`BKJD 2308.50458 + 26.671524 d`):**
   - Forecast epochs: C5 `2308.50458, 2335.17610, 2361.84763, 2388.51915`; C16 `3268.67944, 3295.35097, 3322.02249`; C18 `3402.03706, 3428.70859, 3455.38011`.
   - Offsets from all other epochs: `+9.785 d` (+0.367 cy) vs C5 PH `2318.29`; `+9.807 d` (+0.368 cy) vs C5 `2318.31122`; `+6.617 d` (+0.248 cy) vs C16 `3301.968`; `-2.100 d` (-0.079 cy) vs C18 `3453.28`; `+12.431 d` / `+6.612 d` vs Dattilo+19 `T0`/`T1`. Period ratio $75.6651/26.6715 = 2.8369$ (non-harmonic).

---

## 2. Raw Community Notes & K2 GO Proposal Provenance

- **Planet Hunters Talk (`talk.planethunters.org`, static archive):**
  - **Verbatim hits (2 posts, both pre-C16/C18 in `DPH0001ici`, date range `2016-09-12` to `2016-12-23`):**
    1. `2016-10-10T10:41:42Z` (`Dolorous_Edd`, comment `57fb7066d55a0c7bbb000a2b`): under **Good looking dips** (EVEREST C5): `211904757   - single dip at 2318.29`.
    2. `2016-12-19T22:31:10Z` (`Shellface` = Alexander Venner, comment `58585fae95ad3619b80009b3`): `211904757 | long | single-transit planet candidate` (Cycle 5 GO target table).
  - **Exhaustive post-2016 check:** Scanned **133** discussions across all 5 boards (including `DPH0001l71` *"C16 K2 Finds"* [13 comments, `2018-03-02`..`2018-07-02`], `DPH0001l84` *"C18 K2 Finds"* [6 comments, `2018-08-20`..`2018-11-05`], `DPH0001ien` *"C17 - C18 overlap"*, `DPH00019on` *"C5 K2 Finds"* [222 comments]) plus user pages of `Dolorous_Edd`, `Shellface`, `zoo3hans`, and `ajamyajax` $\Rightarrow$ **0** follow-up mentions of `211904757`, `3301.96`, `3453.28`, `75.66`, `37.83`, or `26.67` ([02_github_deep_and_community.json](../data/02_github_deep_and_community.json), [04_targeted_gaps_and_fixes.json](../data/04_targeted_gaps_and_fixes.json)).
- **NASA K2 Approved GO Proposals (`keplergo.github.io/KeplerScienceWebsite`):**
  - **`GO16015`** (PI T. Boyajian, CoI A. Vanderburg, 39 targets): Explicitly stems from the Dec 2016 C5–C16 overlap visual sweep.
  - **`GO18027`** (PI A. Vanderburg; CoIs M. Omohundro, J. Becker, M. H. Kristiansen, A. Schmitt, H. Schwengeler, I. Terentev, A. Venner; 545 targets): Cycle 6 proposal carrying forward earlier K2 candidates/single-transits into C18 before C16/C18 data existed ([06_eumemic_faint_t2_exact_rows.json](../data/06_eumemic_faint_t2_exact_rows.json)).
- **Zooniverse Talk API:** Project-scoped searches across `Exoplanet Explorers` (3757), `Planet Hunters TESS` (7929), `Eclipsing Binary Patrol` (22939), `Planet Patrol` (12894), plus cached `SuperWASP` (6767) & `NGTS` (11435) for target IDs, `GO16015`, `GO18027`, `3301.96`, `3453.28`, `75.665` $\Rightarrow$ **0 hits**.
- **ExoFOP-TESS (live JSON metadata `2026-12-14`) & Vanderburg K2 HTML:** **0 TOIs, 0 CTOIs, 0 planet parameters, 0 observing notes**, 7 unchanged bulk-export K2 files (no content downloaded). `lweb.cfa.harvard.edu/~avanderb/k2c5/ep211904757.html` is purely the standard automated K2SFF C5 pipeline page; `k2.html` and `k2c18/` have **0** hits.

---

## 3. Public GitHub Repositories & Zenodo Citizen-Science Audit

| Source | Exact State Audited | Volume / Scope | Result for `EPIC 211904757` / `TIC 175264879` | Receipt |
|---|---|---|---|---|
| **`eumemic/exoplanets`** (GitHub) | `main` HEAD `e2eee928fd` (`2026-11-04`) | Full tree (`8,223` entries), all `77` `candidates/` dirs, `97` safe text/JSON/CSV/site/validation files, **all 14/14 `results_public/*.csv.gz`** signal tables (**282,317** rows; headers verified, zero LC/TTV files), 50 issues/PRs | **0 candidates, 0 vetted signals.** **1 explicit TESS Sector 72 null-detection receipt** in `all_signals_faint_t2.csv.gz`: `TIC 175264879`, `rank=1`, unvetted sub-threshold BLS noise peak at unrelated **`P = 1.8816 d`** (`t0 = 3263.94 BTJD`, `snr = 4.24`, `sde = 2.35`, `n_sectors = 1`), absent from all 7 `vetted_signals*.csv.gz` tables and `candidates/`. | [01_github_repos_audit.json](../data/01_github_repos_audit.json), [02_github_deep_and_community.json](../data/02_github_deep_and_community.json), [04_targeted_gaps_and_fixes.json](../data/04_targeted_gaps_and_fixes.json), [06_eumemic_faint_t2_exact_rows.json](../data/06_eumemic_faint_t2_exact_rows.json) |
| **`eumemic` Zenodo Deposits** | Live Zenodo API (`2026-12-14`) | All **11** `eumemic` Zenodo records (incl. `10.5281/zenodo.23934729` AJ catalog & `24329226`) | **0 hits** | [03_ephemeris_arxiv_zenodo_openalex.json](../data/03_ephemeris_arxiv_zenodo_openalex.json) |
| **`macrogrants/skydex`** (GitHub) | `main` HEAD `14e750e338` (`2026-12-14T02:21Z`) | Full tree (`16,158` entries), `1,306` slugs in `_timestamps.json`, `6` delta commits since `./bib211` (`4964fa4e..main`), all `5` K2/duotransit findings (incl. `k2-m-dwarf-transit-candidates-5` & `tic-155657159-duotransit`), 50 issues/PRs | **0 hits** | [01_github_repos_audit.json](../data/01_github_repos_audit.json), [02_github_deep_and_community.json](../data/02_github_deep_and_community.json), [05_finish_remaining_checks.json](../data/05_finish_remaining_checks.json) |
| **`colindm/exofinder`** (GitHub) | `main` HEAD `076f4e388a` (`2026-12-07`) | Full tree (`8,312` entries), `80` candidate JSONs + `14` `web/` index files + 50 issues/PRs | **0 hits** | [01_github_repos_audit.json](../data/01_github_repos_audit.json), [02_github_deep_and_community.json](../data/02_github_deep_and_community.json) |
| **GitHub Global Search** | REST API (`issues` & `repositories`) | `211904757`, `175264879`, `660995883467817472`, `GO16015`, `GO18027`, K2 single-transit/C5-C16-C18 | **0 hits** | [01_github_repos_audit.json](../data/01_github_repos_audit.json) |
| **Santoni (`10.5281/zenodo.25024946`)** | Cached `./bib211` + live Zenodo API | Joint search of **K2 C5, C16, C18** (`2026-12-09`) | **0 hits** (reports `EPIC 211754117.02`, `211897901.01`, `212021516.01` only; notably recovered `211897901`, adjacent to `211904757` on `Dolorous_Edd`'s 2016 list, while omitting `211904757`) | `./bib211/data/01_critical_leads.json`, [03_ephemeris_arxiv_zenodo_openalex.json](../data/03_ephemeris_arxiv_zenodo_openalex.json) |
| **PHANTOM & Zenodo Citizen Science** | Live Zenodo API (`2026-12-14`) + `./bib211` | **70/70** PHANTOM records (count unchanged), `occulta`, `FBLS`, `Lastovka`, `H`, `ExoMiner++` (204,731 TCEs), plus 13 new K2/single/mono/duotransit/VSG/PH Zenodo queries & 16 record file scans | **0 hits** | [03_ephemeris_arxiv_zenodo_openalex.json](../data/03_ephemeris_arxiv_zenodo_openalex.json), `./bib211/data/05_zenodo_supplements_audit.json`, `./bib211/data/06d_phantom_all70_and_santoni.json` |

---

## 4. Public Literature, Paper Tables, NEA & VizieR Verification

- **NASA Exoplanet Archive TAP (all HTTP 200):** `k2pandc` (exact ID + 360″ box + **58** rows matching period-alias windows around `75.665 / 37.8325 / 151.31 / 25.22 / 18.92 / 50.44 / 26.6715 / 13.34 / 53.34 d` + **74** rows matching C5/C16/C18/B epoch windows), `ps`, `pscomppars`, `toi` $\Rightarrow$ **0 target/neighbor hits** (`k2targets` positive control returned exact C5/C16/C18 GO rows) ([04_targeted_gaps_and_fixes.json](../data/04_targeted_gaps_and_fixes.json), [05_finish_remaining_checks.json](../data/05_finish_remaining_checks.json)).
- **VizieR (CfA mirror, 19 HTTP-200 queries):**
  - **Dattilo+19 (`J/AJ/157/169`)**: Re-verified exact single `'J'` row on `211904757` (`table3`); **0** in `table1`, **0** on neighbors, **0** other target rows in `Camp=16` near `Time=3301.8..3302.1` or `Per=75.0..76.3`, `37.5..38.2`, `26.5..26.9`.
  - **Explicit K2 null-detection & rotation positive controls:** **Zink+2020 (`J/AJ/159/154/table1`)** C5 `Np = 0`; **Zink+2021 (`J/AJ/162/259/table2`)** C5, C16, C18 all searched with blank `planet` flag (`table1` = 0); **Reinhold & Hekker (2020, `J/A+A/635/A43/table2`)** C16 stellar rotation `Prot = 31.69 +/- 8.54 d` (non-transit; also cached **Gaia DR4 `SOLARLIKE`** rotation `8.05183 +/- 0.00004 d`, `prob_ep = 2.16e-4`, `prob_ecl = 5.13e-5`, 0 transit/EB/NSS rows).
  - **Zero rows** in `Christiansen+2022` (`J/AJ/163/244`, Scaling K2 V), `Dholakia+2020` (`J/AJ/159/187`, nonconsecutive K2 long-period), `de Leon+2021` (`J/MNRAS/508/195`, K2 C18), `Incha+2023` (`J/MNRAS/523/3069`, VSG single transits), `LaCourse+2019` (`J/AJ/157/84`, K2 single transits), `Castro González+2020` (`J/A+A/642/A121`), `K2-OjOS` (`J/MNRAS/509/1075`), and `Yu+2018` (`J/AJ/156/78`, C16).
- **arXiv Full-Text Source Tarball Audit (59 unique papers combined: 37 in `./bib211` + 22 newly scanned + 3 VSG papers rechecked for `75.66/37.83/3301/3453`):**
  - Critically resolved a `./bib211` mis-mapping: **`arXiv:2109.03346`** is the actual arXiv ID of **Castro González et al. (2022, *The K2-OjOS Project: C5, C16, & C18*)** (9 LaTeX/table files scanned $\Rightarrow$ **0 hits**).
  - Also scanned **Dholakia+2020 (`1912.04287`)**, **Mortier+2018 (`1807.03152`, cites `GO16015`)**, **de Leon+2021 (`2104.06046`)**, **Livingston+2019 (`1901.09092`)**, **Hamann+2019 (`1811.09612`)**, **Sandford+2019 (`1904.04980`)**, **Kawahara & Masuda 2019 (`1905.07405`)**, **Giles+2018 (`1806.08757`)**, **van Sluijs+2019 (`1904.09313`)**, **Kovács 2020 (`2003.06319`)**, **Becker+2019 (`1809.11116`)**, **Berardo+2019 (`1903.00531`)**, **Santerne+2019 (`1909.04625`)**, **Mann/ZEIT X (`2003.12940`)**, **Valizadegan+2023 (`2208.05981`)**, **Tarrants & Mendes 2023 (`2302.07891`)**, **Hirano+2023 (`2302.00699`)**, **Incha+2023 C19 (`2305.18516`)**, **2601.19870 (2026)**, plus rechecked **LaCourse+2019 (`1810.02350`)**, **Kristiansen+2022 (`2204.07065`)**, and **Incha+2023 (`2305.13426`)** $\Rightarrow$ **0 target ID or epoch/period hits** ([03_ephemeris_arxiv_zenodo_openalex.json](../data/03_ephemeris_arxiv_zenodo_openalex.json), [07_scan_k2ojos_and_recent_arxiv.json](../data/07_scan_k2ojos_and_recent_arxiv.json)).
- **Bibliographic Indexes:** `OpenAlex` returned `0` for `"211904757"`, `"660995883467817472"`, and `"PM I08405+1847"` (and `3` works citing `"GO16015"`, none mentioning `211904757`); `arXiv API` returned `0` for `"211904757"`, `"660995883467817472"`, `"GO16015"`, `"GO18027"`; `SIMBAD`, `DataCite`, `Crossref`, `VSX`, `MAST TESS SPOC TCE` (16/16 runs, 130,372 TCEs) verified `0` in `./bib211`.

---

## 5. Honest Limitations & Reproducibility

- **Residual blind spots:** Private/unindexed forums, closed spreadsheets, and user-hosted Dropbox ZIP archives linked in `DPH0001ici` (skipped to maintain strict zero-photometry/image compliance); transient HTTP 429 on 3 secondary OpenAlex terms (`"175264879"`, `"GO18027"`, `"K2-OjOS"`, all independently covered via arXiv/VizieR/Zenodo/GitHub/web); and `gaiadr4.vari_summary` HTTP 503 noted in `./bib211` (other DR4 variability/transit/EB/NSS tables definitive).
- **Receipts & Integrity:** All scripts (`bib75/scripts/*.py`), raw JSON receipts (`bib75/data/*.json`), and SHA-256 manifest (`bib75/reports/SHA256SUMS.txt`, `bib75/reports/manifest_sha256.json`) are portable, strictly `< 60 MB`, and contain zero personal paths.
