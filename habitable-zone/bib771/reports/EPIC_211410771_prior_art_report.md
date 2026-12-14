# Prior-Art & Registry Audit: EPIC 211410771 (TIC 443965408 / LP 485-39)

- **Audit date (UTC):** 2026-12-14
- **Target:** `EPIC 211410771` = `TIC 443965408` = `Gaia DR2/DR3/DR4 602102879587825536` = `2MASS J08400985+1148136` = `LP 485-39` (SIMBAD main ID)
- **Evaluated K2 C5+C18 hypothesis:** $P = 35.21527764\text{ d}$, $T_0 = \text{BKJD } 2329.472774$ ($\text{BJD}_{\text{TDB}} = 2457162.472774$, $\text{BTJD} = 162.472774$), depth $\approx 380\text{ ppm}$.
- **Scope & blinding policy:** Literature and public registry metadata only; strictly **Campaign 16 (C16)-blind** (zero C16 data, coverage, availability, catalog rows, GO proposals, forum threads, or C16 ephemeris projections); zero `arxiv.org` queries; zero MAST downloads; zero light curves, fluxes, pixels, images, spectra, RVs, or observational timestamps. No claims of validation are made.

---

## 1. Executive Verdict

1. **No K2 prior art found (C16-blind):** Across SIMBAD, OpenAlex, Crossref, DataCite, 39 C16-blind VizieR K2/TESS/M-dwarf/EB/TCE catalogs (including AstroNet-K2 C5/C18 `table1` & `table3`, Kruse+2019, Zink+2020/2021, Hardegree-Ullman+2020/2025, Dressing+2017/2019, Hirano+2018, de Leon+2021, and K2-OjOS full text), Gaia DR3/DR4 static exoplanet/transit/EB/NSS tables, AAVSO VSX, Zenodo (including all 8 Giorgio Santoni deposits and PHANTOM), Planet Hunters Talk (C5/C18 and non-C16 K2 threads + volunteer pages), Zooniverse Exoplanet Explorers, `eumemic/exoplanets`, and GitHub global search, **zero prior planet candidate, TCE, or single-transit claims match the C5+C18 $35.21527764\text{ d}$ ($\sim 380\text{ ppm}$) hypothesis** on `EPIC 211410771` or any neighbor within $120''$–$180''$.
2. **Two linked TESS prior records discovered — both rejected FP and incompatible with the K2 hypothesis:**
   - **ExoMiner++ rejected TESS SPOC TCE (`443965408-1-S1-46`, Valizadegan et al. 2025, `J/AJ/170/287` & Zenodo `10.5281/zenodo.15466293`):** 2-transit multi-sector TCE ($P = 47.36786652\text{ d}$, $T_0 = \text{BTJD } 1499.003$ in Sector 7, duration $1.488\text{ hr}$, depth $6269.5\text{ ppm}$, $R_p = 2.337\,R_\oplus$, $\text{MES} = 9.658$), classified **False Positive** (`EScore = 0.00704 ± 0.00318`, `ELab = FP`; unlabeled-TCE `ExoMiner Score = 0.012`).
   - **Planet Hunters TESS forum single event (`discussion_id = 2293422`, `Subject 71602205`, TESS Sector 45):** Posted 2022-01-05 by `plphy` (`"#possibletransit at 15.6 d. TIC 443965408"`, seconded 2022-01-07 by `spalfrenb`). From Subject 71602205 metadata (`Initial_TJD = 2525.5027`), day $15.6$ corresponds to $\text{BTJD } 2541.10$, matching $T_0 + 22\,P = 2541.0961\text{ BTJD}$ (Sector 45 day $15.593$, offset $9.6\text{ min}$) of `443965408-1-S1-46`.
   - **Incompatibility with C5+C18 hypothesis:** Distinct period ($47.368\text{ d} / 35.215\text{ d} = 1.3451$; S7-to-S45 baseline $1042.093\text{ d} = 29.592\,P_{\text{K2}}$), off-phase relative to $\text{BTJD } 162.4728$ (phases $0.953$ and $0.545$), and $\sim 16.5\times$ deeper ($6270\text{ ppm}$ vs $\sim 380\text{ ppm}$).
3. **Stellar rotation context (non-transit):** `Reinhold & Hekker (2020)` (`J/A+A/635/A43`, C5) report $P_{\text{rot}} = 29.53 \pm 6.56\text{ d}$ ($R_{\text{var}} = 0.23\%$), and `Gaia DR4` (`vari_classifier_result` / `vari_rotation_modulation` / `spurious_signal`) classifies the star `SOLARLIKE` (`prob = 0.9974`, `prob_ep = 0.0014`, `prob_ecl = 1.66e-5`) with `best_rotation_period = 37.44 d` ($\text{amp} = 0.0074\text{ mag}$). Both lie near $35.22\text{ d}$ and are relevant stellar-activity context, not transit claims.
4. **C16 prior-disclosure status:** Zero audited literature/registry records reported a C16 claim on `EPIC 211410771`; C16-only catalogs, coverage tables, GO16 proposals, and C16 Planet Hunters threads were strictly excluded to maintain blindness.

---

## 2. Target Identity, Aliases, and Ephemeris/Period Aliases

### Resolved Identifiers (Nearby High-PM M3 Dwarf: $d = 37.56\text{ pc}$, $\mu = (-162.03, -72.47)\text{ mas yr}^{-1}$, $G = 13.655$, $K_p = 13.813$, $T = 12.418$, $T_{\text{eff}} \approx 3385\text{ K}$, $R_\star \approx 0.287\,R_\odot$)

| Catalog / Registry | Identifier |
|---|---|
| SIMBAD main ID | `LP 485-39` (`oid = 4002366`, `otype = PM*`, `nbref = 9`) |
| K2 / TESS / Gaia | `EPIC 211410771`, `TIC 443965408`, `Gaia DR2/DR3/DR4 602102879587825536` |
| Proper-motion / legacy | `NLTT 20009`, `LSPM J0840+1148`, `PM I08401+1148` (Muirhead+2018), `USNO-B1.0 1018-00173404` |
| Photometric / survey | `2MASS J08400985+1148136`, `AP J08400985+1148136`, `WISE J084009.73+114812.8`, `UCAC4 510-047878`, `APASS 41723581`, `SDSS DR9 1237670595477045332`, `LAMOST J084009.85+114813.5`, `Sp0840+1148` (SPECULOOS, `J/A+A/645/A100`), `ATO J130.0403+11.8034` (ATLAS, `Class = dubious`) |

### C5 & C18 Ephemeris & Period Aliases (Strictly No C16 Projections)

- **C5 predicted epochs (cycles $n = 0, 1$):** $\text{BKJD } 2329.472774$, $2364.688052$ ($\text{BTJD } 162.472774$, $197.688052$).
- **C18 predicted epochs (cycles $n = 31, 32$):** $\text{BKJD } 3421.146381$, $3456.361658$ ($\text{BTJD } 1254.146381$, $1289.361658$).
- **Harmonic period aliases ($P/k$ and $kP$):**
  - $P/2 = 17.607639\text{ d}$, $P/3 = 11.738426\text{ d}$, $P/4 = 8.803819\text{ d}$, $P/5 = 7.043056\text{ d}$, $P/6 = 5.869213\text{ d}$, $P/7 = 5.030754\text{ d}$, $P/8 = 4.401910\text{ d}$, $P/9 = 3.912809\text{ d}$, $P/10 = 3.521528\text{ d}$.
  - $2P = 70.430555\text{ d}$, $3P = 105.645833\text{ d}$, $4P = 140.861111\text{ d}$.
- **C5-to-C18 baseline ($\Delta t_{31} = 1091.673607\text{ d}$) adjacent integer-cycle aliases:** $\Delta t_{31}/30 = 36.389120\text{ d}$, $\Delta t_{31}/32 = 34.114800\text{ d}$, $\Delta t_{31}/29 = 37.643917\text{ d}$, $\Delta t_{31}/33 = 33.081018\text{ d}$.
- **Rejected TESS TCE baseline aliases ($\Delta t_{\text{S7–S45}} = 1042.093\text{ d}$):** $P_{\text{TCE}} = \Delta t / 22 = 47.367867\text{ d}$; divisors near $35.22\text{ d}$ are $\Delta t / 29 = 35.934\text{ d}$ and $\Delta t / 30 = 34.736\text{ d}$ (neither matches $35.2153\text{ d}$).

---

## 3. Source-by-Source Audit Summary

| Domain / Source | Result for Target & Neighbors | Evidence Receipt |
|---|---|---|
| **SIMBAD TAP** (`oid 4002366` + 4 neighbors within $180''$) | **0 planet/EB/C16 refs.** All 9 target refs (`1995yCat.1098....0L`, `2005AJ....129.1483L`, `2016ApJS..224....2H`, `2020ApJ...892...31B`, `2021A&A...649A...6G`, `2021RAA....21..292W`, `2022AJ....163..152S`, `2022ApJS..259...35A`, `2023AJ....165..267H`) and 14 neighbor refs are stellar/astrometric/spectroscopic. | [01_ident_simbad_gaia_vsx_local.json](../data/01_ident_simbad_gaia_vsx_local.json), [05b_simbad_9refs_neighbors_ephem.json](../data/05b_simbad_9refs_neighbors_ephem.json) |
| **OpenAlex / Crossref / DataCite / Web** (11 aliases, no `arxiv.org`) | **0 target planet/transit papers.** OpenAlex = 0 across all 11 aliases; DataCite = 0; Crossref = 0 exact matches; web search = 0 hits for `"EPIC 211410771"`. | [03_ads_simbad_bib_openalex_go_c16blind.json](../data/03_ads_simbad_bib_openalex_go_c16blind.json) |
| **K2 Surveys & AstroNet / Rejected TCEs (VizieR, C16-blind)** | **0 K2 planet candidates or TCEs.** Zero hits in Dattilo+2019 AstroNet-K2 (`table1`/`table3`, C5 & C18), Kruse+2019, Zink+2021 (C5 & C18 PCs), Pope+2016, Barros+2016, Petigura+2018, Mayo+2018, Livingston+2018, Dressing+2017/2019, Hirano+2018, de Leon+2021 (C18), Castro-Gonzalez+2020/2022 (plus full-text K2-OjOS check via `digibuo.uniovi.es`, 37 positive-control EPICs), Christiansen+2022, Hardegree-Ullman+2025, Dholakia+2020, LaCourse+2019, Incha+2023, Adams+2016/2021. Explicit `Np = 0` in Zink+2020 (C5) and Hardegree-Ullman+2020 (C5, C18). Server-side C16-filtered NEA `k2pandc` $180''$ cone = 0 rows. | [02_vizier_k2_surveys_c16blind.json](../data/02_vizier_k2_surveys_c16blind.json), [05_simbad_bib_go_details_neighbors_k2ojos.json](../data/05_simbad_bib_go_details_neighbors_k2ojos.json) |
| **TESS TCE / Vetting Catalogs** (`J/AJ/170/287`, Zenodo `15466293`, `J/AJ/158/25`, `J/ApJS/259/33`, `J/ApJS/254/39`, `J/AJ/161/273`, `J/MNRAS/498/1726`) | **1 rejected TESS SPOC TCE** (`443965408-1-S1-46`, $P=47.3679\text{ d}$, $T_0=\text{BTJD } 1499.003$, $6270\text{ ppm}$, `EScore = 0.00704`, `ELab = FP`), unrelated to the K2 hypothesis. Zero hits in Yu+2019, Kunimoto+2022, Guerrero+2021, Olmschenk+2021, Montalto+2020; zero neighbor TCEs within $120''$. | [02_vizier_k2_surveys_c16blind.json](../data/02_vizier_k2_surveys_c16blind.json), [05_simbad_bib_go_details_neighbors_k2ojos.json](../data/05_simbad_bib_go_details_neighbors_k2ojos.json) |
| **Gaia DR3/DR4 Static & Variables/VSX** ($120''$–$300''$ cones) | **0 exoplanet/transit/EB/NSS rows** for target or 25 Gaia neighbors within $120''$. DR4 `vari_rotation_modulation`: $P_{\text{rot}} = 37.44\text{ d}$ (`SOLARLIKE`, `prob = 0.9974`). `Hardegree-Ullman+2023`: `Any-bin = F`; `Kervella+2022`: `N = 0` CPM companions. AAVSO VSX: 0 target hits (nearest is `Gaia DR3 602103085746253312` at $88.4''$, type `ROT`). | [01_ident_simbad_gaia_vsx_local.json](../data/01_ident_simbad_gaia_vsx_local.json) |
| **K2 GO Proposals (C5 & C18 ONLY; C16 excluded)** | **C5 (5 proposals):** `GO5006` (Schlieder, *K2 M Dwarf Project*), `GO5011` (Beichman, *Planets Transiting Bright M Dwarfs*), `GO5020` (Stello, *Galactic Archaeology C4–5*), `GO5060` (Coughlin, *Discovery and Vetting of K2 Exoplanets*), `GO5097` (Johnson, *Cooler KOIs / Mid-M Dwarfs*). **C18 (3 proposals):** `GO18063` (Dressing, *K2 M Dwarf Project*), `GO18067` (Barclay, *Getting a Head Start on TESS*), `GO18068` (Stello, *Galactic Archaeology C17–19*). | [03_ads_simbad_bib_openalex_go_c16blind.json](../data/03_ads_simbad_bib_openalex_go_c16blind.json), [05_simbad_bib_go_details_neighbors_k2ojos.json](../data/05_simbad_bib_go_details_neighbors_k2ojos.json) |
| **Zenodo (incl. Santoni & PHANTOM)** | **0 target hits** across all aliases (`size=25`), all 8 Giorgio Santoni deposits (including full-file scan of `25024946`, which covers unrelated EPICs `211754117`, `211897901`, `212021516`), and 70 PHANTOM deposits. | [04_zenodo_santoni_ph_zooniverse_github.json](../data/04_zenodo_santoni_ph_zooniverse_github.json), [05_simbad_bib_go_details_neighbors_k2ojos.json](../data/05_simbad_bib_go_details_neighbors_k2ojos.json) |
| **Planet Hunters Talk (C5/C18, C16-blind) & Zooniverse Talk (6 projects)** | **0 K2 hits** across `DPH00019on` (C5 Finds), `DPH0001l84` (C18 Finds), `DPH0001ien` (C17–C18 overlap), 17 other non-C16 K2 threads, 6 volunteer user pages (`DPH0001l71`/`DPH0001ici` strictly skipped), and Zooniverse Exoplanet Explorers / EB Patrol / Planet Patrol / SuperWASP / NGTS. **1 Planet Hunters TESS hit:** `discussion_id = 2293422` (`Subject 71602205`, S45 day $15.6 = \text{BTJD } 2541.10$), proven to be transit #2 ($N=22$) of rejected TESS TCE `443965408-1-S1-46`. | [04_zenodo_santoni_ph_zooniverse_github.json](../data/04_zenodo_santoni_ph_zooniverse_github.json), [05_simbad_bib_go_details_neighbors_k2ojos.json](../data/05_simbad_bib_go_details_neighbors_k2ojos.json), [05b_simbad_9refs_neighbors_ephem.json](../data/05b_simbad_9refs_neighbors_ephem.json) |
| **GitHub Citizen / Dev Ledgers & Allowed Local Caches** | **0 hits** in `eumemic/exoplanets` (HEAD `e2eee928`, 8,223 entries, 77 candidate dirs, 97 files scanned), GitHub global issues/repos search across all aliases, and allowed local static caches (`bib211`, `bib75`, `bib187`, `refs/records/443965408`, `refs/gaia_fields/211410771`). (Parent already checked NEA, ExoFOP + raw, Skydex/Exofinder/H.) | [01_ident_simbad_gaia_vsx_local.json](../data/01_ident_simbad_gaia_vsx_local.json), [04_zenodo_santoni_ph_zooniverse_github.json](../data/04_zenodo_santoni_ph_zooniverse_github.json) |

---

## 4. Neighbors Within $120''$–$180''$

- **Gaia DR3/DR4 ($120''$ cone):** 25 sources (target plus 24 neighbors); zero Gaia exoplanet, planetary transit, EB, or NSS rows. Only one neighbor (`Gaia DR3 602103085746253312` = `UCAC4 510-047882`, $88.4''$, `Em*`) is a cataloged variable (rotational, `SOLAR_LIKE` / VSX `ROT`).
- **Huber+2016 EPIC ($120''$ cone):** Only one neighboring EPIC target, `EPIC 211408662` (`TYC 805-1046-1`, $111.5''$, $T_{\text{eff}} = 6139\text{ K}$), listed with `Np = 0` in Zink+2020 and zero planet/TCE/EB claims.
- **SIMBAD ($180''$ cone):** 4 neighbors (`UCAC4 510-047881`, `UCAC4 510-047882`, `TYC 805-1046-1`, `UCAC4 509-046605`), zero planet or EB records.

---

## 5. Reproducibility & Receipts

All scripts, JSON evidence receipts, `audit_summary.json`, `SHA256SUMS.txt`, and `manifest_sha256.json` are stored under `./bib771/` with zero Python bytecode and verified C16-blind hygiene.
