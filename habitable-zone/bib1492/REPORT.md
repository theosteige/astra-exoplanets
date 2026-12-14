# Kepler-Only Static Priority & Context Audit: Kepler-1492 (KOI-3412 / KIC 5780930)

- **Target Identifiers**: `Kepler-1492` = `KOI-3412` = `KIC 5780930` = `TIC 121660826` = `Gaia DR3 2102111102390564864` = `2MASS J19142330+4102111` (SIMBAD host `oid = 8989910`, `RA = 288.597124°`, `Dec = +41.036447°`; known planet `Kepler-1492b` / `KOI-3412.01`, `oid = 10118715`).
- **Previously Known Planet**: **Kepler-1492 b** (`KOI-3412.01`, `P = 16.75255 d`, validated by Morton et al. 2016 with `FPP = 4e-5 ± 7e-6`, post-Gaia radius `R_p = 1.16–1.36 R_⊕`).
- **Exploratory Unvalidated Clock (No Claim)**: `P = 120.15194166436 d`, `E = 838.42617981 BKJD`, duration `5.39 h` (several failed selection gates; **strictly unvalidated — no discovery or confirmation claim is made**).
- **Scope & Strict Compliance**: Static Kepler-only archival metadata and public catalogs only (`simbad.cfa.harvard.edu`, `vizier.cfa.harvard.edu`, `api.crossref.org`, `talk.zooniverse.org` / `www.zooniverse.org` Kepler-scoped, legacy `planethunters.org` reachability check). Zero access to ESA, MAST, NEA, ExoFOP, OpenAlex, arxiv.org, or SciX/ADS; zero access to unpublished data, time series, transit lists (including planet b), TTV numerical data, RV measurements, images/pixels, TESS or observing/calendar summaries, or follow-up file contents.
- **Portable Receipts & Scripts**: [`./receipts.json`](./receipts.json) (224 paced single-worker HTTP receipts across 7 allowed hosts), [`./verdict.json`](./verdict.json), scripts in [`./scripts/`](./scripts/), raw JSON logs in [`./raw/`](./raw/).

---

## 1. Executive Priority & Context Verdict

| Audit Dimension | Finding | Static Archival Evidence & Receipts |
|---|---|---|
| **Prior Report of Second Planet / ~120.15 d Clock / Single Transit** | **None found** | Single-TCE, single-KOI, single-planet system in DR25 TPS (`J/AJ/152/158`: `Nq = 17, Ntce = 1`), DR24 (`J/ApJS/224/12`: 1 TCE), Q1–Q12 (`J/ApJS/217/16/table1`: `Np = 1`), `Berger+ 2020 II` (`KOIs = 0` extra), `Garcia+ 2023` (confirmed single-exoplanet sample), `Caceres+ 2019` ARPS (`PerTCF = 16.7528 d` only). **0 hits** in `Uehara+ 2016`, `Kawahara & Masuda 2019`, `Herman+ 2019`, `Foreman-Mackey+ 2016`, `Kunimoto+ 2020`, `Valizadegan+ 2022`, `Shallue & Vanderburg 2018`, `Ofir & Dreizler 2013`, `Huang+ 2013`. SIMBAD (26 host + 10 planet-b refs) and Crossref title search list zero second-planet or single-transit reports. |
| **Citizen Science (Planet Hunters / Zooniverse)** | **None found** *(legacy Talk gap)* | **0 hits** across published Planet Hunters catalogs (`Schwamb+ 2012`, `Lintott+ 2013`, `Wang+ 2013`, `Schmitt+ 2014`, `Wang+ 2015` PH VIII) by KIC and 60" cone. **0 hits** in Zooniverse Talk `/searches` scoped to 2010 Kepler `Planet Hunters` (`project-26`) for `5780930`, `3412`, `Kepler-1492`. *Gap*: legacy Ouroboros `talk.planethunters.org` returns HTTP 404 (retired). |
| **Positional Aliases & Field Isolation** | **Very isolated; no ephemeris-match alias** | Gaia DR3 60" cone (`I/355/gaiadr3`): **0 other sources within `18.99"`** (~4.8 Kepler pixels). Nearest neighbor is `18.99"` (`G = 19.01`, `ΔG = +4.53`); nearest star with `ΔG < 2` is `30.80"` away (`KIC 5780958`, `G = 15.40`, `ΔG = +0.91`). **0 neighboring KOIs, SIMBAD objects, EBs, or variables within 60"**. `Coughlin+ 2014` (`J/AJ/147/119`): `KOI-3412.01` appears only in `table1` (input KOI list), **0 hits** in `table2` (matched false positives). `Thompson+ 2018` DR25 ephemeris-match FPs (`J/ApJS/235/38/table8`): **0 hits**. |
| **EB / Variable / Activity Status** | **Not an EB; confirmed active rotating K dwarf (`Ro*`)** | **0 hits** in KEBC (`Kirk+ 2016`, `Slawson+ 2011`), Gaia DR3 variability (`I/358`, `VarFlag = NOT_AVAILABLE`), VSX, ASAS-SN, ZTF, ATLAS (60" cone), and Kepler flare catalogs (`Davenport 2016`, `Yang & Liu 2019`). SIMBAD `otype = Ro*`: strong spot-induced rotation at **`P_rot = 14.09 ± 1.00 d`** with **`S_ph = 2441.0 ± 89.7 ppm`** (`Santos+ 2021`), `14.15 ± 0.03 d` (`Mazeh+ 2015`), differential `P1 = 14.36 d / P2 = 17.12 d` (`Reinhold+ 2013`), gyro/activity age `0.57 ± 0.09 Gyr` (`Mathur+ 2023`). |
| **High-Res Imaging, AO, & Multiplicity** | **1 Robo-AO obs (`Nc = 0`), clean CKS HIRES (`SB2 = 1`) & Gaia (`RUWE = 0.976`)** | Single published AO obs: **Palomar 1.5 m Robo-AO** (`2014-07-17`, `LP600`, `PSF = 0.15"`, `Q = medium`, latest detectable companion `SpType = M5`) with **`Nc = 0`** (`Furlan+ 2017` `table2,table3`; `Ziegler+ 2017` `table9`, 0 hits in companion `table4–7`). **Keck/HIRES** SpecMatch-Emp (`Petigura+ 2022` CKS X): **`SB2 = 1`** (single-lined, no secondary detected), `CXM = 1`. Gaia DR3: **`RUWE = 0.976`**, `epsi = 0`, `IPDfmp = 0`, `NSS = 0`, 0 co-moving companions within 180" (~60,000 AU). *Gap*: no published Keck/NIRC2, Palomar/PHARO, or sub-0.1" speckle imaging. |
| **Host Radius Discrepancy (`1.802` vs `0.653 R_☉`)** | **Resolved: unambiguously a `~0.65–0.66 R_☉` K dwarf; DR25 `1.802 R_☉` is obsolete** | DR25 `1.802 (+1.029/-1.131) R_☉` (`Mathur+ 2017`) was carried verbatim from `Huber+ 2014` DSEP fits to pre-Gaia photometric KIC gravity (`log g = 4.097 ± 0.400`, `[Fe/H] = +0.484 ± 0.300`), which predicted an erroneous `Dist = 935.6 pc`. Gaia DR3 200σ parallax (`Plx = 3.0050 ± 0.0151 mas`, `d = 332.8 ± 1.7 pc`, `M_G = +6.87`), `Berger+ 2020` (`R* = 0.653 ± 0.012 R_☉`), and Keck/HIRES CKS X (`Petigura+ 2022`, `R* = 0.66 ± 0.02 R_☉`) decisively establish a mid-K main-sequence dwarf. |

---

## 2. Host Status Resolution: DR25 Legacy `1.802 R_☉` vs. Gaia/Berger `0.653 R_☉`

The `2.76×` radius discrepancy is completely explained by pre-Gaia photometric `log g` degeneracy in the Kepler Input Catalog (`V/133/kic`), resolved once Gaia parallaxes and Keck/HIRES spectroscopy became available:

| Catalog / Source | Method / Input | `Teff` (K) | `log g` (cgs) | `[Fe/H]` (dex) | `R*` (`R_☉`) | `M*` (`M_☉`) | `Dist` (pc) | Notes / Receipt |
|---|---|---:|---:|---:|---:|---:|---:|---|
| Brown+ 2011 (`V/133/kic`) | Broadband `griz+D51` phot. | `4598` | `4.097` | — | — | — | — | Source of low photometric `log g` (`raw/step2_vizier_core.json`) |
| Huber+ 2014 (`J/ApJS/211/2/catalog`) | KIC `log g=4.097±0.4`, `[Fe/H]=+0.484±0.3`, `PHO` `Teff=4790` + DSEP | `4807` | `3.906` | `+0.480` | **`1.802`** | `0.955` | — | `n_log(g)=KIC`, `n_M=DSEP` (`raw/step5_vizier_details.json`) |
| Rowe+ 2015 (`J/ApJS/217/16/table1`) | Inherited Huber+ 2014 | `4807±110` | `3.906±0.544` | `+0.48±0.17` | **`1.802 (+1.405/-1.032)`** | — | — | Lower error bar spans down to dwarf (`raw/step3_vizier_planets_ao_eb.json`) |
| Mathur+ 2017 DR25 (`J/ApJS/229/30/catalog`) | Verbatim Huber+ 2014 DSEP (`H14=1`, no spec.) | `4807±129` | `3.906 (+0.70/-0.30)` | `+0.480 (+0.05/-0.25)` | **`1.802 (+1.029/-1.131)`** | `0.955 (+0.196/-0.160)` | `935.6±535.8` | Erroneous `935.6 pc` & `Av=0.39`; obsolete (`raw/step6_meta_verify.json`) |
| Morton+ 2016 (`J/ApJ/822/86/table5`) | Multi-band `isochrones` | `4712` | `4.62` | `+0.06` | `0.72` | `0.77` | `371` | Pre-Gaia dwarf solution (`raw/step3_vizier_planets_ao_eb.json`) |
| Berger+ 2018 (`J/ApJ/866/99/table1`) | Gaia DR2 parallax + M17 `Teff` | `4790±168` | — | — | `0.623 (+0.046/-0.042)` | — | `331.5±2.3` | `Evol=0` (MS dwarf), `Bin=0` (`raw/step3_vizier_planets_ao_eb.json`) |
| **Berger+ 2020 GKSPC** (`J/AJ/159/280`) | Gaia DR2 (`plx=3.0173±0.0209`) + `g,Ks` isochrones | **`4467.5 (+76.1/-74.0)`** | **`4.635 (+0.017/-0.020)`** | **`-0.091 (+0.107/-0.104)`** | **`0.653 ± 0.012`** | **`0.671 ± 0.024`** | **`332.1 ± 5.9`** | `log(ρ/ρ_☉)=+0.380` (`ρ=2.40 ρ_☉`), `GOF=1.000`, `RUWE=0.959`, `Ncomp=0` (`raw/step6_meta_verify.json`) |
| **Petigura+ 2022 CKS X** (`J/AJ/163/179`) | **Keck/HIRES** SpecMatch-Emp (`prov=emp`) + Gaia | **`4510 ± 110`** | — | **`-0.05 ± 0.09`** | **`0.66 ± 0.02`** | **`0.67 ± 0.03`** | `328.9` (`Gplx=3.04`) | `rstar=0.64±0.02`, `ρ=2.35±0.20 ρ_☉`, **`SB2=1`**, **`CXM=1`** (`raw/step6_meta_verify.json`) |
| Gaia DR3 (`I/355/gaiadr3`, CfA VizieR) | Astrometry + `G,BP,RP` | — | — | — | — | — | **`332.8 ± 1.7`** | `Plx=3.0050±0.0151 mas` (`200σ`), `G=14.483`, `BP-RP=1.369`, `M_G=+6.87`, `RUWE=0.976` (`raw/step2_vizier_core.json`) |
| SWEET-Cat 2024 (`J/A+A/691/A53`) | Homogeneous compilation + Gaia DR3 | `4712` | `4.620` | `+0.06` | `0.559` | `0.712` | `332.8` | `logg_g=4.745` (`raw/step2_vizier_core.json`) |
| Lu+ 2025 (`J/ApJS/276/29`) | UV/HZ compilation | `4655.2` | `4.64` | `-0.27` | — | — | `329.6` | `SpT=K`, `OT=d` (K dwarf), `E(B-V)=0.00` (`raw/step2_vizier_core.json`) |

- **2MASS & AllWISE Photometry**: `J = 12.804 ± 0.020`, `H = 12.260 ± 0.022`, `Ks = 12.158 ± 0.021` (`Qflg = AAA`, `Cflg = 000`, `Bflg = 111`, `J - Ks = 0.646`, classic mid-K dwarf); `W1 = 12.084`, `W2 = 12.137`, `W3 = 12.210` (`ex = 0`, `var = 00nn`).
- **Effect on Known Planet b & Geometric Duration Context**: Under the obsolete DR25 giant radius, `Kepler-1492 b` was inflated to `3.09–3.7 R_⊕` (`Coughlin+ 2016`; `Furlan+ 2017`); Gaia/Berger/CKS revised it to a **`1.16–1.36 R_⊕`** super-Earth (`Berger+ 2018`: `1.26 R_⊕`; `Berger+ 2020`: `1.32 R_⊕`; `Petigura+ 2022`: `1.16 R_⊕`; `2025AJ....169..234J`: `1.361 ± 0.050 R_⊕`). Purely geometrically (with **no confirmation claim**), an unvalidated `P = 120.1519 d` clock has circular central transit duration `T_14(b=0) = 6.68 h` (`Berger+ 2020`, `a = 0.417 AU`) or `6.76 h` (`Petigura+ 2022`), making `5.39 h` correspond to `T_obs / T_0 = 0.80–0.81` (`b_circ ≈ 0.59–0.60`), whereas under the obsolete DR25 `1.802 R_☉` radius `T_14(b=0) = 16.39 h` (`b_circ ≈ 0.94`, highly grazing).

---

## 3. High-Resolution Imaging, AO, Multiplicity, & Positional Aliases

1. **Published High-Resolution Imaging**:
   - **Furlan et al. (2017, `2017AJ....153...71F`, `J/AJ/153/71/table2,table3`)**: `KOI = 3412`, `KIC = 5780930`: **`Nc = 0`** (0 companions detected), **`Nobs = 1`** (single observation: Palomar 1.5 m **`Robo-AO`**, `Flt = LP600`, **`PSF = 0.15"`**, `Date = 2014-07-17`). Zero observations in `A12`, `H11`, `B16`, `LB12`, `LB14`, `K16`.
   - **Ziegler et al. (2017, `2017AJ....153...66Z`, `J/AJ/153/66/table9`)**: Present only in the full 1629-KOI observation list (`table9`: `KOI = K03412`, `Date = 2014-07-17`, `LP600`, `Q = medium`, latest detectable companion `SpType = M5`); **0 hits** in detected-companion tables `table4–table7`.
   - **0 hits** across `Ziegler+ 2018a/b` (`J/AJ/155/161`, `J/AJ/156/83`), `Baranec+ 2016` (`J/AJ/152/18`), `Law+ 2014` (`J/ApJ/791/35`), `Kraus+ 2016` (`J/AJ/152/8`), `Hirsch+ 2017` (`J/AJ/153/117`), `Matson+ 2019` (`J/AJ/157/211`), `Colton+ 2021` (`J/AJ/161/21`), `Lillo-Box+ 2012/2014` (`J/A+A/546/A10`, `J/A+A/566/A103`), `B/wds/wds`, `VI/120` (INT4), `J/ApJS/235/6` (Tokovinin MSC), and `J/MNRAS/506/2269` (El-Badry+ 2021).
2. **Spectroscopic & Astrometric Singleness**:
   - **Petigura et al. (2022, `J/AJ/163/179/table1`)**: Keck/HIRES SpecMatch-Emp (`prov = emp`) flags **`SB2 = 1`** (clean single-lined; confirmed via sample distribution where `SB2 = 1` denotes non-SB2 stars and `SB2 = 3` denotes binary detections) and **`CXM = 1`**.
   - **Gaia DR3 (`I/355/gaiadr3`, CfA VizieR)**: `RUWE = 0.976`, `epsi = 0.000`, `sepsi = 0.000`, `IPDfmp = 0`, `IPDfow = 0`, `Dup = 0`, `NSS = 0` (`I/357` 0 hits), `gofAL = -0.631`. Zero co-moving companions (`|ΔPlx| < 1 mas`, `ΔPM < 10 mas/yr`) within `180"` (~60,000 AU).
3. **Field Isolation & Positional Aliases (`60"` Cone)**:
   - **0 other Gaia DR3 stars within `18.99"`** (~4.8 Kepler pixels). Closest 5 Gaia DR3 stars with `ΔG < 4.0`: `24.06"` (`KIC 5780947`, `G = 17.33`, `ΔG = +2.85`), `30.80"` (`KIC 5780958`, `G = 15.40`, `ΔG = +0.91`), `37.06"` (`KIC 5780891`, `G = 17.27`, `ΔG = +2.79`, `RUWE = 6.76` background/foreground M star), `52.38"` (`G = 18.32`), `55.79"` (`G = 17.18`).
   - **0 neighboring KOIs, SIMBAD stars, or EBs/variables within `60"`**; **0 ephemeris-match false positives** in `Coughlin+ 2014` (`J/AJ/147/119/table2`) and `Thompson+ 2018` (`J/ApJS/235/38/table8`).

---

## 4. Variability, Stellar Activity, & Bibliography Summary

- **Photometric Rotation & Activity Context**: `Kepler-1492` is an active rotating K dwarf (`SIMBAD otype = Ro*`): `P_rot = 14.09 ± 1.00 d`, **`S_ph = 2441.0 ± 89.7 ppm`**, `flag3 = 0` (`Santos+ 2021`, `J/ApJS/255/17/table1`); `P_rot = 14.15 ± 0.03 d`, clean flags (`Mazeh+ 2015`, `J/ApJ/801/3`); differential `P1 = 14.356 d`, `P2 = 17.116 d` (`Reinhold+ 2013`, `J/A+A/560/A4`); `Age = 0.57 ± 0.09 Gyr` (`Mathur+ 2023`, `J/ApJ/952/131`). No flare detections (`Davenport 2016`; `Yang & Liu 2019`). While `P_cand / P_rot ≈ 8.49–8.53` and `P_cand / P_b = 7.172` are not low-order integer harmonics, the ~2440 ppm starspot amplitude (~6.8× planet b's 360 ppm depth) is a major astrophysical noise caveat for any unvalidated weak transit-like signal.
- **SIMBAD Full Reference Inventory (36 links: 26 host, 10 planet b; [`./raw/step1b_simbad_refs.json`](./raw/step1b_simbad_refs.json))**:
  - *KOI/Validation/Demographics*: `2014AJ....147..119C`, `2014ApJ...794L...5K`, `2015ApJS..217...16R`, `2015ApJ...809....8B`, `2015ApJ...814..130M`, `2016ApJ...822...86M` (validation), `2016AJ....152..158T`, `2017A&A...603A..30S`, `2017MNRAS.465.2634A`, `2018ApJ...866...99B`, `2020AJ....159..239G`, `2020AJ....160..108B`, `2020ApJ...890...23L`, `2021MNRAS.504.5327A`, `2022AJ....163..179P`, `2023AJ....165..168O`, `2023A&A...679L..12G`, `2023NatAs...7..900C`, `2024A&A...689A.250C`, `2024A&A...691A..53S`, `2025AJ....169..234J`, `2025ApJS..276...29L`.
  - *High-Resolution Imaging*: `2017AJ....153...66Z`, `2017AJ....153...71F`.
  - *Rotation/Activity*: `2013A&A...560A...4R`, `2015ApJ...801....3M`, `2021ApJS..255...17S`, `2023ApJ...952..131M`.
  - *TTV-Related Citations (Bibliographic Note Only — Data Not Accessed)*: `2015ApJ...807..170H`, `2016ApJS..225....9H`, `2019AJ....157..171K`, `2019RAA....19...41G` (linked to `KOI-3412.01` / `Kepler-1492 b`; per strict policy, none of their TTV numerical tables or transit-time lists were queried).

---

## 5. Explicit Gaps & Non-Claims

1. **Out-of-Scope Indexes (Separate Parent Lanes)**: Full-text bibliographic indexes (`SciX`/`ADS`, `OpenAlex`, `arxiv.org`) and archive/follow-up portals (`ESA`, `MAST`, `NEA`, `ExoFOP`) were strictly excluded. Any unindexed prose mention of KIC 5780930 / KOI-3412 / Kepler-1492 outside SIMBAD, CfA VizieR catalogs, Crossref titles, and Zooniverse `project-26` remains outside this lane.
2. **Legacy Planet Hunters Talk Retired**: `talk.planethunters.org` returned HTTP 404 (`WebContentNotFound`), and `www.planethunters.org` now redirects to Planet Hunters TESS (not queried). Uncataloged 2010–2016 volunteer Talk posts cannot be directly retrieved from the retired Ouroboros server; audit coverage relies on published Planet Hunters I–VIII catalogs and Zooniverse `project-26`.
3. **High-Resolution Imaging Depth**: Only one optical Robo-AO (`LP600`, `0.15"` PSF, medium quality, M5 companion limit) observation is published; no Keck/NIRC2, Palomar/PHARO, or sub-0.1" speckle imaging is published, leaving close (`< 0.15"`) or very faint (`> M5`) bound companions unconstrained by published imaging (though Gaia DR3 `RUWE = 0.976` and Keck/HIRES `SB2 = 1` constrain bright/astrometric close companions).
4. **Excluded Data Types**: No light curves, time series, transit lists (including `Kepler-1492 b`), TTV numerical data, RV measurements, images/pixels, TESS or observing/calendar summaries, or follow-up file contents were accessed.
5. **No Confirmation Claim**: The exploratory `P = 120.15194166436 d` (`E = 838.42617981 BKJD`, `5.39 h`) clock failed several selection gates and remains **strictly unvalidated**. Clean prior-art status and K-dwarf host-radius clarification do **not** validate or confirm any additional planet.
