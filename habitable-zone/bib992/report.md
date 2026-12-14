# Independent Static Metadata & Literature Audit: Kepler-992 (KIC 10454632 / KOI-1877)

**Scope:** Static metadata and literature-only check for a provisional outer signal at `P = 134.816294 d` (half `67.408147 d`, double `269.6326 d`) around **Kepler-992** (`KIC 10454632`, `KOI-1877`, `TIC 164723619`, `Gaia DR3 2131432706679279104`, `2MASS J18574326+4738304`), with known inner planet **Kepler-992 b** (`KOI-1877.01`, `P = 20.16034 d`). Strictly no timing information, epochs, numerical event dates, observing windows, quarter lists, light curves, TTVs, fluxes, pixels, spectra, or RVs were used or stored.

## 1. Public Priority & Segregation from Known Planet b
- **No prior public claim found** for `Kepler-992 c`, `KOI-1877.02`, a `134.816 / 67.408 / 269.633 d` periodicity, or any single-dip/single-transit event at this star across all queried channels:
  - **CfA SIMBAD** (`./bib992/simbad_static.json`): `Kepler-992` has only **one** hierarchical child (`Kepler-992b` = `KOI-1877.01`); 61 unique indexed references through 2025 include `2023A&A...679L..12G` (which explicitly includes Kepler-992 in the confirmed **single-exoplanet** sample) and `2025AJ....169..234J` (only `Kepler-992 b`).
  - **CfA VizieR Kepler/KOI/TCE/FPP/ExoMiner catalogs** (`./bib992/vizier_static_results.json`, `./bib992/vizier_static_followup.json`): DR25 TPS (`J/AJ/152/158/table1`) reports **`Ntce = 1`** (matched solely to `KOI-1877.01`, `P = 20.1603 d`); DR24 (`J/ApJS/224/12`), Q1–Q12 (`J/ApJS/217/16`), Q1–Q8 (`J/ApJS/210/19`), Q1–Q6 (`J/ApJS/204/24`), Morton+ 2016 (`J/ApJ/822/86`, `Np = 1`, `KOI-1877.01 FPP = 2e-5 ± 5e-6`), Berger+ 2018/2020 (`Np = 1`), CKS I/II/VII/X (`Npl = 1`), and ExoMiner V1.2 (`J/AJ/166/28/table9`, `TCE = 1`, `K01877.01`, `Prob = 1.0`) all list **only** `KOI-1877.01`.
  - **Single-transit / long-period / EB / contamination catalogs**: Zero hits on `KIC 10454632` (or within 15") in Kawahara & Masuda 2019 (`J/AJ/157/218`), Foreman-Mackey+ 2016 & Uehara+ 2016 static tables (`dfm/peerless`, including `uehara.csv`, `lpebs.csv`, `ms.tex`, `rejecttab.tex`), Kunimoto+ 2020 (`J/AJ/159/124`), Ofir & Dreizler 2013 (`J/A+A/555/A58`), Huang+ 2013 (`J/MNRAS/429/2001`, only `.01`), Kirk+ 2016 Kepler EB (`J/AJ/151/68`), and Coughlin+ 2014 contamination (`J/AJ/147/119/table2`, 0 contamination parent/child matches).
  - **Public catalogs & citizen science**: Open Exoplanet Catalogue (`./bib992/priority_channels.json`) lists only `Kepler-992 b`. Zooniverse Talk across Planet Hunters (`project-26`), Exoplanet Explorers (`project-4605`), and Planet Hunters TESS (`project-7929`) yields **1 total post** (`discussion_id 2169555`, 1 comment), which cites only the confirmed inner planet `Kepler-992 b / KOI 1877.01` (`./bib992/step8_final_checks.json`). Crossref title/abstract searches found zero `Kepler-992 c` / `KOI-1877.02` claims.
  - **Coverage caveat**: Full supplementary tables of Herman+ 2019 (`AJ 157, 248`), Wang+ 2015 (`ApJ 815, 127`), Schmitt+ 2014 (`AJ 148, 28`), Kunimoto+ 2020 (`AJ 159, 248`), Armstrong+ 2021 (`MNRAS 504, 5327`, indexed in SIMBAD for Kepler-992 as a training/already-validated KOI), and Valizadegan+ 2022 (`ApJ 926, 120`) are not hosted in VizieR and publisher HTML blocked automated access; parent-owned channels (ADS/NASA archive/arXiv) should cross-check those 6 tables if not already covered.
- **Clean segregation from known planet b:** `P_0 / P_b = 6.6872` (half: `3.3436`, double: `13.3744`), far from any integer alias or 1:1/2:1/3:1 harmonic of `Kepler-992 b` (`20.16034 d`).

## 2. Host Star Parameters (Consensus Static Values)
| Source | Teff (K) | log g (cgs) | [Fe/H] (dex) | M* (Msun) | R* (Rsun) | Dist (pc) | Age (Gyr) | Notes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Gaia DR3 (`I/355/gaiadr3`) & BJ21 (`I/352/gedr3dis`) | 4769 | 4.56 | +0.02 | — | — | 259.8 ± 0.8 | — | `Plx = 3.8227 ± 0.0112 mas`, `G = 13.378`, `BP-RP = 1.205`, `RUWE = 1.011`, `NSS = 0` |
| TIC v8.2 (`IV/39/tic82`) | 4773 ± 107 | 4.56 ± 0.08 | -0.05 ± 0.04 | 0.769 ± 0.088 | 0.759 ± 0.046 | 259.6 ± 1.1 | — | `LClass = DWARF`, `Rcont = 0.0413` |
| Berger+ 2020 GKSPC (`J/AJ/159/280`) | 4762 | 4.58 | +0.01 | 0.752 | 0.735 | 259.3 | 8.29* | `RUWE = 0.949`, `Ncomp = 0`, `GOF = 1.0` |
| CKS I/VII/X (`J/AJ/154/107`, `156/264`, `163/179`) | 4890–4914 | 4.63 | +0.02–+0.03 | 0.77–0.78 | 0.72–0.75 | 259.6 | 2.2–6.6 | Keck-HIRES; `vsini = 2.8 km/s`, `RCF = 1.002`, `SB2 = 1` (clean), `CXM = 1` |
| SWEET-Cat 2024 (`J/A+A/691/A53`) | 4913 | 4.63 | +0.02 | 0.744 | 0.718 | 261.6 | — | Homogeneous spectroscopic compilation |
| Mathur+ 2023 / See+ 2024 / Berger+ 2018 Li | 4773–4914 | 4.63–4.66 | -0.05 to +0.02 | 0.77–0.79 | 0.72 | — | 2.6–4.1 | `EW(Li) = 3.5 ± 4.1 mÅ` (`A(Li) < 0.09`, Li-depleted mature K3V); thin disk (`TD/D = 0.042`) |

- **Static orbital scale** (for `M* ≈ 0.77 Msun`, `R* ≈ 0.73 Rsun`, `Teff ≈ 4890 K`): `P = 134.816 d` corresponds to `a ≈ 0.473 AU`, `a/R* ≈ 139`, circular central transit duration `T14 ≈ 7.4 hr`, `Teq(A=0) ≈ 293 K` (half `67.408 d`: `0.298 AU`, `T14 ≈ 5.9 hr`, `369 K`; double `269.633 d`: `0.751 AU`, `T14 ≈ 9.3 hr`, `233 K`).

## 3. Multiplicity & High-Resolution Imaging
- **No stellar companion detected across imaging, spectroscopy, or astrometry:**
  - **Keck II / NIRC2 NRM + AO (`K'` band, Kraus+ 2016 `J/AJ/152/8`, Furlan+ 2017 `J/AJ/153/71`)**: `0` companions (`Nc = 0`, `I/PSF = 0`, `NRMc = ''`). Deep contrast limits:
    - NRM: `ΔK' = 2.71` (15 mas / 3.9 AU), `3.45` (20 mas / 5.2 AU), `4.39` (30 mas / 7.8 AU), `4.68` (40–160 mas / 10–42 AU).
    - Direct AO: `ΔK' = 4.9` (150 mas / 39 AU), `5.9` (200 mas), `6.4` (300 mas), `7.5` (500 mas / 130 AU), `8.0` (1000–2000 mas / 260–520 AU).
  - **Robo-AO (`i'`, `LP600`, Baranec+ 2016 `J/AJ/152/18`, Furlan+ 2017)**: PSF `0.12"`, `0` companions (`Comp = ''`, `B16 = 0`).
  - **High-resolution spectroscopy (CKS X `J/AJ/163/179`)**: `SB2 = 1` (clean single-star code shared by 1,669/1,715 stars; no secondary spectrum detected in Keck-HIRES ReaMatch).
  - **Gaia DR3 astrometry & wide binaries**: `RUWE = 1.011`, `NSS = 0` (0 hits across all 9 `I/357/*` tables), `0` matches in El-Badry+ 2021 wide-binary catalog (`J/MNRAS/506/2269` within 30"), and `0` comoving companions in the 60" Gaia DR3 cone.
- **Residual multiplicity blind spot**: Very faint M-dwarf companions (`ΔK' > 4.7` inside 0.15" or close unresolved binaries `< 15 mas ≈ 3.9 AU` with low mass ratio / small flux ratio `< 1%` below HIRES ReaMatch and Gaia RUWE sensitivity) are not fully excluded by static metadata alone.

## 4. Stellar Rotation & Activity Alias Risks
- **Strong, well-established K3V spot modulation:** `Prot = 25.58–26.13 d` across 6 catalogs (`Santos+ 2019: 25.58 ± 1.85 d`, `Reinhold+ 2023 ACF: 25.71 d / GPS: 23.85 d`, `Mazeh+ 2015: 25.77 ± 0.25 d`, `Walkowicz+ 2013: 25.82 d`, `McQuillan+ 2013: 25.953 ± 0.023 d`, `Angus+ 2018 GP: 26.127 d`), plus differential-rotation half-harmonics in `Reinhold+ 2013` (`P1 = 13.3841 ± 0.0975 d`, `P2 = 12.0276 ± 0.0484 d`).
- **High photometric & chromospheric activity:** `Rvar = 1.16–1.24%` (`12,413 ppm`, Mazeh+ 2015; `Rvar6h = 1.231%`, Reinhold+ 2023), `Sph = 3,402 ± 89 ppm` (Santos+ 2019), `S = 0.476` and `log R'_HK = -4.548` (Isaacson+ 2024 CKS XI).
- **Harmonic / alias check vs `134.816294 d` (half `67.408147 d`, double `269.6326 d`):**
  - Against fundamental `Prot ≈ 25.58–26.13 d`: `134.816 / Prot = 5.16–5.27` (+3.2% to +5.4% off `5×Prot`), half `67.408 / Prot = 2.58–2.64` (non-integer), double `269.633 / Prot = 10.32–10.54` (non-integer). **Not an exact fundamental rotation harmonic.**
  - **Watch item (differential-rotation half-harmonic & spot noise):** `134.816 / 13.3841 = 10.073` (+0.73% from `10×P1`), and `67.408 / 13.3841 = 5.036` (+0.73% from `5×P1`). More importantly, `~1.2%` starspot variability (`~12,000 ppm`) is ~10–50× larger than typical small-planet transits, posing a significant risk of **detrending residuals, spot-crossing distortions, or active-region evolution mimics** for a long-period few-event signal.

## 5. Crowded-Neighbor & Background Eclipsing Binary (BEB) Risks
- **Very clean immediate field (low dilution):** Zero Gaia DR3 neighbors within `6.0"`; total Gaia flux ratio from all neighbors within `20"` is only **`0.49%`** (`radius dilution factor = 1.0025`, matching CKS VII `RCF = 1.002` and TIC v8.2 `Rcont = 0.0413` for TESS's 21" pixels).
- **Specific faint-neighbor BEB risk budget (within 30"):**
| Gaia DR3 Source | Sep (") | Gmag | ΔG | Flux Ratio | Max 50% BEB Depth (ppm) | Max 100% BEB Depth (ppm) | Plx (mas) | Comoving? |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `2131432706677595776` | 6.19 | 20.11 | +6.73 | 0.00204 | 1016 | 2032 | 0.942 | No |
| `2131432706679279232` | 8.78 | 19.92 | +6.54 | 0.00242 | 1206 | 2412 | -0.197 | No |
| `2131432702380869760` | 22.09 | 21.48 | +8.10 | 0.00057 | 287 | 575 | — | No |
| `2131432393143219456` | 28.00 | 20.08 | +6.70 | 0.00209 | 1042 | 2084 | 0.877 | No |
| `2131432706679278720` | 29.26 | 17.32 | +3.94 | 0.02655 | 12931 | 25861 | 0.910 | No |
| `2131432706677594240` | 29.88 | 20.63 | +7.25 | 0.00126 | 627 | 1253 | — | No |

- **KIC note:** `KIC 10454640` (`r = 7.74"`, `Kp = 19.04`, `ΔKp = +5.65`, flux ratio `0.0055`) lies between the two faint Gaia DR3 background stars at `6.19"` (`G = 20.11`, `ΔG = +6.73`) and `8.78"` (`G = 19.92`, `ΔG = +6.54`). Neither star is in Kirk+ 2016 Kepler EB (`0` hits within 15"), but **if the provisional outer signal has depth ≤ ~1,000–1,200 ppm, either of those two background stars at 6.2"–8.8" (1.5–2.2 Kepler pixels) could energetically host a deep BEB** unless ruled out by pixel/centroid vetting (outside this static scope). Brighter neighbors (`G = 17.32` at `29.3"`, `G = 15.16` at `40.2"`, `G = 14.86` at `51.4"`) lie well outside typical Kepler apertures but enter TESS apertures.

## 6. Retained Files & Resource Audit
- **Network used:** `2,583,616` bytes (`2.464 MB` << 200 MB limit), 0 forbidden domains contacted.
- **Free disk space:** `13.02 GiB` (>= 11.5 GiB reserve).
- **Retained artifacts (relative paths):** `./bib992/report.md`, `./bib992/analysis_summary.json`, `./bib992/citations.json`, `./bib992/checksums.sha256`, `./bib992/simbad_static.json`, `./bib992/vizier_schemas.json`, `./bib992/vizier_static_results.json`, `./bib992/vizier_static_followup.json`, `./bib992/priority_channels.json`, `./bib992/step5_priority_and_readmes.json`, `./bib992/step6_verify_details.json`, `./bib992/step7_zooniverse_and_readmes.json`, `./bib992/step8_final_checks.json`, and scripts `./bib992/step*.py`.

*Note: This static metadata/literature review makes no validation or mission-completion claims.*
