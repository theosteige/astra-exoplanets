# Holdout-Blind C5/C6 Prior-Art & Context Audit: 7 K2 M-Dwarf Hypotheses (4 Sparse + 3 Periodic)

- **Audit Date (UTC):** 2026-12-14
- **Scope:** Independent public static catalog, citizen-science (Planet Hunters C5/C6 Talk & Zooniverse), SIMBAD, rotation, multiplicity, and bibliographic screening of 4 sparse (`T1–T4`) and 3 periodic (`T5–T7`) K2 C5/C6 transit hypotheses.
- **Strict Holdout & Policy Compliance:**
  - **Strictly C5/C6-only:** Zero Campaign 16, 17, or 18 coverage, mission times, data, catalogs, or candidate reports were opened or retained; zero other-campaign timing tables were opened. All multi-campaign VizieR tables passed a metadata-only (`-out.max=0`) schema gate and were filtered server-side (`Camp=5`/`CAMP=5` or `Camp=6`/`CAMP=6`) before any rows were transmitted; conflicting sources lacking a server-side campaign column were skipped.
  - **Endpoint & Data Restrictions:** Zero `arxiv.org`, `MAST`, `ExoFOP`, or `ESA Gaia TAP` calls; zero flux, photometry series, images/pixels, spectra, RV, or epoch products; zero git, child agents, external contacts, or Python bytecode (`PYTHONDONTWRITEBYTECODE=1 python3 -B`, single-threaded).

---

## Executive Verdict

**ZERO direct C5/C6 prior-art conflicts** (published planets, rejected candidates, single-transit catalogs, EBs, Planet Hunters C5/C6 Talk, Zooniverse Talk, SIMBAD, or bibliographic indexes) were found for any of the 7 targets or their neighbors within 60″–120″.

All 7 stars are **quiet, astrometrically clean, field M-dwarfs** (`G = 15.53–16.65`, `Teff ~ 3320–3600 K`, `d ~ 112–161 pc`, Gaia DR3 `RUWE = 1.000–1.086`, `IPDfmp = 0`, `NSS = 0`, `VarFlag = NOT_AVAILABLE`, **0 Praesepe/open-cluster memberships**, **0 binary/multiplicity flags**, **0 co-moving companions within 60″**). Four C5 targets (`T1, T2, T5, T6`) have explicit **`Np = 0`** null-detection receipts in `Zink+2020` (C5), and `T2` also has `Np = 0` in `Hardegree-Ullman+2025` (`Camp=5`). Notable vetting context flags are limited to **aperture crowding** on `T2` (`Rcont = 0.0872`, brighter field star `G = 15.42` at `19.13″`) and `T5` (`Rcont = 0.0552`, `G = 16.14` at `21.27″`), and a modest **C6 rotation signal** on `T7` (`Reinhold & Hekker 2020`: `Prot = 22.59 ± 2.80 d`, `Rvar = 0.66%`; non-harmonic to `P = 36.504 d`, with `P/2 = 18.25 d` at `1.55σ`).

| # | Target (Group / Camp) | Hypothesis | Direct Prior Art? | SIMBAD / Explicit K2 Null Receipts | Star, Crowding (`Rcont`) & Rotation / Multiplicity Context |
|---|---|---|---|---|---|
| **1** | `EPIC 211950843` / `TIC 332025168` (sparse, C5) | C5 single BKJD 2309.1786911, D=3.08 h, P=73-92 d | **NONE** | Not in SIMBAD (0 refs); Zink+2020 (C5): Np=0, CDPP10=749.527 ppm | Field M-dwarf (`G=15.67`, `d=137.2 pc`, `Teff=3522.0 K`, `R=0.353 Rsun`, `RUWE=1.061`, `NSS=0`); `Rcont=0.0114`; 1 Gaia <=30″ (nearest `10.53″`, `G=18.71`, `dG=+3.04`); 0 rot/var hits |
| **2** | `EPIC 211949497` / `TIC 184896289` (sparse, C5) | C5 duo BKJD 2308.7767449 & 2364.7031797, P=55.92643476 d | **NONE** | 2 refs (APOGEE/SDSS DR17 only); Zink+2020 (C5): Np=0, CDPP10=495.980 ppm; Hardegree-Ullman+2025 (C5): Np=0, Teff=3374 K, Rstar=0.452 Rsun, Mstar=0.446 Msun | Field M-dwarf (`G=15.59`, `d=161.2 pc`, `Teff=3396.0 K`, `R=0.446 Rsun`, `RUWE=1.086`, `NSS=0`); `Rcont=0.0872`; 1 Gaia <=30″ (nearest `19.13″`, `G=15.42`, `dG=-0.17`); 0 rot/var hits |
| **3** | `EPIC 212456147` / `TIC 422287868` (sparse, C6) | C6 duo BKJD 2387.5078960 & 2450.4838814, P=31.48799268 d or 62.97598536 d | **NONE** | Not in SIMBAD (0 refs); Not in C5-only Zink+20; 0 hits in C6 VizieR surveys | Field M-dwarf (`G=16.65`, `d=112.4 pc`, `Teff=3374.0 K`, `R=0.233 Rsun`, `RUWE=1.036`, `NSS=0`); `Rcont=0.0085`; 1 Gaia <=30″ (nearest `28.01″`, `G=20.2`, `dG=+3.56`); 0 rot/var hits |
| **4** | `EPIC 212552611` / `TIC 196686913` (sparse, C6) | C6 duo BKJD 2408.7518899 & 2461.7222813, P=52.97039132 d | **NONE** | Not in SIMBAD (0 refs); Not in C5-only Zink+20; 0 hits in C6 VizieR surveys | Field M-dwarf (`G=16.18`, `d=153.4 pc`, `Teff=3520.0 K`, `R=0.326 Rsun`, `RUWE=1.000`, `NSS=0`); `Rcont=0.0370`; 1 Gaia <=30″ (nearest `24.51″`, `G=17.85`, `dG=+1.67`); 0 rot/var hits |
| **5** | `EPIC 211894013` / `TIC 178246688` (periodic, C5) | C5 periodic P=24.10626504 d, T0=2318.993827 (alt P=24.74630987 d, T0=2307.875742) | **NONE** | Not in SIMBAD (0 refs); Zink+2020 (C5): Np=0, CDPP10=727.381 ppm | Field M-dwarf (`G=15.95`, `d=155.4 pc`, `Teff=3321.0 K`, `R=0.413 Rsun`, `RUWE=1.012`, `NSS=0`); `Rcont=0.0552`; 3 Gaia <=30″ (nearest `21.27″`, `G=16.14`, `dG=+0.19`); 0 rot/var hits |
| **6** | `EPIC 211597295` / `TIC 21276947` (periodic, C5) | C5 periodic P=29.44992943 d, T0=2322.002102 | **NONE** | 2 refs (APOGEE/SDSS DR17 only); Zink+2020 (C5): Np=0, CDPP10=516.427 ppm | Field M-dwarf (`G=15.53`, `d=115.4 pc`, `Teff=3535.0 K`, `R=0.331 Rsun`, `RUWE=1.052`, `NSS=0`); `Rcont=0.0009`; 0 Gaia <=30″; 0 rot/var hits |
| **7** | `EPIC 212694315` / `TIC 2558005` (periodic, C6) | C6 periodic P=36.50392363 d, T0=2389.913510 | **NONE** | Not in SIMBAD (0 refs); Not in C5-only Zink+20; 0 hits in C6 VizieR surveys | Field M-dwarf (`G=15.81`, `d=143.9 pc`, `Teff=3402.0 K`, `R=0.379 Rsun`, `RUWE=1.050`, `NSS=0`); `Rcont=0.0091`; 2 Gaia <=30″ (nearest `8.89″`, `G=18.81`, `dG=+2.99`); Reinhold & Hekker (2020) C6: Prot=22.59+/-2.80 d, HPeak=0.40, Rvar=0.66% |

---

## Per-Target Identity, Aliases & Audit Summary

### 1. `EPIC 211950843` / `TIC 332025168` (Sparse, C5)
- **Aliases & Coords (Gaia DR3 J2016):** `EPIC 211950843`, `TIC 332025168`, `Gaia DR3 660713652576989184`, `2MASS J08494627+1929078`, `AllWISE J084946.28+192907.2`, `UCAC4 548-046572` (`RA = 132.442913 deg`, `Dec = +19.485248 deg`).
- **Hypothesis (C5 Only; C16/17/18 Omitted):** C5 single BKJD 2309.1786911, D=3.08 h, P=73-92 d.
- **Host Star (Static VizieR Gaia DR3 + TIC v8.2):** Field M-dwarf, `G = 15.673533`, `BP-RP = 2.351032`, `Tmag = 14.539`, `Kmag = 12.302`, `Plx = 7.2861 mas` (`d ~ 137.2 pc`), `pm = (27.930, -65.716) mas/yr`, `Teff = 3522.0 K`, `Rad = 0.353 Rsun`, `Mass = 0.338 Msun`, `RUWE = 1.061`, `IPDfmp = 0`, `NSS = 0`, `VarFlag = NOT_AVAILABLE`.
- **SIMBAD:** Not present in SIMBAD (`0` entries, `0` refs).
- **Explicit K2 Null Receipts:** Zink+2020 (C5): Np=0, CDPP10=749.527 ppm.
- **Rotation & Variability:** 0 hits in `Reinhold & Hekker 2020` (`Campaign=5/6`), Praesepe C5 rotation catalogs, `Ilin+2021`, VSX (300″), GCVS, ASAS-SN, ZTF, ATLAS, CRTS, Gaia DR3 `I/358`, and `Prsa+2022` (non-timing).
- **Multiplicity & Crowding:** `Rcont = 0.0114`. None (RUWE <= 1.09, IPDfmp=0, NSS=0, 0 hits in El-Badry+21/Kervella+22/WDS/Ziegler+18/Matson+18/Stauffer+18, 0 co-moving Gaia companions <=60").
  - Gaia DR3 neighbors <=30″ (all unrelated background/field stars): `Gaia 660713652576988672` at `10.53″` (`G=18.71`, `dG=+3.04`, `dPM=63.25 mas/yr`, `Var=NOT_AVAILABLE`, `NSS=0`).
- **Citizen Science & Global Indexes:** 0 hits in Planet Hunters Talk C5 (`DPH00019on`) / C6 (`DPH0001ff3`) + 37 general K2 threads, Zooniverse Talk (6 projects), OpenAlex, Crossref, DataCite, Zenodo, GitHub, and PHANTOM (70/70).

### 2. `EPIC 211949497` / `TIC 184896289` (Sparse, C5)
- **Aliases & Coords (Gaia DR3 J2016):** `EPIC 211949497`, `TIC 184896289`, `Gaia DR3 661134662450932736`, `2MASS J08441192+1927544`, `AllWISE J084411.92+192754.5`, `UCAC4 548-046337`, `AP J08441192+1927544` (`RA = 131.049682 deg`, `Dec = +19.465125 deg`).
- **Hypothesis (C5 Only; C16/17/18 Omitted):** C5 duo BKJD 2308.7767449 & 2364.7031797, P=55.92643476 d.
- **Host Star (Static VizieR Gaia DR3 + TIC v8.2):** Field M-dwarf, `G = 15.590894`, `BP-RP = 2.570437`, `Tmag = 14.382`, `Kmag = 12.000`, `Plx = 6.2027 mas` (`d ~ 161.2 pc`), `pm = (-3.785, -3.858) mas/yr`, `Teff = 3396.0 K`, `Rad = 0.446 Rsun`, `Mass = 0.442 Msun`, `RUWE = 1.086`, `IPDfmp = 0`, `NSS = 0`, `VarFlag = NOT_AVAILABLE`.
- **SIMBAD:** `UCAC4 548-046337` (`otype = *`), 2 refs: `2022ApJS..259...35A` (*The Seventeenth Data Release of the Sloan Digital Sky Surveys: Complete Rel*); `2022AJ....163..152S` (*APOGEE Net: An Expanded Spectral Model of Both Low-mass and High-mass Stars*). **0 planet/transit/EB refs.**
- **Explicit K2 Null Receipts:** Zink+2020 (C5): Np=0, CDPP10=495.980 ppm; Hardegree-Ullman+2025 (C5): Np=0, Teff=3374 K, Rstar=0.452 Rsun, Mstar=0.446 Msun.
- **Rotation & Variability:** 0 hits in `Reinhold & Hekker 2020` (`Campaign=5/6`), Praesepe C5 rotation catalogs, `Ilin+2021`, VSX (300″), GCVS, ASAS-SN, ZTF, ATLAS, CRTS, Gaia DR3 `I/358`, and `Prsa+2022` (non-timing).
- **Multiplicity & Crowding:** `Rcont = 0.0872`. None (RUWE <= 1.09, IPDfmp=0, NSS=0, 0 hits in El-Badry+21/Kervella+22/WDS/Ziegler+18/Matson+18/Stauffer+18, 0 co-moving Gaia companions <=60").
  - Gaia DR3 neighbors <=30″ (all unrelated background/field stars): `Gaia 661134662450932992` at `19.13″` (`G=15.42`, `dG=-0.17`, `dPM=10.53 mas/yr`, `Var=NOT_AVAILABLE`, `NSS=0`).
- **Citizen Science & Global Indexes:** 0 hits in Planet Hunters Talk C5 (`DPH00019on`) / C6 (`DPH0001ff3`) + 37 general K2 threads, Zooniverse Talk (6 projects), OpenAlex, Crossref, DataCite, Zenodo, GitHub, and PHANTOM (70/70).

### 3. `EPIC 212456147` / `TIC 422287868` (Sparse, C6)
- **Aliases & Coords (Gaia DR3 J2016):** `EPIC 212456147`, `TIC 422287868`, `Gaia DR3 3609749626641339008`, `2MASS J13304840-1340100`, `AllWISE J133048.41-134010.9` (`RA = 202.701732 deg`, `Dec = -13.669814 deg`).
- **Hypothesis (C6 Only; C16/17/18 Omitted):** C6 duo BKJD 2387.5078960 & 2450.4838814, P=31.48799268 d or 62.97598536 d.
- **Host Star (Static VizieR Gaia DR3 + TIC v8.2):** Field M-dwarf, `G = 16.646160`, `BP-RP = 2.604168`, `Tmag = 15.437`, `Kmag = 13.031`, `Plx = 8.9004 mas` (`d ~ 112.4 pc`), `pm = (-0.501, -68.470) mas/yr`, `Teff = 3374.0 K`, `Rad = 0.233 Rsun`, `Mass = 0.203 Msun`, `RUWE = 1.036`, `IPDfmp = 0`, `NSS = 0`, `VarFlag = NOT_AVAILABLE`.
- **SIMBAD:** Not present in SIMBAD (`0` entries, `0` refs).
- **K2 Survey Screening:** 0 hits across all verified C6 / C0–C10 historical and server-side `Camp=6`-filtered VizieR planet, candidate, single-transit, and EB catalogs.
- **Rotation & Variability:** 0 hits in `Reinhold & Hekker 2020` (`Campaign=5/6`), Praesepe C5 rotation catalogs, `Ilin+2021`, VSX (300″), GCVS, ASAS-SN, ZTF, ATLAS, CRTS, Gaia DR3 `I/358`, and `Prsa+2022` (non-timing).
- **Multiplicity & Crowding:** `Rcont = 0.0085`. None (RUWE <= 1.09, IPDfmp=0, NSS=0, 0 hits in El-Badry+21/Kervella+22/WDS/Ziegler+18/Matson+18/Stauffer+18, 0 co-moving Gaia companions <=60").
  - Gaia DR3 neighbors <=30″ (all unrelated background/field stars): `Gaia 3609749656705902976` at `28.01″` (`G=20.2`, `dG=+3.56`, `dPM=67.0 mas/yr`, `Var=NOT_AVAILABLE`, `NSS=0`).
- **Citizen Science & Global Indexes:** 0 hits in Planet Hunters Talk C5 (`DPH00019on`) / C6 (`DPH0001ff3`) + 37 general K2 threads, Zooniverse Talk (6 projects), OpenAlex, Crossref, DataCite, Zenodo, GitHub, and PHANTOM (70/70).

### 4. `EPIC 212552611` / `TIC 196686913` (Sparse, C6)
- **Aliases & Coords (Gaia DR3 J2016):** `EPIC 212552611`, `TIC 196686913`, `Gaia DR3 3611361476327255168`, `2MASS J13315109-1137029`, `AllWISE J133151.05-113702.3` (`RA = 202.962622 deg`, `Dec = -11.617243 deg`).
- **Hypothesis (C6 Only; C16/17/18 Omitted):** C6 duo BKJD 2408.7518899 & 2461.7222813, P=52.97039132 d.
- **Host Star (Static VizieR Gaia DR3 + TIC v8.2):** Field M-dwarf, `G = 16.182947`, `BP-RP = 2.360374`, `Tmag = 15.059`, `Kmag = 12.802`, `Plx = 6.5194 mas` (`d ~ 153.4 pc`), `pm = (-62.969, 53.167) mas/yr`, `Teff = 3520.0 K`, `Rad = 0.326 Rsun`, `Mass = 0.306 Msun`, `RUWE = 1.000`, `IPDfmp = 0`, `NSS = 0`, `VarFlag = NOT_AVAILABLE`.
- **SIMBAD:** Not present in SIMBAD (`0` entries, `0` refs).
- **K2 Survey Screening:** 0 hits across all verified C6 / C0–C10 historical and server-side `Camp=6`-filtered VizieR planet, candidate, single-transit, and EB catalogs.
- **Rotation & Variability:** 0 hits in `Reinhold & Hekker 2020` (`Campaign=5/6`), Praesepe C5 rotation catalogs, `Ilin+2021`, VSX (300″), GCVS, ASAS-SN, ZTF, ATLAS, CRTS, Gaia DR3 `I/358`, and `Prsa+2022` (non-timing).
- **Multiplicity & Crowding:** `Rcont = 0.0370`. None (RUWE <= 1.09, IPDfmp=0, NSS=0, 0 hits in El-Badry+21/Kervella+22/WDS/Ziegler+18/Matson+18/Stauffer+18, 0 co-moving Gaia companions <=60").
  - Gaia DR3 neighbors <=30″ (all unrelated background/field stars): `Gaia 3610610853483481984` at `24.51″` (`G=17.85`, `dG=+1.67`, `dPM=75.89 mas/yr`, `Var=NOT_AVAILABLE`, `NSS=0`).
- **Citizen Science & Global Indexes:** 0 hits in Planet Hunters Talk C5 (`DPH00019on`) / C6 (`DPH0001ff3`) + 37 general K2 threads, Zooniverse Talk (6 projects), OpenAlex, Crossref, DataCite, Zenodo, GitHub, and PHANTOM (70/70).

### 5. `EPIC 211894013` / `TIC 178246688` (Periodic, C5)
- **Aliases & Coords (Gaia DR3 J2016):** `EPIC 211894013`, `TIC 178246688`, `Gaia DR3 662620102661084032`, `2MASS J08314103+1838190`, `AllWISE J083140.99+183818.1` (`RA = 127.920746 deg`, `Dec = +18.638243 deg`).
- **Hypothesis (C5 Only; C16/17/18 Omitted):** C5 periodic P=24.10626504 d, T0=2318.993827 (alt P=24.74630987 d, T0=2307.875742).
- **Host Star (Static VizieR Gaia DR3 + TIC v8.2):** Field M-dwarf, `G = 15.950627`, `BP-RP = 2.718044`, `Tmag = 14.691`, `Kmag = 12.178`, `Plx = 6.4358 mas` (`d ~ 155.4 pc`), `pm = (-46.764, -86.047) mas/yr`, `Teff = 3321.0 K`, `Rad = 0.413 Rsun`, `Mass = 0.406 Msun`, `RUWE = 1.012`, `IPDfmp = 0`, `NSS = 0`, `VarFlag = NOT_AVAILABLE`.
- **SIMBAD:** Not present in SIMBAD (`0` entries, `0` refs).
- **Explicit K2 Null Receipts:** Zink+2020 (C5): Np=0, CDPP10=727.381 ppm.
- **Rotation & Variability:** 0 hits in `Reinhold & Hekker 2020` (`Campaign=5/6`), Praesepe C5 rotation catalogs, `Ilin+2021`, VSX (300″), GCVS, ASAS-SN, ZTF, ATLAS, CRTS, Gaia DR3 `I/358`, and `Prsa+2022` (non-timing).
- **Multiplicity & Crowding:** `Rcont = 0.0552`. None (RUWE <= 1.09, IPDfmp=0, NSS=0, 0 hits in El-Badry+21/Kervella+22/WDS/Ziegler+18/Matson+18/Stauffer+18, 0 co-moving Gaia companions <=60").
  - Gaia DR3 neighbors <=30″ (all unrelated background/field stars): `Gaia 662620102661083264` at `21.27″` (`G=16.14`, `dG=+0.19`, `dPM=92.37 mas/yr`, `Var=NOT_AVAILABLE`, `NSS=0`), `Gaia 662620098363809280` at `26.28″` (`G=20.62`, `dG=+4.67`, `dPM=93.05 mas/yr`, `Var=NOT_AVAILABLE`, `NSS=0`), `Gaia 662620098363812608` at `27.35″` (`G=18.5`, `dG=+2.55`, `dPM=89.41 mas/yr`, `Var=NOT_AVAILABLE`, `NSS=0`).
- **Citizen Science & Global Indexes:** 0 hits in Planet Hunters Talk C5 (`DPH00019on`) / C6 (`DPH0001ff3`) + 37 general K2 threads, Zooniverse Talk (6 projects), OpenAlex, Crossref, DataCite, Zenodo, GitHub, and PHANTOM (70/70).

### 6. `EPIC 211597295` / `TIC 21276947` (Periodic, C5)
- **Aliases & Coords (Gaia DR3 J2016):** `EPIC 211597295`, `TIC 21276947`, `Gaia DR3 609490360775971712`, `2MASS J08384795+1430136`, `AllWISE J083847.91+143014.3`, `UCAC4 523-048977`, `AP J08384795+1430136`, `WISE J083847.91+143014.4` (`RA = 129.699556 deg`, `Dec = +14.504077 deg`).
- **Hypothesis (C5 Only; C16/17/18 Omitted):** C5 periodic P=29.44992943 d, T0=2322.002102.
- **Host Star (Static VizieR Gaia DR3 + TIC v8.2):** Field M-dwarf, `G = 15.533673`, `BP-RP = 2.339619`, `Tmag = 14.417`, `Kmag = 12.171`, `Plx = 8.6687 mas` (`d ~ 115.4 pc`), `pm = (-48.317, 53.045) mas/yr`, `Teff = 3535.0 K`, `Rad = 0.331 Rsun`, `Mass = 0.312 Msun`, `RUWE = 1.052`, `IPDfmp = 0`, `NSS = 0`, `VarFlag = NOT_AVAILABLE`.
- **SIMBAD:** `UCAC4 523-048977` (`otype = PM*`), 2 refs: `2022ApJS..259...35A` (*The Seventeenth Data Release of the Sloan Digital Sky Surveys: Complete Rel*); `2022AJ....163..152S` (*APOGEE Net: An Expanded Spectral Model of Both Low-mass and High-mass Stars*). **0 planet/transit/EB refs.**
- **Explicit K2 Null Receipts:** Zink+2020 (C5): Np=0, CDPP10=516.427 ppm.
- **Rotation & Variability:** 0 hits in `Reinhold & Hekker 2020` (`Campaign=5/6`), Praesepe C5 rotation catalogs, `Ilin+2021`, VSX (300″), GCVS, ASAS-SN, ZTF, ATLAS, CRTS, Gaia DR3 `I/358`, and `Prsa+2022` (non-timing).
- **Multiplicity & Crowding:** `Rcont = 0.0009`. None (RUWE <= 1.09, IPDfmp=0, NSS=0, 0 hits in El-Badry+21/Kervella+22/WDS/Ziegler+18/Matson+18/Stauffer+18, 0 co-moving Gaia companions <=60").
  - Gaia DR3 neighbors <=30″: **None** (isolated).
- **Citizen Science & Global Indexes:** 0 hits in Planet Hunters Talk C5 (`DPH00019on`) / C6 (`DPH0001ff3`) + 37 general K2 threads, Zooniverse Talk (6 projects), OpenAlex, Crossref, DataCite, Zenodo, GitHub, and PHANTOM (70/70).

### 7. `EPIC 212694315` / `TIC 2558005` (Periodic, C6)
- **Aliases & Coords (Gaia DR3 J2016):** `EPIC 212694315`, `TIC 2558005`, `Gaia DR3 3618970577828498048`, `2MASS J13521709-0824026`, `AllWISE J135217.05-082403.0`, `UCAC4 408-059090` (`RA = 208.070974 deg`, `Dec = -8.400884 deg`).
- **Hypothesis (C6 Only; C16/17/18 Omitted):** C6 periodic P=36.50392363 d, T0=2389.913510.
- **Host Star (Static VizieR Gaia DR3 + TIC v8.2):** Field M-dwarf, `G = 15.812145`, `BP-RP = 2.547543`, `Tmag = 14.605`, `Kmag = 12.217`, `Plx = 6.9484 mas` (`d ~ 143.9 pc`), `pm = (-54.502, -26.732) mas/yr`, `Teff = 3402.0 K`, `Rad = 0.379 Rsun`, `Mass = 0.367 Msun`, `RUWE = 1.050`, `IPDfmp = 0`, `NSS = 0`, `VarFlag = NOT_AVAILABLE`.
- **SIMBAD:** Not present in SIMBAD (`0` entries, `0` refs).
- **K2 Survey Screening:** 0 hits across all verified C6 / C0–C10 historical and server-side `Camp=6`-filtered VizieR planet, candidate, single-transit, and EB catalogs.
- **Rotation & Variability:** Reinhold & Hekker (2020) C6: Prot=22.59+/-2.80 d, HPeak=0.40, Rvar=0.66%. 0 hits in VSX (300″), GCVS, ASAS-SN, ZTF, ATLAS, CRTS, Gaia DR3 `I/358`, and `Prsa+2022` (non-timing).
- **Multiplicity & Crowding:** `Rcont = 0.0091`. None (RUWE <= 1.09, IPDfmp=0, NSS=0, 0 hits in El-Badry+21/Kervella+22/WDS/Ziegler+18/Matson+18/Stauffer+18, 0 co-moving Gaia companions <=60").
  - Gaia DR3 neighbors <=30″ (all unrelated background/field stars): `Gaia 3618970577828498176` at `8.89″` (`G=18.81`, `dG=+2.99`, `dPM=56.68 mas/yr`, `Var=NOT_AVAILABLE`, `NSS=0`), `Gaia 3618970783986293632` at `26.02″` (`G=20.09`, `dG=+4.28`, `dPM=49.24 mas/yr`, `Var=NOT_AVAILABLE`, `NSS=0`).
- **Citizen Science & Global Indexes:** 0 hits in Planet Hunters Talk C5 (`DPH00019on`) / C6 (`DPH0001ff3`) + 37 general K2 threads, Zooniverse Talk (6 projects), OpenAlex, Crossref, DataCite, Zenodo, GitHub, and PHANTOM (70/70).

---

## Confirmed Nulls vs. Documented Coverage Gaps

### A. Confirmed Nulls (Verified Active / Positive-Controlled Channels)

| Channel | Scope, Positive Controls & Server-Side Holdout Filter | Outcome | Evidence File |
|---|---|---|---|
| **Planet Hunters Talk (C5 & C6)** | 98 `BPH0000007` board threads listed -> **39 C5/C6/general threads opened** (`DPH00019on` C5 K2 Finds: **525** unique `211xxxxxx` positive controls; `DPH0001ff3` C6 K2 Finds: **817** unique `212xxxxxx` positive controls); **12 reserved C16/17/18/overlap threads skipped** | **0 hits** (IDs, aliases, and C5/C6 epochs) | [04_planethunters_zooniverse_biblio.json](../data/04_planethunters_zooniverse_biblio.json), [05_deep_verify_gaps_and_controls.json](../data/05_deep_verify_gaps_and_controls.json) |
| **Zooniverse Talk API (`/searches`)** | 6 projects (`Exoplanet Explorers` 3757 [positive controls: `211913977` (2), `211945201` (3), `212587672` (2)], `Planet Hunters TESS` 7929, `Eclipsing Binary Patrol` 22939, `Planet Patrol` 12894, `SuperWASP` 6767, `NGTS` 11435); 0 API errors | **0 hits** across all 7 targets & aliases | [04_planethunters_zooniverse_biblio.json](../data/04_planethunters_zooniverse_biblio.json), [05b_verify_nulls_vs_gaps.json](../data/05b_verify_nulls_vs_gaps.json) |
| **VizieR Historical K2 C0–C10 & Single-Transit / EB Catalogs** | 13 `-out.max=0`-verified catalogs (120″ cone + exact EPIC): `Barros+2016` (C1–C6 PCs & EBs), `Kruse+2019` (C0–C8 PCs & EBs), `Petigura+2018` (C5–C8), `Mayo+2018` (C0–C10 PCs/FPs), `Livingston+2018` (C5–C8), `Zink+2020` (C5-only), `Dressing+2017`, `Vanderburg+2016`, `Crossfield+2016`, `LaCourse+2015`, `Foreman-Mackey+2016`, `Rizzuto+2017`, `Libralato+2016`; 0 HTTP errors | **0 candidate/EB hits**; explicit **`Np = 0`** for all 4 C5 targets (`T1, T2, T5, T6`) in `Zink+2020` | [02_vizier_readme_gate_and_k2_surveys.json](../data/02_vizier_readme_gate_and_k2_surveys.json), [05_deep_verify_gaps_and_controls.json](../data/05_deep_verify_gaps_and_controls.json), [05b_verify_nulls_vs_gaps.json](../data/05b_verify_nulls_vs_gaps.json) |
| **VizieR Multi-Campaign K2 Surveys (Server-Side Filtered)** | 10 `-out.max=0`-gated tables filtered strictly server-side (`Camp=5/6` or `CAMP=5/6`): `Dattilo+2019 table3`, `Zink+2021 table1`, `Hardegree-Ullman+2020 table1`, `Hardegree-Ullman+2025 table5/table7`, `Dressing+2019 J/AJ/158/87`; 0 HTTP errors | **0 candidate hits**; explicit **`Np = 0`** for `T2` in `Hardegree-Ullman+2025` (`Camp=5`) | [02b_vizier_multicamp_server_filtered.json](../data/02b_vizier_multicamp_server_filtered.json) |
| **SIMBAD TAP (Static IDs & Refs)** | Direct IDs + 180″ cones + `ident` + `h_link` + two-step `has_ref`/`ref` excluding C16/17/18 bibcodes | 5 targets absent (`0` refs); `T2` & `T6` have `2` refs each (SDSS/APOGEE DR17 only; **0 planet/EB refs**) | [01_ephem_simbad_static_aliases.json](../data/01_ephem_simbad_static_aliases.json), [05_deep_verify_gaps_and_controls.json](../data/05_deep_verify_gaps_and_controls.json) |
| **VSX, Variable, EB, Gaia DR3 Static (`I/355`, `I/358`, `I/357`), Rotation, Cluster & Multiplicity** | Live AAVSO VSX (300″) + 39 verified VizieR static non-RV tables (incl. `I/355/gaiadr3`, `I/358/veb,vclassre,vrm,vst,vpltrans,varisum`, `I/357/tbooc,tboeb,acc7,acc9,vimfl`, `Prsa+2022` non-timing, `Reinhold+2020` `Campaign=5/6`, `Ilin+2021` `Campaign=5/6`, `Rebull+17`, `Douglas+17/19`, `Stauffer+18`, `Cantat-Gaudin+18/20`, `Hunt+23`, `El-Badry+21`, `Kervella+22`, `WDS`, `Ziegler+18`, `Matson+18`, `Hardegree-Ullman+23`, `Pancino+26`); 0 HTTP errors | **0 EB, variable, cluster, or binary hits** on all 7 targets or neighbors <=60″; 1 C6 rotation hit (`T7`, `Prot = 22.59 ± 2.80 d`) | [03_var_eb_rot_multiplicity_vizier_vsx.json](../data/03_var_eb_rot_multiplicity_vizier_vsx.json), [05c_gaia_dr3_vizier_vpltrans_tbooc.json](../data/05c_gaia_dr3_vizier_vpltrans_tbooc.json) |
| **Global Bibliographic & Community Indexes** | OpenAlex, Crossref, DataCite, Zenodo, GitHub issues, PHANTOM (70/70), safe `./refs` & C5 `bib211` caches | **0 astronomy hits** (3 non-astronomy numeric collisions dismissed: Zenodo `21276947`, DataCite `2558005`, GitHub `mage-ai#1725`) | [04_planethunters_zooniverse_biblio.json](../data/04_planethunters_zooniverse_biblio.json), [05b_verify_nulls_vs_gaps.json](../data/05b_verify_nulls_vs_gaps.json) |

### B. Documented Coverage Gaps & Intentional Holdout Exclusions

1. **Historical Papers Not Archived in VizieR (verified absent via `-out.max=0`):** `Pope+2016` (`2016MNRAS.461.3399P`, K2 C5/C6 candidates & EBs — major gap for C5/C6 if not covered by parent's ExoFOP/NEA check), `Osborn+2016` (`2016MNRAS.457.2273O`), `LaCourse & Jacobs 2019` (`2019RNAAS...3...29L`), `Incha+2023` (Visual Survey Group), `Kristiansen+2022`, `Christiansen+2022` (Scaling K2 V), `Adams+2016` / `Adams+2021`, `Heller+2019`, `del Ser+2020`, `Mann+2017`, `Kawahara & Masuda 2019`.
2. **Blocked Public TAP Endpoint:** NASA Exoplanet Archive `k2pandc` TAP returned `HTTP 403` (WAF/anti-bot block; not bypassed per policy).
3. **Intentional Holdout Exclusions (Strict C16/C17/C18 & Timing Blindness):** All C16/C17/C18 surveys (`Yu+2018 J/AJ/156/78`, `Crossfield+2018 J/ApJS/239/5`, `de Leon+2021 J/MNRAS/508/195`, `Zink+2021 table2`, `Zinn+2022 J/ApJ/926/191`, `Dholakia+2020 J/AJ/159/187`, `Castro-González+2020/2022 K2-OjOS`, `Rampalli+2021`, `Santoni 2026 Zenodo 25024946`), multi-campaign subtables lacking a server-side campaign column (`J/ApJS/247/28/table3`, `J/AJ/159/211/table2`), TESS TCE timing tables (`ExoMiner++ J/AJ/170/287`), and 12 Planet Hunters C16/17/18/overlap threads (`DPH0001l71`, `DPH0001ici`, `DPH0001l84`, `DPH0001ien`, etc.) were intentionally skipped.
4. **Parent-Delegated / Policy-Excluded Channels:** `arxiv.org` (rate limit), `MAST`, `ExoFOP`, `ESA Gaia TAP` (including Gaia DR4), and unindexed private forums.
