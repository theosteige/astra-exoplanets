# Metadata-Only Archival Context & Priority Investigation: `EPIC 211407372` (`./bib372`)

- **Scope:** Metadata-only archival context, alias/neighbor/kinematics vetting, K2 Campaign 5 prior-disclosure check, ground-based historical static metadata, and C5 artifact / `LC 110421` / Channel 53 investigation for **`EPIC 211407372`** (`TIC 366399453`, `Gaia DR3 649234098348072448`, `2MASS J08243911+1145137`, `UCAC4 509-045751`, `APASS 41713399`). **No discovery, validation, or mission-success claim is made.**
- **Blinding & Compliance:** Executed exclusively inside `./bib372` (`source env.sh`, `python3 -B`, single worker, strictly relative paths, `<1 MB` disk used, `>12 GiB` free, `<700 MB` RAM, no git/subagents/external posting/credentials). **Fully blind to all later K2 campaigns (especially C18, and C6–C19) and all TESS exposures, predictions, calendars, and data.** Zero calls to `arxiv.org`, OpenAlex, ESA TAP, NASA Exoplanet Archive, ExoFOP, or MAST. Zero light curves, fluxes, images, spectra, cadence measurements, individual or cataloged RVs, or target/neighbor event series were accessed. All VizieR queries were zero-row `-meta.all` schema-gated (`./bib372/data/00_target_and_schemas.json`), restricted to explicit non-RV/non-TESS allowlists, and server-side filtered strictly to Campaign 5 where multi-campaign.

---

## Executive Summary

| Dimension | Finding | Archival Risk / Priority Note |
|---|---|---|
| **C5 Prior Planet / Transit Disclosures** | **0 published or citizen-science hits** on `EPIC 211407372` or any alias across C5-filtered K2 planet catalogs, SIMBAD, Planet Hunters `DPH00019on` (`651` C5 EPICs), non-TESS Zooniverse, K2-OjOS, Crossref, DataCite, Zenodo, and GitHub (2 sailing-analytics numeric collisions dismissed). Explicitly included in `Zink+2020` C5 search sample (`Np=0`) and `HU+2020` C5 stellar table (`Np=0`). | **NO PRIOR C5 DISCLOSURE FOUND** (subject to explicit non-VizieR/DS gaps below) |
| **Stellar, Multiplicity & Crowding** | Isolated single astrometric early/mid M dwarf (`d = 106.58 pc`, `G = 14.308`, `Kp = 14.411`, `Teff ≈ 3560–3720 K`, `R* ≈ 0.46 R_sun`, `M* ≈ 0.46 M_sun`). `RUWE = 1.018`, `epsi = 0.000`, `IPDfmp = 0`, `NSS = 0`. **0 Gaia neighbors `<20"`** (`TIC v8.2 Rcont = 0.0127`); only 2 faint background Gaia stars at `20.89"` (`G=19.59`) & `20.90"` (`G=17.12`), plus an ultra-faint SDSS DR16 source at `7.40"` (`r=23.08`, flux ratio `~4×10⁻⁴`, far too faint to produce a `1700 ppm` dip). **0 co-moving companions `<=300"`**, 0 WDS/El-Badry/Kervella hits. | **LOW** (very clean, isolated, astrometrically single) |
| **EB, Variability, Rotation & Activity** | **0 hits** in Gaia DR3 Vari (`I/358/*`, `180"`), AAVSO VSX (live + VizieR, `300"`), GCVS (`300"`), ASAS-SN (`180"`), ZTF Chen+2020 (`180"`), ZTF Arévalo+2026 (`60"`), ATLAS (`180"`), CRTS (`180"`), LINEAR (`180"`), NSVS (`180"`), SuperWASP Norton+2011 (`180"`), KELT (`120"`), MEarth (`60"`), HATNet (`180"`), C5 K2 rotation/flare catalogs (`Reinhold+20`, `Ilin+21`, `Raetz+20`, `Stelzer+16`, `Rebull+17`, `Douglas+17`, `Rampalli+21` C5-only), ROSAT 2RXS (`60"`), eROSITA eRASS1 (`30"`, live sky coverage verified), XMM 4XMM (`30"`), and SDSS West+2011 (`30"`). AllWISE `var = 110n` (low/non-variable IR). | **LOW** (no published EB, rotation period, or X-ray/flare activity flag; GALEX UV unverified due to mirror gap) |
| **Kinematics & Cluster Membership** | Field M dwarf (`l = 212.63°`, `b = +25.95°`, `pm = (-54.67, -50.25) mas/yr`, `v_tan = 37.4 km/s`; `8.78°` from Praesepe/M44 and `6.52°` from M67). **0 hits** in Cantat-Gaudin+18/20, Hunt & Reffert 2023, Godoy-Rivera+21, Long+23, Kounkel & Covey 2019, and BANYAN Sigma. | **LOW** (non-cluster field star) |
| **C5 Artifacts, `LC 110421` (`BKJD 2365.2214`), Ch 53 & `DPH00019on` (`EPIC 211732823`)** | Official K2 C5 DRN (DR7/DR31) lists two campaign-wide anomalies: an Argabrightening at `+38 d` (`BKJD ~2344.6`, `LC ~109412`) and a CME-attributed dark-level increase at `+55.5 d` lasting `~1 d` (`BKJD ~2362.1–2363.1`, `LC ~110268–110317`, i.e., **~2–3 d prior** to `LC 110421` / `BKJD 2365.2214`). EVEREST C5 LC breakpoint is at `LC 109326` (`+36.3 d`). No published C5 bad-LC cadence list specifically flags `LC 110421` in KeplerGO DRN, EVEREST, or K2SC. **However**, Planet Hunters `DPH00019on` explicitly notes a `~2.5 h`, `~700 ppm` dip at **`BKJD 2365.2`** on **`EPIC 211732823`** — a bright (`Kp=11.966`) star **`5.47°` away** on a completely different detector channel (**Channel 44** vs target **Channel 53**). | **MODERATE ATTENTION FLAG** (independent ~2.5 h dip at ~2365.2 BKJD on a distant Channel 44 star warrants verifying spacecraft-wide thruster/pointing/rolling-band/quality context at `LC 110421` in downstream vetting without relying on this metadata audit) |

---

## 1. Identifiers, Aliases & Static Stellar Context

- **Primary & Cross-Catalog Aliases** (`./bib372/data/01_simbad_audit.json`, `./bib372/data/02_vizier_c5_gaia_var_audit.json`, `./bib372/data/04b_micro_verify_go_ch53_zenodo.json`):
  - `EPIC 211407372` | `TIC 366399453` | `Gaia DR3 649234098348072448` (`Gaia DR2 649234098348072448`)
  - `2MASS J08243911+1145137` | `UCAC4 509-045751` (SIMBAD `main_id`, `otype = PM*`) | `APASS 41713399`
  - **Newly cataloged aliases:** **`AP J08243911+1145137`** (APOGEE-2), **`WISE J082439.08+114513.3`** / **`AllWISE J082439.07+114513.2`**, **`USNO-B1.0 1017-0159751`**, **`SDSS objID 1237667782272942313`**
- **SIMBAD (`simbad.harvard.edu`, live verified on `K2-95`):** `EPIC 211407372` and `TIC 366399453` are **absent** from SIMBAD `ident`. Only **2 references** exist (0 redacted): `2022ApJS..259...35A` (SDSS DR17) and `2022AJ....163..152S` (Sprague+2022, *APOGEE Net*). Zero planet, transit, EB, or variability citations. *(Per policy, zero APOGEE/SDSS spectra or RVs were accessed.)*
- **Static Astrometry & Photometry (no RVs):**
  - Gaia DR3 (`I/355/gaiadr3`): `RA_ICRS = 126.1627208°`, `DE_ICRS = +11.7535985°` (J2016.0; J2000 `126.162975°, +11.753806°`), `Plx = 9.3779 ± 0.0234 mas` (`Dist = 106.58 pc`), `pmRA = -54.667`, `pmDE = -50.253 mas/yr`, `G = 14.3078`, `BP-RP = 2.2169`, `RUWE = 1.018`, `epsi = 0.000`, `IPDfmp = 0`, `IPDgofha = 0.0313`, `VarFlag = NOT_AVAILABLE`, `NSS = 0`, `Teff = 3720 K`, `logg = 4.748`, `[Fe/H] = -0.070`.
  - TIC v8.2 (`IV/39/tic82`): `Tmag = 13.226`, `Gmag = 14.327`, `J = 11.874`, `H = 11.247`, `K = 11.049`, `Teff = 3603 K`, `Rad = 0.460 R_sun`, `Mass = 0.457 M_sun`, `Lum = 0.0321 L_sun`, **`Rcont = 0.0127`**.
  - Photometry: `2MASS` (`Qflg = AAA`), `AllWISE` (`W1=10.915`, `W2=10.836`, `W3=10.760`, `W4=8.994`, `ccf=0000`, `var=110n`), `APASS DR9` (`B=16.761`, `V=15.264`, `g'=15.965`, `r'=14.685`, `i'=13.694`, `nobs=4`), `SDSS DR16` clean (`u=18.640`, `g=16.054`, `r=14.626`, `i=14.024`, `z=13.135`, `class=6`).
  - Official K2 C5 Guest Observer Programs (`./bib372/data/03b_c5_drn_ch53_and_cadence110421.json`, `./bib372/data/04b_micro_verify_go_ch53_zenodo.json`): proposed in `K2Campaign5targets.csv` under **`GO5006_LC`** (Schlieder, *K2 M Dwarf Project*), **`GO5011_LC`** (Beichman, *Bright M Dwarf Planets*), **`GO5020_LC`** (Stello, *Galactic Archaeology*), and **`GO5060_LC`** (Coughlin).
- **Kinematics (no RV):** Galactic `(l, b) = (212.633°, +25.950°)`, `(pml*cosb, pmb) = (+22.925, -70.709) mas/yr`, tangential speed `v_tan = 37.4 km/s`, `8.78°` from M44 (Praesepe) and `6.52°` from M67. Zero cluster or moving-group hits.

---

## 2. Neighbor & Multiplicity Vetting

- **Gaia DR3 (`I/355/gaiadr3`, `./bib372/data/02_vizier_c5_gaia_var_audit.json`):**
  - **0 Gaia DR3 sources within `20"`**; **2 faint background neighbors within `30"`** (`10` within `60"`):
    1. `Gaia DR3 649234094051304704` at **`20.89"`** (`G = 19.59`, `dG = +5.28`, `Plx = 1.35 mas`, `pm = (-1.77, -4.28)`, `RUWE = 1.036`, non-var/non-NSS).
    2. `Gaia DR3 649234098348073088` at **`20.90"`** (`G = 17.12`, `dG = +2.81`, `Plx = 1.08 mas`, `pm = (-9.16, -11.60)`, `RUWE = 0.985`, non-var/non-NSS).
  - **0 co-moving Gaia DR3 companions within `300"`** (`|dPlx| <= 2.5 mas`, `dPM <= 15 mas/yr`).
- **SDSS DR16 (`V/154/sdss16`, `./bib372/data/04b_micro_verify_go_ch53_zenodo.json`):** One ultra-faint clean point source `1237667782272942314` at **`7.40"`** (`g = 24.48`, `r = 23.08`, `i = 22.23`, `z = 22.91`; `dr ≈ +8.45 mag`, flux contribution `~4×10⁻⁴`, unable to cause a `1700 ppm` event even for total eclipse).
- **SIMBAD `180"` cone (`./bib372/data/01_simbad_audit.json`):** 3 unrelated sources — `SDSS J082435.91+114530.8` (`G`, `49.49"`), `UCAC4 509-045753` (`*`, `80.64"`), and `2MASS J08243076+1143355` (`AB?`, `155.91"`).
- **Multiplicity & High-Res Imaging Metadata:** **0 hits** in Gaia DR3 NSS (`I/357/tbooc`, `tboeb`, `tbosb1`), El-Badry+2021 (`J/MNRAS/506/2269`), Kervella+2022 (`J/A+A/657/A7/tablea3`), WDS (`B/wds/wds`), Dressing+2017/2019 AO/speckle (`J/AJ/154/207`, `J/AJ/158/87`), and Matson+2018 C5 speckle (`J/AJ/156/259/table1`, `K2C=5`).

---

## 3. K2 Campaign 5 Prior Disclosures, Ground-Based Variability & Literature

- **K2 C5 Surveys (server-side filtered strictly to Campaign 5; `./bib372/data/02_vizier_c5_gaia_var_audit.json`, `./bib372/data/03_c5_artifacts_ph_and_table_gaps.json`):**
  - **`Zink+2020` (`J/AJ/159/154/table1`, C5-only):** `EPIC 211407372` was in the searched C5 stellar sample with **`Np = 0`** (quiet C5 noise: `CDPP10 = 384 ppm`, `CDPP20 = 286 ppm`, `CDPP30 = 253 ppm`, `CDPP50 = 210 ppm`). **0 rows** in `table3` (C5 planet candidates).
  - **`HU+2020` (`J/ApJS/247/28/table1`, `Camp=5`):** `EPIC 211407372` listed with **`Np = 0`** (`Teff = 3560 K`, `Rstar = 0.461 R_sun`, `Mstar = 0.460 M_sun`, `Kpmag = 14.411`). **0 rows** in `table3`.
  - **0 candidate/rotation/flare hits** (verified by cone + exact EPIC ID) in `Barros+16`, `Petigura+18` (`Camp=5`), `Mayo+18`, `Livingston+18` (`Field=5`, `table5` excluded), `Kruse+19` (`C=5`), `Zink+21` (`CAMP=5`, `table2` excluded), `Dattilo+19` (`Camp=5`), `Dressing+17/19` (`Camp=5`), `HU+25` (`Camp=5`), `Rizzuto+17`, `Libralato+16`, `Rebull+17` (`table12` RVs excluded), `Douglas+17`, `Rampalli+21` (`C5*` cols only), `Stauffer+18`, `Reinhold & Hekker 2020` (`Campaign=5`), `Ilin+21` (`Campaign=5`), `Raetz+20` (`Campaign=5`), and `Stelzer+16` (`Campaign=5`).
- **Ground-Based Variability & X-Ray/Activity Metadata (static only, no time series/spectra/RVs):**
  - **0 hits** in live AAVSO VSX (`300"`), VizieR VSX (`300"`), GCVS (`300"`), ASAS-SN (`180"`), ZTF Chen+2020 (`180"`), ZTF Arévalo+2026 (`60"`), ATLAS (`180"`), CRTS (`180"`), LINEAR (`180"`), NSVS (`180"`), SuperWASP Norton+2011 (`180"`), KELT (`120"`), MEarth (`60"`), HATNet (`180"`), Gaia DR3 Vari (`180"`), ROSAT 2RXS (`60"`), eROSITA eRASS1 (`30"`, live sky coverage confirmed with 2 sources in `600"`), XMM 4XMM-DR13 (`30"`), and SDSS West+2011 M-dwarf activity (`30"`).
- **Citizen Science, PDF & Bibliographic Repositories (`./bib372/data/03_c5_artifacts_ph_and_table_gaps.json`, `./bib372/data/04_literature_zooniverse_ds_and_ch53.json`, `./bib372/data/04b_micro_verify_go_ch53_zenodo.json`):**
  - **Planet Hunters Talk (`BPH0000007`):** 17 C5/general threads scanned (16 later-campaign threads skipped); **`DPH00019on`** ("C5 K2 Finds", `651` unique C5 EPICs) has **0 hits** for `EPIC 211407372` or any alias.
  - **Non-TESS Zooniverse Talk:** **0 hits** across `Exoplanet Explorers` (project 3757, positive control `211916756` = 3 hits), `SuperWASP` (6767), and `NGTS` (11435). *(TESS Zooniverse projects strictly excluded.)*
  - **K2-OjOS published PDF** (Castro-González+2022, `37` unique positive-control EPICs extracted; temp PDF deleted immediately): **0 hits**.
  - **Crossref, DataCite & Zenodo:** **0 exact hits** across all target aliases (live positive control `K2-95` / `211916756`: Crossref `5`, DataCite `8`, Zenodo `7`).
  - **GitHub public issues:** 2 numeric collisions on `211407372` in `eclipse-sailing-analytics/sailing-analytics#5745` (and mirror repo) — non-astronomy sailing-wind import bug, dismissed.

---

## 4. K2 Campaign 5 Artifacts, `LC 110421` (`BKJD 2365.2214`), Channel 53 & `DPH00019on` (`EPIC 211732823`)

1. **Official K2 C5 Timeline & Data Release Notes (`DR7` & `DR31`; `./bib372/data/03b_c5_drn_ch53_and_cadence110421.json`):**
   - C5 span: **LC `107552`** (`2015-04-27 02:18:12 UTC`, `BKJD ~2306.60`) through **LC `111214`** (`2015-07-10 22:39:44 UTC`, `BKJD ~2381.45`; `74.85 d`, `3663` LC cadences). Target event `BKJD 2365.2214` / `LC 110421` (`2015-06-24 ~17:19 UTC`) is `+58.62 d` into C5.
   - **Documented C5 DRN Anomalies:**
     - *Argabrightening:* `+38 d` into C5 (`BKJD ~2344.6`, `LC ~109412`, bit 13 flagged) — **~20.6 d before** `LC 110421`.
     - *CME dark-level anomaly:* `+55.5 d` into C5, lasting `~1 d` (`BKJD ~2362.1–2363.1`, `LC ~110268–110317`, `~4000 e-/cadence` median dark increase) — **~2–3 d before** `LC 110421`.
     - *Reprocessed DR31 short-cadence pixel-calibration bug:* affects 74 SC targets only; DRN states *"Long cadence data is unaffected"*, and neither `211407372` nor `211732823` is in the bad SC list.
   - **EVEREST (`rodluger/everest` `k2.py`):** C5 LC breakpoint is `[1774]` (0-indexed -> `LC 109326`, `BKJD ~2342.8`, ~22.4 d prior); `bad_bits = [1..9, 11..14, 16, 17]`. No hardcoded bad-cadence mask specifically flagging `LC 110421` was found in `rodluger/everest`, `KeplerGO/KeplerScienceWebsite`, or `lightkurve`.
2. **Channel 53 Context:** From `rodluger/everest` static `c05.stars`, `EPIC 211407372` lies on **Channel 53** (`Module 16, Output 1` in Kepler's 84-channel focal plane; rolling-band noise is a known generic Kepler/K2 CCD additive background effect documented in `KeplerGO` `2018-lightkurve-rolling-bands.md` and `KSCI-19033`, best vetted on pixels/apertures outside this metadata-only audit).
3. **`DPH00019on` Comparison Star `EPIC 211732823` (`~2365.2 BKJD`):**
   - Exact `DPH00019on` text (`./bib372/data/03_c5_artifacts_ph_and_table_gaps.json`): *"EPIC 211732823 Maybe long transit at BKJD 2311.3, depth 0.0007, duration 18 hours, **another short one at BKJD 2365.2, depth 0.0007, duration about 2.5 hours.**"*
   - Static metadata (`K2Campaign5targets.csv`, `c05.stars`, `Zink+2020 table1`): `RA(J2000) = 129.19667°`, `Dec(J2000) = +16.36603°`, `Kp = 11.966`, **`Channel 44`** (vs `Channel 53`), GO proposals `GO5007/5029/5033`, `Zink+2020 Np = 0`, 0 hits in C5 planet catalogs/SIMBAD/Crossref/DataCite/Zooniverse.
   - **Separation:** **`5.4706°` (`19,694"`)** on a different CCD module/channel — ruling out direct optical blend, ghosting, or shared-channel crosstalk between the two stars. However, the near-simultaneity (`BKJD ~2365.2` vs `2365.2214`) and matching `~2.5 h` duration across two distant channels is a concrete archival priority flag for downstream spacecraft-wide systematic/thruster/coarse-point/quality-bit checks at `LC 110421`. *(Also note: `DPH00019on` logs frequent C5 ecliptic asteroid crossings across unrelated stars at many epochs.)*

---

## 5. Live Positive Controls & Mirror / Search-Gap Verification

| Service / Mirror | Probe / Positive Control | Observed Result | Status |
|---|---|---|---|
| **CfA VizieR (`vizier.cfa.harvard.edu`)** | `K2-95` (`211916756`) & `K2-34` (`212110888`) across C5 catalogs; `eRASS1 600"` | Recovered across `Zink+20/21`, `Kruse+19`, `HU+20/25`, `Barros+16`, `Dattilo+19`, `Rizzuto+17`, `Rampalli+21`, `Reinhold+20`, `GaiaDR3`; `eRASS1 600"` = 2 rows | **PASS (LIVE)** |
| **CDS Strasbourg VizieR (`vizier.cds.unistra.fr`, `vizier.u-strasbg.fr`, `cdsarc.cds.unistra.fr`, `tapvizier.cds.unistra.fr`)** | `K2-95` in `J/AJ/159/154` | HTTP `404` on `/viz-bin/asu-tsv` & `cdsarc`; `tapvizier` timed out (`18.2 s`) | **UNAVAILABLE / GAP** |
| **SIMBAD TAP (`simbad.harvard.edu` vs `simbad.cds.unistra.fr`)** | `K2-95` (`EPIC 211916756`) | Harvard mirror LIVE (`200`, `oid=1091045`, `77` clean refs); CDS Strasbourg `404` | **PASS (CfA LIVE)** |
| **Crossref / DataCite / Zenodo (25 s)** | `K2-95` / `211916756` | Crossref `5`, DataCite `8`, Zenodo `7` | **PASS (LIVE)** |
| **Planet Hunters `DPH00019on` & K2-OjOS PDF** | Unique C5 / K2 EPIC extraction | `DPH00019on`: `651` C5 EPICs; K2-OjOS PDF: `37` EPICs | **PASS (LIVE)** |
| **Non-TESS Zooniverse (`Exoplanet Explorers` 3757)** | `211916756` (`K2-95`) | `3` hits (`status=200`) | **PASS (LIVE)** |
| **ADS API / Semantic Scholar / Europe PMC / DASCH** | Unauthenticated probes (no credentials, refusals respected) | ADS API: `401` (auth required); Semantic Scholar: `200` on `K2-95`, `429` on next query (respected); Europe PMC: `status=0`/no hitCount; DASCH homepage `200` (not queried for plate LCs) | **LOGGED GAPS** |

---

## 6. Explicit Known Gaps

1. **Intentional policy exclusions (tested separately by parent or blind-protected):** `arxiv.org`, OpenAlex, ESA TAP, NASA Exoplanet Archive, ExoFOP, MAST, all later K2 campaigns (`C6–C19`, especially `C18`), all TESS exposures/predictions/calendars/data/catalogs, and all light curves, fluxes, images, spectra, cadence measurements, individual or cataloged RVs (including SDSS DR17 / APOGEE-2), and target/neighbor event series.
2. **Non-VizieR C5 catalogs (not hosted on CfA VizieR):** `Pope+2016` (`J/MNRAS/461/3399` C5–C6), `Adams+2016/2021` USP (`J/AJ/152/47`, `J/PSJ/2/152`), `Mann+2017` Praesepe (`J/AJ/153/64`), `Hirano+2018` (`J/AJ/155/127`), `Heller+2019` TLS (`J/A+A/625/A31`), `Christiansen+2022` (`J/AJ/163/244`), `Osborn+2016` (`J/MNRAS/457/2273`), `Foreman-Mackey+2015` (`J/ApJ/806/215`), `LaCourse & Jacobs 2019`, and `Incha+2023` VSG. Indirectly checked via SIMBAD, Crossref, DataCite, Zenodo, and Planet Hunters `DPH00019on`, but full table text requires parent ADS/SciX/NEA/publisher checks.
3. **CDS Strasbourg / large-catalog mirror gaps:** Because CDS Strasbourg VizieR/TAP endpoints returned `404`/timeout during this session and CfA VizieR does not serve certain billion-row catalogs (`II/335/galex_ais`, `II/312/ais`, `II/349/ps1`, `II/365/catwise`, `I/345/gaia2`), GALEX UV excess, Pan-STARRS DR1, and CatWISE2020 were not live-verified (`GALEX 600"` positive control returned `0` rows).
4. **Unauthenticated DS / full-text search gaps:** NASA ADS API requires an auth token (`401` respected), Semantic Scholar rate-limited unauthenticated queries after 1 call (`429` respected), and Europe PMC returned no live JSON count; full-text literature coverage of non-VizieR tables remains a gap to be covered by the parent's authenticated ADS/SciX & Exoplanet Archive checks.
5. **Channel 53 rolling-band & cadence-level quality flags:** Static documentation confirms `EPIC 211407372` is on Channel 53 (`Mod 16.1`) and no C5 DRN/EVEREST published bad-cadence list flags `LC 110421`, but per-cadence spacecraft quality flags and rolling-band diagnostics at `LC 110421` (`BKJD 2365.2214`) are outside this metadata-only boundary.

---

## 7. Relative Path Receipts & Scripts

- `./bib372/scripts/00_target_and_schema_gate.py` -> `./bib372/data/00_target_and_schemas.json`
- `./bib372/scripts/01_simbad_audit.py` -> `./bib372/data/01_simbad_audit.json`
- `./bib372/scripts/02_vizier_c5_gaia_var_audit.py` -> `./bib372/data/02_vizier_c5_gaia_var_audit.json`
- `./bib372/scripts/03_c5_artifacts_ph_and_table_gaps.py` -> `./bib372/data/03_c5_artifacts_ph_and_table_gaps.json`
- `./bib372/scripts/03b_c5_drn_ch53_and_cadence110421.py` -> `./bib372/data/03b_c5_drn_ch53_and_cadence110421.json`
- `./bib372/scripts/04_literature_zooniverse_ds_and_ch53.py` -> `./bib372/data/04_literature_zooniverse_ds_and_ch53.json`
- `./bib372/scripts/04b_micro_verify_go_ch53_zenodo.py` -> `./bib372/data/04b_micro_verify_go_ch53_zenodo.json`
- `./bib372/scripts/99_verify_and_manifest.py` -> `./bib372/reports/audit_summary.json`, `./bib372/reports/SHA256SUMS.txt`, `./bib372/reports/manifest_sha256.json`
- Read-only input (single static `EPIC 211407372` row only): `./k2/design/fill/sample.csv`
