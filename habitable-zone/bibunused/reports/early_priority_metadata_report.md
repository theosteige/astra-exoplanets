# Independent Early-Priority Metadata Check (`./bibunused`)

- **Scope:** Independent static-metadata prior-art, alias, neighbor, period-alias, rotation/EB/binary, citizen-science, and novel-catalog audit for 3 K2 targets (`EPIC 213844354`, `EPIC 245940514`, `EPIC 205961768`). **No discovery or statistical validation claims.**
- **Blinding & Compliance:** Strictly under `./bibunused`; single worker (`python3 -B`); no git, external messages, child agents, or edits to existing files; no absolute private paths. **Zero access** to light curves, flux, images, pixels, RVs, individual epochs/timestamps, TESS/K2 coverage or timing tables, later-campaign or 19-day protected-interval (C19) measurements, ESA TAP, ExoFOP, MAST, `arxiv.org`, or OpenAlex (cooldown). All VizieR queries were preceded by zero-row `-meta` / `-meta.all` schema checks (`./bibunused/data/00_targets_and_schemas.json`, `./bibunused/data/00b_subtable_schemas.json`), restricted to explicit non-epoch/non-RV/non-coverage `-out` allowlists, and server-side filtered to each target's primary campaign (`C7`, `C12`, `C3`). All event timestamps (including VSX epochs and forum glitch times) were redacted.

---

## Executive Summary Table

| Target | Primary IDs & SIMBAD Aliases | Candidate `(P [d], R [R_earth])` | Direct Published Planet-Period Conflict? | Prior-Art / Variability / EB / Neighbor Flags | Overall Risk |
|---|---|---|---|---|---|
| **T1** (`C7`) | `EPIC 213844354`, `TIC 169683404`, `Gaia DR3 6765045873182592256`, `2MASS J19334255-2806252`, `WISEA J193342.60-280626.4` | `10.443591 d`, `1.509 R_e` | **NO** | 0 planet/EB/var/citizen-sci/novel hits. Single astrometric M dwarf (`RUWE=0.999`, `NSS=0`, `d=53.7 pc`). **Crowded Sgr field**: 11 Gaia background neighbors `<=30"` (closest `6.51"`, `dG=+3.45`), `Rcont=0.1030`. 0 neighbor period-alias matches `<=300"`. | **LOW-MODERATE** (crowding only) |
| **T2** (`C12`) | `EPIC 245940514`, `TIC 49710644`, `Gaia DR3 2436606380916952704`, **`LP 762-78`**, **`NLTT 56981`**, `2MASS J23283383-1112007` | `15.721180 d`, `1.805 R_e` | **NO** | 0 planet/EB/var/citizen-sci/novel hits. Single astrometric high-PM M dwarf (`RUWE=1.048`, `IPDfmp=0`, `NSS=0`, `d=75.7 pc`). ZTF Arévalo+2026 `nonvar-star` (`p=0.547`). **Isolated**: 0 Gaia neighbors `<=30"`, `Rcont=0.0012`. 0 neighbor period-alias matches `<=300"`. | **LOW** (cleanest target) |
| **T3** (`C3`) | `EPIC 205961768`, `TIC 240625745`, `Gaia DR3 2596630265296144384`, **`SIPS J2237-1559`**, **`AP J22371271-1559139`**, `2MASS J22371271-1559139` | `8.292694 d`, `2.323 R_e` | **NO published planet period**, **YES prior EB-candidate flag** | **1) Planet Hunters Talk `DPH0000nvq` ("C3 K2 Finds", Martti_Holst_Kristiansen):** `EPIC 205961768` explicitly listed under **`Eclipsing Binary Candidates:`** (no period stated; timestamps redacted). **2) Armstrong+2016 (`J/MNRAS/456/2260/table5,6,7`, C3) & AAVSO VSX OID `691025`:** published periodic variable (`Class=OTHPER`, `POTHPER=0.915`, `PEB=0.040`; VSX `Type=VAR`), **`Per1=0.768461 d`**, `Amp=3.23%` (`0.032 Kp`, `Per2=13.30–13.83 d`; non-harmonic to `P=8.2927 d`, `P/Per1=10.79`). **3)** Faint background Gaia neighbor at `5.40"` (`dG=+3.34`), `Rcont=0.0418`. | **HIGH** (prior citizen-sci EB flag + 3.2% fast rotator) |

---

## Per-Target Detailed Findings

### 1. `T1_213844354` — `EPIC 213844354` / `TIC 169683404` (K2 Campaign 7)
- **Identifiers & Aliases:** `EPIC 213844354`, `TIC 169683404`, `Gaia DR3 6765045873182592256`, `2MASS J19334255-2806252`, `WISEA J193342.60-280626.4`. Period aliases checked: `P=10.443591`, `P/2=5.221795`, `P/3=3.481197`, `P/4=2.610898`, `P/5=2.088718`, `P/6=1.740598`, `2P=20.887181`, `3P=31.330772`, `2P/3=6.962394`, `3P/2=15.665386 d` (`./bibunused/data/00_targets_and_schemas.json`).
- **SIMBAD (`./bibunused/data/01_simbad_audit.json`):** `main_id = Gaia DR3 6765045873182592256`, `otype = PM*`, 1 reference (`2021A&A...649A...6G`, Gaia Catalogue of Nearby Stars). Zero planet, transit, EB, or variability references.
- **Static Stellar, Astrometry & Multiplicity (`./bibunused/data/02_vizier_vsx_audit.json`, `./bibunused/data/04_deep_verify_and_controls.json`):**
  - Gaia DR3 (`I/355/gaiadr3`): `G=15.705`, `BP-RP=3.225`, `Plx=18.632±0.040 mas` (`d=53.7 pc`), `pmRA=+66.84`, `pmDE=-107.33 mas/yr`, `RUWE=0.999`, `IPDfmp=1`, `VarFlag=NOT_AVAILABLE`, `NSS=0`.
  - TIC v8.2 (`IV/39/tic82`): `Tmag=14.298`, `Kmag=11.607`, `Teff=3069 K`, `Rad=0.213 R_sun`, `Mass=0.182 M_sun`, **`Rcont=0.1030`**. Also in Bioverse nearby-star catalog (`J/AJ/165/267/table1`, `Teff=3133 K`, `Rad=0.214 R_sun`, `Mass=0.181 M_sun`, `Dist=53.67 pc`) and Huber+2016 EPIC (`J/ApJS/224/2/table5`).
  - Binary/CPM catalogs: 0 hits in Gaia DR3 NSS (`I/357/tbooc`, `tboeb`) and El-Badry+2021 (`J/MNRAS/506/2269`); in Kervella+2022 (`J/A+A/657/A7/tablea3`) listed only as parent (`T=1`) with **0** bound CPM companions (`./bibunused/data/04_deep_verify_and_controls.json`).
- **K2 / TESS / Variability / Citizen Science / Literature / Novel Catalogs:**
  - **0 hits** in C7-filtered K2 planet/rotation/flare surveys (Kruse+19, Petigura+18, Mayo+18, Livingston+18, Dressing+17/19, Dattilo+19, HU+20, Zink+21, HU+25, Reinhold+20, Ilin+21, K2-OjOS), Gaia DR3 Vari (`I/358/*`), VSX, GCVS, ASAS-SN, ZTF, ATLAS, CRTS, Prsa+22 TESS EB, Guerrero+21 TOI, Olmschenk+21, Montalto+20, ExoMiner++ (`J/AJ/170/287`), Planet Hunters C7 (`DPH0001fj3`, 246 positive-control `213x` EPICs), Zooniverse (6 projects), Zenodo/PHANTOM, Crossref, DataCite, Skydex, Exofinder, and H Company.
  - Dismissed non-astronomy numeric collision: GitHub `oppia/oppia#16630` (UI bug report).
- **Neighbors & Period-Alias Cross-Check (`<=300"`):**
  - 11 Gaia DR3 background neighbors within `30"` (0 co-moving within `60"`), closest at `6.51"` (`Gaia DR3 6765045903245694848`, `G=19.15`, `dG=+3.45`, non-var/non-NSS) and `13.71"` (`G=20.22`, `dG=+4.51`).
  - Variable/EB neighbors `<=300"`: `Gaia DR3 6765057688635996288` (`E`, `sep=119.2"`, `P=0.298098 d`), `ASASSN-V J193343.66-280925.7` (`EB`, `sep=181.0"`, `P=1.3959 d`), `ASASSN-V J193358.25-280249.0` (`SR`, `sep=299.9"`, `P=88.17 d`), `Gaia DR3 6765057761652071296` (`ROT`, no VSX period). **Zero period-alias matches** (closest `>=19.8%` off).

### 2. `T2_245940514` — `EPIC 245940514` / `TIC 49710644` (K2 Campaign 12)
- **Identifiers & Aliases:** `EPIC 245940514`, `TIC 49710644`, `Gaia DR3 2436606380916952704`, `Gaia DR2 2436606380916952704`, **`LP 762-78`**, **`NLTT 56981`**, `2MASS J23283383-1112007`. Period aliases checked: `P=15.721180`, `P/2=7.860590`, `P/3=5.240393`, `P/4=3.930295`, `P/5=3.144236`, `P/6=2.620197`, `2P=31.442360`, `3P=47.163540`, `2P/3=10.480787`, `3P/2=23.581770 d`.
- **SIMBAD (`./bibunused/data/01_simbad_audit.json`):** `main_id = LP 762-78`, `otype = PM*`, 4 references (`2023AJ....165..267H` Bioverse, `2021A&A...649A...6G` GCNS, `2003ApJ...582.1011S` Salim & Gould, `1995yCat.1098....0L` NLTT). Zero planet, transit, EB, or variability references.
- **Static Stellar, Astrometry & Multiplicity (`./bibunused/data/02_vizier_vsx_audit.json`, `./bibunused/data/04_deep_verify_and_controls.json`):**
  - Gaia DR3 (`I/355/gaiadr3`): `G=15.376`, `BP-RP=2.880`, `Plx=13.205 mas` (`d=75.7 pc`), `RUWE=1.048`, `IPDfmp=0`, `VarFlag=NOT_AVAILABLE`, `NSS=0`.
  - TIC v8.2 (`IV/39/tic82`): `Tmag=14.077`, `Teff=3235 K`, `Rad=0.290 R_sun`, `Mass=0.266 M_sun`, **`Rcont=0.0012`**. Bioverse (`J/AJ/165/267/table1`): `Teff=3246 K`, `Rad=0.294 R_sun`, `Mass=0.270 M_sun`, `Dist=75.73 pc`.
  - Binary/CPM catalogs: Gaia DR3 NSS (`I/357/tbooc`, `tboeb`) cleanly re-verified as **0 rows** on both source ID and `60"` cone (resolving Step 2 CDS VOTable glitch; `./bibunused/data/04_deep_verify_and_controls.json`); El-Badry+2021 0 hits; Kervella+2022 (`J/A+A/657/A7/tablea3`) parent-only (`T=1`, **0** bound CPM companions).
- **K2 / TESS / Variability / Citizen Science / Literature / Novel Catalogs:**
  - **0 hits** across all C12-filtered K2 surveys (Dattilo+19, Dressing+19, HU+20, Zink+21, HU+25, Reinhold+20, Ilin+21, K2-OjOS), Gaia DR3 Vari (`I/358/*`), VSX, GCVS, ASAS-SN, ZTF Chen+20, ATLAS, CRTS, Prsa+22 TESS EB, Guerrero+21 TOI, Olmschenk+21, Montalto+20, ExoMiner++, Planet Hunters C12 (`DPH0001ie0`, 101 positive-control `245x` EPICs), Zooniverse (6 projects), Zenodo/PHANTOM, Crossref, DataCite, GitHub (0 hits), Skydex, Exofinder, and H Company.
  - ZTF Arévalo+2026 (`J/A+A/705/A247/catalog`, `sep=3.69"`, offset consistent with high proper motion): classified **`nonvar-star`** (`predClassProb=0.547`, `Std=0.030`).
- **Neighbors & Period-Alias Cross-Check (`<=300"`):**
  - **0 Gaia DR3 neighbors within `30"`** and **0 co-moving neighbors within `60"`**.
  - Variable neighbors `<=300"`: `CSS_J232838.7-111456` (`RRAB`, `sep=189.5"`, `P=0.48614 d`), ATLAS `J352.1635-11.1752` (`sep=120.3"`, `P=0.557222 d`), `Gaia DR3 2436606522651316096` (`RS`, no VSX period). **Zero period-alias matches** (closest `>=78.7%` off).

### 3. `T3_205961768` — `EPIC 205961768` / `TIC 240625745` (K2 Campaign 3)
- **Identifiers & Aliases:** `EPIC 205961768`, `TIC 240625745`, `Gaia DR3 2596630265296144384`, `Gaia DR2 2596630265296144384`, **`SIPS J2237-1559`**, **`AP J22371271-1559139`**, `2MASS J22371271-1559139`. Period aliases checked: `P=8.292694`, `P/2=4.146347`, `P/3=2.764231`, `P/4=2.073174`, `P/5=1.658539`, `P/6=1.382116`, `2P=16.585388`, `3P=24.878083`, `2P/3=5.528463`, `3P/2=12.439041 d`.
- **SIMBAD (`./bibunused/data/01_simbad_audit.json`):** `main_id = SIPS J2237-1559`, `otype = PM*`, 3 references (`2022ApJS..259...35A` SDSS DR17, `2021A&A...649A...6G` GCNS, `2007A&A...468..163D` SIPS II). Zero planet or EB SIMBAD references.
- **PRIORITY / PRIOR-ART FLAGS FOUND:**
  1. **Citizen Science — Planet Hunters Talk `DPH0000nvq` ("C3 K2 Finds", post by `Martti_Holst_Kristiansen`):** `EPIC 205961768` is **explicitly listed under `Eclipsing Binary Candidates:`** (`./bibunused/data/04b_micro_verify.json`). No period is stated in that thread (all thread glitch timestamps redacted). This represents a **direct prior public citizen-science classification of the exact target as an EB candidate** (not a planet-period claim, but a high-priority false-positive/EB prior flag).
  2. **Published Variability Catalogs — Armstrong et al. (2016) (`J/MNRAS/456/2260/table5,6,7`, C3) & AAVSO VSX OID `691025`:**
     - `J/MNRAS/456/2260/table5`: **`Per1 = 0.768461 d`**, `Per2 = 13.300284 d`, `Per3 = 0.818479 d`, `Amplitude = 0.032317` (~3.23%).
     - `J/MNRAS/456/2260/table6`: **`Class = OTHPER`** (`POTHPER = 0.9152`, `PEB = 0.0399`, `PEA = 0.0039`, `PNoise = 0.0169`, `Anomaly = 0.1029`).
     - `J/MNRAS/456/2260/table7`: **`Per1 = 0.768234 d`**, `Per2 = 13.828209 d`, `Per3 = 1.741588 d`, `Amplitude = 0.031225` (~3.12%).
     - AAVSO VSX OID `691025` (`EPIC 205961768`, citing `2016MNRAS.456.2260A`): `VariabilityType = VAR`, **`Period = 0.768461 d`**, `MaxMag = 15.695 Kp`, `MinMag = (0.032) Kp` (**Epoch redacted**; `./bibunused/data/02_vizier_vsx_audit.json`, `./bibunused/data/04_deep_verify_and_controls.json`, `./bibunused/data/04b_micro_verify.json`, `./bibunused/data/04c_armstrong_and_hco_verify.json`).
     - Period-alias check: `P / Per1 = 8.292694 / 0.768461 = 10.791` (not a low-order harmonic); `Per2 = 13.30–13.83 d` is `6.9–11.2%` from `3P/2 = 12.439 d`. Indicates a fast-rotating active late M dwarf (`~3.2%` spot modulation).
- **Static Stellar, Astrometry & Multiplicity:**
  - Gaia DR3 (`I/355/gaiadr3`): `G=16.759`, `BP-RP=3.462`, `Plx=14.493 mas` (`d=69.0 pc`), `RUWE=1.070`, `IPDfmp=0`, `VarFlag=NOT_AVAILABLE`, `NSS=0`.
  - TIC v8.2 (`IV/39/tic82`): `Tmag=15.290`, `Teff=2999 K`, `Rad=0.195 R_sun`, `Mass=0.164 M_sun`, **`Rcont=0.0418`**. Bioverse (`J/AJ/165/267/table1`): `Teff=3021 K`, `Rad=0.194 R_sun`, `Mass=0.160 M_sun`, `Dist=69.03 pc`; Huber+2016 EPIC (`J/ApJS/224/2/table5`).
  - Binary/CPM catalogs: 0 hits in Gaia DR3 NSS (`I/357/*`) and El-Badry+2021; Kervella+2022 parent-only (`T=1`, 0 bound CPM companions).
- **Other Planet/EB/Community/Novel Catalogs:**
  - **0 hits** in Vanderburg+16, Crossfield+16, Barros+16, Dressing+17/19, Mayo+18, Kruse+19, Dattilo+19, HU+20, Zink+21, HU+25, Reinhold+20, Ilin+21, LaCourse+15 K2 EB, K2-OjOS, Prsa+22 TESS EB, Guerrero+21 TOI, Olmschenk+21, Montalto+20, ExoMiner++, Zooniverse (6 projects), Zenodo/PHANTOM, Crossref, DataCite, Skydex, Exofinder, and H Company.
  - Dismissed non-astronomy numeric collision: GitHub `elastic/kibana#147120`.
- **Neighbors & Period-Alias Cross-Check (`<=300"`):**
  - 2 Gaia DR3 background neighbors within `30"` (0 co-moving within `60"`): **`Gaia DR3 2596630643253689216` at `5.40"`** (`G=20.10`, `dG=+3.34`, `Plx=-0.19`, `dPM=114 mas/yr`, non-var/non-NSS) and `2596677200698755968` at `21.98"` (`G=18.53`, `dG=+1.77`).
  - Variable neighbors `<=300"`: `EPIC 205960229` (`VAR`, `sep=205.1"`, `P=7.6211 d`, `8.1%` off `P`, far outside aperture) and `Gaia DR3 2596629960353883008` (`DSCT|GDOR|SXPHE`, no VSX period). **Zero period-alias matches within 5%**.

---

## Novel Discovery Catalogs Verified (`./bibunused/data/03_citizensci_zenodo_novel_bib.json`, `./bibunused/data/04_deep_verify_and_controls.json`, `./bibunused/data/04c_armstrong_and_hco_verify.json`)

- **H Company ("A thousand pairs of eyes on the sky", `hcompany.ai/blog/a-thousand-pairs-of-eyes` & `huggingface.co/Hcompany`):** Verified exact 3 published planet candidates verbatim — `TOI-2215` (K dwarf, 231 ly, `2.22 d`, `1.71 R_e`), `TOI-2289` (`TIC 82452140`, G dwarf, 455 ly, `14.68 d`, `2.26 R_e`), `TOI-6871` (G dwarf, 242 ly, `17.47 d`, `2.06 R_e`). **0 overlap** with our 3 M-dwarf targets.
- **Skydex (`macrogrants/skydex` & `skydex.org`):** Scanned `966` files in `findings/`, `1,094` URLs in `skydex.org/sitemap.xml`, `100` recent PRs, and repo-scoped GitHub issue/PR searches across all 3 EPICs & TICs. **0 hits**.
- **Exofinder (`colindm/exofinder` & `exofinder.com`):** Scanned all `7,690` repo file paths (structured as `candidates/<TIC>-tce-<id>.json`), `25` text/index files, `100` recent PRs, and repo-scoped GitHub searches across all 3 TICs & EPICs. **0 hits**.
- **Zenodo / PHANTOM:** Live Zenodo ID+alias searches (`0` hits) and PHANTOM live count (`70` records; positive control `K2-138` = `11` Zenodo hits).

---

## Positive Controls Summary

| Control | Expected | Observed | Status |
|---|---|---|---|
| SIMBAD `K2-55` (`EPIC 205924614`, C3) & `K2-138` (`EPIC 245950175`, C12) | Known planet hosts with refs & hierarchy | `K2-55` (`31` refs, `2` hier); `K2-138` (`79` refs, `6` hier) | **PASS** |
| CfA VizieR K2 C3 (`K2-55`) & C12 (`K2-138`) server-filtered surveys | Recovery in C3 & C12 tables | `K2-55`: 9 K2 tables; `K2-138`: HU+20/HU+25 (`Per=8.262 d`) | **PASS** |
| CfA VizieR Armstrong+2016 (`J/MNRAS/456/2260`) on `EPIC 205960229` | Recovery in `table4–7` | 1 row in each of `table4, table5, table6, table7` | **PASS** |
| CfA VizieR ExoMiner++ (`J/AJ/170/287`) on `TIC 184914188` | 2 exact SPOC FP TCE rows | 2 exact rows (`ELab=FP`) | **PASS** |
| Planet Hunters Talk (`BPH0000007`) C3 (`DPH0000nvq`), C7 (`DPH0001fj3`), C12 (`DPH0001ie0`) | Unique campaign EPICs extracted | C3: `213` `205x`; C7: `246` `213x`; C12: `101` `245x` (C19 skipped) | **PASS** |
| Zooniverse Talk (`Exoplanet Explorers` project 3757) on `245950175` (`K2-138`) | Community discussion hits | `5` search hits (`status=200`) | **PASS** |
| K2-OjOS published PDF (Castro-González+2022) | Unique EPICs extracted | `37` unique EPICs extracted; `0` target hits | **PASS** |
| Crossref / DataCite / Zenodo on `K2-138` | Published literature & dataset records | Crossref `5`, DataCite `117`, Zenodo `11` | **PASS** |

---

## Explicit Gap Log

1. **Intentional policy exclusions (covered by parent or blind-protected):**
   - ExoFOP, NASA Exoplanet Archive (NEA), and SciX/ADS (handled by parent agent).
   - ESA Gaia TAP, MAST, `arxiv.org`, and OpenAlex (cooldown).
   - All light curves, fluxes, images, pixels, RVs, individual epochs/transit times, TESS/K2 coverage/timing tables (e.g. Zink+2021 `table2`, Zinn+2022 GAP), and any measurements in later campaigns or the 19-day protected interval (`C19`).
2. **Non-VizieR published K2 catalogs (no CDS/VizieR table hosted):**
   - `J/AJ/152/47` (Adams+2016 USP), `J/A+A/625/A31` (Heller+2019 TLS), `J/AJ/163/244` (Christiansen+2022 Scaling K2 V), `J/PSJ/2/152` (Adams+2021 USP), `J/AJ/155/127` (Hirano+2018), `J/ApJ/910/110` (Gordon+2021), plus non-VizieR single-transit tables (LaCourse & Jacobs 2019, Incha+2023 VSG). Indirectly covered via SIMBAD, Crossref, DataCite, Zenodo, and Planet Hunters C3/C7/C12, and to be covered in full-text by parent SciX/NEA.
3. **Skydex full-body text of all 966 Markdown files:**
   - All `966` finding filenames in `macrogrants/skydex/findings/`, `1,094` sitemap URLs on `skydex.org`, `100` recent PRs, and GitHub's repo-scoped issue/PR search (`repo:macrogrants/skydex`) were checked (0 hits); unauthenticated GitHub code-search API requires login, so multi-target finding bodies that do not include the target ID in filename, PR, or sitemap slug could not be full-text searched via API without bulk-downloading 966 files.
4. **Zooniverse Talk `/tags` endpoint behavior:**
   - Zooniverse `/tags?section=...&name=...` ignores `name` on unmatched queries and returns recent project tags; therefore Zooniverse verification relied on exact `/searches` queries (which passed positive control `K2-138` with 5 hits and returned 0 hits on all 3 targets across all 6 projects).
5. **Minor CfA VizieR table-level error:**
   - `J/MNRAS/456/2260/table4` returned a transient error for `EPIC 205961768`, while `table5`, `table6`, and `table7` all succeeded and returned the complete Armstrong+2016 C3 classification (`OTHPER`, `Per1=0.768461 d`, `Amp=3.23%`) matching VSX OID `691025`.

---

## Relative Path Sources

- `./bibunused/scripts/00_load_targets_and_schema_gate.py` -> `./bibunused/data/00_targets_and_schemas.json`
- `./bibunused/scripts/00b_subtable_schemas.py` -> `./bibunused/data/00b_subtable_schemas.json`
- `./bibunused/scripts/01_simbad_audit.py` -> `./bibunused/data/01_simbad_audit.json`
- `./bibunused/scripts/02_vizier_vsx_audit.py` -> `./bibunused/data/02_vizier_vsx_audit.json`
- `./bibunused/scripts/03_citizensci_zenodo_novel_bib.py` -> `./bibunused/data/03_citizensci_zenodo_novel_bib.json`
- `./bibunused/scripts/04_deep_verify_and_controls.py` -> `./bibunused/data/04_deep_verify_and_controls.json`
- `./bibunused/scripts/04b_micro_verify.py` -> `./bibunused/data/04b_micro_verify.json`
- `./bibunused/scripts/04c_armstrong_and_hco_verify.py` -> `./bibunused/data/04c_armstrong_and_hco_verify.json`
- `./bibunused/scripts/99_compile_and_manifest.py` -> `./bibunused/reports/audit_summary.json`, `./bibunused/reports/SHA256SUMS.txt`, `./bibunused/reports/manifest_sha256.json`
- Read-only input (3 identifier rows only): `./k2/design/unused19/sample.csv`
