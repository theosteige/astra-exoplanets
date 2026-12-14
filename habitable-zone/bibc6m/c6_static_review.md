# Early Static & K2 Campaign-6-Only Prior-Event Review

**Scope & Blindness Notice**: Early static catalog and public prior-event review only for two unverified K2 Campaign 6 (C6) exploratory hypotheses. **No validation claim is made.** All multicampaign K2 catalog queries enforced server-side Campaign=6 filters and explicit static allowlisted columns (excluding all light curves, schedules, timing/epochs `T0`/`BJD`/`HJD`/`MJD`, pixels, FFI, images, spectra, and RVs). Strict blindness was preserved to K2 C17, all other K2 campaigns, TESS, and any additional measurements. No forbidden services (ExoFOP, NEA, MAST, ESA TAP, ADS/SciX, arxiv.org, OpenAlex) were queried.

---

## 1. EPIC 212596094 (`P_hyp = 17.04802746 d`, unverified)
- **Identifiers**: `EPIC 212596094` / `TIC 772193` / `Gaia DR2/DR3 3616627892210910464` / `2MASS J13415843-1040383` / `AllWISE J134158.42-104039.6` (`RA 205.4934391`, `Dec -10.6773818`).
- **Static Host Context (CfA SIMBAD & CfA VizieR `I/355/gaiadr3`, `II/246/out`)**:
  - SIMBAD (`oid=27234846`): `main_id = Gaia DR3 3616627892210910464`, `otype = PM*` (only 1 static alias; no `EPIC`/`K2-*` designation in SIMBAD).
  - Gaia DR3 static astrometry/photometry: `Plx = 11.1750 ± 0.0581 mas` (`d ≈ 89.5 pc`), `pmRA = -4.325 mas/yr`, `pmDE = -106.833 mas/yr` (1.71" J2000→2016.0 shift), `G = 16.292`, `BP = 18.000`, `RP = 15.039`, `BP-RP = 2.961` (`M_G ≈ 11.53`, mid-M dwarf), `RUWE = 0.939`, `NSS = 0`.
  - 2MASS static photometry (`sep = 0.22"`): `J = 13.281 ± 0.026`, `H = 12.673 ± 0.023`, `K = 12.390 ± 0.024` (`Qflg=AAA`, `Bflg=111`, `Cflg=000`).
- **Early Literature & Prior C6 Signals**:
  - **SIMBAD static bibliography** (server-side blind-filtered): 1 catalog reference only — Gaia Collaboration et al. (2021, `2021A&A...649A...6G`, *Gaia Catalogue of Nearby Stars*).
  - **Crossref / DataCite / Zenodo**: 0 target-specific bibliographic or dataset hits (EPIC, Gaia DR2/DR3, 2MASS queries).
  - **C6 Planet Hunters / Exoplanet Explorers** (Zooniverse `project 3757`, `C6_real_miniplots` 20,245 subjects; positive control `EPIC 212521166` returned 2 Talk hits): 0 public Talk hits.
  - **K2 C6 Candidate & EB Catalogs (CfA VizieR, server-side C6-filtered)**: 0 detections for the target or within 120" in Kruse et al. (2019, `J/ApJS/244/11/table7` & `table9`, `C=6`), Zink et al. (2021, `J/AJ/162/259/table1`, `CAMP=6`), Petigura et al. (2018, `J/AJ/155/21/table1`, `Camp=C6`), Barros et al. (2016, `J/A+A/594/A100/table3` & `table5`, C6 EPIC range), Dressing et al. (2017, `J/AJ/154/207/table3`, C6 EPIC range), Mayo et al. (2018, `J/AJ/155/136/Planets`), Armstrong et al. (2017, `J/MNRAS/465/2634/table3`), and Paudel et al. (2018, `J/ApJ/858/55/targets`, `Cam=6`).
- **Rotation, Variability & Neighbor/EB Risk**:
  - **0 matches** in Gaia DR3 variability (`I/358/vclassre`, `I/358/veb`, `I/358/vrm` within 120"), WDS (120"), GCVS (300"), ASAS-3 (300"), CRTS (120"), ATLAS (120"), ASAS-SN (180"), ZTF periodic/suspected (120"), KELT (120"), and SIMBAD (120" all; 300" bright `G/V < 13.5` or variable/EB).
  - **Close In-Aperture Blend Risk**: Gaia DR3 (`I/355/gaiadr3`) lists **1 faint background neighbor at `5.67"` (`~1.4` K2 pixels)**: `Gaia DR3 3616627862146605568`, `G = 20.633` (`ΔG = +4.34 mag`, ~1.8% flux ratio in G), `RP = 20.350` (`ΔRP = +5.31 mag`, ~0.75% flux ratio in RP), `BP-RP = 0.386`, `Plx = -0.24 ± 1.49 mas`, `RUWE = 0.929`, `NSS = 0`. Although not flagged as variable/EB in Gaia DR3 or ground-based catalogs, its `5.67"` proximity places it inside a standard K2 aperture and leaves a faint background-EB blend pathway open for shallow signals (max blended depth ~0.9% in G / ~0.37% in RP for a 50% eclipse) pending separate pixel/centroid vetting.
  - Other Gaia DR3 sources within 60" are faint and well separated (`32.85"` `G=20.10`, `33.42"` `G=18.82`, `48.27"` `G=20.11`). Within 60"–120", three `G = 15.77–16.46` stars sit at `68.9"–92.9"`, all `NSS=0`, `RUWE ≤ 1.08`, with no cataloged variability.

---

## 2. EPIC 212790999 (`P_hyp = 21.727904 d`, unverified)
- **Identifiers**: `EPIC 212790999` / `TIC 270467557` / `Gaia DR2/DR3 3632722135397125504` / `2MASS J13463225-0548428` / `AllWISE J134632.26-054843.4` (`RA 206.6343961`, `Dec -5.8118985`).
- **Static Host Context (CfA SIMBAD & CfA VizieR `I/355/gaiadr3`, `II/246/out`)**:
  - SIMBAD: **Not indexed** (0 exact ID matches, 0 SIMBAD objects within 120", 0 bright/variable/EB objects within 300").
  - Gaia DR3 static astrometry/photometry: `Plx = 7.5752 ± 0.0840 mas` (`d ≈ 132.0 pc`), `pmRA = +14.666 mas/yr`, `pmDE = -54.391 mas/yr` (0.89" J2000→2016.0 shift), `G = 16.987`, `BP = 18.512`, `RP = 15.778`, `BP-RP = 2.734` (`M_G ≈ 11.38`, mid-M dwarf), `RUWE = 0.927`, `NSS = 0`.
  - 2MASS static photometry (`sep = 0.06"`): `J = 14.130 ± 0.036`, `H = 13.560 ± 0.035`, `K = 13.270 ± 0.046` (`Qflg=AAA`, `Bflg=111`, `Cflg=000`).
- **Early Literature & Prior C6 Signals**:
  - **SIMBAD / Crossref / DataCite / Zenodo**: 0 target-specific bibliographic or dataset hits.
  - **C6 Planet Hunters / Exoplanet Explorers** (Zooniverse `project 3757`): 0 public Talk hits.
  - **K2 C6 Candidate & EB Catalogs (CfA VizieR, server-side C6-filtered)**: 0 detections across Kruse+ (2019, `C=6` candidates & EBs), Zink+ (2021, `CAMP=6`), Petigura+ (2018, `Camp=C6`), Barros+ (2016, C6), Dressing+ (2017, C6), Mayo+ (2018), Armstrong+ (2017), and Paudel+ (2018, `Cam=6`).
- **Rotation, Variability & Neighbor/EB Risk**:
  - **0 matches** in Gaia DR3 variability (`I/358/vclassre`, `I/358/veb`, `I/358/vrm` within 120"), WDS (120"), GCVS (300"), ASAS-3 (300"), CRTS (120"), ATLAS (120"), ASAS-SN (180"), ZTF periodic/suspected (120"), and KELT (120").
  - **Isolated Field**: 0 Gaia DR3 sources within `34"`, and 0 sources brighter than `G = 16.5` within `120"`.
  - Nearest Gaia DR3 neighbors in `30"–60"`:
    - `Gaia DR3 3632722131101449344` (`2MASS J13463432-0548277`) at **`34.76"`** (`~8.7` K2 pixels), `G = 19.091` (`ΔG = +2.10 mag`, `RP = 17.923`), `RUWE = 1.401` (borderline elevated RUWE, possible faint background binary, though well outside typical apertures and unflagged in variable/EB catalogs).
    - `Gaia DR3 3632721345122900608` at **`50.65"`**, `G = 20.509` (`ΔG = +3.52 mag`), `RUWE = 1.017`.

---

## 3. Important Limits & Caveats
1. **Unserved K2 Rotation / C6 Candidate Tables on CfA VizieR**: Reinhold & Hekker (2020, `2020A&A...635A..43R`, K2 C0–C18 rotation), Pope et al. (2016, `2016MNRAS.461.3399P`, K2 C5–C6 candidates), and Gordon et al. (2021, `2021ApJ...913...70G`, K2 rotation) returned no tables on CfA VizieR (primary CDS TAP timed out from this network) and had no static C6 tables on Zenodo. Raetz et al. (2020, `J/A+A/637/A22/tableb`) had 0 Campaign-6 rows on CfA VizieR.
2. **CfA VizieR `IV/34/epic` Backend Issue**: `IV/34/epic` returned 0 rows on CfA VizieR even for C6 positive control `EPIC 212521166`; static astrometry and photometry were verified via `I/355/gaiadr3`, `II/246/out`, and CfA SIMBAD instead.
3. **Faint Mid-M Dwarf Sensitivity Limit**: At `G = 16.29` and `G = 16.99`, wide-field ground-based variability/rotation surveys (ASAS-3, KELT, ASAS-SN, and partially CRTS/ATLAS) have poor completeness; absence of a published `Prot` or variable flag does **not** rule out M-dwarf rotation, flares, or starspot modulation near `17.05 d` / `21.73 d` or harmonics.
4. **Intentional Blindness Exclusions**: AAVSO VSX (`B/vsx/vsx`) was omitted because it lacks a server-side K2 campaign filter and continuously ingests TESS/C17 variables; TIC-string searches in Crossref/DataCite/Zenodo were avoided to prevent TESS leakage; Villanova K2 EB and legacy Ouroboros Planet Hunters archives were not queried.
5. **No Validation Claim**: Zero prior C6 detections merely indicates no publicly cataloged prior C6 planet/EB signal in the checked static sources; it provides no validation of either exploratory hypothesis.

---

## 4. Key Citations & Portable Artifacts
- **Catalogs & Services Cited**: Gaia Collaboration (2021, `2021A&A...649A...6G`; 2022, `I/355/gaiadr3`, `I/358/vclassre`, `I/358/veb`, `I/358/vrm`); Cutri et al. (2003, `II/246/out`); Mason et al. (`B/wds/wds`); Samus et al. (`B/gcvs/gcvs_cat`); Pojmanski et al. (`II/264/asas3`); Drake et al. (2014, `J/ApJS/213/9`); Oelkers et al. (2018, `J/AJ/155/39`); Heinze et al. (2018, `J/AJ/156/241`); Jayasinghe et al. (`II/366/catv2021`); Chen et al. (2020, `J/ApJS/249/18`); Barros et al. (2016, `J/A+A/594/A100`); Dressing et al. (2017, `J/AJ/154/207`); Armstrong et al. (2017, `J/MNRAS/465/2634`); Mayo et al. (2018, `J/AJ/155/136`); Petigura et al. (2018, `J/AJ/155/21`); Paudel et al. (2018, `J/ApJ/858/55`); Kruse et al. (2019, `J/ApJS/244/11`); Zink et al. (2021, `J/AJ/162/259`); Zooniverse Exoplanet Explorers (`project 3757`, `C6_real_miniplots`); CfA SIMBAD, CfA VizieR, Zenodo, Crossref, DataCite.
- **Artifacts under `bibc6m/`**:
  - `bibc6m/c6_static_review.md` — this report
  - `bibc6m/summary.json` — structured machine-readable summary & compliance audit
  - `bibc6m/lane1_simbad.json`, `bibc6m/lane1_simbad_wide300.json` — CfA SIMBAD static aliases, refs, 120"/300" neighbors
  - `bibc6m/lane2_vizier_clean.json`, `bibc6m/lane2_vizier_patch.json` — CfA VizieR positive controls & allowlisted static/C6 results
  - `bibc6m/lane3_planethunters_c6.json` — Zooniverse C6 Planet Hunters / Exoplanet Explorers metadata & Talk checks
  - `bibc6m/lane4_bib_zenodo.json`, `bibc6m/lane4_extra_catalogs.json` — Zenodo, Crossref, and DataCite metadata searches
  - `bibc6m/network_audit.jsonl` — full per-request host/byte audit log
