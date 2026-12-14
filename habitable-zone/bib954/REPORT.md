# Static Prior-Art & Archival Catalog Check: EPIC 246404954 / 2MASS J23322437-0050251

**Target**: `2MASS J23322437-0050251` = `ULAS2MASS J2332-0050` = `SDSS J233224.38-005025.4` (`SDSS J233224.37-005025.4`) = `EPIC 246404954` = `Gaia DR3 2644192462549742336` (`SIMBAD oid = 5124211`)  
**C12 Discovery Hypothesis (Unvalidated)**: `P = 3.8573 d`, `R_p ~ 1.26 R_⊕` (strictly unvalidated; no discovery or confirmation claim is made here).  
**Scope & Provenance**: Strictly static bibliography and static public catalog metadata only (CfA SIMBAD, CfA VizieR with server-side `Campaign=12` filters on K2 tables, Crossref & Zenodo DOI records, Zooniverse K2/Backyard Worlds Talk API, plus local static provenance receipts `bibliography.json` and `246404954.json`). Zero light curves, spectra, images, pixels, exposures, individual epochs, RVs, transit timings, SkyView queries, TESS records, or non-C12 campaign records were accessed or recorded.  
**Reproducible Script & Receipts**: [`run_prior_art.py`](./run_prior_art.py) → [`sources/prior_art_bundle.json`](./sources/prior_art_bundle.json)

---

## 1. Concise Prior-Art Verdict

| Category | Previously Reported? | Exact Static Archival Evidence |
|---|---|---|
| **Spectroscopic Binary (SB1 / Spectral Binary)** | **No** | SIMBAD `otype = LM*` (`*`, `LM*`, `NIR`, `Opt`, `PM*`; no `SB*`/`SB?`). **Bardalez Gagliuffi et al. (2014ApJ...794..143B)** link is strictly to the **499-star ordinary parent SpeX observation table (Table 2)**, **not** to the 14 candidate spectral binaries (confirmed via CfA VizieR `J/ApJ/794/143/table2`, SIMBAD, `2015AJ....150..163B`, UltracoolSheet v2.0.0 DOI `10.5281/zenodo.10573247`, Bouy+ 2022, and Zhou+ 2025). `I/357` (Gaia DR3 NSS), `B/sb9`, `J/ApJ/710/1142` (Burgasser+ 2010), West+ 2011 `WDM=0`, Kiman+ 2019 `WDM=0`, Hardegree-Ullman+ 2023 `SIMBADbin=F, DR3bin=F, Any-bin=F`: all **0 / False**. |
| **Double-Lined Spectroscopic Binary (SB2)** | **No** | `I/357` (Gaia DR3 `tbosb2`), `B/sb9`, `J/AJ/162/184` (APOGEE SB2), SIMBAD `otypes`/`mesSpT`: **0 hits**. Single-component empirical SpT across SDSS optical (`M8`–`M9V`) and IRTF/SpeX NIR (`M7.7`–`M8.0`/`M8β`). *(Gap: no published high-resolution optical/NIR radial-velocity spectroscopic monitoring.)* |
| **Visual / Wide / Astrometric Binary** | **No** | Gaia DR3 `RUWE = 1.097`, `IPDfmp = 0`, `NSS = 0`. Zero hits in `B/wds/wds` (60"), `VI/120` (INT4, 30"), `J/ApJS/235/6` (Tokovinin MSC, 60"), `J/A+A/649/A6/table3` (GCNS resolved multiples, 60"), `J/MNRAS/506/2269` (El-Badry+ 2021, 30"), `J/ApJS/246/4` (Tian+ 2020, 30"), `J/ApJS/247/66` (SUPERWIDE, 30"), `J/AJ/157/216` (Winters+ 2019), UltracoolSheet `Binaries.csv`/`Triples+.csv`, and Hardegree-Ullman+ 2023 (`GCNS=F, Gaiabin=F, AObin=F, Any-bin=F`). Zero Gaia DR3 co-moving/same-parallax companions within 180" (~7,270 AU). *(Gap: no published dedicated AO/speckle/HST high-resolution imaging.)* |
| **Flare Star / Photometric Rotator / Variable** | **No photometric variable/flare/rotator report; yes chromospheric Hα emission** | Zero hits in `B/vsx/vsx` (45"), SIMBAD `mesVar`/`mesRot`, `I/358/vclassre` & `varisum` (`VarFlag = NOT_AVAILABLE`), `II/366/catv2021` (ASAS-SN), `J/ApJS/249/18` (ZTF), `J/AJ/156/241` (ATLAS), `J/ApJS/213/9` (CRTS), `J/ApJ/916/77` (Popinchalk+ 2021), and C12-filtered K2 catalogs: `J/A+A/635/A43/table2` (Reinhold & Hekker 2020), `J/A+A/645/A42/stars` (Ilin+ 2021), `J/A+A/637/A22/tableb` (Raetz+ 2020), `J/ApJ/858/55/targets` (Paudel+ 2018). **However**, SDSS spectroscopy explicitly reports **chromospheric Hα activity**: West+ (2008) `Ac = y`, `EW(Hα) = 11.14 ± 0.25 Å`; West+ (2011) `MHa = 1`, `EW(Hα) = 6.828 ± 1.203 Å`; Kiman+ (2019) `ACTHA = 1`, `EW(Hα) = 6.99 ± 0.55 Å`. |
| **Exoplanet / K2 C12 TCE / EB** | **No (explicit non-detection in both 2020 K2 UCD surveys)** | Target was included in **Sagear et al. (2020AJ....160...19S)** (0 planets detected across entire 827-UCD sample) and **Sestovic & Demory (2020A&A...641A.170S)** (C12 row present; only 1 previously validated mini-Neptune detected in entire 702-UCD sample, 0 super-Earths). Zero C12 hits in `J/AJ/162/259/table1` (Zink+ 2021), `J/AJ/157/169/table1` (Dattilo+ 2019 C12 TCEs), `J/AJ/158/87/table2` (Dressing+ 2019). |
| **Citizen Science Event (C12)** | **No** | Zooniverse Talk API search strictly scoped to **Exoplanet Explorers** (`project-3757`, K2) for `246404954`: **0 hits**. **Backyard Worlds: Planet 9** (`project-2416`) for `23322437-0050251` and `2332-0050`: **0 hits**. |

**Overall Verdict**: **Clean prior-art status** — no prior report of binarity (SB1, SB2, spectral binary, astrometric, or visual/wide binary), photometric flare/rotation/variability, C12 exoplanet/TCE/EB, or C12 citizen-science event. Two notable published stellar caveats require attention in downstream modeling (not prior-art disqualifiers): **(1)** persistent **Hα chromospheric activity** (SDSS DR5/DR7), and **(2)** **intermediate surface gravity (`INT-G` / `M8β`)** in the SpeX NIR spectrum (Bouy+ 2022; Zhou+ 2025), alongside a ~33% spread between the two published stellar luminosities (`5.23 × 10⁻⁴` vs `6.96 × 10⁻⁴ L_☉`).

---

## 2. Targeted Literature & Catalog Scrutiny

### 2.1 SIMBAD's Bardalez Gagliuffi et al. (2014) Link — Ordinary Sample vs. Spectral Binary
- **Exact citation**: `2014ApJ...794..143B` (DOI `10.1088/0004-637X/794/2/143`), *"SpeX Spectroscopy of Unresolved Very Low Mass Binaries. II. Identification of 14 Candidate Binaries with Late-M/Early-L and T Dwarf Components"*, **ApJ, 794, 143** (there is **no** 2014 *AJ* paper by Bardalez Gagliuffi on this star; Crossref confirms the related *AJ* follow-up is `2015AJ....150..163B`, DOI `10.1088/0004-6256/150/5/163`).
- **Why SIMBAD links it**: The paper analyzed 815 SpeX Prism Library spectra and published **499 newly observed M7–L6 dwarfs in Table 2** (`J/ApJ/794/143/table2`), which SIMBAD ingested en masse (554 SIMBAD-linked objects total: 354 `BD*`, 149 `LM*`, 29 `PM*`, etc.). Our target appears in **Table 2** as `SDSS J233224.38-005025` (`ID = J23322438-005025`, `OSpType = M8` from `Ref = 48` = West+ `2008AJ....135..785W`, `SSpType = M7.7`, `Jmag = 13.650`, `J-Ks = 1.04`).
- **Proof it is NOT among the 14 spectral binary candidates**:
  1. **The UltracoolSheet v2.0.0** (Zenodo DOI `10.5281/zenodo.10573247`) tracks `Bard14` (`2014ApJ...794..143B`) flags in `Main.csv` (`ref_literature_flag`): 13 `specblend`/`specblend?` candidates plus 5 `subd` contaminants (with the remaining confirmed binary already flagged under earlier spectral-binary refs). `2MASS J23322437-0050251` is absent from all `Bard14` `specblend`/`subd` flags and absent from `Binaries.csv` and `Triples+.csv`.
  2. **Bardalez Gagliuffi et al. (2015AJ....150..163B)** Keck/NIRC2 high-res imaging follow-up of 43 VLM spectral binary systems (47 SIMBAD-linked objects) does **not** include `2MASS J23322437-0050251`.
  3. **SIMBAD** assigns only single-star `otype = LM*` and single-component `mesSpT = M7.7V` from `2014ApJ...794..143B`.
  4. **Bouy et al. (2022A&A...664A.111B)** and **Zhou et al. (2025ApJ...992...93Z)** both re-analyzed the exact same Bardalez Gagliuffi 2014 SpeX spectrum (`SNR = 92`) and typed it as a single intermediate-gravity dwarf (`M8.0 INT-G` and `M8β`), not a binary blend.

### 2.2 2020 K2 Ultracool Dwarf Transit Surveys (C12 Only)
- **Sagear, Skinner & Muirhead (2020AJ....160...19S, DOI `10.3847/1538-3881/ab9224`)**: Server-side C12-filtered query of `J/AJ/160/19/table1` returns `EPIC 246404954` (`Gaia 2644192462549742336`, `Kpmag = 14.98`, spectroscopic `SpT = M9.0`, `f_SpT = s`). Crossref/SIMBAD official abstract states verbatim: *"Having found **no transiting planets** in our sample [of 827 ultracool dwarfs], we determined an upper limit on the occurrence of planets."* → **Explicit non-detection.**
- **Sestovic & Demory (2020A&A...641A.170S, DOI `10.1051/0004-6361/202037732`)**: Server-side `Campaign = 12` query of `J/A+A/641/A170/target` returns `Epic = 246404954`, `Campaign = 12`, `ultracool = True`, `ggSpType = M8`, `SpTypefit = M6.5V`, `vosaLbol = (6.963 ± 0.163) × 10⁻⁴ L_☉`, `vosaTeff = 2700 ± 50 K`, `vosaRstar = 0.1201 ± 0.0008 R_☉`, `Mstar = 0.097 M_☉`, `Rstar = 0.129 R_☉`. Crossref/SIMBAD official abstract reports *"We detect **one planet** in our sample of 702 ultracool dwarfs: **a previously validated mini-Neptune** [2–4 R_⊕]"* and zero super-Earths (`1–2 R_⊕`). → **Explicit non-detection.**

### 2.3 2025 Spectral Typing Paper (Zhou et al. 2025) & Bouy et al. (2022)
- **Zhou et al. (2025ApJ...992...93Z, DOI `10.3847/1538-4357/adfb7d`, `J/ApJ/992/93`)**: Evaluates the Bardalez Gagliuffi 2014 SpeX prism spectrum (`Name = SDSS J233224.38-005025`, `ShortName = J2332-0050`, `SNR = 92`, `r_SpType = 2014ApJ...794..143B`).
  - `table2`: Adopted NIR **`SpType = M8beta`**, **`DwarfType = 2`** (verified from `table2` distribution: `-3 = esd`, `-2 = sd`, `-1 = d/sd`, `0 = field`, `1 = gamma/VL-G`, **`2 = beta/INT-G`**), `SpTypeB06 = M8beta`, `SpTypeC18 = M8beta`, `SpTypeK10 = M8beta`, `SpTypeSimbad = M9V`, `JMAG = 10.62`, `Chi2 = 4184.41`.
  - `table7`: Unanimous ML classification across all three models — **`SpTypeRFS = M8beta`, `SpTypeSVM = M8beta`, `SpTypeKNN = M8beta`** (adopted `M8beta`).
- **Bouy et al. (2022A&A...664A.111B, DOI `10.1051/0004-6361/202243850`, `J/A+A/664/A111/tableb4`)**: Included as one of 891 SpeX Prism Library comparison spectra (not an Upper Sco/Oph target in `table1`). Reports **`SpType = M8.0`**, **`SpecClass = INT-G`** (intermediate gravity; `Hcont = 0.986 ± 0.006`, `TLI-g = 1.000 ± 0.011`).

### 2.4 West et al. (2008, 2011), SDSS, Kiman et al. (2019), & Deacon et al. (2009)
- **West et al. (2008AJ....135..785W, `J/AJ/135/785/stars`)**: SDSS DR5 optical **`SpT = M8`** (`M8e`), `Dist = 40 pc`, `EWHa = 11.14 ± 0.25 Å`, `Ac = y` (active), `TiO5 = 0.23`, `CaH2 = 0.26`, `CaH3 = 0.58`.
- **West et al. (2011AJ....141...97W, `J/AJ/141/97/catalog`)**: SDSS DR7 optical **`SpT = M9`** (SIMBAD adopted `M9V`), `Dist = 39.2 pc`, `W(Ha) = 6.828 ± 1.203 Å`, `MHa = 1` (active), metallicity index `ζ = 1.009 ± 0.024` (consistent with solar metallicity), `WDM = 0` (not a WD+dM binary), `NU = 1`, `r22 = 11.00"` (matches the SDSS DR16 background galaxy at 11.23").
- **Kiman et al. (2019AJ....157..231K, `J/AJ/157/231/table1`)**: Re-tabulates SDSS `SpType = 9` (M9), `ACTHA = 1`, `EW(HA) = 6.9865 ± 0.5456 Å`, `WDM = 0`, Gaia DR2 `Plx = 24.7083 ± 0.2557 mas`, `r-est = 40.43 pc`.
- **Deacon et al. (2009MNRAS.394..857D, `J/MNRAS/394/857/UCstars`)**: Lists `ULAS2MASS2332-0050` with proper motion `pm = 0.098 ± 0.013 "/yr`, `PA = 86.5°`, UKIDSS `Y = 14.330, J = 13.555, H = 13.013, K = 12.579`, `Note = ""`, `Mm = ""` (not flagged as a cluster member or binary).
- **SDSS DR16 (`V/154/sdss16`)**: Primary photometric object `objID = 1237656906352033996` (`class = 6` star, `g = 21.443, r = 19.869, i = 17.070, z = 15.633`). Its automated SDSS pipeline label `subCl = M6III` is a routine automated-template artifact for late-M dwarfs, firmly superseded by West+ (2008, 2011), SpeX spectroscopy, and Gaia DR3 parallax (`M_G = 14.66`, `M_J = 10.62`).

### 2.5 Bound Companions & High-Resolution Imaging Publications
- **Zero published high-resolution imaging detections or observations** found across `VI/120` (INT4), `J/AJ/159/139` (Lamman+ 2020 Robo-AO), `J/AJ/163/200` (Salama+ 2022 Robo-AO), `J/AJ/153/66` / `155/161` / `156/83` (Ziegler+ Robo-AO), `J/AJ/163/178` (Vrijmoet+ 2022 SOAR), `J/AJ/156/259` (Matson+ 2018 K2 speckle), `J/AJ/161/164` (Howell+ 2021 speckle), `J/ApJ/754/44` & `789/102` (Janson+ AstraLux), `J/MNRAS/449/2618` (Ward-Duong+ 2015 AO), `2015AJ....150..163B` (Bardalez Gagliuffi+ 2015 Keck/NIRC2), and `J/AJ/165/267` (`AObin = F`).
- **Zero bound wide/astrometric/visual companions** across `B/wds/wds`, `J/ApJS/235/6`, `J/A+A/649/A6/table3` (GCNS), `J/MNRAS/506/2269` (El-Badry+ 2021), `J/ApJS/246/4`, `J/ApJS/247/66`, `I/357` (Gaia DR3 NSS), and our Gaia DR3 180" (~7,270 AU) cone check (0 stars with compatible parallax or proper motion).

---

## 3. Verified Empirical Spectral Type, Stellar Luminosity, & Static Field Isolation

### 3.1 Empirical Published Spectral Type
| Source (Bibcode) | Band / Method | Published SpT | Notes |
|---|---|---|---|
| West et al. (`2008AJ....135..785W`) | Optical (SDSS DR5) | **M8** (`M8e`) | Active (`EW(Hα) = 11.14 ± 0.25 Å`) |
| West et al. (`2011AJ....141...97W`) | Optical (SDSS DR7) | **M9** (`M9V`) | SIMBAD adopted; active (`EW(Hα) = 6.83 ± 1.20 Å`), `ζ = 1.009 ± 0.024` |
| Bardalez Gagliuffi+ (`2014ApJ...794..143B`) | NIR (IRTF/SpeX prism) | **M7.7** (`M7.7V`) | Table 2 (`OSpType = M8`) |
| Best et al. (`2018ApJS..234....1B`) | Optical compilation | **M8** | `Ngh = 0`, `f_2MASS = 0`, `f_AllWISE = 0` |
| Kiman et al. (`2019AJ....157..231K`) | Optical (SDSS/Gaia) | **M9** | Active (`EW(Hα) = 6.99 ± 0.55 Å`) |
| Sagear et al. (`2020AJ....160...19S`) | Spectroscopic (lit.) | **M9.0** | `f_SpT = s` (C12-filtered) |
| Sestovic & Demory (`2020A&A...641A.170S`) | Lit. / VOSA SED fit | **M8** (`ggSpType`) | Model `SpTypefit = M6.5V` (warmer SED fit; not empirical SpT) |
| Bouy et al. (`2022A&A...664A.111B`) | NIR (SpeX library) | **M8.0 INT-G** | Intermediate gravity (`Hcont = 0.986`, `TLI-g = 1.000`) |
| Zhou et al. (`2025ApJ...992...93Z`) | NIR (SpeX ML+std) | **M8β** | `DwarfType = 2` (INT-G); RF/SVM/KNN + B06/C18/K10 all `M8beta` |

**Consensus Empirical SpT**: **M8–M9 dwarf** (optical `M8e`–`M9V`, NIR `M7.7`–`M8.0`) with consistent **intermediate-gravity (`INT-G` / `M8β`)** NIR indices.

### 3.2 Published Stellar Luminosity & Fundamental Parameters
- **Hardegree-Ullman et al. (2023AJ....165..267H, Bioverse `J/AJ/165/267/table1`, Gaia DR3)**:
  - **`L = (5.23 ± 0.168) × 10⁻⁴ L_☉`** (`log(L/L_☉) = -3.281 ± 0.014`)
  - `Teff = 2722 ± 340 K`, `R* = 0.121 ± 0.004 R_☉`, `M* = 0.096 ± 0.003 M_☉`, `Dist = 40.36 (+0.30/-0.27) pc`.
- **Sestovic & Demory (2020A&A...641A.170S, `J/A+A/641/A170/target`, C12 row, VOSA SED fit + Gaia DR2)**:
  - **`L_bol = (6.963 ± 0.163) × 10⁻⁴ L_☉`** (`log(L_bol/L_☉) = -3.157 ± 0.010`), `F_tot = (1.358 ± 0.013) × 10⁻¹¹ erg s⁻¹ cm⁻²`
  - `Teff = 2700 ± 50 K`, `R* = 0.1201 ± 0.0008 R_☉` (adopted `Mstar = 0.097 M_☉`, `Rstar = 0.129 R_☉`), `Dist = 40.50 ± 0.28 pc`.
- **Gaia DR3 (`I/355/gaiadr3`, `I/355/paramp`) & GCNS (`J/A+A/649/A6/table1c`)**: `Plx = 24.7660 ± 0.1714 mas` (`d = 40.38 ± 0.28 pc`, GCNS `Dist50 = 40.36 pc`), `G = 17.6917`, `BP-RP = 4.4502`, `J = 13.650`, `H = 13.038`, `Ks = 12.606`, `W1 = 12.396`, `W2 = 12.198` (`M_J = 10.62`, `M_Ks = 9.58`). Gaia DR3 `I/355/paramp` has **no** FLAME luminosity/Teff entry for this star.
- **Note**: Published luminosities span **`5.23 × 10⁻⁴` to `6.96 × 10⁻⁴ L_☉`** (33% / 0.12 dex systematic offset between photo-astrometric calibration and VOSA SED integration).

### 3.3 Static Archival Field Isolation (Catalog-Only, No Images/SkyView)
- **Gaia DR3 (`I/355/gaiadr3`)**: **Completely isolated within 60"** (15 K2 pixels) — only 1 source (`2644192462549742336`). Nearest Gaia DR3 source is **`66.86"`** away (`2644192630053637376`, `G = 20.65`, `Plx = 3.33 mas`). Zero co-moving companions within 180" (~7,270 AU).
- **SDSS DR16 Primary (`V/154/sdss16`, `mode = 1`, deep Stripe 82)**:
  - **0 other sources within 11.2"** down to `r ~ 23, i ~ 23–24`.
  - Nearest source: **`11.23"`** (`objID 1237656906352033951`, **`class = 3` galaxy**, `g = 21.75, r = 19.83, i = 18.88, z = 18.85`; Δi = +1.81, Δz = +3.22 mag fainter; matches West+ 2011 `r22 = 11.00"`).
  - Second nearest: **`15.19"`** (`objID 1237663783120601840`, **`class = 3` galaxy**, `r = 20.15, i = 19.69, z = 19.33`).
  - Nearest point source (`class = 6` star): **`17.03"`** (`objID 1237663783120601841`, `r = 22.10, i = 22.00, z = 22.03`; Δi = +4.93, Δz = +6.40 mag fainter).
  - Bright background galaxy at **`25.3"` (J2016) / `27.3"` (J2000)**: **`LEDA 1133202`** (`SDSS objID 1237656906352033948`, `class = 3`, `subCl = STARFORMING`, `g = 15.99, r = 15.68, i = 15.52, z = 15.42`; `2MASS 23322521-0050480` at `26.04"`, `AllWISE J233225.16-005045.5` at `23.50"`). This extended star-forming galaxy is brighter than the target in optical bands (~6.4–6.8 K2 pixels away) and is not in Gaia DR3; compact apertures easily exclude it, though wide apertures/background rings should be mindful of it.
- **2MASS (`II/246/out`)**: Target unblended (`Qflg = AAA, Bflg = 111, Cflg = 000, Xflg = 0`); nearest neighbor **`26.04"`** (`LEDA 1133202`).
- **AllWISE (`II/328/allwise`)**: Target unblended (`ccf = 0000, ex = 0, nb = 1, na = 0`); nearest neighbor **`23.50"`** (`LEDA 1133202`).
- **Best et al. (2018, `J/ApJS/234/1`)**: Pan-STARRS1 neighbor flag **`Ngh = 0`**, `f_2MASS = 0`, `f_AllWISE = 0`.
- **SIMBAD (60" cone)**: Only 3 other SIMBAD objects within 60", all galaxies (`LEDA 1133202` at 25.3", `SDSS J233223.73-005000.5` at 27.1", `HSCS J233221.29-005017.1` at 48.4").

---

## 4. Key Gaps & Caveats
1. **No published high-resolution imaging (AO / speckle / HST)**: Close companions at `< 0.5–1"` (below SDSS/Gaia resolution and below Gaia RUWE sensitivity for faint/tight brown-dwarf or planetary-mass companions) are not yet ruled out by published imaging.
2. **No published multi-epoch high-resolution RV monitoring**: While `RUWE = 1.097` and `NSS = 0` disfavor large astrometric perturbations and SpeX prism spectra (`R ~ 120`) rule out an obvious M+T spectral blend, a tight equal-mass or low-mass spectroscopic binary (SB1/SB2) is not observationally excluded in the static literature.
3. **Intermediate-gravity (`INT-G` / `M8β`) & chromospheric activity (`Hα`)**: Both Bouy+ (2022) and Zhou+ (2025) flag intermediate surface gravity (`INT-G` / `M8β`), and SDSS DR5/DR7 show persistent Hα emission (`6.8–11.1 Å`). If the star is young rather than field age, its radius and luminosity could deviate from field-age M8–M9 relations (`0.120–0.129 R_☉`), directly affecting any radius/insolation inference.
4. **Luminosity discrepancy (33%)**: Published luminosities differ between Hardegree-Ullman+ (2023) (`5.23 × 10⁻⁴ L_☉`) and Sestovic & Demory (2020) VOSA SED (`6.96 × 10⁻⁴ L_☉`), and neither Filippazzo+ (2015) nor UltracoolSheet `FundamentalProperties.csv` covers this 40.4 pc target.
5. **Publisher full-text HTML/PDF WAF**: Direct automated fetches to `iopscience.iop.org` and `aanda.org` returned HTTP 403; conclusions on Bardalez Gagliuffi (2014), Sagear (2020), Sestovic & Demory (2020), and Zhou (2025) are therefore anchored strictly in CfA VizieR tables, CfA SIMBAD metadata/abstracts, Crossref official DOI abstracts, and UltracoolSheet v2.0.0 (Zenodo DOI `10.5281/zenodo.10573247`).
6. **CfA VizieR mirror coverage for ultra-large catalogs**: `II/349/ps1`, `II/319/las9`, `II/371/des_dr2`, and `II/365/catwise` returned metadata-only/0 data rows via CfA VizieR `asu-tsv`; static field isolation is instead firmly established via Gaia DR3 (60"/180"), deep SDSS DR16 Stripe 82 primary (`mode = 1`, 30"), 2MASS (30"), AllWISE (30"), Best+ (2018) PS1 (`Ngh = 0`), and SIMBAD (60").
