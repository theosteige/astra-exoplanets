# Independent Static-Only Early Public Priority & Risk Audit (`bibrem3`)

**Audit Scope & Non-Confirmation Notice:**  
This is an independent, static-metadata-only early public priority and risk audit for three unconfirmed Kepler exploratory periodic events. **No confirmation, validation, or planetary-nature claims are made.** All conclusions are strictly limited to static public catalog metadata, bibliographic indexes, and text-only community metadata retrieved from allowlisted endpoints (SIMBAD CfA mirror, VizieR CfA mirror with strict static column allowlists, Crossref, Zooniverse Talk, and Wikidata).

**Policy Compliance Summary:**  
- **Zero access** to time series, photometric observations, pointing calendars, Kepler quarter lists (`Q` columns explicitly blocked), transit times/epochs (including `t0`/`T0`/`BJD`/`BJD0`/`Epoch` even for inner planet `b`), numerical TTV or timing tables, TESS data, radial velocities, spectra, images/pixels, ExoFOP, NEA, MAST, ESA, OpenAlex, ADS/SciX, or `arxiv.org`.
- **Zero access** to local scientific products or sibling directories.
- **Resource usage:** ~1.41 MB total logged network transfer (limit: 200 MB); < 0.85 MB disk under `./bibrem3/` (limit: 18 MB); paced at <= 1 req/s; single numerical worker; no absolute paths in any report or receipt.

---

## 1. Executive Summary & Early Triage Priority Ranking

| Triage Rank | Target (KIC / KOI / Confirmed Name) | Exploratory Period $P_{\rm exp}$ (d) | Known Cataloged Clocks (Static Periods Only) | Separation from Known Clocks | Host Type & $G$ mag (Gaia DR3) | Static Multiplicity / AO Coverage | Primary Static Risks & Gaps |
| :---: | :--- | :---: | :--- | :--- | :--- | :--- | :--- |
| **1** | **KIC 8282651** / KOI-2193 / **Kepler-1136** (TIC 164671623, Gaia DR3 `2106617691313437568`) | `104.53904250` | **Kepler-1136 b** (`KOI-2193.01`, CONFIRMED, `2.3617243 d`); **`KOI-2193.02`** (CANDIDATE, `4.1628874 d`) | Cleanly separated (`44.26x` inner `b`; `25.11x` `.02`); non-integer vs $P_{\rm rot}$ (`3.40-3.58x`) | K dwarf, $T_{\rm eff}\approx4394$–$4535$ K, $R_\star=0.623\,R_\odot$, $d\approx495$ pc, $G=15.63$ | **Strongest:** Gaia DR3 `RUWE=0.987`, `IPDfmp=0`, `NSS=0`; Palomar 1.5m **Robo-AO `Nc=0`** (`PSF=0.15"`); Morton+16 `rexcl=0.50"` (for `b`) | Faintest host ($G=15.63$); bright unrelated background star at `7.87"` ($\Delta G=+0.56$, flux ratio `59.5%`); CfA `STDB_ERR` gap on Kirk+16 60" EB cone; SIMBAD links APOGEE-N & TTV papers (excluded by policy). |
| **2** | **KIC 6036286** / KOI-5228 (TIC 394173057, Gaia DR3 `2101470843027211904`) | `72.1786` | **`KOI-5228.01`** (CANDIDATE, `546.533 d`; Swift+15 `546.28 ± 5544.62 d`) | Cleanly separated (`546.533 / 72.1786 = 7.572`); $P_{\rm exp}/P_{\rm rot} \approx 1.35$–$1.38$ | Nearby high-PM M dwarf, $T_{\rm eff}\approx3505$–$3627$ K, $R_\star=0.436\,R_\odot$, $d\approx151$ pc, $G=15.31$ | **Strong:** Gaia DR3 `RUWE=1.045`, `IPDfmp=0`, `NSS=0`; Palomar 1.5m **Robo-AO `Nc=0`** (`PSF=0.15"`); Kirk+16 60" EB clean | **Strongest starlight modulation** (VSX `BY` Dra, $P_{\rm rot}=52.5$–$53.6$ d, $R_{\rm per}=12,327$ ppm, $S_{\rm ph}=2867$ ppm); bright blue background blend at `8.64"` ($\Delta G=+0.60$, flux ratio `57.5%`, TIC `Rcont=0.125`); no confirmed planet; CfA `STDB_ERR` gap on Kawahara+19 & Kunimoto+20. |
| **3** | **KIC 9114614** / KOI-5616 (TIC 268931174, Gaia DR3 `2085190786673131008`) | `117.68022408` | **`KOI-5616.01`** (`441.619 d`; Mullally+15 `FP`, Berger+20 `CANDIDATE`) | Cleanly separated (`441.619 / 117.680 = 3.753`); **near 5x $P_{\rm rot}$** (`5.087x`, `1.74%` off McQuillan+14) | Brightest host, K dwarf, $T_{\rm eff}\approx4329$–$4414$ K, $R_\star=0.656\,R_\odot$, $d\approx300$ pc, $G=14.45$ | **Partial (AO gap):** Gaia DR3 `RUWE=1.044`, `IPDfmp=0`, `NSS=0`; **no Robo-AO** (confirmed absent Ziegler+17/18; not cited in Furlan+17 via SIMBAD) | **No sub-arcsecond high-res AO imaging** found; prior `KOI-5616.01` flagged `FP` in Mullally+15 (`V-Shape=0.471`) with low SOM score (`theta1=0.127, theta2=0.350`, Armstrong+17); moderate spot modulation ($R_{\rm per}=8388$ ppm) near $5\times P_{\rm rot}$; no confirmed planet. |

> **Why KIC 8282651 ranks #1 in static triage (strictly priority, NOT validation):** It is the only system with a confirmed inner planet (`Kepler-1136 b`, Morton+ 2016 `FPP = 1e-4`), has prior multi-planet architecture (`KOI-2193.02`), has both Gaia DR3 astrometric cleanliness (`RUWE = 0.987`) and Robo-AO imaging clearance (`Nc = 0`), exhibits the weakest starspot amplitude of the three ($S_{\rm ph} = 908$ ppm vs 1894 and 2867 ppm), and shows zero integer-harmonic coincidence between $P_{\rm exp} = 104.539$ d and either inner clocks or stellar rotation ($P_{\rm rot} \approx 29.2$–$30.8$ d). However, its bright `7.87"` background neighbor (`59.5%` relative $G$-band flux) and faint magnitude ($G = 15.63$) make aperture/centroid contamination screening essential in any downstream (non-static) follow-up.

---

## 2. Target-by-Target Static Audit

### 2.1 KIC 9114614 / KOI-5616 (`P_exp = 117.68022408 d`)
- **Identifiers & Static Stellar Properties:**  
  `KIC 9114614` = `KOI-5616` = `TIC 268931174` = `Gaia DR3 2085190786673131008` = `2MASS J19581610+4528248`. SIMBAD main ID `KOI-5616` (`otype = *`, 15 SIMBAD references across host and `KOI-5616.01`).  
  - Gaia DR3 (`I/355/gaiadr3`): $\varpi = 3.3245 \pm 0.0155$ mas ($d \approx 300.8$ pc), $\mu = 9.598$ mas yr$^{-1}$, $G = 14.446$, $BP-RP = 1.485$, `RUWE = 1.044`, `IPDfmp = 0`, `IPDfow = 0`, `epsi = 0.015`, `NSS = 0`, `Dup = 0`, `VarFlag = NOT_AVAILABLE`.
  - Berger+ (2020, `J/AJ/159/280`): $T_{\rm eff} = 4414.1$ K, $\log g = 4.624$, $[\mathrm{Fe/H}] = -0.061$, $M_\star = 0.664^{+0.024}_{-0.021}\,M_\odot$, $R_\star = 0.656 \pm 0.012\,R_\odot$, $d = 299.1$ pc, `Ncomp = 0`. Berger+ (2018): `Evol = 0`, `Bin = 0`. Mathur+ (2023): `flBin = 0`, `flag = 0`, `Age = 2.79` Gyr. TIC v8.2: `Tmag = 13.718`, `LClass = DWARF` (note `Rcont` blank in TIC v8.2).
- **Prior Planets / Single Events & Separation from Known Clocks:**  
  - **One prior unconfirmed KOI:** **`KOI-5616.01`** at **`P = 441.619 ± 0.019 d`** (Mullally+ 2015 `J/ApJS/217/31/KOIs`: `FP = 'FP'`, `V-Shape = 0.471`, `Depth = 820 ± 151 ppm`, `Rad = 1.71 R_Earth`). Later catalogs retained it as an unconfirmed candidate: Berger+ 2020 (`J/AJ/160/108`: `PD = CANDIDATE`, `Radius = 1.90 (+0.16/-0.22) R_Earth`, `a = 0.9903 AU`, `Flux = 0.15 S_Earth`); Liberles+ 2024 (`J/AJ/168/92`: `Type = s`, `Per = 441.619 d`, `Rp = 1.959 R_Earth`); Wikidata (`Q113594272`, unconfirmed exoplanet). Confirmed absent from Morton+ 2016 FPP (`J/ApJ/822/86/table6`).
  - **No confirmed inner designations.** No prior second planet or single-transit/missed-planet claim found in Kawahara & Masuda 2019 (`confirmed_clean` 0), Kunimoto+ 2020 (`confirmed_clean` 0), Huang+ 2013 (0), Ofir & Dreizler 2013 (0), SIMBAD (0), Crossref title/abstract search (0), or Panoptes Zooniverse Talk (0).
  - **Clock separation:** $P_{\rm KOI} / P_{\rm exp} = 441.619 / 117.68022408 = 3.7527$ (6.18% away from integer 4 -> clearly distinct from `KOI-5616.01`). Kepler spacecraft year ratio $372.5 / 117.680 = 3.1654$.
- **Starlight Modulations, Artifacts & Transit-Shape Risk:**  
  - Active rotating K dwarf: **VSX** lists `KIC 9114614` as `Type = ROT`, `Period = 23.133 d`, amplitude `0.009 mag`. **McQuillan+ 2014** (`J/ApJS/211/24/table1`): $P_{\rm rot} = 23.133 \pm 0.133$ d, $R_{\rm per} = 8388$ ppm, `LPH = 0.929`, `w = 0.575`. **Reinhold+ 2013** (`J/A+A/560/A4`): $P_1 = 23.118 \pm 0.218$ d, $R_{\rm var} = 0.77\%$. **Santos+ 2019** (`J/ApJS/244/21/table3`): $P_{\rm rot} = 22.42 \pm 1.91$ d, $S_{\rm ph} = 1893.5 \pm 56.2$ ppm, `Fl2=Fl3=Fl5=0`, `Fl4=1` (KOI flag).
  - **Harmonic caution:** $P_{\rm exp} / P_{\rm rot} = 5.087$ (1.74% from `5x` McQuillan+ 2014 / Reinhold+ 2013; `5.249x` Santos+ 2019). While `5x` is a high harmonic and unlikely to mimic a clean box transit alone, active spot modulation at 0.84% peak-to-peak can interact with detrending filters.
  - **Prior transit-shape SOM warning (applies to cataloged KOI-5616.01, not directly to $P_{\rm exp}$):** Armstrong+ 2017 (`J/MNRAS/465/2634/table2`, captured in diagnostic check) gives `theta1 = 0.127`, `theta2 = 0.350` (low planet-like shape ranking, consistent with Mullally+ 2015 `FP` / `V-Shape = 0.471`).
  - **Ephemeris matching & field EB artifacts:** `confirmed_clean` absent from Thompson+ 2018 DR25 ephemeris matching (`J/ApJS/235/38/table8`), Coughlin+ 2014 ephemeris matching (`J/AJ/147/119/table2`), and Kirk+ 2016 Kepler EB catalog within 60" (`J/AJ/151/68/catalog`). VSX within 60" contains only the target itself (`ROT`).
- **Field Crowding & Multiplicity Limits:**  
  - Gaia DR3 within 20": 7 other sources, **all unrelated background stars** (parallaxes $\le 1.02$ mas vs $3.325$ mas). Only 1 source lies within 12": `Gaia DR3 2085190786673132544` at `6.333"` ($G = 16.876$, $\Delta G = +2.430$, flux ratio `10.7%`, `VarFlag = NOT_AVAILABLE`, `NSS = 0`). Six faint stars ($G = 19.08$–$21.00$) lie at `15.0"`–`18.8"`.
  - Confirmed absent from El-Badry+ 2021 wide binaries (`J/MNRAS/506/2269`).
  - **High-res AO gap:** Confirmed absent from Ziegler+ 2017 & 2018 Robo-AO surveys (`J/AJ/153/66/table9`, `J/AJ/155/161/table9`); absent from Kraus+ 2016 (`J/AJ/152/8`); not linked to Furlan+ 2017 (`2017AJ....153...71F`) in SIMBAD (direct VizieR CfA retry on `furlan17` hit `STDB_ERR`). Sub-arcsecond multiplicity is therefore constrained only by Gaia DR3 (`RUWE = 1.044`, `IPDfmp = 0`, `NSS = 0`).

---

### 2.2 KIC 8282651 / KOI-2193 / Kepler-1136 (`P_exp = 104.53904250 d`)
- **Identifiers & Static Stellar Properties:**  
  `KIC 8282651` = `KOI-2193` = `Kepler-1136` = `TIC 164671623` = `Gaia DR3 2106617691313437568` = `2MASS J18562587+4414449` = `AP J18562587+4414449`. SIMBAD main ID `Kepler-1136` (`otype = *`, 59 SIMBAD references across host, `Kepler-1136b`, and `KOI-2193.02`).
  - Gaia DR3 (`I/355/gaiadr3`): $\varpi = 2.0327 \pm 0.0270$ mas ($d \approx 492$–$502$ pc), $\mu = 13.972$ mas yr$^{-1}$, $G = 15.630$, $BP-RP = 1.444$, `RUWE = 0.987`, `IPDfmp = 0`, `IPDfow = 0`, `epsi = 0.020`, `NSS = 0`, `Dup = 0`, `VarFlag = NOT_AVAILABLE`.
  - Berger+ (2020, `J/AJ/159/280`): $T_{\rm eff} = 4393.6$ K, $\log g = 4.655$, $[\mathrm{Fe/H}] = -0.159$, $M_\star = 0.641 \pm 0.023\,M_\odot$, $R_\star = 0.623 \pm 0.016\,R_\odot$, $d = 494.8$ pc, `Ncomp = 0`. Berger+ (2018): `Np = 2`, `Evol = 0`, `Bin = 0`. Mathur+ (2023): `flBin = 0`, `flag = 0`, `Age = 4.71` Gyr. TIC v8.2: `Tmag = 14.922`, `LClass = DWARF`.
- **Confirmed Inner Designation, Prior Second Planet & Separation from Known Clocks:**  
  - **Confirmed inner planet:** **`Kepler-1136 b` = `KOI-2193.01`**, `P = 2.3617243 ± 0.0000037 d` (Rowe+ 2015; also Batalha+ 2013 `2.361715 d`, Burke+ 2014 `2.361718 d`, Coughlin+ 2016 DR24 TCE `2.361722 d`, `MES = 29.1`, `LPP-DV = 4.35e-4`), `Depth = 594.2 ppm`, `Rp = 1.47 (+0.07/-0.06) R_Earth` (Berger+ 2020). Statistically validated by **Morton+ (2016, `J/ApJ/822/86/table6`)** with **`FPP = 1e-4 ± 1e-5`**, `Disp = CA`, `rexcl = 0.50"`, `PrEB = 0`, `PrHEB = 0`, `PrBEB = 6e-6`, `PrBEB2 = 1e-5`, `Kepler = 1136b`. Also cited in Armstrong+ 2021 ML validation (`2021MNRAS.504.5327A` for `K02193.01`) and Shallue & Vanderburg 2018 (`2018AJ....155...94S`).
  - **Prior second planet candidate (inner):** **`KOI-2193.02`** at **`P = 4.1628874 ± 0.0000168 d`** (`Depth = 391.7 ppm`, `S/N = 12.0`, `Rp = 1.32 R_Earth` Rowe+ 2015; `Rp = 1.26 (+0.46/-0.04) R_Earth`, `PD = CANDIDATE` Berger+ 2020). Independently discovered prior to Rowe+ 2015 by **Ofir & Dreizler (2013, `J/A+A/555/A58`: `New='+'`, `P = 4.162900 d`, `Depth = 473 ppm`)** and **Huang, Bakos & Hartman (2013, `J/MNRAS/429/2001/table5`: `P = 4.16285 d`, `SNR = 54.25`, `Com = KOI2193,O12`)**. Confirmed absent from Morton+ 2016 Table 6 FPP (`confirmed_clean` 0 -> remains unconfirmed `CANDIDATE`). Note Liberles+ 2024 (`J/AJ/168/92/table4`) lists two planets (`Type = m`) with a placeholder `Per = 0.000` for the second entry.
  - **No prior long-period / single-event claim near `104.54 d`:** `confirmed_clean` absent from Kawahara & Masuda 2019 (`J/AJ/157/218/table3`) and Kunimoto+ 2020 (`J/AJ/159/124/table5`), and zero mentions near `104.5 d` in SIMBAD, Crossref, or Panoptes Zooniverse Talk.
  - **Clock separation:** $P_{\rm exp} / P_b = 104.53904250 / 2.3617243 = 44.2639$ and $P_{\rm exp} / P_{.02} = 104.53904250 / 4.1628874 = 25.1121$ — completely separated from both inner clocks and not an integer alias of either. Kepler spacecraft year ratio $372.5 / 104.539 = 3.5633$.
- **Starlight Modulations, Artifacts & Transit-Shape Checks:**  
  - Mild-to-moderate K-dwarf rotation: **Santos+ 2019** (`J/ApJS/244/21/table3`): $P_{\rm rot} = 29.18 \pm 2.37$ d, $S_{\rm ph} = 908.3 \pm 31.0$ ppm (lowest activity index of the three targets), `Fl2=Fl3=Fl4=Fl5=0`. **Mazeh+ 2015** (`J/ApJ/801/3/table1`): $P_{\rm rot} = 30.78 \pm 1.12$ d, $R_{\rm var} = 3554$ ppm, `LPH = 0.499`, `w = 0.330`, all quality/centroid/FP flags (`D,N,C,G,T,F,R`) = `0`. **McQuillan+ 2013** (`J/ApJ/775/L11`): $P_{\rm rot} = 30.821 \pm 1.655$ d, $R_{\rm var} = 3.40$ mmag. VSX lists `Kepler-1136` as `EP+ROT` with `Period = 2.36172433 d` (reflecting inner `Kepler-1136 b`).
  - **Harmonic check:** $P_{\rm exp} / P_{\rm rot} = 3.392$–$3.583$ — cleanly non-integer (well away from `3x` or `4x`).
  - **Transit-shape SOM (Armstrong+ 2017 `J/MNRAS/465/2634/table2`):** `theta1 = 0.630`, `theta2 = 0.765` (healthy planet-like transit-shape metrics for the cataloged system).
  - **Ephemeris matching clarification (important):** SIMBAD links `2014AJ....147..119C` (Coughlin+ 2014) to `KOI-2193`, which could superficially look like a contamination flag. Direct allowlisted VizieR CfA queries prove `KOI-2193.01` and `KOI-2193.02` appear **only in Table 1** (the complete input KOI list) and are **`confirmed_clean` absent from Table 2** (the 685 ephemeris-matched FPs, both as child and as parent), and **`confirmed_clean` absent from Thompson+ 2018 DR25 ephemeris matching (`table8`)** and Coughlin+ 2016 DR24 ephemeris matching (`table2`).
- **Field Crowding, Multiplicity Limits & Policy-Excluded Literature Pointers:**  
  - Gaia DR3 within 20": Only 2 other sources, both unrelated background stars:
    - **`Gaia DR3 2106617691313437440` at `7.867"`**: **$G = 16.194$ ($\Delta G = +0.564$, flux ratio `59.5%`!)**, $\varpi = 1.092 \pm 0.035$ mas (vs $2.033$ mas), `RUWE = 1.014`, `VarFlag = NOT_AVAILABLE`, `NSS = 0`. At ~2.0 Kepler pixels from the target, this bright neighbor is a major potential aperture-dilution / background-EB blend source!
    - `Gaia DR3 2106617691313437184` at `13.635"`: $G = 17.594$ ($\Delta G = +1.964$, flux ratio `16.4%`), $\varpi = 0.264$ mas.
  - **High-res AO imaging:** Observed with **Palomar 1.5m Robo-AO (`LP600`, `PSF = 0.15"`)** in **Furlan+ 2017 (`J/AJ/153/71/table2,table3`)** and **Ziegler+ 2017 (`J/AJ/153/66/table9`)**: **`Nc = 0` detected companions** (and `confirmed_clean` absent from Ziegler+ 2018 detections). Also confirmed absent from El-Badry+ 2021 wide binaries.
  - **Excluded-source pointers (noted strictly from SIMBAD bibliography, NOT accessed):** SIMBAD links `Kepler-1136` to `2023ApJS..265...50C` (Cañas+ 2023, APOGEE-N low-mass companions to KOIs — spectroscopic/RV, excluded) and `2019AJ....157..171K` / `2019RAA....19...41G` (TTV papers, excluded). Any future non-static work outside this audit should inspect Cañas+ 2023 for spectroscopic companion limits.

---

### 2.3 KIC 6036286 / KOI-5228 (`P_exp = 72.1786 d`)
- **Identifiers & Static Stellar Properties:**  
  `KIC 6036286` = `KOI-5228` = `TIC 394173057` = `Gaia DR3 2101470843027211904` = `2MASS J19191576+4123471` = `AP J19191576+4123471`. SIMBAD main ID `KOI-5228` (`otype = PM*`, high proper motion star, 27 SIMBAD references across host and `KOI-5228.01`).
  - Gaia DR3 (`I/355/gaiadr3`): $\varpi = 6.6028 \pm 0.0222$ mas ($d \approx 151.5$ pc), $\mu = 68.952$ mas yr$^{-1}$ ($\mu_\alpha = -12.304$, $\mu_\delta = -67.845$ mas yr$^{-1}$), $G = 15.308$, $BP-RP = 2.373$, `RUWE = 1.045`, `IPDfmp = 0`, `IPDfow = 0`, `epsi = 0.014`, `NSS = 0`, `Dup = 0`, `VarFlag = NOT_AVAILABLE`.
  - Berger+ (2020, `J/AJ/159/280`): $T_{\rm eff} = 3626.6$ K, $\log g = 4.785$, $[\mathrm{Fe/H}] = +0.110$, $M_\star = 0.426 \pm 0.011\,M_\odot$, $R_\star = 0.436 \pm 0.011\,R_\odot$, $d = 149.7$ pc, `Ncomp = 0`. TIC v8.2: `Tmag = 14.171`, `Teff = 3505 K`, `Rad = 0.436 R_sun`, `Mass = 0.432 M_sun`, **`Rcont = 0.1250`**, `LClass = DWARF`. Gaidos+ 2016: $T_{\rm eff} = 3556$ K, $R_\star = 0.46\,R_\odot$, $M_\star = 0.48\,M_\odot$. Berger+ 2018 `Bin = 0`; Mathur+ 2023 `flBin = 0`, `flag = 0`, `Age = 10.01` Gyr.
- **Prior Planets / Single Events, Period Uncertainty & Clock Separation:**  
  - **One prior unconfirmed outer KOI:** **`KOI-5228.01`** at **`P = 546.533 ± 0.042 d`** (Mullally+ 2015 `J/ApJS/217/31/KOIs`: `FP = 'PC'`, `V-Shape = 0.366`, `Flag = 1`, `Depth = 758 ± 81 ppm`, `Rad = 1.03 (+0.17/-0.15) R_Earth`). Berger+ 2018 (`Rp = 1.246 R_Earth`, `Fp = 0.027 S_Earth`); Berger+ 2020 (`PD = CANDIDATE`, `Radius = 1.24 (+0.03/-0.16) R_Earth`, `a = 0.9841 AU`, `Flux = 0.03 S_Earth`). Confirmed absent from Morton+ 2016 FPP (`J/ApJ/822/86/table6`).
  - **Alternative / poorly-constrained period note for `KOI-5228.01`:** Swift+ (2015, `J/ApJS/218/26/table1`, Cool KOIs VIII) fitted `KOI-5228.01` with `Per = 546.280708 d` but a massive formal uncertainty **`dPer = 5544.62 d`** and `Ttot = 33.96 hr` (with `Rp/R* = 2.483%`, `b = 0.52`), flagging extreme period/duration uncertainty on the cataloged outer signal `.01`.
  - **No confirmed inner designations.** No prior claim near `72.1786 d` found in SIMBAD, Crossref, Panoptes Zooniverse Talk, Mullally+ 2015, Rowe+ 2015, Burke+ 2014, Batalha+ 2013, Huang+ 2013, or Ofir & Dreizler 2013. (Note: Kawahara+ 2019 & Kunimoto+ 2020 direct CfA retries hit `STDB_ERR`, preserved as explicit gaps below.)
  - **Clock separation:** $P_{\rm KOI} / P_{\rm exp} = 546.533 / 72.1786 = 7.5720$ (5.35% away from integer 8 -> distinct from the nominal `KOI-5228.01` period; though because Swift+ 2015 flagged extreme `dPer` on `.01`, static metadata alone cannot rule out whether a sparse-event alias relationship existed without non-static timing checks). Kepler spacecraft year ratio $372.5 / 72.1786 = 5.1608$.
- **Starlight Modulations & Artifacts:**  
  - **Strongest rotational variability of the three targets:** **VSX** classifies `KIC 6036286` as **`Type = BY`** (BY Draconis spotted star), `Period = 52.484 d`, amplitude `0.014 mag`. **McQuillan+ 2014** (`J/ApJS/211/24/table1`): $P_{\rm rot} = 53.528 \pm 0.243$ d, **`Rper = 12,327 ppm` (1.23%)**, `LPH = 1.275`, `w = 0.589`. **Santos+ 2019** (`J/ApJS/244/21/table3`): $P_{\rm rot} = 52.96 \pm 3.61$ d, **`Sph = 2867.0 ± 56.0 ppm`**, `Fl2=Fl3=Fl5=0`, `Fl4=1` (KOI flag). Swift+ 2015: $P_{\rm rot} = 53.6$ d. Mazeh+ 2015 (`J/ApJ/801/3`): `C=0` (no centroid-rotation mismatch flag), `F=0`, `R=0`, `G=0`, `D=1`, `T=1` ($T_{\rm eff} < 3500$ K cutoff).
  - **Modulation risk:** $P_{\rm exp} / P_{\rm rot} = 1.347$–$1.375$ (not an integer harmonic, but close in timescale to a 1.23% peak-to-peak M-dwarf starspot modulation; detrending residuals or quasi-periodic spot dips are an elevated static-prior risk).
  - **Ephemeris matching & field EB artifacts:** `confirmed_clean` absent from Thompson+ 2018 DR25 ephemeris matching (`table8`), Coughlin+ 2014 ephemeris matching (`table2`), and Kirk+ 2016 Kepler EB catalog within 60". VSX within 60" contains only the target itself (`BY`).
- **Field Crowding & Multiplicity Limits:**  
  - Gaia DR3 within 20": 5 other sources, **all unrelated background stars** (parallaxes `0.43`–`0.75` mas vs `6.603` mas, and totally different proper motions vs `68.95` mas yr$^{-1}$):
    - `Gaia DR3 2101470843024241408` at **`5.129"`**: faint ($G = 21.000$, $\Delta G = +5.692$, flux ratio `0.5%`).
    - **`Gaia DR3 2101470843027211136` at `8.640"`**: **bright ($G = 15.909$, $\Delta G = +0.600$, flux ratio `57.5%`!)**, much bluer ($BP-RP = 0.956$ vs $2.373$), $\varpi = 0.433$ mas, `RUWE = 0.986`, `VarFlag = NOT_AVAILABLE`, `NSS = 0`. Sits ~2.2 Kepler pixels away and drives TIC v8.2 `Rcont = 0.1250` — high background-blend risk if an aperture extends to ~2–3 pixels!
    - Three fainter background stars ($G = 19.10$–$19.51$) at `12.5"`–`17.1"`.
  - **High-res AO imaging:** Observed with **Palomar 1.5m Robo-AO (`LP600`, `PSF = 0.15"`)** in **Furlan+ 2017 (`J/AJ/153/71/table2,table3`)** and **Ziegler+ 2017 (`J/AJ/153/66/table9`)**: **`Nc = 0` detected companions** (and `confirmed_clean` absent from Ziegler+ 2018). Also confirmed absent from El-Badry+ 2021 wide binaries.
  - **Excluded-source pointer:** SIMBAD links `KOI-5228.01` to `2019AJ....157..171K` (Kane+ 2019 visual TTVs — excluded by policy, NOT accessed).

---

## 3. Preserved Gaps, Mirror Errors & Policy Exclusions

To avoid overstating negative findings, every incomplete check or policy boundary is explicitly preserved below:

1. **VizieR CfA Backend Flaps (`metaviz@CFA` / `STDB_ERR`):** During verification runs, `vizier.cfa.harvard.edu` intermittently returned `#INFO Error=The database is not currently reachable / Can't connect to ReferenceDirectory 'metaviz@CFA'`. All critical checks were re-tested with explicit `#INFO Error=` inspection (`./bibrem3/raw/verified_negatives_receipt.json`). The following 6 checks remained `cfa_backend_error` after retries and are preserved as **unverified gaps** (not confirmed absences):
   - `J/AJ/151/68/catalog` (Kirk+ 2016 Kepler EB 60" cone) for **KIC 8282651** (note: AAVSO VSX 60" cone returned clean with only `Kepler-1136` itself, and `03a` returned 0 rows, but Kirk+ 2016 retry hit `STDB_ERR`).
   - `J/AJ/157/218/table3` (Kawahara & Masuda 2019 single-transit clean sample) for **KIC 6036286**.
   - `J/AJ/159/124/table5` (Kunimoto+ 2020 missed-planet candidates) for **KIC 6036286**.
   - `J/AJ/153/71/table2` (Furlan+ 2017 imaging summary) for **KIC 9114614** (corroborated indirectly as absent because SIMBAD `has_ref` links `2017AJ....153...71F` to KIC 8282651 and KIC 6036286 but NOT to KIC 9114614, and Ziegler+ 2017/2018 are `confirmed_clean` absent).
   - `J/MNRAS/465/2634/table2` (Armstrong+ 2017 SOM) for **KIC 6036286** (and retry for KIC 9114614, though KIC 9114614's exact row `theta1=0.127, theta2=0.350` was captured prior to the flap, and KIC 8282651's exact row `theta1=0.630, theta2=0.765` is saved in `dimensionless_tables_receipt.json`).
2. **Zooniverse Talk Legacy Archive Gap:**
   - Live Panoptes Talk (`https://talk.zooniverse.org/searches`) was queried across `section=zooniverse` (verified live: `query=Kepler` returns 22 hits; all three targets return **0 hits**) and `section=project-26` (Planet Hunters). A direct coverage check (`comments?section=project-26`) confirmed `count = 0` total comments on Panoptes `project-26`, proving that **historical Kepler Planet Hunters (2010–2014) discussions from the retired Ouroboros `talk.planethunters.org` platform are NOT indexed in the live Panoptes Talk API**.
   - **`project-7929` (Planet Hunters TESS) was intentionally NOT queried** to maintain strict compliance with the TESS-data exclusion rule.
3. **VizieR Catalogs Not Hosted on VizieR (Checked & Empty):**  
   Several known Kepler single-transit / ML papers have 0 tables in VizieR (`J/AJ/152/206` Foreman-Mackey+ 2016, `J/ApJ/822/2` Uehara+ 2016, `J/AJ/157/248` Herman+ 2019, `J/ApJ/815/127` Wang+ 2015, `J/AJ/159/248` Kunimoto+ 2020, `J/MNRAS/504/5327` Armstrong+ 2021, `J/AJ/155/94` Shallue & Vanderburg 2018), and the full DR25 KOI table (`Thompson+ 2018`) is hosted on NEA (excluded) rather than VizieR. Crossref searches only titles and publisher-provided abstracts (not full-text or supplementary tables), which explains why Crossref returned 0 exact title/abstract hits even where SIMBAD indexed 15, 59, and 27 papers via machine-readable tables.
4. **Policy-Excluded Data & Literature Pointers (Intentionally Not Accessed):**  
   No access was made to transit times/epochs, Kepler quarters, light curves, pixel/centroid time series, TESS data, RV/spectroscopic tables (including SIMBAD-linked APOGEE/SDSS/LAMOST/Cañas+ 2023 tables), or TTV/timing tables (including SIMBAD-linked `2019AJ....157..171K` Kane+ 2019 and `2019RAA....19...41G` Gajdoš+ 2019).

---

## 4. Portable Receipt & Script Index (`./bibrem3` Only)

All raw receipts and reproducible single-worker scripts live exclusively inside `./bibrem3/` with zero absolute paths:

- **Summary & Report:**
  - `./bibrem3/audit_report.md` — This report.
  - `./bibrem3/audit_summary.json` — Machine-readable cross-check metrics (period ratios, neighbor flux dilution, transfer/disk/portability checks).
- **Raw Receipts (`./bibrem3/raw/`):**
  - `./bibrem3/raw/simbad_cfa_receipt.json` — SIMBAD CfA static identity, astrometry, fluxes, nearby 30" objects.
  - `./bibrem3/raw/simbad_cfa_refs_receipt.json` — SIMBAD CfA bibliographic references & parent-child hierarchy (`h_link`) for hosts and KOI/planet children.
  - `./bibrem3/raw/vizier_cfa_schemas.json` — Schema-only (`-out.max=0`, zero data rows) column audit across 46 VizieR CfA catalogs.
  - `./bibrem3/raw/vizier_cfa_inventory.json` — Positional presence check (`-out=_r,_tabname`, zero data columns).
  - `./bibrem3/raw/vizier_cfa_core_receipt.json` — Allowlisted Gaia DR3 (target + 20" field), TIC v8.2, VSX 60", KOI catalogs (Mullally+15, Rowe+15, Burke+14, Batalha+13, Coughlin+16 DR24), Berger+18/20, Swift+15, Liberles+24.
  - `./bibrem3/raw/vizier_cfa_risk_rot_ao_receipt.json` — Allowlisted Coughlin+14 ephemeris matching, Huang+13, McQuillan+14, Reinhold+13, Santos+19, Mazeh+15, Furlan+17, Ziegler+17.
  - `./bibrem3/raw/vizier_cfa_patch_receipt.json` — Cone/format patch (Morton+16 `table5`, Santos+19 `KIC 8282651`, Mazeh+15, McQuillan+13, Ofir+13, Berger+20 `KIC 6036286`, Mathur+23, Furlan+17 `KOI-5228`, Gaidos+16).
  - `./bibrem3/raw/vizier_cfa_micro_receipt.json` — Exact KOI format verification for Morton+16 (`Kepler-1136b`), Furlan+17 `table2` (`KOI-5228`), Ziegler+17 `table9` (`KOI-5228`).
  - `./bibrem3/raw/dimensionless_tables_receipt.json` — Fixed tab-unit parser receipt (Armstrong+17 `KIC 8282651` SOM).
  - `./bibrem3/raw/verified_negatives_receipt.json` — Explicit `confirmed_clean` vs `cfa_backend_error` verification across 29 critical negative/remaining checks.
  - `./bibrem3/raw/crossref_zooniverse_receipt.json` — Initial Crossref bibliographic metadata receipt.
  - `./bibrem3/raw/final_checks_receipt.json` — Morton+16 `2193.01` full FPP breakdown, Santos+19 `KIC 9114614`, Mathur+23 `KIC 9114614/8282651`, focused Crossref token search, Wikidata entity check.
  - `./bibrem3/raw/zooniverse_and_doi_receipt.json` — Live Zooniverse Talk (`project-26`, `zooniverse`) search receipt & Crossref DOI verification of key SIMBAD-linked papers.
  - `./bibrem3/raw/final_supplement_receipt.json` — Zooniverse Talk live-index sanity checks (`zooniverse` live vs `project-26` empty).
  - `./bibrem3/raw/verify_remaining_receipt.json` — Raw VizieR CfA `metaviz@CFA` / `STDB_ERR` diagnostic receipt.
- **Scripts (`./bibrem3/scripts/`):**
  - `01_simbad_cfa.py`, `01b_simbad_cfa_refs.py`, `02_vizier_cfa_discover.py`, `02b_vizier_cfa_schemas.py`, `03_vizier_cfa_static.py`, `03a_vizier_cfa_core.py`, `03b_vizier_cfa_risk_rot_ao.py`, `03c_vizier_cfa_patch.py`, `03d_vizier_cfa_micro.py`, `04_crossref_zooniverse.py`, `04b_zooniverse_crossref_morton.py`, `04c_zooniverse_talk.py`, `04d_final_supplement.py`, `04e_dimensionless_tables.py`, `04g_critical_negatives_verify.py`, `05_crosscheck_and_metrics.py`.
