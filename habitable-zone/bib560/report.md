# Metadata-Only Early Priority & Astrophysical Risk Check: KIC 8845205 (KOI-463 / Kepler-560)

## 1. Executive Verdict

- **Early Priority Status (Planet / Candidate / Single-Dip):** **OPEN (No Prior Second-Planet or Single-Dip Claim Found), WITH HIGH TTV-LITERATURE OVERLAP CAVEAT.**
  - Across SIMBAD (70 references on Kepler-560, 36 on Kepler-560 b, 4 on Kepler-560 B through 2026), Crossref metadata, CfA VizieR static/period-only KOI/TCE/independent-search catalogs (DR24, DR25, Rowe+2015, Huang+2013, Ofir & Dreizler 2013, Dressing & Charbonneau 2015, Swift+2015, Morton+2016, Foreman-Mackey+2016, Kawahara & Masuda 2019, Kunimoto+2020, Berger+2020), and public exoplanet/citizen-science metadata, **no prior claim exists for a second planet (`Kepler-560 c`, `KOI-463.02`, `K00463.02`), a `30.3578 d` signal (or major aliases `10.12, 15.18, 20.24, 45.54, 60.72, 91.07 d`), or a single-dip candidate** on KIC 8845205 or KIC 8845251. Recent 2023–2026 demographic studies (`2023A&A...679L..12G`, `2024AJ....168...92L`, `2025ApJ...993..233W`, `2026AJ....172..121T`) treat Kepler-560 as a single-planet system.
  - **Prior TTV Literature Caveat (Bibliographic/Schema-Only — Zero Numerical TTV Tables Opened):** SIMBAD bibliography and schema-only metadata show `KOI-463.01` (`Kepler-560 b`) was explicitly analyzed in multiple Kepler TTV/TDV/exomoon studies, notably **Ofir et al. 2018 (`2018ApJS..234....9O`, `J/ApJS/234/9/table1`, N=436 spectral TTV fits)**, **Holczer et al. 2015 (`2015ApJ...807..170H`, `table2`, starspot-induced TTVs)**, **Holczer et al. 2016 (`2016ApJS..225....9H`)**, **Kane et al. 2019 (`2019AJ....157..171K`)**, **Gajdoš et al. 2019 (`2019RAA....19...41G`, `table1` linear ephemeris only — absent from `table2` of 64 periodic TTV planets)**, **Shahaf et al. 2021 (`2021MNRAS.505.1293S`, TDVs)**, **Kipping et al. 2014 (`2014ApJ...784...28K`, HEK IV exomoons)**, **Hippke 2015 (`2015ApJ...806...51H`)**, and **Zuckerman et al. 2024 (`2024AJ....167...20Z`)**. Because numerical TTV tables are sealed, no TTV numbers were inspected; checking whether Ofir+2018 `table1` already flagged a periodicity on KOI-463.01 is a mandatory unsealing-stage priority check for the parent owner.

- **Astrophysical Risk Verdict:** **HIGH STELLAR-ACTIVITY / SPOT-ALIAS RISK; LOW CLOSE-BINARY / KEPLER-APERTURE BLEND RISK; HIGH TESS-CROWDING RISK.**
  1. **Primary Red Flag — Stroboscopic Spot-Crossing TTV Alias & Spotted BY Dra Activity (`HIGH`):** KIC 8845205 is a strongly spotted, flaring BY Dra M2–M3V star (`Prot = 49.10–51.00 d`, `Rvar ≈ 1.09%` / `10,845 ppm`, `Sph = 3,740 ppm`, SIMBAD `Ro*`, `Er*`). While `P_trial = 30.35781834 d` sits $-1.423\%$ inside the 5:3 MMR with `Kepler-560 b` (`18.477627 d`) giving an exact 5:3 super-period of **`426.67 d`**, the stroboscopic beat between `3 × P_b = 55.433 d` and stellar rotation $P_{\text{rot}}$ hits **`426.7 d` at `Prot = 49.06 d`** (within $0.05\sigma$ of Janes 2017 `49.10 ± 0.81 d` and $0.4\sigma$ of Mazeh+2015 `49.43 ± 0.93 d`, spanning `430–610 d` across `49.1–50.8 d`). Furthermore, even the high-SNR confirmed planet `KOI-463.01` (`MES = 78.0`) received a DR25 Robovetter `Score = 0.001`, reflecting harsh activity/red-noise systematics.
  2. **Close Binarity & Sub-Arcsec Blends on KIC 8845205 (`LOW`):** Gaia DR3 astrometry is single-star clean (`RUWE = 1.102`, `epsi = 0.030 mas`, `sepsi = 0.3`, `NSS = 0`). Ten high-resolution imaging datasets (Keck/NIRC2 AO + NRM, Gemini/DSSI speckle, Robo-AO, AstraLux lucky imaging; Furlan+2017 `Nc = 0`) rule out companions to `ΔK' > 1.75–3.77 mag` at `15–160 mas`, `> 5.2–7.9 mag` at `0.15–2.0"`, and `Δm_opt > 4.8–5.2 mag` at `0.20"`.
  3. **Wide Binary Companion KIC 8845251 (`LOW` in Kepler, `MODERATE–HIGH` in TESS; Hierarchical Triple):** KIC 8845251 (`Gaia DR3 2082162147537267456`, `TIC 239275856`) is a physically bound common-proper-motion wide companion at **`40.45"`** (`PA = 101.02°`, `~4,426–4,569 AU`; El-Badry+2021 `R = 0.0099`; Michel & Mugrauer 2024 `CPM = 96.0`). Crucially, **KIC 8845251 has `Gaia DR3 RUWE = 17.663` (`epsi = 2.906 mas`, `sepsi = 3793.0`; DR2 `RUWE = 11.35`)**, indicating KIC 8845251 is almost certainly an **unresolved close binary itself** (making the wide pair a hierarchical triple). Note a literature naming inversion: Mann+2017 and Michel+2024 designate brighter KIC 8845251 (`G = 14.37`, `Ks = 11.01`) as `KOI-463A / Kepler-560A` and planet-host KIC 8845205 (`G = 14.73`, `Ks = 11.46`) as `KOI-463B / Kepler-560B`, whereas SIMBAD labels KIC 8845205 `Kepler-560` and KIC 8845251 `Kepler-560B`. At `40.45"` (~10.2 Kepler pixels), KIC 8845251 is outside standard Kepler apertures, though inside TESS contamination radii.
  4. **Adjacent Field Sources & Crowding (`LOW` inside 11", `MODERATE` wings at 22.6" in Kepler, `VERY HIGH` in TESS):** Gaia DR3 shows **zero sources within `11.3"`** of KIC 8845205 (nearest is `G = 19.15` at `11.66"`). However, at **`22.60"` (~5.7 Kepler pixels)** sits **`KIC 8845207` = `TYC 3558-2489-1`** (`Kp = 10.65`, `G = 10.57`, **4.1 mag / 42× brighter** red giant), alongside `KIC 8845217` (`22.3"`, `Kp = 14.66`). In TESS, TIC 239275865 carries **`Rcont = 4.0912`** (>80% contaminating flux!). A known Kepler eclipsing binary **`KIC 8845221` = `KOI-7098`** (`Kp = 13.62`, `P = 5.403462 d`, `Morph = 0.39`) lies `55.23"` (~13.9 Kepler pixels) away; its period is incommensurate with `30.3578 d` (`ratio = 5.618`) and Coughlin+2014 / DR25 found zero ephemeris-match contamination on KOI-463.

---

## 2. Target Cross-IDs & Adopted Post-Gaia Stellar Parameters

| Quantity | KIC 8845205 (Target / Host) | KIC 8845251 (Wide Companion) | Source(s) |
|---|---|---|---|
| Alternate IDs | KOI-463, K00463, Kepler-560 (`Kepler-560B` in M+17/MM+24), TIC 239275865, 2MASS J20004946+4501053 | `Kepler-560B` (SIMBAD) / `Kepler-560A` (M+17, MM+24), TIC 239275856, 2MASS J20005320+4500575 | SIMBAD, TIC v8.2 |
| Gaia DR3 Source ID | `2082162147537254400` | `2082162147537267456` | `I/355/gaiadr3` |
| Separation / PA | `0"` (reference) | `40.4519"` (`PA = 101.02°`, `~4,426–4,569 AU`) | `J/MNRAS/527/3183`, `J/MNRAS/506/2269` |
| Photometry (`Kp / G / BP-RP / Ks`) | `14.708 / 14.729 / 2.263 / 11.455` | `14.859 / 14.369 / 2.305 / 11.014` | `V/133/kic`, `I/355/gaiadr3` |
| Parallax / Distance | `9.1387 ± 0.0173 mas` (`109.4 ± 0.2 pc`) | `8.8540 ± 0.2281 mas` (`110–113 pc`, biased by RUWE) | `I/355/gaiadr3`, `J/AJ/159/280` |
| Proper Motion (`pmRA, pmDE`) | `+84.708, +18.854 mas/yr` | `+82.926, +19.069 mas/yr` (`CPM = 96.0`) | `I/355/gaiadr3`, `J/MNRAS/527/3183` |
| Astrometric Binarity (`RUWE / epsi / sepsi / NSS`) | `1.102 / 0.030 mas / 0.3 / 0` (Clean single) | **`17.663 / 2.906 mas / 3793.0 / 0`** (Likely unresolved close binary) | `I/355/gaiadr3`, `J/MNRAS/527/3183` |
| `Teff` / Spectral Type | `3569–3714 K` (Gaia `3637 K`, B+20 `3691 K`), `M3V` | `~3640–3745 K` (B+20 `3745 K`, MM+24 `3640 K`) | `I/355/gaiadr3`, `J/AJ/159/280`, SIMBAD |
| `R*` / `M*` / `logg` / `[Fe/H]` | `0.39–0.406 R_sun`, `0.394–0.41 M_sun`, `4.80–4.82`, `-0.09 to -0.12` | `0.475 R_sun`, `0.469–0.474 M_sun`, `4.75` (inflated if binary!) | `J/AJ/159/280`, `IV/39/tic82`, `J/ApJ/952/131` |
| Rotation / Activity | `Prot = 49.10–51.00 d`, `Rvar = 10,845 ppm`, `Sph = 3,740 ppm`, BY Dra + flares (`Ro*`, `Er*`) | `Prot = 45.16 ± 3.62 d` (ambiguous, Janes+17); no reliable period in Santos+19 (`Fl1=1`) | `J/ApJS/244/21`, `J/ApJ/801/3`, `J/ApJ/835/75`, `B/vsx/vsx` |
| TIC v8.2 Contamination (`Rcont`) | `4.0912` (`Ncont = 882`) | — | `IV/39/tic82` |

*Note on Pre-Gaia vs Post-Gaia Parameter Shift:* Pre-Gaia catalogs (Muirhead+2014, Swift+2015, Dressing+2015, Mathur+2017 DR25) underestimated KIC 8845205's distance (`47–72 pc`), `Teff` (`3389–3395 K`), and radius (`0.26–0.30 R_sun`). Post-Gaia DR2/DR3 parallaxes (`109.4 pc`) revise `R*` to `0.403 R_sun` and `Kepler-560 b`'s radius upward from `1.55–1.67 R_earth` to `2.20 (+0.18/-0.14) R_earth` (`a = 0.1002 AU`, `S = 2.72 S_earth`; Berger+2020 `J/AJ/160/108/table1`).

---

## 3. Priority Audit: Published Planets, Candidates, Independent Searches & TTVs

### 3.1 Catalog & Literature Coverage (No Second Planet or Single-Dip Found)

| Source / Catalog | Scope | Hits on KIC 8845205 / 8845251 | Priority Finding |
|---|---|---|---|
| SIMBAD (`simbad_cfa`) | 70 refs (`Kepler-560`), 36 (`Kepler-560b`), 4 (`Kepler-560B`) through 2026 | Only `Kepler-560 b` (`KOI-463.01`) | No `Kepler-560 c` or `KOI-463.02`; 2023–2026 studies treat system as single-planet |
| Rowe+2015 (`J/ApJS/217/16/table1,4`) | Q1–Q12 KOIs | `KOI-463.01` (`Np=1`, `P=18.47764 d`) | Single candidate |
| Coughlin+2016 DR24 (`J/ApJS/224/12/tce,table1,2,7`) | Q1–Q17 DR24 TCEs & FPs | 1 real TCE (`18.47763 d`, `MES=93.1`); 0 FP ephemeris matches | No 2nd TCE (`table6` has only a synthetic injected test at `428.08 d`) |
| Thompson+2018 DR25 (`J/ApJS/235/38/kic,t1,t2,t7,t8`) | Q1–Q17 DR25 KOIs/TCEs | `KOI-463.01` (`18.47763 d`, `MES=78.0`, `Score=0.001`); `Ninv=0, Nscr=0, FP=0` | No 2nd KOI/TCE; low DR25 `Score=0.001` flags strong stellar-noise stress |
| Morton+2016 (`J/ApJ/822/86/table3,5,6`) | FPP validation | `KOI-463.01` (`Np=1`, `FPP=5e-5 ± 1e-5`, `PrEB=PrHEB=0`, `PrBEB=5e-5`) | Single validated planet (`Kepler-560 b`) |
| Torres+2017 (`2017AJ....154..264T`) | BLENDER HZ validation | `KOI-0463.01` (`Kepler-560 b`) | Independent validation of `b` only |
| Huang+2013 (`J/MNRAS/429/2001/t2,3,5`) | Independent transit search | `KOI-463.01` (`18.4778 d`) only | No new candidate or FP |
| Ofir & Dreizler 2013 (`J/A+A/555/A58/fits`) | Independent search | 0 rows | No claim |
| Dressing & Charbonneau 2015 (`J/ApJ/807/45/table9`) | M-dwarf pipeline | `KOI-463.01` (`18.47718 d`) only | No 2nd candidate |
| Foreman-Mackey+2016 (`J/ApJ/831/64/table1`) | Long-period / single-transit search | 0 rows | No claim |
| Kawahara & Masuda 2019 (`J/AJ/157/218/t2,3`) | Single/double-transit search | 0 rows | No claim |
| Kunimoto+2020 (`J/AJ/159/124/table5`) | Independent Kepler search | 0 rows | No claim |
| Berger+2020 (`J/AJ/160/108/table1`) | Gaia-Kepler planets | `KOI-463.01` (`CONFIRMED`, `2.20 R_earth`) only | Single planet |
| Public DBs / Citizen Science (web search) | Exoplanet.eu, Open Exoplanet Cat., Zooniverse/Planet Hunters | `Kepler-560 b` only | No `c` / `.02` / `30.36 d` / single-dip discussion found (note: `talk-api.zooniverse.org` DNS failed; see §6) |

### 3.2 Prior TTV / TDV / Exomoon Literature Coverage (Sealed-Data Compliant)

No numerical TTV table or transit timing list was opened. Pure bibliographic (`SIMBAD has_ref`) and schema-only (`-out.max=0`) checks establish that `KOI-463.01` (`Kepler-560 b`) appears in:
1. **Ofir et al. 2018 (`2018ApJS..234....9O`, `J/ApJS/234/9/table1`, N=436):** SIMBAD links `KOI-463.01` directly to `table1` (*"Results of the combined perturbative approximation (PA) and the full MCMC spectral approach fit"*). **Highest-priority check for the parent owner once unsealed.**
2. **Holczer et al. 2015 (`2015ApJ...807..170H`, `J/ApJ/807/170/table2`, N=2117):** Starspot-induced TTV analysis (`table2` covers the tested KOI sample).
3. **Holczer et al. 2016 (`2016ApJS..225....9H`)**, **Mazeh et al. 2013 (`2013ApJS..208...16M`)**, **Ford et al. 2011/2012 (`2011ApJS..197....2F`, `2012ApJ...756..185F`)**, **Steffen et al. 2012 (`2012ApJ...756..186S`)**: Standard Kepler TTV catalogs including KIC 8845205 / KOI-463.
4. **Kane et al. 2019 (`2019AJ....157..171K`, N=4067):** Visual TTV ratings of KOIs including `KOI-463.01`.
5. **Gajdoš et al. 2019 (`2019RAA....19...41G`):** SIMBAD links `Kepler-560 b` to `table1` (*Linear ephemerides*, N=1982) only, **not** `table2` (*Periods and amplitudes of found TTV*, 64 systems).
6. **Shahaf et al. 2021 (`2021MNRAS.505.1293S`, `table1`, N=573):** Long-term transit duration variation (TDV) variance study of 561 KOIs.
7. **Kipping et al. 2014 (`2014ApJ...784...28K`, HEK IV)**, **Hippke 2015 (`2015ApJ...806...51H`)**, **Zuckerman et al. 2024 (`2024AJ....167...20Z`)**: Exomoon and anomalous-transit searches including KOI-463.01.

---

## 4. Astrophysical Confounder & Risk Analysis

### 4.1 Pure-Math Resonance vs. Stellar-Rotation Stroboscopic Beat

- **Known planet vs. trial period:** $P_b = 18.477627\text{ d}$, $P_{\text{trial}} = 30.35781834\text{ d}$, ratio $P_{\text{trial}} / P_b = 1.642950$ ($\Delta = -0.01423$, i.e. $1.42\%$ inside the **5:3 second-order MMR**).
- **Exact 5:3 MMR super-period:**
  $$P_{\text{super}, 5:3} = \left|\frac{5}{P_{\text{trial}}} - \frac{3}{P_b}\right|^{-1} = 426.67\text{ d}$$
- **Trial aliases:** $P/3 = 10.1193\text{ d}$, $P/2 = 15.1789\text{ d}$, $2P/3 = 20.2385\text{ d}$, $3P/2 = 45.5367\text{ d}$, $2P = 60.7156\text{ d}$, $3P = 91.0735\text{ d}$.
- **CRITICAL CONFOUNDER — Spot-Crossing Stroboscopic Alias on `Kepler-560 b`:**
  - Published rotation periods of KIC 8845205 cluster tightly at **`Prot = 49.10–51.00 d`** (Janes 2017: `49.10 ± 0.81 d`; Mazeh+2015: `49.43 ± 0.93 d`, `Rvar = 10,845 ppm`; McQuillan+2013: `49.930 ± 0.301 d`; Swift+2015: `50.8 d`; Santos+2019: `50.81 ± 3.65 d`, `Sph = 3,739.7 ppm`; VSX: `51.002 d`, `BY`, `0.014 mag`).
  - Because $3 P_b = 55.4329\text{ d}$, the stroboscopic beat period $|1/P_{\text{rot}} - 1/(3 P_b)|^{-1}$ between transits of `Kepler-560 b` and rotating starspots equals **`426.67 d` at `Prot = 49.06 d`** — essentially identical to Janes 2017 (`49.10 d`, giving `430 d`) and within `0.4σ` of Mazeh+2015 (`49.43 d`, giving `456 d`)!
  - Additionally, KIC 8845205 is a known flare/active M dwarf (`Er*`, Walkowicz+2011, Bromley+2021, Wanderley+2024 magnetic fields). Weak D-only dips at `30.36 d` (`~0.60 × Prot`, with `5 × 30.36 d ≈ 3 × 50.6 d`) sit directly inside the active-longitude / spot-evolution / detrending red-noise regime.

### 4.2 High-Resolution Imaging & Close-Companion Constraints (KIC 8845205)

Furlan et al. 2017 (`J/AJ/153/71/table2,3`) compile **10 observations** with **`Nc = 0` detected companions**:
- **Keck/NIRC2 NRM (`Kraus+2016`, `J/AJ/152/8/table2`):** `ΔK' > 1.75` (`15 mas`), `2.48` (`20 mas`), `3.43` (`30 mas`, `~3.3 AU`), `3.77` (`40–160 mas`).
- **Keck/NIRC2 AO Imaging (`Kraus+2016`, `J/AJ/152/8/table4`):** `ΔK' > 5.2` (`0.15"`), `6.0` (`0.20"`), `6.5` (`0.25"`), `6.7` (`0.30"`), `7.1` (`0.40"`), `7.3` (`0.50"`), `7.7` (`0.7–1.0"`), `7.9` (`1.5"`), `7.8` (`2.0"`).
- **Gemini/DSSI Speckle (`Furlan+2017`):** `Δm > 4.84` (`692 nm`) and `5.21` (`880 nm`) at `0.20"`.
- **Robo-AO (`Law+2014`, `LP600`):** `Δm > 4.00` at `0.30"`, no companion.
- **AstraLux Lucky Imaging (`Lillo-Box+2014`, `i'`):** `Δi' > 1.74` (`0.2"`), `3.48` (`0.5"`), `5.55` (`1.0"`), `6.69` (`2.0"`), `5.83` (`3.0"`), no companion.

### 4.3 Nearby Sources Within 60" (Gaia DR3, KIC, Kepler EB, VSX)

| Sep (`"`) | Kepler Pix | IDs (KIC / Gaia DR3 / Other) | `Kp` / `G` | `ΔKp` | `RUWE` | Role / Risk |
|---:|---:|---|---:|---:|---:|---|
| `0.0` | `0.0` | `KIC 8845205` / `Kepler-560` | `14.71 / 14.73` | `0.00` | `1.10` | Target (`M3V`, `Prot≈50 d`, `BY`, flares) |
| `11.4–21.7` | `2.9–5.5` | 8 faint field stars (`KIC 8845195`, `8845210`, `8845194`, `8845182`, etc.) | `17.3–20.9` | `+2.6 to +6.2` | `0.96–1.05` | Negligible flux (`<9%` to `<0.3%`), outside `11"` clear zone |
| `22.3` | `5.6` | `KIC 8845217` / `Gaia DR3 2082162044458037504` | `14.66 / 14.58` | `-0.05` | `0.96` | Distant giant (`Plx=0.065 mas`), SIMBAD `Pe*` (`2025A&A...695A..75Y`); moderate wing/TESS blend |
| **`22.6`** | **`5.7`** | **`KIC 8845207` = `TYC 3558-2489-1`** | **`10.65 / 10.57`** | **`-4.06`** | `0.95` | **42× brighter red giant (`10.9 R_sun`)**; potential PSF wing/scattered-light systematic in Kepler, dominates TESS `Rcont=4.09` |
| `31.9` | `8.0` | `KIC 8845206` | `13.06 / 13.02` | `-1.65` | `1.06` | 4.6× brighter field subgiant; TESS blend |
| **`40.5`** | **`10.2`** | **`KIC 8845251` = `Kepler-560A/B` (wide binary)** | `14.86 / 14.37` | `+0.15` | **`17.66`** | **Co-moving wide binary & likely unresolved close binary**; outside Kepler aperture, inside TESS blend |
| `53.1` | `13.3` | `KIC 8845133` / `Gaia DR3 2082164999395521920` | `12.80 / 12.74` | `-1.91` | `5.49` | Bright astrometric binary; far outside Kepler aperture |
| **`55.2`** | **`13.9`** | **`KIC 8845221` = `KOI-7098` (Kepler EB)** | `13.62 / 13.55` | `-1.09` | `0.95` | **Deep EA EB (`P=5.403462 d`, depths `24.9%/16.7%`)**; period incommensurate with `30.36 d`, 0 ephemeris-match FP in Coughlin+2014 / DR25 |

---

## 5. Risk Matrix Summary

| Risk Category | Severity | Key Metadata Evidence |
|---|---|---|
| Prior planet / single-dip claim | **LOW** | Zero claims for `Kepler-560 c`, `KOI-463.02`, `30.36 d`, aliases, or single dips across SIMBAD, KOI/TCE, independent searches, citizen science |
| Prior TTV claim overlap | **MEDIUM–HIGH (Check Required)** | `KOI-463.01` appears in Ofir+2018 `table1` (N=436 spectral TTV fits) & Holczer+2015/2016, Kane+2019 (absent from Gajdoš+2019 `table2` periodic TTVs); numerical tables kept strictly sealed |
| Stellar rotation / spot-induced TTV alias | **HIGH** | Strongly spotted BY Dra flare host (`Prot=49.1–51.0 d`, `Rvar=1.09%`, `Sph=3740 ppm`, DR25 `Score=0.001`); `3×P_b` vs `Prot=49.06 d` stroboscopic beat = `426.7 d` (matches 5:3 MMR super-period!) |
| Sub-arcsec / close binary dilution on KIC 8845205 | **LOW** | Gaia DR3 `RUWE=1.102`, `sepsi=0.3`, `NSS=0`; 10 AO/speckle/NRM observations (`Nc=0`) down to `15–30 mas` |
| Wide companion KIC 8845251 contamination | **LOW (Kepler) / HIGH (TESS)** | Physically bound wide binary at `40.45"` (~10.2 Kepler pix) with `RUWE=17.66` (hierarchical triple) |
| Field crowding / bright star / nearby EB | **LOW–MOD (Kepler) / VERY HIGH (TESS)** | Empty inside `11.3"`, but `Kp=10.65` giant at `22.6"` (~5.7 Kepler pix) and `P=5.403 d` EB at `55.2"`; TESS `Rcont=4.0912` |

---

## 6. Provenance, Sealing Compliance & Failures

- **Forbidden Services Contacted:** **ZERO** (no requests to `arxiv.org`, OpenAlex, ESA Gaia TAP, MAST, ExoFOP, NEA, or SciX/ADS).
- **Sealed Observational Data Opened:** **ZERO** (no light curves, time series, pixels, spectra, RVs, transit timing lists, TESS/K2/Kepler quarter-coverage lists, or numerical TTV tables).
- **Schema-First & Column Allowlist Enforcement:** Every CfA VizieR catalog was schema-inspected via `-out.max=0` before any row query. Rejected tables (zero data rows fetched): `J/ApJS/235/38/table6` (DR25 TTVs), `J/ApJS/217/16/table2` (Rowe+2015 TTVs), `J/ApJS/234/9/table1` (Ofir+2018 TTVs), `J/ApJ/807/170/table1,2` (Holczer+2015 spot TTVs), `J/AJ/157/171/table2,4` (Kane+2019 TTVs), `J/other/RAA/19.41/table1,2` (Gajdoš+2019 TTVs), `J/MNRAS/505/1293/table1` (Shahaf+2021 TDVs), `J/AJ/167/20/table1` (Zuckerman+2024 `RevTTV/Nt`), `J/ApJS/241/29/table2` (individual flare epochs), `J/ApJS/213/5/fits` (spectra FITS), and all spectroscopic/RV `I/357/*` tables. All RV, epoch, TTV, and quarter-coverage (`Q`, `SC`, `LC`, `NQ`) columns were excluded from allowlists. *(Minor hygiene note: `J/MNRAS/429/2001/table2` included `EpK`/`Ep` columns for the known planet KOI-463.01 only due to a short column name; those values were ignored and excluded from all analysis/outputs.)*
- **Archive & Resource Accounting (from `./bib560/provenance.json`):**
  - `vizier_cfa` (`vizier.cfa.harvard.edu`): 159 requests, 159 OK, 0 errors, `1.043 MB` (`<=1 req/s`, `1.15 s` spacing).
  - `crossref` (`api.crossref.org`): 25 requests, 25 OK, 0 errors, `0.512 MB` (`<=1 req/s`).
  - `simbad_cfa` (`simbad.cfa.harvard.edu`): 14 requests, 11 OK, 3 initial HTTP 400 errors (ADQL reserved keyword `"year"` / schema mismatch before reading `simbad_schema.json`; resolved cleanly in the corrected query returning all 128 bibliography rows), `0.237 MB`.
  - `zooniverse_talk` (`talk-api.zooniverse.org`): 5 requests, 0 OK, 5 DNS resolution failures (`Errno 8: nodename nor servname provided`); mitigated via scoped `search_web` citizen-science queries (`site:zooniverse.org OR site:planethunters.org`), and 1 `search_web` call (`exoplanet.eu` / `astro.keele.ac.uk`) returned an empty `GenerateContent` summary error.
  - **Total Network:** `1.792 MB` (`< 350 MB` limit). **Total Disk under `./bib560`:** `< 1.5 MB` (`< 25 MB` limit).
- **Files Produced (all relative paths under `./bib560`):**
  - `./bib560/report.md` — This priority & astrophysical risk report.
  - `./bib560/verdict.json` — Compact machine-readable summary of verdict, key parameters, risks, and provenance totals.
  - `./bib560/provenance.json` — Consolidated request-level audit log, failures, and pure-math resonance/beat diagnostics.
  - `./bib560/raw/` — Raw SIMBAD, Crossref, schema-only CfA VizieR (`./bib560/raw/vizier_schemas/`), and allowlisted CfA VizieR JSON dumps.
  - `./bib560/scripts/` — Reproducible single-thread `python3 -B` audit scripts.
