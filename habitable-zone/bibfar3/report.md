# Independent Static-Metadata, Bibliography & Counter-Hypothesis Audit (`bibfar3`)

> **Scope & Blinding Notice:** Strictly static published metadata, exact-ID bibliography/repository metadata, and programmatically redacted citizen-science summaries for three discovery-only TESS leads (Targets A, B, C). **No discovery, validation, disposition, or completion claim is made.** Zero access to light curves, pixels, images, spectra, RVs, observing schedules, transit epochs/dates, TESS sectors, or TRIAL/HOLDOUT products. Parent channels (`arxiv.org`, `OpenAlex`, `MAST`, `ESA Gaia TAP`, `ExoFOP`, `NEA`, `SciX/ADS`) were strictly excluded. All schemas were verified live before querying, and forbidden time/RV/epoch/sector columns were programmatically blocked.

---

## 1. Executive Summary & Counter-Hypothesis Verdict

| Target | TIC / 2MASS / Gaia DR3 | Lead $P$ (d) / $R_p$ ($R_\oplus$) / Depth | Prior Planet / EB / Citizen-Sci Disclosure | Primary Counter-Hypotheses & Risk Ranking |
|---|---|---|---|---|
| **A** | TIC 306508608 / J07554196-6658045 / 5274565605834718336 | 39.9315 d / ~1.71 $R_\oplus$ / ~885 ppm | **None** in searched static channels (3 APOGEE refs in SIMBAD; 0 PHT/EBP hits). *Does not prove novelty.* | **1. Crowded-field BEB/blend** (`gallat=-18.9°`, `Rcont=0.0226`, **14 Gaia stars within 63"** capable of mimicking ~885 ppm as a 50% EB, incl. `dRP=4.37` at 20.6").<br>**2. Inner-HZ overheating**: APOGEE DR17 spectroscopic `Teff=3844 K` raises insolation to `S=1.61 S_earth` (DR16 `3903 K` -> `1.71 S_earth`; Gaia FLAME `Rad=0.606 Rsun` -> `S=1.58 S_earth`, `Rp~1.97 R_earth`), hotward of Recent Venus (~1.49 $S_\oplus$).<br>**3. Unresolved close binary** not excluded (`RUWE=1.055`, `NSS=0`, `Pbin=0.007`, `Pbin-S=0.415`). |
| **B** | TIC 441717644 / J16582751+7626466 / 1704732069505911808 | 30.7588 d / ~1.93 $R_\oplus$ / ~1577 ppm | **None** in searched static channels (1 HZ target-list ref in SIMBAD; 0 PHT/EBP hits). *Does not prove novelty.* | **1. Unresolved close binary (HIGH PRIORITY)**: Gaia DR3 `I/355/paramp` flags **`Pbin=0.999999`**, **`Pbin-S=1.000000`**, converged 2-star MSC fit (`Flag-MSC=0`, `logpost=+240.3`, `Teff1=3692 K`, `Teff2=3366 K`), mildly elevated `RUWE=1.123`, `epsi=0.064 mas` (`sepsi=1.64`), `IPDgofha=0.0272`, `NBPblend=2`, `delta_MG=-0.159 mag` (larger at sub-solar `[M/H]~-0.1 to -0.2`), and anomalous GSP-Phot `AG=0.455` at `d=103.5 pc, b=+32.8°`. Could dilute a larger planet (`>=2.09 R_earth`) or blended EB.<br>**2. Inner-HZ irradiation**: `S=1.38 S_earth` (TIC) to `1.68 S_earth` (Gaia FLAME), hotward of conservative Runaway Greenhouse (~0.92 $S_\oplus$).<br>**3. Outer-aperture blend**: brighter star (`dRP=-0.18`) at 78.5" and high-RUWE binary (`RUWE=3.095`) at 79.6". |
| **C** | TIC 32034254 / J03453113-6820039 / 4667711122321035520 | 124.199 d / ~2.49 $R_\oplus$ / ~1807 ppm | **No published planet/EB**, but **1 exact-ID Planet Hunters TESS (`project-7929`) comment tagged `#glitch`** (redacted at boundary). 2 SIMBAD target-catalog refs (`Cloutier 2019`, `Kaltenegger+2021`). *Does not prove novelty.* | **1. Instrumental glitch / single-dip systematic**: PHT `#glitch` tag + long `124.2 d` period where few events/systematics dominate.<br>**2. Wide-wing / WISE-scale blend**: clean inner 45" (0 Gaia stars <45" can mimic ~1807 ppm), but `AllWISE ex=1` (extended flag), APASS `e_Vmag=0.780` scatter, and astrometric-binary neighbor `4667711087961297024` (`RUWE=2.561`, `dRP=4.07`) at 57.7".<br>**3. Unresolved close binary** not excluded (`RUWE=1.063`, `NSS=0`, `Pbin=0.002`; twin dilution -> `Rp~2.75 R_earth`, `S~0.24 S_earth`). |

---

## 2. Target-by-Target Static Metadata & Counter-Hypothesis Analysis

### Target A — TIC 306508608

* **Aliases (SIMBAD + Gaia DR3 + TIC v8.2):** `UCAC4 116-016063` (SIMBAD `main_id`, `otype=PM*`), `TIC 306508608`, `2MASS J07554196-6658045`, `AP J07554196-6658045`, `Gaia DR3 5274565605834718336`, `WISE J075541.91-665804.2` / `AllWISE J075541.91-665804.1`, `APASS 32487845` / `APASS9 39432344`, `GSC2.3 S4MJ024967`, `SkyMapper DR2 463156130`.
* **Static Astrometry & Photometry:** $\alpha,\delta$ (J2000) = `118.924855, -66.967959`; Gaia DR3 $\varpi = 9.9069 \pm 0.0111\text{ mas}$ ($d = 100.94\text{ pc}$; Bailer-Jones `rgeo = 100.63 pc`, `rpgeo = 100.62 pc`); $\mu = (-29.066, +49.133)\text{ mas yr}^{-1}$; $G = 13.645$, $BP-RP = 2.028$, $T = 12.640$, $K_s = 10.505$, $M_G = 8.625$, $M_{K_s} = 5.485$, $J-K_s = 0.871$, $W1-W2 = 0.049$, $W1-W3 = 0.149$. AllWISE flags: `ccf=d000` (W1 diffraction-spike artifact flag), `ex=0`, `var=220n`.
* **Prior Disclosure & Bibliography:**
  * **SIMBAD (`nbref=3`):** `2020AJ....160..120J` (Jönsson+2020, APOGEE DR16), `2022ApJS..259...35A` (Abdurro'uf+2022, SDSS/APOGEE DR17), `2022AJ....163..152S` (Sprague+2022, APOGEE Net II). All three are spectroscopic stellar-parameter catalogs; none disclose a planet, single dip, or EB.
  * **Crossref / DataCite / Zenodo / VizieR TOI-EB catalogs:** 0 matches in Crossref, DataCite, Zenodo, `J/ApJS/254/39` (Guerrero+2021 TOIs), `J/ApJS/259/33` (Kunimoto+2022 faint TOIs), `J/ApJS/258/16` (Prša+2022 TESS EBs), `B/vsx/vsx`, `II/366/catv2021`, `I/358/varisum`/`vclassre`.
  * **Redacted Citizen Science (Zooniverse):** 0 exact-ID matches across `project-7929` (Planet Hunters TESS), `project-18983`, `project-34264`, and `project-22939` (Eclipsing Binary Patrol).
* **Rotation, Activity & Variable Contamination:**
  * SIMBAD `mesRot` reports APOGEE rotational broadening `vsini = 3.831 km/s` (DR16) and `1.504 km/s` (DR17). Because APOGEE $v\sin i \lesssim 4\text{ km s}^{-1}$ approaches the instrumental/macroturbulence floor, this implies slow-to-moderate rotation ($P_{\rm rot} \gtrsim 7\text{–}18\text{ d}$ if $\sin i \approx 1$), not rapid activity. Gaia DR3 `EWHa = +0.143`, `VarFlag = NOT_AVAILABLE`, 0 ROSAT (`1RXS`/`RASS-FSC`) X-ray matches within 60", 0 `J/ApJS/268/4` (Fetherolf+2023) matches within 120".
  * **TESS Blend/BEB Risk (Elevated):** At `gallat = -18.9°`, `TIC Rcont = 0.0226` (`Ncont = 214`), with **64 Gaia DR3 neighbors within 120"**. For a ~885 ppm lead depth, any neighbor with $\Delta RP \le 6.88\text{ mag}$ can mimic the dip via a $\le 50\%$ eclipse (assuming full aperture capture): **14 stars within 63"** and **50 within 120"** meet this threshold. Highest-risk uncataloged neighbors:
    * `Gaia DR3 5274565605834718208` (`20.6"`, `dRP = 4.37`, min eclipse depth `5.0%`)
    * `Gaia DR3 5274565979494357888` (`20.1"`, `dRP = 6.08`, min eclipse depth `23.9%`)
    * `Gaia DR3 5274565910774878464` (`26.0"`, `dRP = 5.49`, min eclipse depth `14.0%`)
    * `Gaia DR3 5274565983791840640` (`36.9"`, `dRP = 4.21`, min eclipse depth `4.3%`)
* **Wide & Close Binary Context:**
  * **Wide:** 0 matches in El-Badry+2021 (`J/MNRAS/506/2269/catalog`), WDS (`B/wds/wds` 60"), Kervella+2022 (`J/A+A/657/A7`), and 0 co-moving Gaia DR3 companions within 600" (~60,500 AU; 3 field stars in parallax window, none co-moving).
  * **Close:** `RUWE = 1.055`, `epsi = 0.000 mas`, `IPDgofha = 0.0056`, `IPDfmp = 0`, `Dup = 0`, `NSS = 0`, Riello+2021 $C^* = -0.0116$ ($\sigma_{C^*} = 0.0099$), `Pbin = 0.0070` (`Pbin-S = 0.415`), `Flag-MSC = 1` (unconverged, `logpost = -3704`), `NRPblend = 1`, $\Delta M_G = -0.077\text{ mag}$ vs solar-metallicity MS ridge. No positive astrometric/photometric binary flag, but close spectroscopic, twin, or faint sub-arcsecond binaries are **not excluded**.
* **Stellar Parameters & Irradiation Deviations:**
  * `stars.csv`/TIC (Mann $M_{K_s}$): `Teff = 3749 ± 157 K`, `R = 0.526 Rsun`, `M = 0.523 Msun`, `L = 0.0493 Lsun` $\rightarrow$ **`S = 1.452 S_earth`**, $T_{\rm eq}(A_B=0) = 306\text{ K}$.
  * StarHorse 2021 (`fidelity=1`): `Teff = 3775 K`, `M = 0.533 Msun`, `R = 0.511 Rsun`, `[M/H] = -0.09`, `AV = 0.047` $\rightarrow$ **`S = 1.389 S_earth`** ($T_{\rm eq} = 302\text{ K}$).
  * **APOGEE Spectroscopy (Credible Hotter Deviation):** DR17 `Teff = 3844 K, log g = 4.662, [Fe/H] = -0.174` (DR16 `3903 K, log g = 4.872, [Fe/H] = -0.153`). Combining DR17 `3844 K` with empirical Mann `R = 0.526 Rsun` gives `L = 0.0545 Lsun` $\rightarrow$ **`S = 1.605 S_earth`** (+10.5%; DR16 `3903 K` gives **`1.706 S_earth`**, +17.5%), pushing Target A **hotward of the optimistic Recent Venus HZ edge (~1.49 $S_\oplus$)**. (Note: APOGEE Net II `Teff = 5524 K` is a clear ML outlier inconsistent with $BP-RP=2.03$ and $M_K=5.49$.)
  * Gaia DR3 GSP-Phot / FLAME: `Teff = 3601 K`, `[Fe/H] = -0.71`, `AG = 0.188`, `Rad-Flame = 0.606 Rsun`, `Lum-Flame = 0.0556 Lsun`, `Mass-Flame = 0.554 Msun` $\rightarrow$ **`S = 1.577 S_earth`** (+8.6%; implied $R_p \approx 1.97\,R_\oplus$). Likely inflated by GSP-Phot extinction–metallicity degeneracy given APOGEE's `[Fe/H] = -0.17` and StarHorse's `AV = 0.047`.

---

### Target B — TIC 441717644

* **Aliases (SIMBAD + Gaia DR3 + TIC v8.2):** `2MASS J16582751+7626466` (SIMBAD `main_id`, `otype=PM*`), `TIC 441717644`, `Gaia DR3 1704732069505911808`, `UCAC4 833-015172`, `AllWISE/WISEA J165827.51+762645.5`, `URAT1-833057438`, `APASS 60599060` / `APASS9 9174047`, `GSC2.3 N42D000189`, `PS1 199732546146835981`.
* **Static Astrometry & Photometry:** $\alpha,\delta$ (J2000) = `254.614640, +76.446287`; Gaia DR3 $\varpi = 9.6624 \pm 0.0161\text{ mas}$ ($d = 103.49\text{ pc}$; Bailer-Jones `rgeo = 103.20 pc`, `rpgeo = 103.15 pc`); $\mu = (-1.022, -100.229)\text{ mas yr}^{-1}$; $G = 14.356$, $BP-RP = 2.249$, $T = 13.264$, $K_s = 11.069$, $M_G = 9.281$, $M_{K_s} = 5.994$, $J-K_s = 0.809$, $W1-W2 = 0.096$, $W1-W3 = 0.266$. AllWISE flags clean (`ccf=0000`, `ex=0`, `var=111n`).
* **Prior Disclosure & Bibliography:**
  * **SIMBAD (`nbref=1`):** `2021AJ....161..233K` (Kaltenegger+2021, Revised TESS Habitable Zone Catalog, `J/AJ/161/233/table5` — HZ target catalog only; no planet/EB disclosure).
  * **Crossref / DataCite / Zenodo / VizieR TOI-EB / Redacted Zooniverse:** 0 matches across all queried literature, repository, TOI/EB/VSX/ASAS-SN, and Zooniverse TESS projects (`7929`, `18983`, `34264`, `22939`).
* **Rotation, Activity & Variable Contamination:**
  * No published $P_{\rm rot}$, $v\sin i$, VSX, ASAS-SN, Gaia DR3 variability (`VarFlag=NOT_AVAILABLE`), Fetherolf+2023, or ROSAT X-ray detection within 60"–120". Gaia DR3 `EWHa = -0.080` (weak emission-side residual; `PdMactive` blank).
  * **TESS Blend/BEB Risk (Low inner aperture, notable outer stars):** High Galactic latitude (`gallat = +32.8°`), `TIC Rcont = 0.0006` (`Ncont = 62`), **22 Gaia DR3 stars within 120"**. For ~1577 ppm ($\Delta RP_{\max} = 6.25\text{ mag}$ for a 50% EB), only **4 stars within 63"** qualify (`1704732065211289600` at 25.7", `dRP=6.22`, min eclipse 48%; `1704731962130206080` at 28.7", `dRP=6.17`, min eclipse 46%; `1704732133928655488` at 35.7", `dRP=4.97`, min eclipse 15.4%; `1704732103864796160` at 49.5", `dRP=6.03`, min eclipse 41%). However, watch outer PSF wings: a **brighter star** `1704731828987741312` (`G=13.98`, `dRP = -0.18`) sits at `78.5"`, and an astrometric binary `1704731794628053376` (`dRP = 2.73`, **`RUWE = 3.095`**) sits at `79.6"`.
* **Wide & Close Binary Context:**
  * **Wide:** 0 matches in El-Badry+2021, WDS (60"), Kervella+2022, and 0 co-moving Gaia DR3 companions within 600" (~62,000 AU).
  * **Close (HIGH-PRIORITY COUNTER-HYPOTHESIS):** Although `NSS = 0`, `Dup = 0`, `IPDfmp = 0`, and $C^* = -0.0146$ ($\sigma = 0.0117$), multiple independent Gaia DR3 `I/355/paramp` & astrometric diagnostics converge on a binary-blend hypothesis:
    * `Pbin` (`classprob_dsc_combmod_binarystar`) = **`0.999999`**; `Pbin-S` (`classprob_dsc_specmod_binarystar`) = **`1.000000`**
    * Converged Gaia DR3 Multiple Star Classifier 2-star solution (`Flag-MSC = 0`, `logpost-MSC = +240.3`) with `Teff1-MSC = 3692 K`, `Teff2-MSC = 3366 K`
    * Mildly elevated astrometric scatter relative to A & C: `RUWE = 1.123`, `epsi = 0.064 mas` (`sepsi = 1.64`, below $2\sigma$ significance), `IPDgofha = 0.0272`, `NBPblend = 2`
    * CMD offset $\Delta M_G = -0.159\text{ mag}$ brightward of the solar-metallicity MS ridge (which widens to $\sim 0.25\text{–}0.35\text{ mag}$ if sub-solar `[M/H] ~ -0.09 to -0.20` per StarHorse/GSP-Phot), plus anomalous GSP-Phot extinction `AG = 0.455 mag` (vs StarHorse `AV = 0.032`, TIC `E(B-V) = 0.0086`) — classic behavior when a single-star template fits a composite binary SED.
    * *Caution:* Gaia DR3 DSC `Pbin` has known false positives on M dwarfs due to TiO/metallicity mismatches in low-resolution XP spectra, so this is a **strong binary counter-hypothesis requiring high-resolution imaging and spectroscopy**, not a confirmed binary.
* **Stellar Parameters & Irradiation Deviations:**
  * `stars.csv`/TIC & Kaltenegger+2021: `Teff = 3589 ± 157 K`, `R = 0.445 Rsun`, `M = 0.441 Msun`, `L = 0.0296 Lsun` $\rightarrow$ **`S = 1.384 S_earth`**, $T_{\rm eq}(A_B=0) = 302\text{ K}$ (already hotward of conservative Runaway Greenhouse ~0.92 $S_\oplus$ and near Recent Venus ~1.47 $S_\oplus$). *(Note: VizieR `J/AJ/161/233/table5` lists `aEA=0.140, PerEA=28.57 d` and `aRV=0.172, PerRV=39.12 d` — the EA and RV column labels appear swapped relative to $\sqrt{L} = 0.173\text{ AU}$.)*
  * StarHorse 2021 (`fidelity=1`): `Teff = 3565 K`, `M = 0.456 Msun`, `R = 0.441 Rsun`, `[M/H] = -0.09`, `AV = 0.032` $\rightarrow$ **`S = 1.292 S_earth`** (-6.6%, $T_{\rm eq} = 297\text{ K}$).
  * Gaia DR3 GSP-Phot / FLAME: `Teff = 3694 K`, `Rad-Flame = 0.485 Rsun`, `Lum-Flame = 0.0394 Lsun` (+33%), `Mass-Flame = 0.508 Msun` $\rightarrow$ **`S = 1.678 S_earth`** (+21.2%, $T_{\rm eq} = 317\text{ K}$, implied $R_p \approx 2.10\,R_\oplus$); likely biased by `AG = 0.455` / binary SED.
  * Equal-mass unresolved binary scenario: each star has `R ~ 0.341 Rsun`, `M ~ 0.324 Msun`, **`S ~ 1.00 S_earth`**, while 2× flux dilution inflates $R_p$ to **`2.09 R_earth`** (and a fainter-component host would imply an even larger radius).

---

### Target C — TIC 32034254

* **Aliases (SIMBAD + Gaia DR3 + TIC v8.2):** `UCAC4 109-003029` (SIMBAD `main_id`, `otype=*`), `TIC 32034254`, `2MASS J03453113-6820039`, `Gaia DR3 4667711122321035520`, `Gaia DR2 4667711122321035520`, `WISE J034531.14-682004.6` / `AllWISE/WISEA J034531.16-682004.5`, `APASS 33088526` / `APASS9 36328821`, `GSC2.3 S1HW000315`, `SkyMapper DR2 497280564`.
* **Static Astrometry & Photometry:** $\alpha,\delta$ (J2000) = `56.379726, -68.334467`; Gaia DR3 $\varpi = 9.7279 \pm 0.0103\text{ mas}$ ($d = 102.80\text{ pc}$; Bailer-Jones `rgeo = 102.45 pc`, `rpgeo = 102.46 pc`); $\mu = (+14.373, -44.669)\text{ mas yr}^{-1}$; $G = 13.577$, $BP-RP = 2.002$, $T = 12.583$, $K_s = 10.484$, $M_G = 8.517$, $M_{K_s} = 5.424$, $J-K_s = 0.821$, $W1-W2 = 0.034$, $W1-W3 = 0.194$. **Photometric flags to watch:** AllWISE `ex = 1` (extended-source flag in 6" WISE PSF; `W4` SNR=3.1, `qph=AAAB`), and APASS DR9 `Vmag = 14.783 ± 0.780` (large $V$-band uncertainty vs TIC `14.264`, though APASS `g'=15.099 ± 0.010`, `r'=13.749 ± 0.006`, and Gaia `e_Gmag=0.0028` are tight).
* **Prior Disclosure, Bibliography & Citizen Science:**
  * **SIMBAD (`nbref=2`):** `2019AJ....158...81C` (Cloutier 2019, `J/AJ/158/81/catalog` — 1,599-star low-mass TESS input/stellar-parameter table, not a candidate/FP disclosure in VizieR) and `2021AJ....161..233K` (Kaltenegger+2021, `J/AJ/161/233/table5` — HZ target catalog).
  * **Crossref / DataCite / Zenodo / VizieR TOI-EB catalogs:** 0 matches across Crossref, DataCite, Zenodo, `J/ApJS/254/39`, `J/ApJS/259/33`, `J/ApJS/258/16`, `B/vsx/vsx`, `II/366/catv2021`.
  * **Redacted Citizen Science (Zooniverse):** **1 exact-ID comment match in Planet Hunters TESS (`project-7929`)**, bearing redacted hashtag **`#glitch`** (0 matches in `18983`, `34264`, `22939`; raw comment text, dates, epochs, and sectors strictly withheld at the programmatic boundary). This directly elevates an **instrumental glitch / systematic artifact counter-hypothesis** for the `124.2 d` lead.
* **Rotation, Activity & Variable Contamination:**
  * No on-target variability/rotation/X-ray entry in Gaia DR3 (`VarFlag=NOT_AVAILABLE`), VSX, ASAS-SN, Fetherolf+2023, or ROSAT (60"). Gaia DR3 `EWHa = -0.169` (`PdMactive` blank — weak emission-side residual in low-res XP; warrants spectroscopic H$\alpha$ check).
  * **TESS Blend/BEB Risk (Very clean inner 45", binary neighbor at 57.7"):** High Galactic latitude (`gallat = -41.5°`), `TIC Rcont = 0.0018` (`Ncont = 66`), **27 Gaia DR3 neighbors within 120"**. For ~1807 ppm ($\Delta RP_{\max} = 6.11\text{ mag}$ for a 50% EB): **0 stars within 45"** can mimic the depth (closest star `4667711122320270464` at 15.4" has `dRP = 7.07`, incapable even at 100% eclipse). Only **3 stars within 63"** qualify (`4667711156680773120` at 50.0", `dRP = 4.96`, min eclipse 17.4%; **`4667711087961297024`** at **57.7"**, `dRP = 4.07`, **`RUWE = 2.561`**, min eclipse 7.7%; `4667711152384391680` at 58.9", `dRP = 5.68`, min eclipse 33.8%). One Gaia DR3 variable (`I/358` AGN `4667523037112462720`, `G=20.42`) lies at 110.8" — far too faint to contaminate.
* **Wide & Close Binary Context:**
  * **Wide:** 0 matches in El-Badry+2021, WDS (60"), Kervella+2022, and 0 co-moving Gaia DR3 companions within 600" (~61,700 AU).
  * **Close:** `RUWE = 1.063`, `epsi = 0.000 mas`, `IPDgofha = 0.0190`, `IPDfmp = 0`, `Dup = 0`, `NSS = 0`, $C^* = -0.0123$ ($\sigma = 0.0098$), `Pbin = 0.0017`, `Pbin-S = 0.149`, `Flag-MSC = 1` (`logpost = -1674`), $\Delta M_G = -0.110\text{ mag}$. No astrometric/Gaia-DSC binary flag, though `AllWISE ex = 1` warrants checking for a faint close IR neighbor or background galaxy; close spectroscopic/twin/faint binaries remain **unexcluded**.
* **Stellar Parameters & Irradiation Deviations:**
  * Remarkably concordant across all published static catalogs:
    * `stars.csv`/TIC: `Teff = 3767 ± 157 K`, `R = 0.536 Rsun`, `M = 0.533 Msun`, `L = 0.0522 Lsun` $\rightarrow$ **`S = 0.335 S_earth`**, $T_{\rm eq}(A_B=0) = 212\text{ K}$.
    * Cloutier (2019, `J/AJ/158/81/catalog`): `Teff = 3781 ± 49 K`, `R = 0.535 ± 0.016 Rsun`, `M = 0.590 ± 0.005 Msun` (+10.7% heavier), `log g = 4.752` $\rightarrow$ **`S = 0.315 S_earth`** (-6.0%).
    * StarHorse 2021 (`fidelity=1`): `Teff = 3816 K`, `M = 0.548 Msun`, `R = 0.525 Rsun`, `[M/H] = -0.09`, `AV = 0.086` $\rightarrow$ **`S = 0.332 S_earth`** ($T_{\rm eq} = 211\text{ K}$).
    * Kaltenegger+2021 (`J/AJ/161/233/table5`): `Teff = 3767 K`, `R = 0.531 Rsun`, `M = 0.534 Msun`, `L = 0.052 Lsun`, Early Mars period `PerEM = 172.0 d` (placing `P = 124.2 d` inside the conservative outer HZ).
    * Gaia DR3 GSP-Phot/FLAME: **blank/unpopulated** for Target C.
    * Equal-mass binary counter-hypothesis: `R ~ 0.418 Rsun`, `M ~ 0.412 Msun`, **`S ~ 0.242 S_earth`** (near/beyond outer Maximum Greenhouse edge), diluted $R_p \approx 2.75\,R_\oplus$.

---

## 3. Methodological Limitations, Failures & Provenance Summary

* **Artifacts produced (all local relative paths, zero absolute paths):**
  * `bibfar3/audit_bibfar3.py` — reproducible single-worker `python3 -B` script (supports full run, `--supplement`, `--final-enrich`).
  * `bibfar3/schema_manifest.json` — live-verified schemas and allowlists for all 11 SIMBAD tables and 32 CfA VizieR tables.
  * `bibfar3/results.json` — complete structured static metadata, contamination budgets, binary diagnostics, irradiation models, literature, and redacted citizen-science outputs.
  * `bibfar3/provenance.json` — full per-request log, byte counts, latencies, retries, and failures.
  * `bibfar3/report.md` — this report.
* **Resource & Compliance Accounting (from `bibfar3/provenance.json`):**
  * Total HTTP requests: `350` across strictly allowlisted hosts (`vizier.cfa.harvard.edu`: 234, `simbad.cfa.harvard.edu`: 36, `api.crossref.org`: 22, `talk.zooniverse.org`: 21, `api.datacite.org`: 16, `zenodo.org`: 16, `www.zooniverse.org`: 1; 4 initial probe-free runs).
  * Rate limiting: `>= 1.10 s` enforced per host; **0 HTTP 429 responses**.
  * Total network volume: **`1.32 MB`** (limit `< 200 MB`).
  * Total disk used in `bibfar3/`: **`~0.44 MB`** (limit `< 12 MB`).
  * Free disk note: Workspace filesystem reported `14 GiB` free (`df -h .`) at start and `10 GiB` free (`statvfs` `9.99 GiB`) after completion due to concurrent host/volume activity outside `bibfar3/` (which itself used `< 0.5 MB`).
* **Logged Failures & Coverage Gaps (never hidden):**
  1. **CfA VizieR intermittent Postgres (`stdb_pg` / `metaviz@CFA`) errors & read timeouts:** Many CfA VizieR requests hit transient backend errors and succeeded on retry; all 32 target VizieR schemas ultimately verified `OK`.
  2. **`I/345/gaia2` & `II/365/catwise` empty cone returns:** Returned 0 rows within 5"–10" on CfA VizieR for all 3 targets (likely J2000 vs J2015.5 epoch/cone-index behavior or missing entries), so a Gaia DR2-vs-DR3 proper-motion-anomaly ($\Delta\mu$) check could **not** be performed from VizieR.
  3. **`II/349/ps1` (Pan-STARRS1):** Expected 0 rows for Targets A & C ($\delta < -66^\circ$, outside PS1 footprint); also returned 0 rows within 10" for Target B (`+76.4°`) despite Gaia cross-ID `PS1 199732546146835981`.
  4. **Zooniverse `talk.zooniverse.org/searches` without `section`:** Returned `HTTP 422` (API requires `section=project-<id>`), resolved by explicitly querying 4 TESS project sections (`7929`, `18983`, `34264`, `22939`).
  5. **Initial SIMBAD `refs` query (`HTTP 400`):** Caused by `h.ref_raw_id` / `ORDER BY` syntax; resolved cleanly in `--supplement`, recovering all SIMBAD papers for A (3), B (1), and C (2).
  6. **Unsubstantiated-Claim Guardrails:** (a) Absence of hits in Crossref/DataCite/Zenodo/VizieR-2021–2022 catalogs **does not prove novelty** (parent channels ExoFOP/NEA/arXiv/ADS/OpenAlex/MAST were blinded by protocol, and full-text tables in PDFs are not indexed by Crossref metadata). (b) Low `RUWE`, `NSS=0`, `IPDfmp=0`, and `0` El-Badry/WDS/600" Gaia companions **do not exclude** close spectroscopic binaries, twin binaries with minimal photocenter shift, or faint sub-arcsecond companions.
