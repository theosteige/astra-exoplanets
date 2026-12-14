# C16-Blind Metadata-Only Priority Audit: K2 C5+C18 Transit Hypotheses (EPIC 211423671, 211908826, 211934092, + Optional 211642289)

- **Audit Date (UTC):** 2026-12-14
- **Scope:** Independent metadata-only priority, alias, neighbor, rotation, binary, EB, false-positive, and citizen-science audit of 3 primary K2 C5+C18 transit hypotheses plus 1 optional lower-priority target. No science claims are made.
- **Strict Policy & Blindness Compliance:**
  - **Strictly C16-blind:** Zero Campaign 16 measurements, epochs, cadences, availability flags, tables, C16-only catalogs (`J/AJ/156/78`, `J/AJ/162/259/table2`, `J/ApJ/926/191`), C16 literature bibcodes (`2018AJ....156...78Y`), or Planet Hunters C16 threads (`DPH0001l71`, `DPH0001ici`) were accessed or retained. All multi-campaign queries filtered out Campaign 16 server-side and client-side.
  - **Archive / Network Restrictions:** Zero `arxiv.org` queries (cooldown respected), zero `MAST` or `ExoFOP` requests, zero time series, pixels, spectra, individual photometry, or RV data from any archive; zero Git calls, subagents, external contacts, or writes outside `./bibk3`. Single-threaded execution with no Python bytecode (`PYTHONDONTWRITEBYTECODE=1 python3 -B`).

---

## Executive Priority Summary

**ZERO direct transit, exoplanet, eclipsing-binary, or single-transit priority conflicts** were found for any of the 4 targets (or their neighbors within 120″) across all audited C16-blind static catalogs, published K2 C5 & C18 surveys, full-text published **K2-OjOS** (`Castro-González+2022`), **Santoni (2026)** Zenodo (`10.5281/zenodo.25024946`), **PHANTOM** (70/70), **Planet Hunters Talk C5 & C18** (20 non-C16 threads), **Zooniverse Talk** (6 projects), **Gaia DR3 & DR4** static transit/EB/NSS tables, **AAVSO VSX** & 12 variable/EB registries, **SIMBAD**, **OpenAlex**, **Crossref**, **DataCite**, **Zenodo**, and **GitHub**.

However, **critical astrophysical / rotational-alias / photometric-binary context** sharply separates the 4 targets for follow-up priority:

| Target | Key Aliases | Signal ($P$, $T_0$ BKJD, dur) | Direct Priority Conflict? | Critical Metadata / Alias / Risk Flags |
|---|---|---|---|---|
| **T1 (Primary):** `EPIC 211423671` / `TIC 337608147` | `LP 485-40`, `NLTT 20029`, `LSPM J0840+1159`, `PM I08409+1159`, `Gaia 602129783262924544`, `2MASS J08405682+1159436`, `AllWISE J084056.97+115942.6`, `UCAC4 510-047913` | $P = 35.58886\text{ d}$, $T_0 = 2346.61293$, dur $= 0.05941\text{ d}$ ($1.43\text{ h}$) | **NONE** (`Np=0` in Zink+20 & HU+20) | **Cleanest primary target.** Field M3.0 dwarf ($G=14.95$, $d=107.7\text{ pc}$, `RUWE=1.087/1.053`, `Rcont=0.0006`). Weak rotation reports (`Reinhold+20` C5 `31.30±8.15 d`, C18 `22.08±2.63 d`, `Rvar=0.50–0.77%`; `Gaia DR4` `9.765 d`); low-prob ZTF `CV/Nova` (`0.433`) flare/PM flag. |
| **T2 (Primary):** `EPIC 211908826` / `TIC 175231884` | `Cl* NGC 2632 JS 260`, `HSHJ 239`, `Gaia 659698219229186688`, `2MASS J08385694+1851293`, `AllWISE J083856.90+185129.1`, `UCAC4 545-046820` | $P = 49.26837\text{ d}$, $T_0 = 2331.63178$, dur $= 0.06747\text{ d}$ ($1.62\text{ h}$) | **NONE** (`Np=0` in Zink+20, HU+20, HU+25) | **HIGH RISK (Rotation Harmonic + Photometric Binary).** 100% **Praesepe (M44)** `Er*` M3.5–M4V member ($G=15.86$, $d=180\text{ pc}$). Published **$P_{\text{rot}} = 24.8265\text{ d}$** (`Rebull+17`, **`DD=yes`, `Shch=yes`**), `23.67 d` (`Douglas+17/19`, **`SE?=Y`**), `24.20 d` (`Rampalli+21`, `Evol=1`) — **$P/2 = 24.634\text{ d}$ is within 0.78% of $P_{\text{rot}}$**! Also **photometric binary** (`dCMD=-0.643`, `Pancino+26` `StarSample=binMS`). |
| **T3 (Primary):** `EPIC 211934092` / `TIC 184914188` | `AD 3413`, `Gaia 661068932271565696`, `2MASS J08452663+1914127`, `AllWISE J084526.61+1914126` | $P = 35.50834\text{ d}$, $T_0 = 2342.49542$, dur $= 0.12956\text{ d}$ ($3.11\text{ h}$); `1.033–1.034 d` mod. | **NONE** at $35.51\text{ d}$ (`Np=0` in Zink+20, HU+20; 2 disjoint TESS `FP` TCEs) | **HIGH RISK (Published Young Binary M Dwarf + `1.033 d` Mod Resolved + TESS FPs).** **Praesepe (M44)** `Er*` M4.5V ($G=17.09$, $K_p=17.20$, `CDPP10=2351 ppm`, `Rcont=0.1105`). The `1.033–1.034 d` modulation is its **published rotation period** (`Rebull+17` `1.0330 d`, `Long+23` `1.034±0.178 d`) PLUS a second period **`P2 = 0.6037 d`** in **Stauffer+2018 (`J/AJ/156/275`, young binary M dwarfs)**; `dCMD=-0.781`, `Pancino+26` `binMS`. **ExoMiner++ (`J/AJ/170/287`)** flags 2 disjoint TESS SPOC TCEs (`13.587 d`, `44.485 d`) as **`FP`**. |
| **T4 (Optional Lower):** `EPIC 211642289` / `TIC 21336595` | `PM I08400+1507`, `Gaia 657573550446835712`, `2MASS J08400489+1507452`, `AllWISE J084004.88+150743.9` | $P = 27.17295\text{ d}$ ($P/2 = 13.58648\text{ d}$), $T_0 = 2346.81365$ | **NONE** (`Np=0` in Zink+20, HU+20) | **Cleanest lower-priority target.** Faint field M3 dwarf ($G=16.06$, $d=122\text{ pc}$, `RUWE=1.109/1.079`, `Rcont=0.0652`). **0 SIMBAD refs**, **0 rotation/EB/TESS TCE hits**, ZTF `nonvar-star` (`prob=0.957`). |

---

## Per-Target Detailed Audit

### 1. Target 1 (Primary): `EPIC 211423671` / `TIC 337608147` (`LP 485-40`)
- **Identity & Stellar Context:** `Gaia DR3 602129783262924544`, `2MASS J08405682+1159436`, `AllWISE J084056.97+115942.6`, `UCAC4 510-047913`, `LP 485-40`, `NLTT 20029`, `LSPM J0840+1159`, `PM I08409+1159`, `SDSS 1237670965381234931` (`RA = 130.237768 deg`, `Dec = +11.995032 deg` at Gaia J2016; high proper motion $\mu = (+228.43, -108.90)\text{ mas yr}^{-1}$; field M3.0 dwarf, $G = 14.95$, $BP-RP = 2.46$, $\varpi = 9.29\text{ mas}$, $d \approx 107.7\text{ pc}$, `Hardegree-Ullman+2020`: $T_{\text{eff}} = 3644\text{ K}$, $R_\star = 0.385\,R_\odot$, $M_\star = 0.378\,M_\odot$, $K_p = 15.087$).
- **Ephemeris & Harmonics (C5 & C18 Only; C16 Omitted):**
  - C5 epochs (BKJD): `2311.02407, 2346.61293, 2382.20179`
  - C18 epochs (BKJD): `3449.86759`
  - Harmonics checked: $P/2 = 17.79443\text{ d}$ (C5 mid-epochs `2328.81850, 2364.40736`; C18 `3432.07316, 3467.66202`), $P/3 = 11.86295\text{ d}$, $P/4 = 8.89722\text{ d}$, $2P = 71.17772\text{ d}$, $3P = 106.76658\text{ d}$.
- **Prior Literature & Catalogs:**
  - **SIMBAD:** 10 non-C16 references (`1995`–`2022`), exclusively proper-motion, EPIC (`2016ApJS..224....2H`), and SDSS/APOGEE M-dwarf catalogs. **0 exoplanet, transit, or EB papers.**
  - **Explicit K2 Null-Detection Receipts:** `Zink+2020` (`J/AJ/159/154`, C5): `Np = 0`, `CDPP10 = 394.0 ppm`; `Hardegree-Ullman+2020` (`J/ApJS/247/28`, C5 & C18): `Np = 0`.
  - **Gaia DR3 & DR4 Static:** `RUWE = 1.087` (DR3) / `1.053` (DR4), `ipd_frac_multi_peak = 0`, `non_single_star = 0`. **0 rows** in DR3/DR4 transit, EB, exoplanet-candidate, and NSS tables. `gaiadr4.vari_classifier_result`: `prob_solarlike = 0.985`, `prob_ep = 7.50e-5`, `prob_ecl = 3.72e-5`. `gaiadr4.vari_rotation_modulation`: `best_rotation_period = 9.765 d` (`amp = 7.3 mmag`, 1/4 valid segments).
  - **Rotation & Variability Caveats:** `Reinhold & Hekker (2020)` (`J/A+A/635/A43`) report weak modulation `Prot = 31.30 ± 8.15 d` (`HPeak = 0.48`, `Rvar = 0.77%`, C5) and `22.08 ± 2.63 d` (`HPeak = 0.50`, `Rvar = 0.50%`, C18). Note C5 `Prot = 31.3 ± 8.2 d` overlaps $35.59\text{ d}$ within $1\sigma$, though the inconsistent C18/Gaia periods and low amplitude suggest weak/uncertain rotational periodicity. `ZTF Arevalo+2026` (`J/A+A/705/A247`) flags `450_000517_zg_c10_q4` at `0.67"` (`g = 17.10`, `Std = 0.038 mag`, `nEpochs = 102`) as low-confidence `predClass = CV/Nova` (`prob = 0.433`, `predVarClass = Transient`), likely reflecting M-dwarf flares or high-PM photometric drift.
  - **Neighbors:** TIC v8.2 `Rcont = 0.0006`. Only 1 Gaia source within 30″ (`Gaia DR3 602129783262108288` at `6.55"`, very faint $G = 21.03$, $\Delta G = +6.08$). Closest VSX source is `ROT` at `296.0"`; closest ATLAS `dubious` source at `179.5"`; 1 Gaia DR4 `vari_rotation_modulation` neighbor (`602132841279638528`, $G = 17.14$, $P_{\text{rot}} = 23.16\text{ d}$) is far away at `67.7"`.
  - **Citizen Science / Zenodo / GitHub:** 0 hits in K2-OjOS full PDF, Planet Hunters C5/C18, Zooniverse (6 projects), Santoni 2026 (`25024946`), PHANTOM (70/70), Zenodo, OpenAlex, Crossref, DataCite. (1 GitHub issue string match `Charelene/FH2MP#558` confirmed as an unrelated Windows game crash log timestamp.)

---

### 2. Target 2 (Primary): `EPIC 211908826` / `TIC 175231884` (`Cl* NGC 2632 JS 260`)
- **Identity & Stellar Context:** `Gaia DR3 659698219229186688`, `2MASS J08385694+1851293`, `AllWISE J083856.90+185129.1`, `UCAC4 545-046820`, `Cl* NGC 2632 JS 260` (`JS260`), `Cl* NGC 2632 HSHJ 239`, `SDSS J083856.91+185129.2`, `PS1 130631297371020253` (`RA = 129.737044 deg`, `Dec = +18.858083 deg`; SIMBAD `otype = Er*`, M3.5–M4V, $G = 15.86$, $BP-RP = 2.73$, $\varpi = 5.55\text{ mas}$, $d \approx 180\text{ pc}$, $\mu = (-36.87, -12.88)\text{ mas yr}^{-1}$). High-confidence **Praesepe (NGC 2632 / M44)** member (`Cantat-Gaudin+18/20` `proba = 1.00`, `Rizzuto+17` `Pmemb = 100`, `Hunt & Reffert 2023` `Prob = 0.826`, `Godoy-Rivera+21` `Pmemb = 1.000`, `Pancino+26` `memRV = yes`).
- **Ephemeris & Harmonics (C5 & C18 Only; C16 Omitted):**
  - C5 epochs (BKJD): `2331.63178, 2380.90015`
  - C18 epochs (BKJD): `3464.80429`
  - Harmonics checked: **$P/2 = 24.634185\text{ d}$** (C5 mid-epochs `2306.99760, 2356.26596`; C18 `3440.17010`), $P/3 = 16.42279\text{ d}$, $P/4 = 12.31709\text{ d}$, $2P = 98.53674\text{ d}$.
- **Prior Literature & Catalogs:**
  - **SIMBAD:** 45 non-C16 references (`1991`–`2025`), exclusively Praesepe membership, rotation, X-ray/chromospheric activity, and cluster studies (including `Rizzuto+2017 ZEIT V`, `2017AJ....154..224R`, where `211908826` is a searched Praesepe member without a reported planet). **0 planet/transit/EB detections.**
  - **Explicit K2 Null-Detection Receipts:** `Zink+2020` (`J/AJ/159/154`, C5): `Np = 0`, `CDPP10 = 853.6 ppm`; `Hardegree-Ullman+2020` (`J/ApJS/247/28`, C5 & C18): `Np = 0`; `Hardegree-Ullman+2025` (`J/AJ/170/183`, Scaling K2 VIII, C5 & C18): **`Np = 0` in both C5 and C18**.
  - **CRITICAL FLAG 1 — Direct Rotational-Harmonic Alignment ($P \approx 2 P_{\text{rot}}$) with Double-Dipping & Spot Evolution:**
    - `Rebull+2017` (`J/ApJ/839/92`, Praesepe C5): **`PPer = 24.8265 d`**, `S/M = single`, **`DD = yes`** (double-dip light curve), **`Shch = yes`** (shape changer), `LC = 0.021`.
    - `Douglas+2017` (`J/ApJ/842/83`) & `Douglas+2019` (`J/ApJ/879/100`): **`Prot = 23.67 d`**, `RawAmp = 0.02055`, **`SE? = Y`** (spot evolution), `MP? = M` (maybe multi-periodic).
    - `Rampalli+2021` (`J/ApJ/921/167`): **`Prot = 24.20 d`** (`Qual = 1`, `pProt = 23.67 d`, **`Evol = 1`**).
    - `Reinhold & Hekker (2020)` (`J/A+A/635/A43`, C18): **`Prot = 13.37 ± 0.90 d`** (`Rvar = 3.17%`), and `Long+2023` (`J/ApJS/268/30`): **`PRot = 13.626 ± 1.569 d`** (half-period / double-dip harmonic).
    - **Collision geometry:** The candidate's **$P/2 = 24.634185\text{ d}$ sits within `0.78%` of `Rebull+2017`'s `24.8265 d` and `1.8%` of `Rampalli+2021`'s `24.20 d`** (i.e., $P = 49.268\text{ d} \approx 2 \times P_{\text{rot}}$). Combined with `DD = yes`, `Shch = yes`, `SE? = Y`, and `Rvar = 3.17%`, rotational/spot-trough aliasing is a top-tier vetting risk.
  - **CRITICAL FLAG 2 — Photometric Binary Main Sequence:** Elevated ~0.64–0.78 mag above the Praesepe single-star CMD across four independent catalogs: `Douglas+2019` (`dCMD = -0.643 mag`), `Godoy-Rivera+2021` (`J/ApJS/257/46`, `Delta = 0.778`, `FlagMT = bright`), `Rampalli+2021` (`dbprp = 0.638`, `dgrp = 0.643`), and `Pancino+2026` (`J/A+A/711/A67`, **`StarSample = binMS`**). Note Gaia astrometry remains low-RUWE (`RUWE = 1.062` DR3, rising slightly to `1.163` in DR4; `non_single_star = 0`), consistent with a tight or equal-mass photometric binary.
  - **Gaia DR3/DR4, Neighbors, Citizen Science:** 0 Gaia DR3/DR4 transit/EB/NSS hits (`DR4 vari_classifier_result`: `SOLARLIKE` `0.915`, `prob_ep = 4.41e-6`, `prob_ecl = 8.29e-4`); 0 Gaia neighbors within 30″; TIC `Rcont = 0.0012`; 0 ExoMiner++ TESS TCEs; 0 hits in K2-OjOS, Planet Hunters C5/C18, Zooniverse (6 projects), Santoni 2026, PHANTOM, Crossref, DataCite, GitHub. (1 Zenodo hit `17194631` is an unrelated mycology paper matching `"JS 260"`.)

---

### 3. Target 3 (Primary): `EPIC 211934092` / `TIC 184914188` (`AD 3413`)
- **Identity & Stellar Context:** `Gaia DR3 661068932271565696`, `2MASS J08452663+1914127`, `AllWISE J084526.61+1914126`, `AD 3413` (`Douglas+2017`), `PS1 131081313608994744`, `SDSS 1237667254530998558` (`RA = 131.360820 deg`, `Dec = +19.236815 deg`; SIMBAD `otype = Er*`, M4.5V, faint $G = 17.09$, $K_p = 17.20$, $BP-RP = 3.13$, $\varpi = 5.37\text{ mas}$, $d \approx 186\text{ pc}$, $\mu = (-36.51, -12.59)\text{ mas yr}^{-1}$). Confirmed **Praesepe (NGC 2632 / M44)** member (`Cantat-Gaudin+18/20` `proba = 0.90`, `Hunt & Reffert 2023` `Prob = 0.878`, `Rizzuto+17` `Pmemb = 100`, `Godoy-Rivera+21` `Pmemb = 1.000`, `Pancino+26` `memRV = yes`).
- **Ephemeris & Harmonics (C5 & C18 Only; C16 Omitted):**
  - C5 epochs (BKJD): `2306.98708, 2342.49542, 2378.00376`
  - C18 epochs (BKJD): `3443.25396`
  - Harmonics checked: $P/2 = 17.75417\text{ d}$ (C5 mid-epochs `2324.74125, 2360.24959`; C18 `3425.49979, 3461.00813`), $P/3 = 11.83611\text{ d}$, $2P = 71.01668\text{ d}$; modulation ratio $P / P_{\text{mod}} = 34.34–34.37$ (non-integer).
- **Prior Literature & Catalogs:**
  - **SIMBAD:** 37 non-C16 references (`2002`–`2025`), including Praesepe cluster/rotation papers, `Rizzuto+2017 ZEIT V` (`2017AJ....154..224R`, searched Praesepe member, no planet reported), and critically **`Stauffer+2018` (`2018AJ....156..275S`, *"The rotational evolution of young, binary M dwarfs"*)**. **0 prior reports of the `35.50834 d` signal.**
  - **Explicit K2 Null-Detection Receipts:** `Zink+2020` (`J/AJ/159/154`, C5): `Np = 0`, noisy `CDPP10 = 2351.0 ppm`; `Hardegree-Ullman+2020` (`J/ApJS/247/28`, C5 & C18): `Np = 0`.
  - **CRITICAL FLAG 1 — Suspicious `1.033–1.034 d` Modulation Explicitly Resolved:** This modulation is the star's **published Praesepe stellar rotation period** across 6 independent catalogs:
    - `Rebull+2017` (`J/ApJ/839/92`): **`PPer = 1.0330 d`**, **`SPer = 0.6037 d`**, `S/M = multi`, `Close = yes` (resolved close periods), `LC = 0.008`.
    - `Stauffer+2018` (`J/AJ/156/275`): **`P1 = 1.0330 d`**, **`P2 = 0.6037 d`**, `Mass = 0.256 Msun`, `Cluster = Pr`.
    - `Douglas+2017` (`J/ApJ/842/83`): **`Prot1 = 1.03 d`** (`Pw1 = 0.1123`, `RawAmp = 0.00760`), **`Prot2 = 0.6038 d`** (`Pw2 = 0.0429`).
    - `Douglas+2019` (`J/ApJ/879/100`), `Rizzuto+2017` (`J/AJ/154/224`), `Rampalli+2021` (`J/ApJ/921/167`): **`Prot = 1.03 d`** (`Qual = 1`).
    - `Godoy-Rivera+2021` (`J/ApJS/257/46`): **`Period = 1.0330 d`**.
    - `Long+2023` (`J/ApJS/268/30`): **`PRot = 1.034 ± 0.178 d`** (`PSNR = 14.51`).
  - **CRITICAL FLAG 2 — Published Young Photometric Binary M Dwarf:** Explicitly listed in **Stauffer+2018 (`J/AJ/156/275`)** as a multi-periodic rapid-rotating Praesepe binary M dwarf (`P1 = 1.0330 d`, `P2 = 0.6037 d`), and sits **~0.63–0.78 mag above the Praesepe single-star CMD** (`Douglas+2019` `dCMD = -0.781 mag`; `Godoy-Rivera+2021` `Delta = 0.630`, `FlagMT = bright`; `Rampalli+2021` `dbprp = 0.898`, `dgrp = 0.930`; `Pancino+2026` `StarSample = binMS`). Low Gaia `RUWE = 1.012` (DR3) / `1.016` (DR4) with `ipd_frac_multi_peak = 2` (DR3) implies an unresolved close binary (significant flux dilution and binary-component ambiguity).
  - **CRITICAL FLAG 3 — Prior TESS SPOC `FP` TCEs (`ExoMiner++`, `J/AJ/170/287`):** Valizadegan et al. (2025) catalog **two TESS 2-min SPOC TCEs** on `TIC 184914188`:
    - `184914188-1-S46`: $P = 13.586856\text{ d}$, $\text{Dur} = 0.06785\text{ d}$, $R_p = 16.54\,R_\oplus$, $\text{MES} = 8.95$, `EScore = 3.12e-3`, **`ELab = FP`**.
    - `184914188-1-S42-46`: $P = 44.484894\text{ d}$, $\text{Dur} = 0.09314\text{ d}$, $R_p = 11.82\,R_\oplus$, $\text{MES} = 8.50$, `EScore = 3.86e-5`, **`ELab = FP`**.
    - Neither TESS period matches `35.50834 d` or its harmonics (`17.754 d`, `11.836 d`); both are vetted `FP`.
  - **Neighbors, Gaia DR3/DR4, Citizen Science:** TIC `Rcont = 0.1105` (highest contamination of the 4 targets; Gaia neighbors at `15.94"` $G = 18.46$ and `25.79"` $G = 16.20$, both non-variable/non-NSS in Gaia DR3/DR4). 0 Gaia DR3/DR4 transit/EB/NSS hits (`DR4 vari_classifier_result`: `prob_solarlike = 0.548`, `prob_yso = 0.167`, `prob_ep = 2.98e-6`, `prob_ecl = 1.07e-4`). 0 hits in K2-OjOS, Planet Hunters C5/C18, Zooniverse (6 projects), Santoni 2026, PHANTOM, Zenodo, OpenAlex, Crossref, DataCite, GitHub.

---

### 4. Target 4 (Optional Lower Priority): `EPIC 211642289` / `TIC 21336595` (`PM I08400+1507`)
- **Identity & Stellar Context:** `Gaia DR3 657573550446835712`, `2MASS J08400489+1507452`, `AllWISE J084004.88+150743.9`, `PM I08400+1507` (`J/AJ/155/23`), `SDSS 1237667537998643547` (`RA = 130.020325 deg`, `Dec = +15.128711 deg`; field M3 dwarf, $G = 16.06$, $K_p = 16.20$, $BP-RP = 2.76$, $\varpi = 8.22\text{ mas}$, $d \approx 121.6\text{ pc}$, $\mu = (-20.33, -100.01)\text{ mas yr}^{-1}$, `Hardegree-Ullman+2020`: $T_{\text{eff}} = 3647\text{ K}$, $R_\star = 0.316\,R_\odot$, $M_\star = 0.293\,M_\odot$).
- **Ephemeris & Harmonics (C5 & C18 Only; C16 Omitted):**
  - C5 epochs (BKJD): `2319.64070, 2346.81365, 2373.98660`
  - C18 epochs (BKJD): `3433.73165, 3460.90460`
  - **$P/2$ suspect (`13.586475 d`):** C5 intermediate epochs `2306.05422, 2333.22718, 2360.40012`; C18 `3420.14518, 3447.31812`. Other harmonics checked: $P/3 = 9.05765\text{ d}$, $P/4 = 6.79324\text{ d}$, $2P = 54.34590\text{ d}$.
- **Prior Literature, Catalogs & Neighbors:**
  - **SIMBAD:** Not present in SIMBAD (`0` entries, `0` refs).
  - **Explicit K2 Null-Detection Receipts:** `Zink+2020` (`J/AJ/159/154`, C5): `Np = 0`, `CDPP10 = 780.6 ppm`; `Hardegree-Ullman+2020` (`J/ApJS/247/28`, C5 & C18): `Np = 0`.
  - **Gaia DR3/DR4 & Variability:** `RUWE = 1.109` (DR3) / `1.079` (DR4), `ipd_frac_multi_peak = 0`, `non_single_star = 0`. **0 rows** in DR3/DR4 transit, EB, rotation, exoplanet-candidate, and NSS tables (`DR4 vari_classifier_result`: `prob_other = 0.915`, `prob_solarlike = 0.541`, `prob_ep = 2.11e-5`, `prob_ecl = 3.95e-5`). `ZTF Arevalo+2026` classifies target at `0.27"` (`g = 18.48`) as `nonvar-star` (`prob = 0.957`). **0 hits** in all rotation/EB/variable catalogs, VSX, ExoMiner++ TESS TCEs.
  - **Neighbors:** TIC `Rcont = 0.0652`. 1 faint Gaia source within 30″ (`657573511791440000` at `16.70"`, $G = 18.99$, non-variable/non-NSS).
  - **Citizen Science / Zenodo / GitHub:** 0 genuine astronomy hits across K2-OjOS, Planet Hunters C5/C18, Zooniverse (6 projects), Santoni 2026, PHANTOM, OpenAlex, Crossref, DataCite. (False-positive numeric collisions verified and dismissed: Zenodo record ID `21336595` = law article; GitHub `delvtech/council-kit#130` = PNG attachment URL containing `211642289`.)

---

## Audit Coverage Matrix (All 4 Targets; C16-Blind)

| Channel | Scope & Method | Outcome | Receipt |
|---|---|---|---|
| **SIMBAD TAP** | Direct ID lookup + 180″ cones + `ident` aliases + `h_link` + two-step `has_ref`/`ref` (C16 bibcodes scrubbed) | 0 planet/transit/EB refs across T1 (`10`), T2 (`45`), T3 (`37`), T4 (`0`); revealed T2 (`JS 260`) & T3 (`AD 3413`) Praesepe membership & `Stauffer+2018` binary paper on T3 | [01_ident_ephem_simbad_local.json](../data/01_ident_ephem_simbad_local.json), [04_citizensci_zenodo_k2ojos_bib.json](../data/04_citizensci_zenodo_k2ojos_bib.json) |
| **Gaia DR3 & DR4 Static** | Target + 120″ neighbor cones across 25 DR3/DR4 `gaia_source`, `gaia_exoplanet_candidates`, `vari_*`, and non-RV `nss_*` tables (0 epochs/RV/spectra) | 0 transit/EB/NSS hits on any target or neighbor; all 4 low-RUWE (`1.01–1.16`); DR4 `prob_ep <= 7.5e-5`, `prob_ecl <= 8.3e-4`; T1 DR4 `Prot = 9.765 d` | [02_gaia_vsx_eb_rot_neighbors.json](../data/02_gaia_vsx_eb_rot_neighbors.json), [05_targeted_verify_and_deep_audit.json](../data/05_targeted_verify_and_deep_audit.json) |
| **AAVSO VSX & 26 Variable / EB / Rotation / Cluster Catalogs** | Live VSX JSON (300″) + VizieR VSX, GCVS, ASAS-SN, ZTF (`Chen+20`, `Arevalo+26`), ATLAS, CRTS, Gaia EB, Prša+22, Kirk+16, Armstrong+15/16, Rebull+17, Douglas+17/19, Rampalli+21, Reinhold+20 (C5/C18), Libralato+16, Rizzuto+17, Cantat-Gaudin+18/20, Hunt+23, Hardegree-Ullman+23, Kervella+22, El-Badry+21, Stauffer+18 | 0 EB/planet hits; resolved T2 rotation (`23.67–24.83 d`, `DD=yes`, `Shch=yes`, `SE?=Y`, `binMS`), T3 rotation (`1.0330 d` + `0.6037 d` binary in `Stauffer+18`, `binMS`), and T1 weak rotation (`31.3/22.1 d`) | [02_gaia_vsx_eb_rot_neighbors.json](../data/02_gaia_vsx_eb_rot_neighbors.json), [06_github_stauffer2018_readme_verify.json](../data/06_github_stauffer2018_readme_verify.json) |
| **VizieR K2 C5/C18, Single-Transit, TESS & Keyword Cones** | 32 targeted catalogs (120″/30″) + 13 exact-EPIC queries + 5 keyword cones (`K2`, `exoplanet`, `transit`, `eclipsing`, `rotation`, 10″) + TIC v8.2 / Huber+16 / AllWISE / UCAC4 (`J/AJ/156/78`, `J/AJ/162/259/table2`, `J/ApJ/926/191` strictly banned) | 0 K2 transit/EB/single-transit hits; explicit `Np=0` in `Zink+20`, `HU+20`, `HU+25` (T2); discovered 2 disjoint TESS SPOC `FP` TCEs on T3 in `ExoMiner++` (`J/AJ/170/287`), plus `Pancino+26` `binMS`, `Godoy-Rivera+21`, `Long+23` | [03_vizier_k2_c5_c18_surveys.json](../data/03_vizier_k2_c5_c18_surveys.json), [05_targeted_verify_and_deep_audit.json](../data/05_targeted_verify_and_deep_audit.json) |
| **K2-OjOS Full Published PDF** | `Castro-González+2022` (MNRAS 509, 1075) via `digibuo.uniovi.es` (`15.95 MB`, `107,872` chars, positive control: `37` unique `EPIC 21xxxxxxx`; temp file deleted post-scan) | **0 hits** across all 4 targets & aliases | [04_citizensci_zenodo_k2ojos_bib.json](../data/04_citizensci_zenodo_k2ojos_bib.json) |
| **Planet Hunters Talk (C5 & C18; C16-Blind)** | 20 non-C16 K2 threads incl. `DPH00019on` (C5 K2 Finds, multi-page) & `DPH0001l84` (C18 K2 Finds) + cached `bib211` C5 HTML; `DPH0001l71` & `DPH0001ici` strictly skipped | **0 hits** across all 4 targets & aliases | [04_citizensci_zenodo_k2ojos_bib.json](../data/04_citizensci_zenodo_k2ojos_bib.json), [01_ident_ephem_simbad_local.json](../data/01_ident_ephem_simbad_local.json) |
| **Zooniverse Talk API (`/searches`)** | 6 projects (`Exoplanet Explorers` 3757, `Planet Hunters TESS` 7929, `Eclipsing Binary Patrol` 22939, `Planet Patrol` 12894, `SuperWASP` 6767, `NGTS` 11435) across EPIC, TIC, Gaia & aliases | **0 hits** (`0` API errors across all 4 targets) | [05_targeted_verify_and_deep_audit.json](../data/05_targeted_verify_and_deep_audit.json) |
| **Zenodo, Santoni (2026), PHANTOM, Global Indexes, Local Caches & GitHub** | Live Zenodo ID/alias queries; Santoni `25024946` deep EPIC receipt (`8` EPICs, none matching T1–T4) + live DataCite (`2` Santoni K2 DOIs = `25024945`/`25024946`); PHANTOM live count (`70`); OpenAlex, Crossref, DataCite, GitHub issues, `./refs` (`exo_tree`, `sky_tree`, `tess-*.md`, `refs/zen`), `./bib211`, `./bib187` | **0 astronomy priority hits** (dismissed non-astronomy string collisions on Zenodo `17194631`/`21336595` and GitHub `FH2MP#558`/`council-kit#130`) | [04_citizensci_zenodo_k2ojos_bib.json](../data/04_citizensci_zenodo_k2ojos_bib.json), [05_targeted_verify_and_deep_audit.json](../data/05_targeted_verify_and_deep_audit.json), [06_github_stauffer2018_readme_verify.json](../data/06_github_stauffer2018_readme_verify.json) |

---

## Caveats & Residual Blind Spots

1. **Intentional C16 Blindness:** All Campaign 16-specific literature, catalogs (`Yu+2018 J/AJ/156/78`, `Zink+2021 table2`, `Zinn+2022`), Planet Hunters threads (`DPH0001l71`, `DPH0001ici`), and C16 rows of multi-campaign catalogs were strictly excluded. Any C16-only mention remains intentionally unaudited.
2. **arXiv / MAST / ExoFOP Delegation:** Per task instructions, `arxiv.org` (cooldown), `MAST`, and `ExoFOP` were not queried (handled by parent). Unindexed 2025–2026 arXiv-only preprints absent from VizieR/OpenAlex/Crossref/DataCite/Zenodo remain a residual blind spot.
3. **Private / Unindexed Channels:** Closed forums, private spreadsheets, and unindexed repositories cannot be audited.
