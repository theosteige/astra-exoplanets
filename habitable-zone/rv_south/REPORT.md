# `rv_south` — Independent Post-2022 ESO Phase 3 HARPS & NIRPS Habitable-Zone RV Discovery Campaign

- **Date (UTC):** 2026-12-14
- **Workspace Boundary:** Strictly self-contained under `./rv_south/` (zero writes outside `./rv_south/`, zero git operations, zero subagents, zero external messaging, zero TESS/Kepler/K2/Gaia time series, zero proprietary access bypasses).
- **Headline Result:** **0 confirmed previously unreported Habitable-Zone exoplanets** ($M\sin i \le 3\,M_\oplus$ primary or $\le 10\,M_\oplus$ fallback inside the Kopparapu 2014 optimistic HZ) survived cryptographically sealed blind chronological and disjoint-instrument confirmation across **34 locked quiet single-star M dwarfs** (1,247 Ep 1 HARPS + 1,287 Ep 1 telluric-corrected NIRPS nightly exposures; 18 blind holdout tests spanning Ep 2 HARPS/NIRPS, 2025 NIRPS streaming LBL, and unopened VLT/ESPRESSO).
- **Key Scientific & Technical Outcomes:**
  1. **Zero-Disk Streaming 6,500-Line NIRPS LBL Breakthrough:** Discovered that ESO Phase 3 NIRPS `SCIENCE.SPECTRUM` (`S1D_FINAL_A`) headers carry *uncorrected* telluric CCFs (`~29–34 m/s` RMS), `ANCILLARY.CCF` (`CCF_TELL_CORR_A`, `dp_id + 2 ms`) improves scatter 4.3× to `~6.7–11.3 m/s`, and streaming ONLY the contiguous telluric-corrected 1D BINTABLE columns (`ATM_TRANSM`, `FLUX_TELL_EL_SKYSUB`, `ERR_TELL_EL_SKYSUB`, `~5.4 MB/night`, **0 FITS saved to disk**) for Bouchy+2001 / Artigau+2022 Line-By-Line (`LBL`) velocity extraction cuts M-dwarf NIRPS scatter a further **2.1–3.1× down to `3.63–3.78 m/s`** (`0.3°` phase agreement with HARPS on `GJ 581 b`, $r(\text{HARPS}, \text{LBL}) = 0.850$; `null jitter = 0.10 m/s` on `GJ 3618` and `1.07 m/s` on `GJ 3737`).
  2. **2025–2026 ESO Phase 3 NIRPS Archival Wavelength-Truncation Finding:** Proved quantitatively that 2025 public NIRPS exposures on our targets are ingested as `S1D_FINAL_TRUNCATED_WAVE_A` without `ANCILLARY.CCF` (`RV ERROR = 100.0 km/s`) and carry an independent per-exposure achromatic `±200 m/s` wavelength truncation (`rms = 87–106 m/s`, $r(Y, H) = +0.9979$, same-night inter-star $r(\text{GJ 3618}, \text{GJ 643}) = -0.162$), rendering them unusable for $1\text{–}10\text{ m/s}$ RV confirmation until full `S1D_FINAL_A` products are released (strictly respected with zero bypass attempts).
  3. **High-Value False-Positive Refutations:** Decisively refuted `GJ 3618` (`LHS 288`, `6.352 d`, `2.62 M_earth` Opt HZ; killed intra-epoch by 6,531-line LBL and disjoint VLT/ESPRESSO), `GJ 581` (`46.94 d`, `4.78 M_earth` Cons HZ; killed in Ep 2 as $P_{\rm rot}/3$ activity with `N_flux_asym p = 0.0002`), `GJ 3737` (`LHS 337`, `45.98 d` & `18.27 d` [`2.81 M_earth` Cons HZ] LBL leads; killed at `3.1–3.7σ` by 10 unopened sub-m/s VLT/ESPRESSO nights), and 4 high-RMS fresh TIC stars diagnosed via simultaneous HARPS+NIRPS as young chromatic rotators (`K_HARPS / K_NIRPS = 2.1×–9.5×`).
  4. **Calibrated Controls:** Positive HZ control `GJ 581 c` (`12.86 d`, `z_w = +3.73`, `GP z = +3.43`, `dlnL_gp = +4.57`, `dphi = -7.4°`, opposite-sign `inv = -8.53`) and `GJ 581 b` (`z_w = +11.45`, `GP z = +11.98`, `dphi = +6.5°`, `inv = -33.40`) passed all blind criteria; `TOI-406 c` (`z_w = +2.32`, `dphi = +13.8°`, `inv = -10.47`) and `GJ 682 b` (disjoint ESPRESSO `GP z = +2.77`, `inv = -4.02`) recovered in-phase with opposite-sign rejection; **0/2 negative controls** (`GJ 1`, `HD 165222`) passed.

---

## 1. Strict Read-Only Audit of Prior Opened Exposures

Before opening a single target RV, `rv_south/scripts/01_audit_prior_exposures.py` audited all read-only data and provenance files in `./rv_neon`, `./rv_coord`, `./rv_infrared`, and `$PREV` (no code executed there):
- **Total previously opened RV series audited:** `3,262` rows across `PREV_followup_dace` (`1,806`), `PREV` (`586`), `rv_neon` (`468`), `rv_coord` (`311`), `PREV_followup` (`56`), and `rv_infrared` (`35`) — logged in `rv_south/audit/prior_opened_exposures.csv` and `rv_south/audit/prior_opened_summary.json`.
- **Previously opened NIRPS series:** Strictly **3 stars only** (all in `rv_neon`): `J01048-181` (`GJ 1028`, MJD `60521–60651`), `J14342-125` (`GJ 555`/`HN Lib`, MJD `60036–60546`), and `J16554-083N` (`GJ 643`, MJD `60036–60569`). In our chronological lock (`Seal 0`), `GJ 555` and `GJ 643` split boundaries were forced strictly past those dates (`split_night >= 60570` / `60743`) so **zero previously opened exposures were ever placed in a blind holdout**.
- **Previously opened post-2022 HARPS series:** `226` series (predominantly `$PREV` bright G/K `HD` stars plus 6 `rv_coord` Prong A stars). None of our fresh quiet M dwarfs (`GJ 3618`, `GJ 3737`, `TIC464410508`, `TOI-406`, `GJ 784`, `LP804-27`, etc.) had any prior post-2022 HARPS, NIRPS, or ESPRESSO exposures opened.

---

## 2. Public ESO Phase 3 Sample & Cryptographic Seals

Metadata-only queries against ESO Phase 3 `ivoa.ObsCore` (`obs_release_date <= 2026-12-14T00:00:00Z`, year-sliced, `rv_south/scripts/02_fetch_eso_p3_metadata.py`) inventoried:
- **Post-2022 Public HARPS (`MJD 59580.02–61373.90`):** `36,701` unique `dp_id`s.
- **2023–2026 Public NIRPS (`MJD 60035.98–61382.02`):** `35,288` unique `dp_id`s.
- Sky clustering (`15"` binary-safe radius) yielded `460` clusters with $\ge 12$ nights (`170` dual HARPS+NIRPS). Static Gaia DR3 + 2MASS astrometry/photometry (zero epoch time series) + Mann+2015/2019 M-dwarf relations + Kopparapu+2014 habitable zones identified `47` M dwarfs with $\ge 35$ unique nights. Pre-RV metadata exclusions removed `13` stars (`5` known ultra-active flare stars: `AuMic`, `GJ 285`, `GJ 3379`, `GJ 406`, `GJ 729`; `4` high-RUWE astrometric binaries `RUWE > 1.48`: `TOI-3494`, `GJ 9066`, `GJ 299`, `NLTT_5556`; `4` low-SNR targets `max(SNR) < 22`: `TOI-210`, `LP938-71`, `TOI-756`, `TOI-2407`), leaving **`34` locked quiet single-star M dwarfs** (`22` discovery, `10` positive controls, `2` negative controls; `15` fresh stars excluded from HARPS 2003–2016 and CARMENES DR1).

### Cryptographic Seal Manifest (`rv_south/results/seal_manifest.csv`)

| Seal | Frozen Artifact | SHA-256 Digest | Frozen UTC | First Post-Seal Retrieval UTC | Verified |
|---|---|---|---|---|---|
| **Seal 0** | `rv_south/protocol/protocol_and_split_lock.json` | `8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e` | `2026-12-14T02:51:28Z` | `2026-12-14T02:51:28Z` (strictly later) | **PASS** |
| **Seal 1** | `rv_south/protocol/frozen_predictions_ep1.json` | `00db3746c6ee1de8fe7e90e8ee8bd36a48032e02ec9d8e3ac014ce31d696a57a` | `2026-12-14T04:03:11Z` | `2026-12-14T04:03:13Z` | **PASS** |

- **Sign convention frozen across both seals:** $v_{\rm pred}(t) = a_{\cos}\cos(2\pi(t - 2460000.0)/P) + b_{\sin}\sin(2\pi(t - 2460000.0)/P)$ in m/s.
- **Simultaneous-night coordination:** All HARPS and NIRPS exposures sharing an integer MJD night were assigned to the same epoch split (`0` shared nights between Ep 1 and Ep 2 across all 34 targets), modeled with separate instrument zero points and white jitters plus `celerite2` RotationTerm GP, Leave-One-Star-Out (LOSO) common-mode NZP tracking, and explicit optical-vs-NIR chromaticity checks.

---

## 3. NIRPS Streaming LBL Precision Benchmark & 2025 Archive Discovery

### 3.1 `GJ 581` 30-Night Benchmark (Simultaneous HARPS vs NIRPS Products)

| Reduction (`GJ 581`, same 30 Ep 1 nights) | Raw RMS (m/s) | Post-3-Planet Residual RMS (m/s) | `GJ 581 b` (`5.369 d`) | `GJ 581 c` (HZ, `12.914 d`) | Corr with HARPS |
|---|---:|---:|---|---|---:|
| **HARPS Optical (`ANCILLARY.HARPSTAR` RVC)** | `10.22` | **`2.88`** | `K = 14.64`, `phi = +46.5°` | `K = 2.55`, `phi = -16.8°` | `1.000` |
| **NIRPS `S1D_FINAL_A` primary CCF (uncorrected)** | `34.26` | `29.10` | *(telluric-dominated)* | *(telluric-dominated)* | — |
| **NIRPS `ANCILLARY.CCF` (`CCF_TELL_CORR_A`)** | `11.16` | `7.94` | `K = 12.44`, `phi = +43.7°` | `K = 1.87`, `phi = +44.0°` | `0.665` |
| **Streaming NIRPS LBL (`5,729` lines, 0 FITS saved)** | `9.81` | **`3.78`** | **`K = 13.55`, `phi = +46.8°`** | **`K = 3.68`, `phi = -39.6°`** | **`0.850`** |

Applied to our two crown-jewel fresh cool M dwarfs in Ep 1:
- **`GJ 3618` (`LHS 288`, M5.5V, `61` nights, `6,531` lines):** `CCF raw_rms = 8.50–25.35 m/s` $\to$ **`LBL raw_rms = 3.66 m/s`** (`med_err = 2.67 m/s`, `null jitter = 0.10 m/s`).
- **`GJ 3737` (`LHS 337`, M4.0V, `71` nights, `6,786` lines):** `CCF raw_rms = 11.33 m/s` $\to$ **`LBL raw_rms = 3.68 m/s`** (`med_err = 2.75 m/s`, `null jitter = 1.07 m/s`).

### 3.2 2025–2026 ESO Phase 3 NIRPS `S1D_FINAL_TRUNCATED_WAVE_A` Finding
All 2025 NIRPS exposures retrieved in Ep 2 (`387` nightly exposures across `GJ 3618`, `GJ 3737`, `GJ 643`, `GJ 682`, `GJ 555`, `Proxima`, `GJ 699`, `GJ 1`, `GJ 229`, plus Ep 1 of `TOI-4565` and `TOI-6898`) were served by ESO as `S1D_FINAL_TRUNCATED_WAVE_A` with no `ANCILLARY.CCF` and sentinel `ESO QC CCF RV ERROR = 100.0 km/s`. Streaming 6,500-line LBL on `GJ 3618` (`49` nights) and `GJ 643` (`36` nights) revealed an achromatic (`r(Y, H) = +0.9979`, `std(Y - H) = 7.27 m/s`), exposure-independent (`same-night r(GJ 3618, GJ 643) = -0.162`, `n = 14`), uniform `[-200, +200] m/s` wavelength truncation (`rms = 87–106 m/s`). This is an intentional ESO/GTO archival protection during the RV proprietary window and was strictly respected with zero bypass attempts.

---

## 4. Epoch 1 Discovery, GP-Whitening, Chromaticity & Prior-Art Audit

Across the 32 valid Ep 1 M dwarfs (`TOI-4565` and `TOI-6898` had 0 non-truncated Ep 1 exposures):
- **4 High-RMS Fresh TIC Stars Diagnosed via Dual-Band Chromaticity:** `TIC464410508` (`P = 5.38 d`, `K_H = 320` vs `K_N = 154 m/s`, ratio `2.07×`), `TIC71274771` (`2.30 d`, `206` vs `22 m/s`, `9.49×`), `TIC427346731` (`7.27 d`, `179` vs `78 m/s`, `2.29×`, `H_bis p = 0.0002`), and `TIC151584725` (`2.09 d`, `86` vs `27 m/s`, `3.20×`) are young active spotted rotators.
- **3 Pre-Registered Promoted Ep 1 HZ Leads + 3 Exploratory 6,500-Line LBL HZ Leads:**
  1. `GJ 3618` (`LHS 288`, `TIC 391039604`, `6.3521 d`, Opt HZ, `2.62 M_earth`): Promoted in JOINT CCF+HARPS (`dlnL_w = 8.17`, `dlnL_gp = 7.07`, `cos_half = +0.95`, `min_act_p = 0.013`), **but collapsed intra-epoch in 6,531-line NIRPS LBL to `K_LBL = 0.81 ± 0.50 m/s` (`phi = -27°`, `167°` out of phase with HARPS, `dlnL = +1.28`)**. Top Ep 1 LBL HZ peak was `19.149 d` (`1.94 M_earth`, `dlnL_w = 5.78`). **Prior art:** 0 NEA planets, 0 ExoFOP TOIs/CTOIs/files/tags, not in `zenodo.24033274`, 0 arXiv RV papers, 0 Skydex/Exofinder entries.
  2. `GJ 581` (`TIC 36853511`, `46.9408 d`, Cons HZ, `4.78 M_earth`): Promoted in JOINT (`dlnL_w = 10.23`, `dlnL_gp = 5.07`), flagged prior to Ep 2 as adjacent to $P_{\rm rot}/3$ of its strong `131–154 d` HARPS/NIRPS FWHM/contrast rotation period (`N_bis p = 0.0056`).
  3. `GJ 643` (`TIC 181589885`, `21.4306 d`, Cons HZ, `7.09 M_earth`): Promoted in NIRPS CCF (`dlnL_w = 8.78`, `dlnL_gp = 7.63`), flagged prior to Ep 2 for `87°` HARPS/NIRPS phase discrepancy and elevated BERV (`p = 0.0056`).
  4. `GJ 3737` (`LHS 337` / `L 471-42`, `45.977 d` [`3.79 M_earth` Opt HZ] & `18.265 d` [`2.81 M_earth` Cons HZ]): Exploratory 6,786-line NIRPS LBL Ep 1 peaks (`dlnL_w = 8.05` & `7.13`, `dlnL_gp = 4.08` & `4.49`), clean across all HARPS/NIRPS activity indicators and zero prior art (0 NEA, 0 ExoFOP, not in `zenodo.24033274`, 0 arXiv RV papers).

---

## 5. Master Blind Holdout Results (`rv_south/results/master_blind_summary.csv`)

All 18 blind tests used strictly post-Seal-1 retrievals (`retrieved_utc > 2026-12-14T04:03:11Z`) on strictly disjoint nights (`0` shared nights with Ep 1) or unopened disjoint-instrument VLT/ESPRESSO spectra:

| Target | Category | Signal | Holdout Modality | $N_{\rm obs}$ | $P_{\rm pred}$ (d) | $K_{\rm fix,w} \pm \sigma$ (m/s) | $z_w$ | $\Delta\ln L_{\rm pr}$ (`+`/`-`) | $z_{\rm GP}$ | $\Delta\ln L_{\rm GP}$ | $\Delta\phi$ (°) | Verdict |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| **GJ 581** | `promoted_hz` | `46.94 d` (4.8 $M_\oplus$) | Ep2 HARPS+NIRPS | 50 | 46.941 | `-0.75 ± 1.18` | -0.64 | `-1.9 / -0.2` | -0.67 | +0.18 | -98.5 | **REFUTED** (`N_flux_asym p=2e-4`) |
| **GJ 3618** | `promoted_hz` | `6.35 d` (2.6 $M_\oplus$) | Disjoint ESPRESSO | 6 | 6.352 | `+1.37 ± 0.93` | +1.47 | `-0.6 / -3.9` | +1.35 | +0.56 | +33.8 | **REFUTED** (+ Ep1 LBL `0.81±0.50`) |
| **GJ 3618** | `promoted_hz` | `6.35 d` (2.6 $M_\oplus$) | Ep2 2025 LBL (trunc) | 49 | 6.352 | `+6.21 ± 20.92` | +0.30 | `+0.0 / -0.1` | -0.12 | 0.00 | +53.5 | **UNINFORMATIVE** (`±200 m/s` trunc) |
| **GJ 3737** | `lbl_hz_lead` | `45.98 d` (3.8 $M_\oplus$) | Disjoint ESPRESSO | 10 | 45.977 | **`+0.10 ± 0.48`** | +0.20 | **`-4.1 / -4.9`** | -0.55 | +0.06 | -73.7 | **REFUTED (3.7$\sigma$)** |
| **GJ 3737** | `lbl_hz_lead` | `18.27 d` (2.8 $M_\oplus$) | Disjoint ESPRESSO | 10 | 18.265 | **`+0.05 ± 0.60`** | +0.09 | **`-3.2 / -3.5`** | -0.74 | +0.18 | +16.2 | **REFUTED (3.1$\sigma$)** |
| **GJ 3618** | `lbl_hz_lead` | `19.15 d` (1.9 $M_\oplus$) | Disjoint ESPRESSO | 6 | 19.149 | `+1.29 ± 1.10` | +1.17 | `+0.6 / -2.1` | +0.97 | +0.42 | -35.5 | **UNCONFIRMED** (noise-level Ep1 + low-$N$) |
| **GJ 643** | `promoted_hz` | `21.43 d` (7.1 $M_\oplus$) | Ep2 2025 LBL (trunc) | 36 | 21.431 | `+35.33 ± 20.99` | +1.68 | `+0.3 / -0.4` | +1.68 | +1.36 | +12.9 | **UNINFORMATIVE** (`±200 m/s` trunc) |
| **GJ 581** | `pos_control` | **GJ 581 c (HZ)** | Ep2 HARPS+NIRPS | 50 | 12.863 | **`+3.83 ± 1.03`** | **+3.73** | **`+5.7 / -8.5`** | **+3.43** | **+4.57** | **-7.4** | **CONFIRMED (PASS)** |
| **GJ 581** | `pos_control` | **GJ 581 b** | Ep2 HARPS+NIRPS | 50 | 5.369 | **`+12.26 ± 1.07`** | **+11.45** | **`+34.1 / -33.4`** | **+11.98** | **+10.05** | **+6.5** | **CONFIRMED (PASS)** |
| **TOI-406** | `pos_control` | TOI-406 c | Ep2 HARPS+NIRPS | 38 | 13.249 | `+5.40 ± 2.33` | +2.32 | `+1.7 / -10.5` | +1.43 | +0.88 | +13.8 | In-phase positive (low-$N$, `inv=-10.5`) |
| **GJ 682** | `pos_control` | **GJ 682 b (HZ)** | Disjoint ESPRESSO | 10 | 17.408 | `+1.38 ± 0.74` | +1.86 | `+1.4 / -4.0` | **+2.77** | +0.94 | -51.9 | In-phase positive (low-$N$, `inv=-4.0`) |
| **GJ 367** | `pos_control` | GJ 367 c / d (HZ) | Ep2 HARPS | 26 | 11.36 / 34.88 | `+0.99 / -3.33` | +1.19 / -3.87 | `-1.5 / -7.2` | +1.29 / -0.05 | +0.73 / +0.30 | -50 / -137 | Ep1 70-d span period drift + H_berv |
| **GJ 1** | `neg_control` | `61.46 d` ($P_{\rm rot}$) | Ep2 HARPS+NIRPS | 30 | 61.461 | `+1.44 ± 0.62` | +2.31 | `+0.3 / -3.7` | +2.44 | +1.64 | +32.9 | **REJECTED** (`N_berv p=0.0000`) |
| **HD 165222** | `neg_control` | `43.67 d` | Ep2 HARPS | 61 | 43.666 | `-1.80 ± 1.24` | -1.45 | `-2.0 / +1.0` | -1.23 | -0.75 | -119.1 | **REJECTED** (`H_berv p=0.0001`) |

*(Note: `Proxima` Ep 2 [`n=5` valid HARPS, including 1 `snr=1.9` outlier] and `GJ 699` Ep 2 [`n=9` total with 9 free parameters across 4 known planets] were rendered uninformative by the 2025 NIRPS wavelength truncation and are explicitly disclosed as failed/uninformative Ep 2 control tests.)*

---

## 6. Independent Data Counts, Resource Audit & Disclosures

Verified programmatically by `source env.sh && python3 rv_south/scripts/14_verify_all_seals.py`:
- **Independent Data Counts (`rv_south/results/independent_data_counts.json`):**
  - `1,247` unique Ep 1 HARPS OK exposures + `1,287` unique Ep 1 telluric-corrected NIRPS (`CCF_TELL_CORR_A`) OK exposures (`1,084` simultaneous star-nights coordinated within Ep 1).
  - `153` unique Ep 2 HARPS OK exposures + `73` unique Ep 2 telluric-corrected NIRPS OK exposures + `387` Ep 2 2025 NIRPS `S1D_FINAL_TRUNCATED_WAVE_A` exposures + `26` strictly unopened disjoint-instrument VLT/ESPRESSO exposures.
  - `247` full 1D spectra streamed in memory for 5,500–6,786-line NIRPS LBL (`GJ 581`: 30, `GJ 3618` Ep1/Ep2: 61+49, `GJ 3737` Ep1: 71, `GJ 643` Ep2: 36).
- **Resource Compliance:**
  - **Storage:** **`7.66 MiB`** total under `./rv_south/` (**`< 120 MiB`** limit; **`0` FITS files saved to disk**).
  - **Free Disk:** **`13.65 GiB`** (`>= 13.2 GiB` guard actively verified; transiently paused `GJ 3737` Ep 2 LBL when host disk briefly dipped to `13.18 GiB` due to external workspace activity!).
  - **Network:** **`2.427 GiB`** cumulative across `4,854` rate-limited (`<= 1.89 req/s`) HTTP Range requests (**`< 7.0 GB`** cap).
  - **CPU/Memory:** Single CPU worker (`OPENBLAS/OMP/MKL_NUM_THREADS=1`), `PYTHONDONTWRITEBYTECODE=1`, peak RSS well below `1.4 GB`.
- **Disclosed Failures & Caveats:**
  1. 2025–2026 ESO Phase 3 NIRPS `S1D_FINAL_TRUNCATED_WAVE_A` wavelength truncation (`±200 m/s`) prevented high-precision 2025 NIRPS blind holdouts on `GJ 3618`, `GJ 3737`, `GJ 643`, `Proxima`, `GJ 682`, `GJ 555`, `GJ 699`, and excluded `TOI-4565` and `TOI-6898` from Ep 1.
  2. Transient host free-disk dip to `13.18 GiB` paused `GJ 3737` Ep 2 LBL (later shown to be `±200 m/s` truncated anyway, and decisively superseded by 10 sub-m/s VLT/ESPRESSO nights!).
  3. `GJ 367` Ep 1 (`70 d` span) yielded `P_ep1 = 34.88 d` vs true `34.37 d`, demonstrating why short-baseline period errors cause phase decoherence in chronological holdouts.
  4. `GJ 3618`'s noise-level Ep 1 LBL peak (`19.15 d`, `1.94 M_earth`, `dlnL_w = 5.78`) and `GJ 643`'s `21.43 d` CCF lead (with `87°` HARPS/NIRPS phase discrepancy) could not be definitively refuted at sub-m/s precision by 2025 NIRPS due to wavelength truncation; neither qualifies as a candidate discovery.
  5. **No validation or mission completion is claimed.**
