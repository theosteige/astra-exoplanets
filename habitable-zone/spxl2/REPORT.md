# Independently Calibrated Native SPHEREx DR1 Level 2 Forced ePSF Spectrophotometry for Static Cool-Companion Screening of EPIC 211904757

**Target (Static Companion Screening Only):** EPIC 211904757 / TIC 175264879 / Gaia DR3/DR4 `660995883467817472` / 2MASS `J08403514+1847490` (M3V, $d = 79.4\ \mathrm{pc}$, $\beta_{\rm ecl} = +0.45^\circ$, $M_1 = 0.323 \pm 0.008\,M_\odot$, $T_{\rm eff} = 3480 \pm 75\ \mathrm{K}$, $[\mathrm{Fe/H}] = -0.21 \pm 0.10\ \mathrm{dex}$, $K_s = 11.249$).  
**Pre-Retrieval Locked Design (UTC `2026-12-14T05:24:08Z`):** SHA-256 `bf6bf3a04229263be87f47db60eb876d8f1aff81b41a43dbfad4967ce7f1a724` ([`DESIGN_LOCK.json`](DESIGN_LOCK.json), [`DESIGN_LOCK.sha256`](DESIGN_LOCK.sha256))  
**Pre-Unblinding Cryptographic Freeze (UTC `2026-12-14T07:10:37Z`, 19 files):** SHA-256 `9eda01c531dd9c96271609122f68f2e270bc91c6b2be3f96e5d25817ccbb8c7e` ([`FREEZE_MANIFEST.json`](FREEZE_MANIFEST.json), [`FREEZE_MANIFEST.sha256`](FREEZE_MANIFEST.sha256))  
**Scope & Compliance:** Strictly static differential infrared spectrophotometry re-characterizing the exact public SPHEREx DR1 Level 2 spectral images (`spherex_dr1`, pipeline `v7.0.5`) that underlie the previously analyzed DR1 All-Sky Cube (`spherex211`). **Zero** time-domain search, orbital phases, transit/timing lists, light curves, TESS/K2/NGTS, RVs, Gaia epochs, ADS/arXiv queries, git commands, or subagents. All retained outputs stay strictly inside `./spxl2/` (`23.2 MiB` retained `< 100 MiB`; `14.6 GiB` free `>= 12.4 GiB`; `1.977 GB` total network `< 2.2 GB`; archive pacing `<= 1.24 req/s` with `<= 2` streams; peak RSS `244.0 MB <= 0.85 GiB`; single numerical worker; `PYTHONDONTWRITEBYTECODE=1`). **No mission completion or planet-validation claim is made.**

---

## 1. Executive Summary & Core Scientific Finding

1. **Prior Low-Power Negative Result Retained Explicitly (`spherex211/REPORT.md`):**
   - The coadd-only DR1 All-Sky Cube study (`spherex211`) found the nearest-neighbor `12.88″` cube uninformative (`7.0–7.9%` per-channel scatter, LOO-CV SNR `0.26–0.84σ`, TPR `13–39%` at FPR = 5%, spurious `+17.1%` `1/NHITS` bump at `1.4 µm`, `LR_SPHEREx_inc = 1.00` non-constraining), and speculated that native Level 2 forced ePSF photometry (`N_pass = 2`) might achieve `SNR = 2.6–3.3σ` if single-star scatter were uncorrelated white noise with a `1%` cosmic floor.
   - We retain that prior negative result explicitly and directly test whether real, independently calibrated public IRSA native SPHEREx DR1 Level 2 forced ePSF photometry (`6.15″` native pixels + official 5× oversampled detector ePSF libraries) actually adds statistically significant incremental constraints on `0.060–0.140 M_sun` static companions independent of 2MASS/WISE broadband and visible/SED anchors.

2. **Native Level 2 ePSF Eliminates the DR1 Cube Binning Floor (`3×–8×` Cleaner Spectra):**
   - Across **5,584 native `15×15` pixel cutouts of 25 isolated non-target controls** (Cohort A: `20` simultaneous same-footprint field stars via the official IRSA Cutout Tool `360×360` patch `0.78°` NW of EPIC 211904757; Cohort B: `5` low-ecliptic-latitude `spherex211` twins + `dM6` via bit-for-bit verified NASA-IRSA S3 byte-range cutouts, `max_abs_diff = 0.0` across `IMAGE`, `VARIANCE`, and `FLAGS` on all 6 detectors `D1–D6`), native ePSF forced photometry dramatically improves per-channel spectrophotometry:
     - **Direct apples-to-apples comparison on the identical 4 matched low-$|\beta|$ M2–M3 twins (`Cohort B`):** per-channel incremental scatter MAD drops from **`5.99% → 1.44%`** (Band 2, `4.2×`), **`7.59% → 0.93%`** (Band 3, **`8.2×`**), **`5.17% → 1.25%`** (Band 4, `4.1×`), **`4.56% → 1.54%`** (Band 5, `3.0×`), and **`5.02% → 1.80%`** (Band 6, `2.8×`).
     - **Unblinded EPIC 211904757 (`220` DR1 Level 2 exposures, `217` passing `FINAST = 0` + core PSF coverage cuts):** overall incremental residual MAD across all `81` active channels (`1.113–4.988 µm`) drops **`5.4×`** from `7.73%` (DR1 Cube) to **`1.44%`**, completely erasing the DR1 Cube's spurious `+17.1%` `1.4 µm` bump (`H2O_1p4 = +1.69% ± 1.93%`, `+0.88σ`), with broadband ratios `J = 0.974×`, `H = 1.004×`, `Ks = 1.041×`, `W1 = 1.018×`, `W2 = 1.0015×` vs 2MASS/AllWISE.
     - **15.27″ SE Neighbor (`Gaia 660995879171405952`, `2.482` native pixels) cleanly resolved & jointly modeled:** Blinded raw-pixel 15.17″ neighbor stress tests give incremental residual RMS **`0.0266%`** (`joint_2src_fixedsed`, frozen primary), **`0.0268%`** (`joint_2src_sedprior`), and **`0.0419%`** (`joint_2src_free`) — a `5×` improvement over the DR1 Cube (`0.130%`). On unblinded EPIC 211904757, `joint_2src_free` independently recovers the faint $K = 15.6$ background K4V neighbor to `1–4%` across `J, H, Ks, W1` (`0.499, 0.555, 0.383, 0.197 mJy` vs static K4V SED `0.479, 0.560, 0.395, 0.190 mJy`), and all three joint-PSF methods agree on companion $Z$ within **`0.009σ`**.

3. **Core Negative / Non-Constraining Finding — Coherent Band-Level Scatter Caps True Incremental Power at `0.45–1.35σ`:**
   - Once the DR1 Cube's `7–8%` white binning noise is removed, our blinded controls reveal **real positive channel-to-channel correlation** (`within-band lag-1 = +0.256, lag-2 = +0.247` after linear `BP-RP` baseline detrending; `+0.235` even on bright `K1–K5` standards without $\mathrm{H_2O}$!), arising from two-pass gain/PCHIP-broadband-anchor coherence (`1.0–2.2%` band-averaged on `K1–K5` standards) plus real astrophysical M-dwarf $\mathrm{H_2O}$ diversity across `[Fe/H]`/activity (`1.3–1.9%` band-averaged across `H2O_1p4 / 1p9 / 2p7` on matched single M2–M3 twins).
   - **Naive uncorrelated covariance fails catastrophically out-of-sample** (`LOO-CV null Z_sd = 2.35`, producing `60%` false exclusions at `LR < 0.10` on single stars!). Modeling the empirically observed intra-band exponential correlation ($\rho_0 = 0.45, L = 0.25\,\mu\mathrm{m}$) with LOO-CV-calibrated covariance scaling (`inflate = 6.0`, heavy-tailed 1D matched-filter Student-$t$ $\nu = 8$) restores exact out-of-sample unit variance (**M2–M3 LOO-CV `median Z_sd = 1.041`, `max FER@0.10 = 0.00`**; independent same-field `K–M1` `N = 13` null `Z_sd = 1.028`) and exact signed brightening/dimming symmetry (`+1.279σ` vs `-1.280σ` at `0.10 M_sun`).
   - Under this rigorously calibrated out-of-sample model, **blinded end-to-end raw-pixel injection/recovery** yields **`SNR_LOO = 0.45–1.35σ`** (`1.20–1.35σ` for `0.080–0.140 M_sun` and `1.34σ` for `0.070 M_sun` 5 Gyr, corroborated by real native-L2 empirical `M4.5V` = `1.37σ` and `dM6` = `0.60σ`) and **empirical TPR = `10%–30%` at FPR = 5%** — far below the pre-registered `80%` power gate.
   - **Unblinded EPIC 211904757 verdict (`NON_CONSTRAINING` across all `30/30` hypotheses):**
     - Signed matched-filter $Z \in [-0.286, +0.187]\sigma$ across all `30` `(M_2, Age)` hypotheses (opposite-sign dimming $Z_{\rm anti} \in [-0.187, +0.286]\sigma$; empirical two-sided $p \ge 0.73$; every molecular window within `|Z| <= 1.21σ`, with `H2O_2p7 = -0.015% ± 0.99%`).
     - Out-of-sample empirically bounded incremental likelihood ratios lie in **`LR_inc ∈ [0.309, 0.890]`** (`0.504–0.567` across `0.080–0.140 M_sun`, `0.309` at `0.070 M_sun` 5 Gyr). **Zero** hypotheses meet detection ($Z \ge 3.5$) or exclusion ($\mathrm{LR} < 0.10$ AND power $\ge 80\%$).
     - **Recommendation:** While native SPHEREx DR1 Level 2 ePSF spectrophotometry provides an independently calibrated, artifact-free `1.4%`-MAD infrared spectrum confirming EPIC 211904757 looks indistinguishable from a normal single M3 dwarf, it **does not reach constraining power ($\ge 80\%$ TPR)** for `0.060–0.140 M_sun` companions independent of 2MASS/WISE broadband and optical SED anchors. Retain **`LR_SPHEREx_inc = 1.00` (non-constraining)** (never treating the low-power `LR ≈ 0.31–0.89` as an exclusion!).

---

## 2. Control-Only Calibration, Native L2 vs DR1 Cube Comparison & 16″ Neighbor Deblending

We selected **25 isolated non-target controls** strictly before any cutout retrieval ([`permitted_controls_static.csv`](data/permitted_controls_static.csv), all `> 0.40°` from EPIC 211904757, `RUWE < 1.3`, `non_single_star = 0`, clean Gaia isolation, `AAA` 2MASS & `AA/AB` AllWISE):
- **Cohort A (`same_field`, $N = 20$):** Simultaneous same-footprint stars inside a `0.60° × 0.60°` (`360×360` pix) patch centered `0.78°` NW of EPIC 211904757 (`RA = 129.566°, Dec = +19.350°`), retrieved across all `224` overlapping `spherex_dr1` exposures via the official IRSA Cutout Tool (`4,336` native `15×15` stamps: `6` M2–M3 dwarfs, `1` M4.5V cool dwarf, `13` K1–M1 photometric/PSF standards).
- **Cohort B (`matched_s211`, $N = 5$):** `4` closest low-ecliptic-latitude ($|\beta| \le 2.33^\circ$) `Teff/FeH/MKs/Ks`-matched field M2–M3 twins (`659131386625404160`, `3800578940612830464`, `635215909208448256`, `34081669301200512`) plus `1` low-$|\beta|$ `dM6` empirical cool dwarf (`3816101811413834496`) from `spherex211`, retrieved via bit-for-bit verified NASA-IRSA S3 byte-range `15×15` cutouts (`1,248` stamps).

![Native L2 ePSF vs DR1 Cube Scatter, Absolute Broadband Calibration, and 15.17" Neighbor Stress Test](figures/fig1_l2_vs_dr1_cube_and_psf.png)

### Key Instrumental & Calibration Validations (Strictly Control-Only)
- **Archive & Calibration Fidelity:**
  - S3 byte-range `15×15` cutouts match the official IRSA Cutout Tool **bit-for-bit (`max_abs_diff = 0.0` on `IMAGE` & `VARIANCE`, `flags_exact_equal = True`)** on both Cohort A verification and all 6 detectors (`D1–D6`) of unblinded EPIC 211904757.
  - Local WCS+SIP Jacobian pixel solid angle agrees with the official DR1 `solid_angle_pixel_map` (`cal-sapm-v3-2026-191`) to **`1.00033 ± 0.00006`** (`0.033%`).
  - **ZODI subtraction invariance (`4,173` Cohort A exposures):** Fitting local sky background `B` simultaneously with the ePSF yields `median_frac_diff = +4.0 × 10^-7`, `MAD = 0.0019%`, `p95 = 0.016%` between `IMAGE - ZODI` and raw `IMAGE`.
  - **ePSF Fit Quality (Explanatory Supplement Eq. 20):** Median `fit_quality` across all `5,441` accepted control stamps is `1.43 (D1), 1.86 (D2), 1.65 (D3), 1.42 (D4), 0.93 (D5), 0.88 (D6)` (`< 0.23%` exceed `fq_max = 6.0`).
- **2MASS / AllWISE Absolute Calibration (`10` M2–M3 controls / `4` matched twins):**
  - $J$: `0.979 (2.8% MAD)` / `0.970 (1.0%)`; $H$: `1.018 (1.9%)` / `1.014 (0.7%)`; $K_s$: `1.026 (1.7%)` / `1.021 (1.8%)`; $W1$: `1.021 (0.7%)` / `1.022 (0.4%)`; $W2$: `1.002 (1.1%)` / `1.011 (0.6%)`.
- **Apples-to-Apples Native L2 vs DR1 Cube & Instrumental vs Astrophysical Scatter Decomposition:**
  - Across `81` frozen active channels (`1.113–4.988 µm`, excluding `< 0.90 µm` LAMOST overlap, `1.06–1.11 µm` He airglow, blank dichroic planes `50–51`, and leftward PCHIP-extrapolation Band 1 channels), native L2 ePSF cuts per-channel scatter by **`3×–8×`** on the identical 4 matched twins (`0.93–1.80%` vs `4.56–7.59%`).
  - However, decomposing band-averaged residuals on the `9` bright `K1–K5` same-field standards (`BP-RP = 1.07–1.50`, no $\mathrm{H_2O}$) vs our `10` M2–M3 controls (after linear `BP-RP` detrending) reveals **two coherent scatter floors**:
    - `H2O_1p4`: `2.24%` (`K1–K5` instrumental/anchor) vs `1.72%` (`M2–M3` detrended)
    - `H2O_1p9`: `0.80%` (`K1–K5`) vs `1.47%` (`M2–M3` detrended; `1.63%` `Twin4`) → `~1.2%` astrophysical M-dwarf $\mathrm{H_2O}$ diversity
    - `H2O_2p7`: `0.97%` (`K1–K5`) vs `1.33%` (`M2–M3` detrended; `1.89%` `Twin4`) → `~1.0–1.5%` astrophysical M-dwarf $\mathrm{H_2O}$ diversity
    - `CH4_3p3`: `0.25%` (`K1–K5`) vs `0.23%` (`M2–M3`); `LT_4p0`: `1.18%` (`K1–K5`) vs `1.13%` (`M2–M3`); `CO_4p7`: `0.67%` (`K1–K5`) vs `1.00%` (`M2–M3`).
- **Blinded Raw-Pixel 15.17″ Neighbor Stress Test (`10` M2–M3 controls, `±12%` SED scale + `±5%` slope + `0.15″` jitter):**
  - `uncorrected_1src`: bias `-0.0050%`, RMS `0.0273%`
  - `joint_2src_free`: bias `+0.0013%`, RMS `0.0419%`
  - `joint_2src_sedprior`: bias `+0.0012%`, RMS `0.0268%`
  - **`joint_2src_fixedsed` (frozen primary):** bias `+0.0012%`, RMS **`0.0266%`** (`max_ch = 0.0977%`), propagated in quadrature into the frozen noise model.

---

## 3. Blinded Raw-Pixel Injection/Recovery & Unblinded EPIC 211904757 Results

![Blinded Raw-Pixel Injection/Recovery Power, Signed Symmetry, and Exclusion Power Gate](figures/fig2_raw_pixel_injection_recovery.png)

![Unblinded EPIC 211904757 Native L2 Spectrum, Strictly Incremental Residuals, and Joint-PSF Neighbor Deblending](figures/fig3_unblinded_target_spectrum.png)

![Unblinded Signed Matched-Filter Z and Out-of-Sample Calibrated Incremental Likelihood Ratios](figures/fig4_unblinded_z_and_lr_constraints.png)

### Table 1: Blinded Raw-Pixel LOO-CV Power & Unblinded EPIC 211904757 Results (Age = 5 Gyr + 1 Gyr Substellar Cut)

| Age | $M_2$ ($M_\odot$) | $q$ | $T_{\rm eff,2}$ (K) | Inc. Sig RMS (%) | LOO Raw-Pix SNR ($\sigma$) | Raw-Pix Shift (`+1×` / `-1×`) | Raw-Pix TPR (FPR=5%) | Null LOO $Z$ Range | **Target $Z$ (Primary)** | Target $Z$ (`free` / `sedprior`) | Target $Z_{\rm anti}$ (`-1×`) | Emp. $p_{\rm 2-sid}$ | **Target $\mathrm{LR}_{\rm inc}$ (Bounded)** | Pre-Registered Verdict |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 5 Gyr | **0.060** | 0.186 | 1064 | 0.314 | 0.45 | `+0.45 / -0.46` | 10% | `[-0.90, +1.33]` | **$-0.286$** | `-0.295 / -0.287` | $+0.286$ | 0.727 | **0.787** | **NON_CONSTRAINING** |
| 5 Gyr | **0.070** | 0.217 | 1329 | 0.947 | 1.34 | `+1.34 / -1.39` | 20% | `[-0.94, +1.29]` | **$-0.272$** | `-0.281 / -0.272` | $+0.272$ | 0.818 | **0.309** | **NON_CONSTRAINING** |
| 5 Gyr | **0.075** | 0.232 | 1923 | 0.444 | 0.69 | `+0.69 / -0.69` | 20% | `[-1.16, +1.52]` | **$+0.055$** | `+0.052 / +0.056` | $-0.055$ | 0.909 | **0.813** | **NON_CONSTRAINING** |
| 5 Gyr | **0.080** | 0.248 | 2350 | 0.759 | 1.20 | `+1.20 / -1.20` | 30% | `[-1.32, +1.48]` | **$+0.113$** | `+0.111 / +0.114` | $-0.113$ | 0.909 | **0.567** | **NON_CONSTRAINING** |
| 5 Gyr | **0.090** | 0.279 | 2681 | 0.869 | 1.35 | `+1.37 / -1.37` | 30% | `[-1.43, +1.57]` | **$+0.160$** | `+0.159 / +0.161` | $-0.160$ | 0.909 | **0.504** | **NON_CONSTRAINING** |
| 5 Gyr | **0.100** | 0.310 | 2860 | 0.819 | 1.20 | `+1.28 / -1.28` | 30% | `[-1.50, +1.66]` | **$+0.175$** | `+0.175 / +0.176` | $-0.175$ | 0.909 | **0.566** | **NON_CONSTRAINING** |
| 5 Gyr | **0.110** | 0.341 | 2983 | 0.907 | 1.28 | `+1.40 / -1.40` | 30% | `[-1.56, +1.70]` | **$+0.187$** | `+0.186 / +0.188` | $-0.187$ | 1.000 | **0.506** | **NON_CONSTRAINING** |
| 5 Gyr | **0.120** | 0.372 | 3057 | 0.899 | 1.23 | `+1.38 / -1.39` | 30% | `[-1.59, +1.74]` | **$+0.186$** | `+0.185 / +0.187` | $-0.186$ | 1.000 | **0.516** | **NON_CONSTRAINING** |
| 5 Gyr | **0.130** | 0.402 | 3105 | 0.901 | 1.21 | `+1.38 / -1.38` | 30% | `[-1.62, +1.78]` | **$+0.182$** | `+0.182 / +0.183` | $-0.182$ | 1.000 | **0.516** | **NON_CONSTRAINING** |
| 5 Gyr | **0.140** | 0.433 | 3150 | 0.915 | 1.21 | `+1.40 / -1.40` | 30% | `[-1.66, +1.80]` | **$+0.182$** | `+0.182 / +0.183` | $-0.182$ | 1.000 | **0.507** | **NON_CONSTRAINING** |
| 1 Gyr | **0.060** | 0.186 | 1715 | 0.332 | 0.49 | `+0.49 / —` | 10% | `[-1.26, +2.19]` | **$+0.039$** | `+0.035 / +0.040` | $-0.039$ | 1.000 | **0.890** | **NON_CONSTRAINING** |
| 1 Gyr | **0.070** | 0.217 | 2090 | 0.562 | 0.88 | `+0.88 / —` | 20% | `[-1.22, +1.40]` | **$+0.074$** | `+0.071 / +0.075` | $-0.074$ | 0.909 | **0.722** | **NON_CONSTRAINING** |
| 1 Gyr | **0.075** | 0.232 | 2264 | 0.670 | 1.06 | `+1.06 / —` | 30% | `[-1.30, +1.48]` | **$+0.099$** | `+0.097 / +0.100` | $-0.099$ | 1.000 | **0.639** | **NON_CONSTRAINING** |

*(Full 30-row grid covering ages `1, 5, 8 Gyr` is in [`results/target_lr_and_z_grid.csv`](results/target_lr_and_z_grid.csv). Empirical native-L2 cool-dwarf templates confirm the same null result on EPIC 211904757: `same_field_cool_m45` $Z = +0.078$, $\mathrm{LR} = 0.296$, SNR $= 1.37\sigma$; `cool_empirical_m6` $Z = +0.346$, $\mathrm{LR} = 0.987$, SNR $= 0.60\sigma$.)*

---

## 4. Limitations, Scientific Takeaway & Offline Reproducibility

1. **Why Native Level 2 Still Cannot Constrain `0.060–0.140 M_sun` Companions Alone:**
   - Re-extracting SPHEREx DR1 at native `6.15″` pixels with official detector ePSF models **completely solves** the DR1 All-Sky Cube's `7–8%` nearest-neighbor binning failure (achieving `0.93–1.80%` per-channel scatter on matched twins and `1.44%` MAD on EPIC 211904757, with `0.027%` 16″ neighbor residual).
   - The remaining barrier is **fundamental and physical**: after projecting out `J, H, Ks, W1, W2` and optical LAMOST so zero broadband/SED information is double-counted, a `0.060–0.140 M_sun` companion leaves only a `0.31–0.95%` RMS differential molecular signature, whereas real single M2–M3 dwarfs at EPIC 211904757's low ecliptic latitude (`N_pass = 2`) exhibit `1.0–1.9%` band-coherent variation across `H2O 1.4/1.9/2.7 µm` and `4.0 µm` (`lag-1/2 = +0.25`). Even future 2-year DR2 (`N_pass = 4`) will remain bounded by the `~1.2–1.5%` intrinsic astrophysical M-dwarf $\mathrm{H_2O}$ diversity unless `[O/H]`/`[Fe/H]`/spot activity is independently constrained to `< 0.5%`.
2. **Conservative Static Companion Risk Policy:**
   - Both the prior DR1 All-Sky Cube (`spherex211`) and this independently calibrated native Level 2 ePSF study (`spxl2`) classify EPIC 211904757 as **`NON_CONSTRAINING`** for `0.060–0.140 M_sun` static companions (zero detection, zero exclusion). Adopt **`LR_SPHEREx_inc = 1.00`** in any downstream companion risk budget.
3. **Bit-for-Bit Offline Replay & Portable Inventory (Zero Machine-Specific Paths):**
   - **Offline replay command:** `source env.sh && python3 spxl2/04_unblind_target_and_test.py --offline-replay` (verified bit-for-bit identical SHA-256 on `target_lr_and_z_grid.csv` and `target_spectrum_table.csv` with zero network access).
   - **Pre-retrieval & pre-unblinding locks:** [`DESIGN_LOCK.json`](DESIGN_LOCK.json), [`DESIGN_LOCK.sha256`](DESIGN_LOCK.sha256), [`FREEZE_MANIFEST.json`](FREEZE_MANIFEST.json), [`FREEZE_MANIFEST.sha256`](FREEZE_MANIFEST.sha256).
   - **Source code:** [`00_lock_design.py`](00_lock_design.py), [`spherex_l2_io.py`](spherex_l2_io.py), [`spherex_epsf_phot.py`](spherex_epsf_phot.py), [`01_fetch_calibrations_and_controls.py`](01_fetch_calibrations_and_controls.py), [`02_calibrate_controls_and_injections.py`](02_calibrate_controls_and_injections.py), [`03_freeze_before_unblinding.py`](03_freeze_before_unblinding.py), [`04_unblind_target_and_test.py`](04_unblind_target_and_test.py), [`05_make_figures_and_provenance.py`](05_make_figures_and_provenance.py).
   - **Reduced verified cutout caches & fetch manifests:** [`data/dr1_calibrations.npz`](data/dr1_calibrations.npz), [`data/permitted_controls_static.csv`](data/permitted_controls_static.csv), [`data/cohort_a_cutouts.npz`](data/cohort_a_cutouts.npz), [`data/cohort_b_cutouts.npz`](data/cohort_b_cutouts.npz), [`data/target_cutouts.npz`](data/target_cutouts.npz), [`data/phase_a_manifest.json`](data/phase_a_manifest.json), [`data/phase_b_manifest.json`](data/phase_b_manifest.json), [`data/target_fetch_manifest.json`](data/target_fetch_manifest.json).
   - **Machine-readable results & provenance:** [`results/control_calibration_summary.json`](results/control_calibration_summary.json), [`results/raw_pixel_injection_recovery.csv`](results/raw_pixel_injection_recovery.csv), [`results/target_lr_and_z_grid.csv`](results/target_lr_and_z_grid.csv), [`results/target_spectrum_table.csv`](results/target_spectrum_table.csv), [`results/target_unblinded_results.json`](results/target_unblinded_results.json), [`provenance.json`](provenance.json).
   - **Figures:** [`figures/fig1_l2_vs_dr1_cube_and_psf.png`](figures/fig1_l2_vs_dr1_cube_and_psf.png), [`figures/fig2_raw_pixel_injection_recovery.png`](figures/fig2_raw_pixel_injection_recovery.png), [`figures/fig3_unblinded_target_spectrum.png`](figures/fig3_unblinded_target_spectrum.png), [`figures/fig4_unblinded_z_and_lr_constraints.png`](figures/fig4_unblinded_z_and_lr_constraints.png).
