# Retrospective Control-Calibrated Diagnostic of the 4 LAMOST DR12 Low-Resolution Spectra of EPIC 211904757 (`lampair211`)

**Target:** EPIC 211904757 / TIC 175264879 / Gaia DR4 `660995883467817472` / LAMOST UID `G16333774512303` (candidate only).  
**Scope & Non-Claim Policy:** Strictly a **retrospective diagnostic** of the 4 already-measured LAMOST DR12 low-resolution spectra (`OBSID = 627806052, 714406052, 980002189, 995602189`). This is **not** a new blind test, **not** a detection or validation claim, and **never** multiplies summaries into `sed211`, `rvsgrid211`, or `astrom211`. Zero new observations of the target, zero time searches, and zero external archives beyond same-plate non-target LAMOST DR12 v2.0 calibration spectra (`134` spectra / `56` stars, all `>= 511.3"` from EPIC 211904757) were accessed. All writes are confined to `./lampair211/`.

---

## 1. Executive Summary: Do the 4 LAMOST DR12 Spectra Yield a Robust Incremental Constraint?

**No — not on grazing twin binaries (`26.6715 d` or `53.3430 d`), and even on dim/eccentric secondaries the 4-epoch LAMOST DR12 LRS dataset (`R ~ 1800`, `69.03 km/s/pix`) is uninformative to weak and severely single-epoch-fragile.**

Five calibrated, control-backed findings establish this conclusion:

1. **Zero practical dynamical power on grazing twins ($q \ge 0.80$, both `26.6715 d` and `53.3430 d`):**
   - **Empirical TiO-contrast centroid cancellation:** Physical spectrum-level injections of real same-plate `dM3/dM4` controls into real `dM1/dM2` controls (`N = 8` pairs) show that cooler secondaries have $\sim 1.35\times$ deeper red-arm TiO contrast, driving the observed RV attenuation $\eta_{\rm RV} = \Delta v_{\rm obs} / \Delta v_1$ down to **`0.77`** ($q=0.40$), **`0.43`** ($q=0.60$), **`0.03`** ($q=0.80$), and **`0.00`** ($q=1.00$). Consequently, red-arm centroid RV yields `LR = 1.000` for circular twins (`2P 53.34 d` and `1P 26.67 d` at $q=1.0$) and **`LR = 0.986–1.008`** for eccentric `26.67 d` draws in $q \in [0.85, 1.00]$ (52% of posterior weight).
   - **Instrumental LSF floor buries twin profile smearing:** Our noise-unbiased PHOENIX-ACES HiRes Ca II IRT width estimator (`sigma_LSF ~ 70 km/s`) accurately recovers theoretical quadrature broadening $(\Delta v/2)^2$ on injected real-control twins (`+269` vs `+289` at $\Delta v = 34\ \mathrm{km/s}$; `+867` vs `+900` at `60 km/s`; `+2145` vs `+2025 (km/s)^2` at `90 km/s`), but real same-fiber controls have an instrumental scatter of **`MAD = 641–841 (km/s)^2`** within same-spectrograph pairs (`1072 (km/s)^2` across spectrographs). Pure dynamical Ca II IRT broadening therefore gives **`LR = 0.931`** (`0.97` dropping `P1`) for a `53.34 d` circular twin ($\Delta v_{\max} = 34.1\ \mathrm{km/s}$, $\Delta\sigma_{\rm SB2}^2 = 289\ \mathrm{(km/s)^2}$) and **`LR = 0.715–0.798`** (`0.95–0.97` dropping `P1`) across the `26.67 d` eccentric posterior.
   - **Empirical non-orthogonality warning:** On real same-fiber `dM` controls, pairwise red-arm RV shift and Ca II IRT width change correlate at **`r = +0.65`** (`P1P2_sp6: +0.646`, `P3P4_sp2_dM: +0.652`), so RV and differential broadening LRs must be reported **separately**, not naively multiplied as independent factors.

2. **Full 4-epoch anchored RVs actually give `LR > 1` (`1.52–1.70`) on eccentric `26.67 d` EBs — driven entirely by a single degraded red-CCD epoch (`P1 = 627806052`):**
   - Across all 4 epochs (`P1..P4`), EPIC 211904757's frozen control-anchored unitary-FFT red-arm RVs are **`[-6.37, +3.35, +1.06, +1.96] km/s`** (raw `[-4.69, +2.85, +0.98, +0.85] km/s`, triangle-closure RMS `1.77 km/s`; independent 65-star empirical M2 template `[-4.43, +3.81, -0.55, +1.17] km/s`; LAMOST pipeline `Z*c` `[-5.37, +1.47, +1.98, +1.92] km/s`).
   - Same-plate `SPID=6` controls prove that `P1`'s `-6.7` to `-8.9 km/s` blueward excursion is **not** a shared plate zero-point offset (`P1->P2 SPID=6` control median is `-2.19 km/s`, opposite sign). However, `P1` exhibits **four simultaneous red-arm instrumental red flags**: warm red CCD (`TEMPCCDR = -110.9°C` vs `-195.1°C` on `P2`), elevated sky-subtraction chi-squared (`SKYCHI2 = 11.2` vs `1.8–2.4` on `P2–P4`), a `+13.5 km/s` O2 A-band telluric jump on `P1->P2` (despite `ΔHELIO_RV = +2.36 km/s`), and **blue-arm contradiction** (`4400–5540 Å` shifts by only **`+2.11 km/s`** on `P1->P2` and `+1.20 km/s` on `P1->P4`).
   - Under our frozen conservative Multivariate Student-$t$ ($\nu=6$) covariance (`full4_cons_t6`, calibrated on 1,000 genuine-control quads with all outliers preserved so $\mathbb{E}_{H_0}[\mathrm{LR}] \approx 1.0$), this `P1` excursion yields conditional 26.67 d dynamical-only RV LRs of **`1.703 ± 0.046`** (`primary`, `ESS = 405.6`) and **`1.525 ± 0.012`** (`pdc`, `ESS = 1640.4`), sitting at the **87th–93.5th percentile of genuine control nulls** (routine LAMOST red-arm outlier behavior, NOT a binary detection).
   - **Severe single-epoch fragility (Leave-`P1`-out on ultra-clean `P2, P3, P4`):** Omitting degraded epoch `P1` drops `rv_cons_t6_emp` from `1.703 / 1.525` to **`0.837 / 0.804`** (and `0.436 / 0.350` in $q \in [0.30, 0.45)$), and flips the dark-secondary ceiling (`q_L = 0`) by **17×** from **`1.456 / 0.996`** down to **`0.0854 / 0.0593`**.

3. **Low intrinsic power on luminous 26.67 d EBs, modest (but `P1`-fragile) power on dark/dim secondaries:**
   - Injecting true posterior luminous 26.67 d binaries into genuine control quads produces median `LR = 1.014` (`primary`) / `0.904` (`pdc`), with **`81.0%` (`primary`) / `76.5%` (`pdc`)** falling $\le$ observed — confirming low intrinsic power regardless of EPIC 211904757's realization.
   - For **dark/dim secondaries ($q_L = 0$, pure SB1)**, LAMOST does have real intrinsic power (`93.0%–94.5%` of injected 26.67 d dark draws yield `LR > 1`, median `47.5–87.3`, only `5.5%–9.0% <= observed`), and circular `1P / 2P` bounded observed semi-amplitudes (`full4_cons`, corrected UTC) give:
     - **`1P (26.6715 d)`:** $K_{\rm obs} = +3.27 \pm 6.49\ \mathrm{km/s}$ ($95\% < 16.0$, $3\sigma < 22.7\ \mathrm{km/s}$ $\implies M_{2,\rm dark} < 0.210\,M_\odot$ **only if $q_L = 0$**).
     - **`2P (53.3430 d)`:** $K_{\rm obs} = -3.92 \pm 4.57\ \mathrm{km/s}$ ($95\% < 12.9$, $3\sigma < 17.6\ \mathrm{km/s}$ $\implies M_{2,\rm dark} < 0.203\,M_\odot$ **only if $q_L = 0$**).
   - **Amplitude vs. true mass:** Because $\eta_{\rm RV} \to 0.43 \to 0.03 \to 0$ for $q = 0.60 \to 0.80 \to 1.00$, $K_{\rm obs}$ bounds **cannot** be inverted into companion mass bounds for luminous M+M pairs ($q \gtrsim 0.6$).

4. **Independent verification of the 2022 `DATE-OBS` header bug (negligible impact `< 1.5%`):**
   - Across our non-target controls, `82%` of `P3` (`LMJD=59617`) and `92%` of `P4` (`LMJD=59647`) FITS headers copy local CST `DATE-BEG` into `DATE-OBS` (shifting `DATE-OBS` by $+8\ \mathrm{h}$ and creating a `-0.47 km/s` `HELIO_RV` mismatch, vs `< 0.02 km/s` for the `DATE-BEG/END - 8h` UTC midpoint).
   - Evaluating all dynamical-only likelihoods under BOTH `bjd_tdb_corr` and `bjd_tdb_as_written` shifts `primary` LR by only `1.4%` (`1.703` vs `1.680`) and `pdc` by `1.6%` (`1.525` vs `1.500`).

5. **Consistent 4-year (2018–2022) spectral-type and chromospheric quiescence:**
   - All 4 visits independently confirm an inactive, stable M2V dwarf: `TiO5 = 0.528–0.556`, `CaH2 = 0.506–0.521`, `Na8189 = 0.862–0.885`, **`EW(Hα) = -0.50 to -0.67 Å`** (clean absorption on every visit), and **`EW(Ca II IRT sum) = -2.99 to -3.17 Å`** (total 4-year range `0.18 Å < 0.4×` the `0.45 Å` control MAD). `Ca II H&K` (`3900–4000 Å`) has median pixel S/N `1.87–4.46` (too low for meaningful differential constraints).

---

## 2. Control Calibration, Method Validation & Physical Binary Injections

![Control calibration, SB1/unequal injections, and symmetric twin broadening recovery](figures/fig1_control_calibration_and_injections.png)

### Table 1: Same-Plate & Cross-Field Non-Target Control Calibration (`results/control_calibrated_pairs.csv`)

| Control Cohort | $N$ | Pipe `Z*c` MAD (km/s) | Unitary-FFT `dv_red` Med $\pm$ MAD (km/s) | M2 Tmpl MAD (km/s) | Chrom `far-mid` MAD (km/s) | Ca II IRT $\Delta\sigma^2$ Med $\pm$ MAD ($\mathrm{km^2/s^2}$) | $r(\Delta v_{\rm red}, \Delta\sigma_{\rm IRT}^2)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `P1->P2 SPID=6` (same fiber) | 13 | 2.88 | $-2.19 \pm 2.53$ | 2.47 | 7.92 | $-781 \pm 641$ | $+0.646$ |
| `P3->P4 SPID=2 dM` (same fiber) | 16 | 3.93 | $-1.03 \pm 2.79$ | 2.77 | 1.32 | $+9 \pm 841$ | $+0.652$ |
| `P3->P4 SPID=2 K` (same fiber) | 13 | 1.20 | $-2.71 \pm 3.30$ | — | 3.96 | $+35 \pm 625$ | — |
| `P3->P4 SPID=2 all` | 33 | 2.74 | $-1.67 \pm 3.28$ | 2.77 | 4.61 | $+114 \pm 600$ | $+0.254$ |
| `P1->P3` cross-field | 10 | 4.26 | $-3.40 \pm 3.07$ | 1.33 | 3.17 | $-229 \pm 905$ | — |
| `P2->P3` cross-field | 13 | 5.36 | $-0.78 \pm 4.50$ | 2.81 | 7.50 | $-433 \pm 1072$ | — |
| `P2->P4` cross-field | 12 | 4.48 | $+1.18 \pm 4.89$ | 11.12 | 14.09 | $-307 \pm 769$ | — |

### Table 2: Physical Spectrum-Level Injection Recovery on $N=8$ Real `SPID=2 dM` Control Pairs (`results/control_binary_injection_summary.csv`)

| Injection Case | $\Delta v_1$ (km/s) | $|\Delta v|$ (km/s) | $q_{L,\rm red}$ | Recovered $\Delta v_{\rm anch}$ (km/s) | Empirical $\eta_{\rm RV}$ | Pred. $\Delta\sigma_{\rm SB2}^2$ ($\mathrm{km^2/s^2}$) | Recovered $\Delta\sigma_{\rm IRT}^2$ ($\mathrm{km^2/s^2}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `null_sb1` | 0.0 | 0.0 | 0.00 | $+0.21 \pm 3.48$ | — | 0 | $+9 \pm 293$ |
| `sb1_dv10` | 10.0 | 10.0 | 0.00 | $+10.10 \pm 3.56$ | 1.01 | 0 | $-23 \pm 405$ |
| `sb1_dv20` | 20.0 | 20.0 | 0.00 | $+19.95 \pm 3.54$ | 1.00 | 0 | $-68 \pm 494$ |
| `sb1_dv30` | 30.0 | 30.0 | 0.00 | $+29.67 \pm 3.54$ | 0.99 | 0 | $-105 \pm 551$ |
| `twin_sep34` (`53.34 d` max) | $-17.0$ | 34.0 | 1.00 | $+0.01 \pm 3.60$ | 0.00 | 289 | $+269 \pm 319$ |
| `twin_sep60` | $-30.0$ | 60.0 | 1.00 | $-0.20 \pm 3.63$ | 0.01 | 900 | $+867 \pm 488$ |
| `twin_sep90` | $-45.0$ | 90.0 | 1.00 | $+0.01 \pm 3.73$ | 0.00 | 2025 | $+2145 \pm 645$ |
| `twin_sep120` | $-60.0$ | 120.0 | 1.00 | $+2.07 \pm 2.93$ | $-0.03$ | 3600 | $+4310 \pm 683$ |
| `uneq_q040` (`+dM4`) | $+20.0$ | 70.0 | 0.08 | $+15.49 \pm 3.14$ | **0.77** | 336 | $+224 \pm 469$ |
| `uneq_q060` (`+dM4`) | $+20.0$ | 53.3 | 0.25 | $+8.57 \pm 2.77$ | **0.43** | 455 | $+422 \pm 321$ |
| `uneq_q080` (`+dM3`) | $+20.0$ | 45.0 | 0.55 | $+0.64 \pm 1.69$ | **0.03** | 464 | $+663 \pm 276$ |
| `uneq_q095` (self) | $+20.0$ | 41.1 | 0.88 | $+0.81 \pm 3.61$ | **0.04** | 420 | $+362 \pm 449$ |

---

## 3. Target Epoch Measurements, Timestamp Check & Activity Diagnostics

![Target multi-estimator RVs, LSF widths vs plate controls, and 4-year activity quiescence](figures/fig2_target_epochs_and_diagnostics.png)

### Table 3: EPIC 211904757 Frozen Measurements Across All 4 LAMOST DR12 Epochs (`results/target_epoch_measurements.csv`)

| Plate / `OBSID` | `SPID-Fib` | `SNRI` | `TEMPCCDR` / `SKYCHI2` | `bjd_tdb` (corr / written $\Delta t$) | `v_pipe` dev | `v_red` raw | `v_red` **anch** | `v_tmplM2` dev | `v_blue` raw | $\sigma_{\rm IRT}$ (plate med) | $\Delta\sigma_{\rm IRT,anch}^2$ | `TiO5` | `EW(Hα)` (Å) | `EW(Ca IRT)` (Å) |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `P1` `627806052` | 6–52 | 70.7 | $-110.9^\circ\mathrm{C}$ / **11.2** | `2458124.2265` ($0\ \mathrm{h}$) | $-5.37$ | $-4.69$ | **$-6.37$** | $-4.43$ | $-1.80$ | 72.00 (74.57) | $-377$ | 0.528 | $-0.636 \pm 0.074$ | $-3.172 \pm 0.094$ |
| `P2` `714406052` | 6–52 | 219.9 | $-195.1^\circ\mathrm{C}$ / 2.4 | `2458494.2125` ($0\ \mathrm{h}$) | $+1.47$ | $+2.85$ | **$+3.35$** | $+3.81$ | $-0.69$ | 64.01 (70.09) | $-815$ | 0.547 | $-0.498 \pm 0.028$ | $-3.019 \pm 0.047$ |
| `P3` `980002189` | 2–189 | 83.0 | $-274.0^\circ\mathrm{C}$ / 1.8 | `2459617.1693` ($+7.34\ \mathrm{h}$) | $+1.98$ | $+0.98$ | **$+1.06$** | $-0.55$ | $+1.88$ | 64.09 (69.86) | $-773$ | 0.548 | $-0.644 \pm 0.076$ | $-2.991 \pm 0.141$ |
| `P4` `995602189` | 2–189 | 85.4 | $-274.0^\circ\mathrm{C}$ / 1.9 | `2459647.0696` ($+7.34\ \mathrm{h}$) | $+1.92$ | $+0.85$ | **$+1.96$** | $+1.17$ | $+0.61$ | 62.27 (70.98) | $-1160$ | 0.556 | $-0.674 \pm 0.073$ | $-3.120 \pm 0.126$ |

- **Same-fiber pair `P3 -> P4` (29.90 d apart, `SPID=2`, `FIBERID=189`):** `dv_red_raw = -0.17 km/s`, `dv_red_anchored = +0.86 ± 3.11 km/s` (`0.28σ` from zero), `dv_blue = +1.26 km/s`, `dv_chrom(far-mid) = -2.91 km/s`, `dsig2_irt_anch = -387 (km/s)^2` (completely consistent with zero velocity or width change).
- **Same-fiber pair `P1 -> P2` (370 d apart, `SPID=6`, `FIBERID=52`):** `dv_red_raw = +6.69 km/s`, `dv_red_anchored = +8.88 ± 2.68 km/s`, `dv_tell_o2a = +13.51 km/s` (`ΔHELIO_RV = +2.36 km/s`), yet `dv_blue = +2.11 km/s` — diagnosing a red-arm-specific wavelength excursion on warm-CCD / high-`SKYCHI2` epoch `P1`.
- **Triangle-closure RMS across all 6 target pairs:** `1.77 km/s` (`red_full`), matching the control multi-plate median (`1.43 km/s`).

---

## 4. Incremental Dynamical-Only Likelihoods (`26.6715 d` & `53.3430 d`)

![Circular 1P/2P LRs vs q, 26.67 d q-bin LRs, and control power audit](figures/fig3_incremental_likelihoods_and_power.png)

All `267,022` K2 single-eclipse binary configurations from `src/epic211_sb_physics.py` are exported 1-to-1 on `['group', 'seed', 'sample']` in **`lampair211/results/values_lampair211.parquet`** (`31.15 MB`, `zstd`, float32 $\ln\mathrm{LR}$, **strictly dynamical-only with zero static SED term**).

### Table 4: Exact Ratio-of-Integrals Conditional Dynamical-Only LRs (`26.6715 d`, All 267,022 Draws; Seed-Jackknife SE)

| Model Variant (Dynamical-Only) | `primary` LR $\pm$ SE | `primary` ESS | `pdc` LR $\pm$ SE | `pdc` ESS | `horne` LR | Notes |
|---|---:|---:|---:|---:|---:|---|
| **`rv_cons_t6_emp` (Primary Rec.)** | **$1.703 \pm 0.046$** | 405.6 | **$1.525 \pm 0.012$** | 1640.4 | $1.606$ | Anchored red RV, `full4_cons` Student-$t_6$, TiO-contrast $q_{\rm eff}$ |
| `rv_cons_t6_flux` | $1.983 \pm 0.041$ | 408.4 | $1.697 \pm 0.013$ | 1621.0 | $1.857$ | Broadband $R_P$ flux weighting ($c_{\rm TiO}=1$) |
| `rv_written_t6_emp` (`DATE-OBS` +8h) | $1.680 \pm 0.045$ | 407.5 | $1.500 \pm 0.012$ | 1650.8 | $1.580$ | `< 1.6%` change from 2022 header ambiguity |
| `rv_pairs_only_t6_emp` | $2.158 \pm 0.085$ | 298.7 | $1.892 \pm 0.020$ | 1132.3 | $1.953$ | Same-fiber pairs only (zero cross-SPID link) |
| `rv_raw_unanch_t6_emp` | $1.653 \pm 0.038$ | 434.1 | $1.491 \pm 0.011$ | 1804.9 | $1.593$ | Unanchored `hp_fft_raw` |
| `rv_tmplM2_t6_emp` | $1.564 \pm 0.038$ | 426.9 | $1.399 \pm 0.011$ | 1745.9 | $1.478$ | Independent 65-star empirical M2 template |
| `rv_baseM1_t6_emp` ($M_1 = 0.323\,M_\odot$) | $1.575 \pm 0.047$ | 409.1 | $1.449 \pm 0.010$ | 1692.2 | $1.498$ | Fixed single-star primary mass |
| **`rv_leaveout_P1_t6_emp` (`P2,P3,P4`)** | **$0.837 \pm 0.006$** | 496.7 | **$0.804 \pm 0.002$** | 2345.8 | $0.851$ | **Drops degraded red-CCD epoch `P1`** |
| `rv_dark_cons_t6` ($q_L = 0$, 4 ep) | $1.456 \pm 0.036$ | 354.9 | $0.996 \pm 0.006$ | 1182.7 | $1.512$ | Pure SB1 dark-secondary ceiling |
| **`rv_dark_leaveout_P1_t6` ($q_L = 0$, no `P1`)** | **$0.0854 \pm 0.0021$** | 274.4 | **$0.0593 \pm 0.0006$** | 811.6 | $0.0955$ | **17× fragility on `P1` for dark secondaries** |
| **`broad_irt_cons` (4 ep, broadening only)** | **$0.798 \pm 0.008$** | 530.0 | **$0.775 \pm 0.003$** | 2652.5 | $0.850$ | Pure dynamical Ca II IRT width (correlated w/ RV!) |
| `broad_irt_leaveout_P1` (`P2,P3,P4`) | $0.971 \pm 0.002$ | 553.6 | $0.947 \pm 0.001$ | 2707.7 | $0.977$ | Uninformative without `P1` |

Across all 17 K2 reductions (`results/summary_26d_all_reductions.csv`), `rv_cons_t6_emp` spans **`1.448–1.724`**, `rv_leaveout_P1_t6_emp` spans **`0.804–0.851`**, `broad_irt_cons` spans **`0.775–0.850`**, and `rv_dark_leaveout_P1_t6` spans **`0.059–0.096`**.

### Table 5: Circular `1P (26.6715 d)` & `2P (53.3430 d)` Benchmarks vs Mass Ratio $q$ (`results/circular_1p_2p_benchmarks.csv`)

| Period | $q$ | $K_1$ (km/s) | $K_{\rm cent,emp}$ (km/s) | $\max|\Delta v|$ (km/s) | `LR_rv` (4 ep) | `LR_rv` (no `P1`) | `LR_rv` dark ($q_L=0$) | `LR_broad` (4 ep) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `1P 26.67 d` | 0.31 | 12.51 | 10.41 | 51.8 | 0.753 | 0.222 | 0.600 | 1.010 |
| `1P 26.67 d` | 0.50 | 18.06 | 9.04 | 53.1 | 0.852 | 0.301 | 0.272 | 1.017 |
| `1P 26.67 d` | 0.80 | 24.46 | 0.92 | 53.9 | 1.039 | 0.968 | 0.090 | 0.963 |
| `1P 26.67 d` | **1.00** | 27.66 | **0.00** | 54.2 | **1.000** | **1.000** | 0.050 | **0.944** |
| `2P 53.34 d` | 0.31 | 9.93 | 8.27 | 32.6 | 0.574 | 0.210 | 0.437 | 0.995 |
| `2P 53.34 d` | 0.50 | 14.34 | 7.18 | 33.4 | 0.665 | 0.293 | 0.172 | 0.977 |
| `2P 53.34 d` | 0.80 | 19.41 | 0.73 | 33.9 | 0.996 | 0.985 | 0.048 | 0.940 |
| `2P 53.34 d` | **1.00** | 21.96 | **0.00** | 34.1 | **1.000** | **1.000** | 0.025 | **0.931** |

---

## 5. Reproducibility, Portal IDs & Provenance

- **LAMOST DR12 v2.0 Portal (`https://www.lamost.org/dr12/v2.0/`):**
  - TAP metadata queries (`01_query_plate_metadata.py`): `four_plates_catalogue_meta` (`5,051` rows, `min sep = 511.3"`) and `four_plates_mstellar_meta` (`845` rows), raw VOTable SHA-256 hashes logged in `lampair211/cache/metadata_query_receipts.json`.
  - Non-target calibration FITS (`02_select_and_fetch_controls.py`): `134` spectra (`56` stars), transfer `7.05 MB`, gzipped cache `7.64 MB` (`< 80 MB` limit), per-OBSID URLs and raw FITS SHA-256 hashes logged in `lampair211/cache/fetch_receipts.json` and `lampair211/cache/control_manifest.csv`.
- **Read-only target FITS SHA-256 verified against `.fits.meta`:**
  - `627806052`: `b06fc83a865d3b64739f817615d1249048121275bb2f642e41b6ba5fe06c2f27`
  - `714406052`: `08b0870e819a3859d8d13b4764c8f11e5d3a9276511fb812e9735584a70d0fd1`
  - `980002189`: `6fc9bb3c850862091be688a87e4dc5743f097f1707ff42525996069bc1c438b4`
  - `995602189`: `a32d7258969d3c831f11b3794dcf04b87a4756678f980736d752f34329039bda`
- **Full verification:** Run `source env.sh && python3 -B lampair211/verify_lampair211.py` to check all SHA-256 seals, control proximity rules, 1-to-1 parquet matching, resource bounds, and zero machine paths.
