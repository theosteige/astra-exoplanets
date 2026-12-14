# Stage 1 Immutable Protocol: TESS Sector 72 Raw-Pixel Background & Color Constraint Follow-Up for EPIC 211904757 (TIC 175264879)

**Status:** Pre-data-fetch immutable protocol (Stage 1 Lock).
**Scope:** Independent astrophysical pixel-level follow-up of the single predicted TESS Sector 72 visit of EPIC 211904757 / TIC 175264879 (26.67152 d Earth-size habitable-zone candidate).
**Non-Discovery Statement:** The original SPOC Sector 72 quality-zero PDC and SAP test failed coverage (`usable=false`, 0/173 near-transit samples with `QUALITY=0`, all carrying `QUALITY=4096` and absent `PDCSAP_FLUX`). That original test failure is **retained**. Raw `SAP_FLUX` was briefly examined previously; therefore this follow-up **must never be called an independent detection, discovery, or validation claim**. Its sole scientific objective is to determine whether control-calibrated raw pixel background treatment yields informative **signed depth** and **color/dilution** constraints on the single predicted visit, while characterizing line-of-sight systematics, blank-pixel behavior, and statistical power.

---

## 1. Frozen Target Ephemeris & Shape (Verified SHA-256)

All timing and transit-shape inputs are locked verbatim to the already frozen `../astra-exoplanets/habitable-zone/reports/epic211904757/external/prediction.json` (verified against `prediction.sha256`):

- **Target:** `EPIC 211904757` / `TIC 175264879` / `Gaia DR3 660995883467817472`
- **Coordinates (ref epoch 2017.5):** `RA = 130.14671082072243 deg`, `Dec = +18.796492301973693 deg`
- **Frozen `prediction.json` SHA-256:** `977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3`
- **Frozen `joint/posterior.csv` SHA-256:** `b4c8ec5194a9bb85ae1f125e4702a7531958e3eedd1ba1340b9cba57c000a0d8`
- **Predicted Sector 72 Event (Cycle `j = 117`, BJD TDB):**
  - `p025 = 2460262.0555741647` (`BTJD 3262.055574`)
  - `p16  = 2460262.0640187020` (`BTJD 3262.064019`)
  - `p50  = 2460262.0730329400` (`BTJD 3262.073033`)
  - `p84  = 2460262.0820684230` (`BTJD 3262.082068`)
  - `p975 = 2460262.0926254406` (`BTJD 3262.092625`)
- **Primary Template:** Exact exposure-integrated (`TIMEDEL = 0.0013888889 d = 120 s`) posterior-mean transit profile computed from all 4,096 draws of `joint/posterior.csv` via the trapezoid profile formula in `../src/epic211_archive.py` (`period median = 26.671524 d`, `duration median = 0.06236 d = 1.497 h`, `K2 depth = 1002.4 ± 105.5 ppm`, normalized to unit peak `1000 ppm` reference scale for linear depth estimation).
- **Sensitivity Templates (Diagnostic Only):** `quadratic`, `robust`, `unclipped`, `sff`, `pdc` from `joint/posteriors.csv`.
- **No Period/Epoch Search:** Fixed ephemeris only. No tuning, re-centering, or phase selection on the target event.

---

## 2. Approved Photometric Data & Resource Limits

- **Approved Stars (TESS Sector 72 ONLY, 6 TICs from `../src/epic211_archive.py`):**
  1. `175264879` — Target (`EPIC 211904757`), Camera 2, CCD 2, `T = 13.48`, `CROWDSAP = 0.8508`, `FLFRCSAP = 0.6588`
  2. `203214081` — Control (`G 9-40 b`), Camera 2, CCD 2, `T = 11.52`, `CROWDSAP = 0.9889`
  3. `197221381` — Control (`K2-124 b`), Camera 2, CCD 2, `T = 14.28`, `CROWDSAP = 0.9467`
  4. `184914317` — Control (`K2-264 b`), Camera 2, CCD 2, `T = 14.49`, `CROWDSAP = 0.9817`
  5. `307809773` — Control (`HD 260655 b, c`), Camera 1, CCD 1, `T = 7.90`, `CROWDSAP = 0.9882`
  6. `330621494` — Control (`K2-332 b`), Camera 3, CCD 2, `T = 15.15`, `CROWDSAP = 0.7584`
- **Approved New Pixel Products:** Public MAST/STScI S3 120-s SPOC Target Pixel Files (`tess2023315124025-s0072-{tic:016d}-0267-s_tp.fits`) for ONLY these 6 TICs in Sector 72. Fallback (only if a SPOC TPF is absent): 9×9 TESSCut/S3 calibrated FFI cutout at that exact TIC position in Sector 72 only. No other star positions, sectors, bulk FFIs, or external archives.
- **Operational Caps:** Single numerical worker (`OMP/OPENBLAS/MKL/BLIS/NUMEXPR/VECLIB = 1`), `PYTHONDONTWRITEBYTECODE=1`, RSS `< 0.9 GiB`, network `<= 1.2 GB`, retained files under `./tess72` `< 140 MB`, abort writes if free disk `< 12.5 GiB`. Stream TPFs in memory and save compact reduced `.npz` pixel cubes only.

---

## 3. Blinding & Data Splits

- **Blinded Target Event Window (`E_target`):** `TIC 175264879` cadences with `|t - 3262.07303294| <= 0.35 d` (`BTJD [3261.7230, 3262.4230]`). This exceeds the `±0.28 d` fit window to eliminate boundary leakage.
  - **Strict Blinding Rule:** No pixel values, background fits, blank-pixel fluxes, or light-curve diagnostics inside `E_target` of `TIC 175264879` may be inspected or used during Phase 2 calibration or model selection. All calibration scripts enforce an explicit programmatic blind mask zeroing/excluding `E_target` on `TIC 175264879`.
- **Target Non-Event Splits (Unblinded in Phase 2):**
  - `T_clean_cal`: `TIC 175264879`, `QUALITY == 0`, Orbit 1 non-event `BTJD [3262.60, 3272.70]` (used to build spatial masks, PSF weights, and clean baseline).
  - `T_clean_holdout`: `TIC 175264879`, `QUALITY == 0`, Orbit 2 non-event `BTJD [3275.80, 3285.50]` (strictly held-out clean validation).
  - `T_stray_non_event`: `TIC 175264879`, `QUALITY in {0, 4096}`, Orbit 2 straylight episode `BTJD [3274.20, 3275.80]` (excluding `±0.28 d` around exact phase-0.5 `3275.4088` when evaluating pure null shifts, i.e., `tc_shift in [3274.50, 3275.12]`, plus `BTJD [3272.70, 3273.60]` transition checks). Exact half-phase `3275.4088` is recorded separately as a secondary-eclipse diagnostic.
- **Control Star Splits (Unblinded in Phase 2):**
  - **Timing-matched `BTJD 3262.0730` null controls:** Same-CCD controls `197221381`, `184914317`, `203214081` (with `G 9-40 b` known transit `3261.7986 ± 0.08 d` masked when evaluating the `3262.0730` null window), plus Cam 3 `330621494` (`q=4096`) and Cam 1 `307809773` (`q=0`, masking `HD 260655 b` transit `3262.3005 ± 0.06 d`).
  - **Real known-planet positive controls in `q=4096` on Cam 2 CCD 2:**
    - `G 9-40 b` cycle 132 (`BTJD 3261.7986`, Orbit 1 straylight, only 0.274 d from target event!).
    - `K2-264 b` cycle 372 (`BTJD 3275.0725`, Orbit 2 straylight).
  - **Real known-planet positive controls in `q=0`:** All quality-zero transits of `HD 260655 b/c`, `G 9-40 b` (cycles 133, 135, 136), `K2-124 b`, `K2-264 b` (cycles 370, 371, 373), `K2-332 b` (cycle 176).
  - **Control non-event Orbit 1 vs Orbit 2 held-out split:** Calibrate/benchmark on Orbit 1 (`BTJD < 3273.0`) + `T_clean_cal`; validate out-of-sample on Orbit 2 (`BTJD > 3274.0`) + `T_clean_holdout` + `T_stray_non_event`.

---

## 4. Masks & Eligibility Criteria

- **Cadence Quality Mask:** Accept `(QUALITY & ~4096) == 0` (i.e., `QUALITY == 0` or `QUALITY == 4096` Straylight bit ONLY). Reject all other TESS quality flags (attitude tweaks, coarse point, desats, cosmic rays, manual excludes, discontinuities, argabrightening). Require finite `TIME`, finite aperture pixels, and `>= 80%` finite sky-mask pixels.
- **Spatial Masks (computed strictly from clean `q=0` non-event median image `M_clean`):**
  - **Primary Aperture (`A_spoc`):** Official SPOC optimal aperture `(APERTURE & 2) != 0`.
  - **Diagnostic Apertures:**
    - `A_core`: Top 4 brightest pixels of `M_clean` inside `A_spoc` (tests sensitivity to nearby 16" SE neighbor `TIC 175264881` and smaller straylight area).
    - `A_psf`: Optimal PSF-weighted extraction over `A_spoc` with non-negative weights `w_ij = max(0, M_clean_ij) / sum`.
  - **Sky Background Mask (`B_sky`):** All valid TPF pixels `(APERTURE & 1) != 0` outside `A_spoc` (and outside a 1-pixel dilation of `A_spoc` if `>= 25` pixels remain), iteratively 3× clipped at `median + 3 * MAD` on `M_clean` to exclude all field stars (including `TIC 175264881`). Require `|B_sky| >= 15`.
  - **Blank-Pixel Control Apertures (`A_blank`):** Disjoint aperture-sized sky patches (exact pixel count `N_ap = |A_spoc|`) drawn from `B_sky`, evaluated using the same background model fitted to `B_sky \ A_blank` (out-of-sample spatial interpolation test), normalized by the target star's median clean aperture flux `F_star_med` so blank-pixel residuals are directly expressed in target-equivalent `ppm`!
- **Window & Coverage Eligibility (matching `epic211_tess.py`):**
  - Fit window `|t - t_c| <= 0.28 d`.
  - Require `n >= 60` cadences, `>= 25` left-wing cadences (`x < -0.10 d`), `>= 25` right-wing cadences (`x > +0.10 d`).
  - Template information coverage `(a @ a) / full >= 0.55`; projected template `(a_proj @ a_proj) / full >= 0.10`.
  - Iterative wing-only outlier clipping: 3 passes of `5 × MAD` rejection on wings (`|x| > 0.10 d`) ONLY; in-transit cadences (`|x| <= 0.10 d`) are NEVER clipped.

---

## 5. Methodology: Pixel Background Treatment, Signed Depth & Color Constraints

From SPOC calibrated pixel flux `FLUX` and SPOC subtracted background `FLUX_BKG`, reconstruct pre-background-subtraction calibrated pixel flux `F_tot(t, y, x) = FLUX(t, y, x) + FLUX_BKG(t, y, x)`.

### 5.1 Candidate Background & Detrending Models (Benchmarked Blind in Phase 2)
- **`M0_spoc`:** SPOC `FLUX` summed over `A_spoc` + linear baseline `(1, x)` on wings (reproduces raw `SAP_FLUX` benchmark).
- **`M1_const`:** Per-cadence robust scalar sky `median(F_tot[t, B_sky])` subtracted per pixel + linear baseline `(1, x)`.
- **`M2_plane`:** Per-cadence Huber/IRLS 2D planar background `c0 + cx*x + cy*y` fitted on `B_sky`, evaluated on `A_spoc`, subtracted + linear baseline `(1, x)`.
- **`M2_plane_quad`:** `M2_plane` + quadratic local baseline `(1, x, x^2)` on `±0.28 d` window (absorbs smooth straylight ramp curvature across the `q=4096 -> q=0` transition).
- **`M3_quad2d`:** Per-cadence ridge-stabilized IRLS 2D quadratic surface `(1, x, y, x^2, xy, y^2)` fitted on `B_sky` + linear baseline `(1, x)`.
- **`M3_quad2d_quad`:** `M3_quad2d` + quadratic local baseline `(1, x, x^2)`.
- **`M4_plane_bkgreg`:** `M2_plane` + linear baseline `(1, x)` + standardized local background nuisance regressors `(B_bar(t), grad_B(t))` fitted jointly (ridge-stabilized if collinear) on the window.
- **`M5_psf_plane_quad`:** `M2_plane` background + `A_psf` optimal pixel weights + quadratic baseline `(1, x, x^2)`.

**Blind Primary Model Selection Rule (executed in Phase 2 BEFORE Stage 2 Lock):**
Among models satisfying unbiased symmetric injection recovery (`|mean_gain / δ_inj - 1| <= 0.15` for `|δ_inj| >= 5000 ppm`), symmetric dimming/brightening recovery (`|R(+) - R(-)| <= 0.15`), well-centered null shifts (`|median(z_shift)| <= 0.35`), and acceptable blank-pixel control behavior on Cam 2 CCD 2 controls at `BTJD 3262.0730`, select the model minimizing empirical straylight-calibrated depth error `err_cal_stray` on the held-out straylight calibration set (Orbit 2 target straylight + Cam 2 CCD 2 `q=4096` controls), breaking ties in favor of simpler/lower-order models. Lock ONE primary model (and keep all others as pre-specified diagnostics) in the Stage 2 Lock before unblinding `E_target`.

### 5.2 Signed Depth Estimator & Empirical Calibration
For each window (`x = t - t_c`), solve the linear model `y = B β - d · a` (where `a` is the unit-normalized template and `B` is the local baseline/nuisance design matrix), yielding signed depth `d` (`> 0` dimming, `< 0` brightening) and formal white-noise error `se_raw`.
Calibrate `se_raw` using empirical time shifts (`Δt = 0.02 d` steps):
- `scale_clean = max(1, MAD(z_clean), std(z_clean))` on `q=0` non-event shifts.
- `scale_stray = max(1, MAD(z_stray), std(z_stray))` on `q=4096` non-event shifts (target Orbit 2 + same-CCD controls).
- Lock `scale_cal = max(scale_clean, scale_stray)` (plus any additive systematic floor `σ_sys` if blank-pixel or control-star timing-matched tests reveal residual excess variance!) in Stage 2 before unblinding.
Report signed `d_raw`, `d_corr = d_raw / CROWDSAP`, `se_raw`, `err_cal`, `z_cal = d_raw / err_cal`, one-sided dimming tail `p_dip`, and one-sided brightening tail `p_bright`.

### 5.3 Symmetric Pixel-Level Injections (Uniform-Flux & Matched)
All injections are added to `F_tot(t, y, x)` **at the pixel level BEFORE background subtraction and detrending**:
1. **PSF-Matched Posterior-Draw Symmetric Injections (`±posterior`):** Draw individual `(t0, P, T14, r_ing, δ_K2)` samples from `joint/posterior.csv` (seed `211904757`), inject BOTH `+δ` (dimming) and `-δ` (brightening) weighted by clean PSF `P_ij` (`sum(P_ij in A_spoc) = 1`, scaled by `CROWDSAP` for true-star depth) across clean and straylight non-event shifts.
2. **PSF-Matched Fixed-Amplitude Grid (`±δ_grid`):** Inject `δ_inj in {±1000, ±2500, ±5000, ±10000, ±15000, ±20000} ppm` (true target-star depth, diluted by `CROWDSAP` into raw aperture flux) with PSF weights `P_ij` on BOTH clean and straylight non-event shifts to measure linearity, symmetry, bias, and exact power curve `P(z_cal >= 3 | δ_inj)`.
3. **Uniform-Flux Pixel Injections (`±δ_uniform`):** Inject `δ_inj in {±2500, ±5000, ±10000} ppm` distributed **uniformly** across all pixels of `A_spoc` (`1 / N_ap` per pixel) to test spatial sensitivity differences between PSF-weighted vs uniform-aperture flux changes and compare `A_spoc` vs `A_core` vs `A_psf` response.

### 5.4 Color & Cooler Secondary Star Dilution Constraints
Compare crowding-corrected TESS depth `δ_T = δ_raw / CROWDSAP` to K2 depth `δ_K2 = 1002.4 ± 105.5 ppm` (`R_TK = δ_T / δ_K2`):
- Compute synthetic Kepler (`420–900 nm`) vs TESS (`600–1000 nm`) bandpass flux ratios `f_T / f_K` for primary `Teff,A = 3500 ± 80 K` paired with cooler secondary `Teff,B in [2000, 3400] K` using integrated Planck throughput curves (and bracketing empirical M-dwarf color slopes).
- Derive 95% and 99% upper bounds on `δ_T` and `R_TK`, and map them onto:
  - Bound cooler secondary host scenario (`R_TK = [f_T/(1+f_T)] / [f_K/(1+f_K)] > 1`).
  - Diluted primary host scenario (`R_TK = (1+f_K)/(1+f_T) < 1`).
- Explicitly report which `(Teff,B, f_K)` regimes are constrained vs unconstrained given the achieved single-visit uncertainty.

---

## 6. Pass / Validity Criteria (Pre-Registered)

1. **Gate 1 (Data Integrity):** All 6 S72 TPFs fetched within `<= 1.2 GB` network, SHA-256 receipts recorded, `sum(FLUX[A_spoc])` agrees with spent `SAP_FLUX` to `< 1e-3` relative median difference.
2. **Gate 2 (Calibration Validity — Blind to `E_target`):**
   - Known `q=0` control transits (`G 9-40 b`, `HD 260655 b/c`) recovered within `±15%` of SPOC depth.
   - `G 9-40 b` cycle 132 (inside Orbit 1 `q=4096`) measured and reported transparently (success or degradation).
   - Primary model passes unbiased symmetric injection recovery (`|mean_gain / δ_inj - 1| <= 0.15` for `|δ_inj| >= 5000 ppm`) and symmetry (`|R(+) - R(-)| <= 0.15`) on straylight windows.
   - Timing-matched (`BTJD 3262.0730`) Cam 2 CCD 2 control stars and blank-pixel apertures exhibit no unmodeled systematic excess (`|z_cal| < 3.0`); any excess is explicitly logged as a systematic failure/floor.
3. **Gate 3 (Stage 2 Pre-Unblinding Lock):** Before reading `E_target` on `TIC 175264879`, freeze and SHA-256 stamp locked code, calibration table, primary model choice, and noise parameters (`receipts/stage2_lock.json`), and programmatically verify all Stage 1 + Stage 2 digests.
4. **Gate 4 (Informative Constraint Evaluation):** The target measurement constitutes a valid signed depth constraint only if window eligibility and Gate 2 pass. Report honestly whether the resulting precision constrains a nominal 1000 ppm transit (expected: underpowered), a moderate cooler secondary (`R_TK ~ 1.5–2`), or only deep chromatic/red blends (`R_TK >= 5–10`). Never claim independent detection or validation.
