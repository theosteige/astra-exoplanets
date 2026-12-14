# Pre-Measurement Control-Based Design Log (`lampair211`)

- **Frozen Seal:** `lampair211/design_log.json` (SHA-256 `462e39d9a3e60684a4d10dd92487740d83deed5835d2b1fcb646274a68df5253`)
- **Engine Seal:** `lampair211/lamost_engine.py` (SHA-256 `7446459cf6de9813a73b8f9191a2e46778321b55bf23134b5159c871f23c1b2c`)
- **Status at Freeze:** Developed, calibrated, and cryptographically sealed exclusively on **134 non-target same-plate LAMOST DR12 repeat control spectra (56 unique stars)** before opening or measuring a single pixel of the 4 target FITS files of EPIC 211904757.

## 1. Non-Target Same-Plate Control Selection (Metadata-Only)
All calibrators were selected solely from non-RV metadata (`planid`, `lmjd`, `spid`, `fiberid`, `subclass`, `snri`, `fibermask=0`, `fibertype='Obj'`) on the exact 4 LAMOST DR12 plates (`P1 = KII083141N185915B01/58124`, `P2 = KII083141N185915B03/58494`, `P3 = HD084620N203659B03/59617`, `P4 = HD084620N203659B02/59647`), with zero time search, zero RV selection, and strict exclusion of every object within $360''$ of EPIC 211904757 (actual minimum separation: `511.3"`):
- **Cohort A (`P1P2_sp6`):** All 13 repeat stars on `P1` and `P2`, `SPID=6`, `min(snri) >= 18` (12/13 exact same fiber).
- **Cohort B1 (`P3P4_sp2_dM`):** All 16 `dM` repeat dwarfs on `P3` and `P4`, `SPID=2` (all exact same fiber), `min(snri) >= 35`.
- **Cohort B2 (`P3P4_sp2_K`):** Top 10 `K` repeat dwarfs nearest target fiber 189 on `P3` and `P4`, `SPID=2`, `min(snri) >= 80`.
- **Cohort C (`C_cross_3or4plate`):** All 18 cross-field (`KII <-> HD`) 3-plate and 4-plate repeat stars (`min(snri) >= 20`, or 4-plate `dM >= 10`), including 4 stars observed on all 4 exact plates.
- **Cohort D (`P1P2_all_dM`):** All 9 `P1-P2` `dM` repeats across any spectrograph with `min(snri) >= 25`.

## 2. Two Methodological Artifacts Caught & Eliminated on Controls Before Measuring Target
1. **Linear-interpolation sub-pixel pixel-locking (`0.71 km/s` fake precision):** Interpolating two critically sampled (`FWHM = 2.4 pix`, `69.03 km/s/pix`) spectra onto a common grid with linear or spline interpolation artificially changes pixel noise variance with fractional shift, locking pairs to `dv = 0` or pushing them to half-pixel offsets. **Fix:** Exact **unitary Fourier phase-shift** (`pairwise_hp_fft_rv`) with smooth high-pass continuum removal (`sig_pix = 18`), gap-bridging across masked telluric/sky/H$\alpha$ bands, cosine edge tapering, exact FITS `WAVELENGTH` sub-pixel grid alignment (`dln_grid = 1.11 km/s`), Huber weighting ($\delta = 3.5$), and 6-pair graph least-squares with triangle-closure checks. Validated unbiased to `-0.09` to `+0.24 km/s` across `[-15, +25] km/s` on synthetic injections and cross-checked with an independent 65-star noiseless `sed211` empirical M2 template (`EmpiricalM2TemplateRV`).
2. **Noisy-to-noisy broadening noise-smoothing bias (`+55 km/s` fake LSF broadening):** Convolving a noisier epoch to match a higher-SNR epoch reduces pixel noise variance and creates severe spurious broadening bias (`+4371 (km/s)^2` on synthetic zero-broadening pairs). **Fix:** Fit each epoch independently to a **noiseless** pre-convolved Göttingen PHOENIX-ACES HiRes Ca II IRT (`8475–8695 Å`, `t3500_g50_m05`) template grid (`PhoenixIRTEngine`) plus parametric double-Gaussian Na I 8185/8197 Å doublet widths (`fit_na8189_doublet_width`). Verified zero-bias on real `P3->P4 SPID=2 dM` controls (`median dsig2 = +9 (km/s)^2`) and accurate 1:1 quadrature recovery on physical twin injections.

## 3. Frozen Control-Calibrated Anchors & Covariance Models
- **Plate RV zero-points (`v_anch = v_raw - zp`):** `P1: +1.688`, `P2: -0.502`, `P3: -0.077`, `P4: -1.110 km/s` (derived from `P1->P2 SPID=6 = -2.19`, `P3->P4 SPID=2 dM = -1.03`, and 4-path cross-field bridge consensus `P2->P3 = +0.42 km/s`).
- **Block-correlated 4×4 RV covariances** $\Sigma_{\rm RV} = \mathrm{diag}(s_{12}^2, s_{12}^2, s_{34}^2, s_{34}^2) + s_{\rm cross}^2 \mathbf{u}_{\rm HD}\mathbf{u}_{\rm HD}^T$:
  - `full4_nom`: `s_ep12 = 1.90`, `s_ep34 = 2.20`, `s_cross = 3.77 km/s`.
  - `full4_cons` (recommended, with Multivariate Student-$t$ $\nu=6$ so genuine-control null $\mathbb{E}_{H_0}[\mathrm{LR}] \le 1.0$ even with 100% of real control outliers preserved): `s_ep12 = 2.37`, `s_ep34 = 2.75`, `s_cross = 5.50 km/s`.
  - `pairs_only_cons`: same within-pair sigmas, `s_cross = 1000 km/s` (zero cross-spectrograph weight).
- **Noise-unbiased Ca II IRT LSF plate anchors (`sig_med` / `sig2_med`):** `P1_sp6 = 74.57 km/s (5561)`, `P2_sp6 = 70.09 km/s (4912)`, `P3_sp2 = 69.86 km/s (4880)`, `P4_sp2 = 70.98 km/s (5038)`, with empirical differential scatter `713` (`P1-P2`), `841` (`P3-P4 dM`), and `1072 (km/s)^2` (cross-field).
- **Timestamp Protocol:** Evaluate BOTH corrected UTC midpoints (`bjd_tdb_corr`, verified against `HELIO_RV` to `< 0.02 km/s`) AND as-written `DATE-OBS` headers (`bjd_tdb_as_written`, +8h on 2022 `P3/P4`).
