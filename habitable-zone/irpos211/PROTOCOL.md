# Frozen Protocol: Same-Exposure UKIRT/WFCAM K-Band Minus Gaia DR4 G-Band Astrometry for EPIC 211904757 / TIC 175264879

**Lock Timestamp (UTC):** 2026-12-14T07:52:00Z  
**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472` ($G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, $K_s = 11.249$, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$, $d = 79.43\,\mathrm{pc}$)  
**Verified Parent Frame:** UKIRT WFCAM Cam 3 K-band `w20160122_02084_sf_st.fit[3]` (`OBSNUM=2084`, `CAMNUM=3`, `DETECTID='RSC:H2:76'`, `MJD-OBS=57409.453403`, mid-exposure epoch `2016.057370 Jyear TCB`, $\Delta t = -1.442630\,\mathrm{yr}$ from Gaia DR4 `J2017.5 TCB`, `NJITTER=2`, `NUSTEP=4`, `EXP_TIME=5.0 s`, zenith distance $z = 1.49^\circ$, $\sec z = 1.0003$).  
**Epistemic Status & Blinding:** Retrospective archival characterization only. All model selection, centroiding choices, distortion parameterization, color/DCR checks, and weighting choices below were locked strictly using the 14 `wfcam211` `TRAIN` stars (plus the target-masked SE/NE field stars inside `211904757I-kc20160122.fits` to verify cutout crop origin) **prior to** measuring any astrometric offset on the 8 held-out `AUDIT` stars, the 3 known Gaia-resolved positive-control binaries, or EPIC 211904757 itself. Because the target UKIRT cutout was previously inspected in `./image211/`, `./long211/`, and `./wfcam211/`, **no fresh blind discovery or planet-validation claims are made**.

---

## 1. Permitted Read-Only Inputs & Zero-Network Scope
- **Images & stamps (read-only):**
  - `./wfcam211/data/cam3_stamps_121x121_f32.npz` (42 verified same-exposure Cam 3 float32 stamps)
  - `./wfcam211/data/cam3_same_exposure_stars.csv` and `./wfcam211/data/clean_train_audit_split.csv`
  - `./wfcam211/raw_meta/cam3_fits_header_receipts.json` and `overlap_identity_check.json`
  - `./image211/data/exofop_ukirt/211904757I-kc20160122.fits` (verified SHA-256 `92b9db7918669c476895f8e8b4df68c0318b137b2e71b6a369baeeba8b46c9ae`)
- **Static astrometric catalogs & used Gaia epoch scan geometry (read-only):**
  - `./long211/data/gaia_dr4_field_30arcmin.parquet` (contains all 40/40 Gaia-matched Cam 3 stars with full 5p/6p astrometric covariance & RV columns; zero network required)
  - `./long211/data/field_nss_flags.json` and `./wfcam211/raw_meta/gaia_dr4_nss_cam3.json`
  - `./astrom211/results/target_transits.csv` and `./astrom211/results/diagnostics_summary.json` (used solely for Gaia DR4's 47 real transit epochs, scan angles $\psi_k$, and 6p design matrix to model exact Gaia fitted-position absorption)
  - `./wfcam211/results/oos22_controls_grid_v11.csv` and `oos22_control_summaries_v11.csv` (used solely to measure empirical covariance between `wfcam211` PSF-subtraction signal and `irpos211` centroid residuals across the 22 controls)
  - `./ultra211/results/ucd_contrasts_mass_age.csv` (used solely to map physical cool/ultracool companion $(\Delta K, \Delta G)$ tracks)
- **Strictly excluded:** All transit light curves, spectra, RVs, transit timing data, and new survey products. Zero network requests required.

---

## 2. Frozen Star Selection & Train / Audit / Positive-Control Partitions
We inherit the exact pre-existing catalog-stratified `wfcam211` selection and split (zero re-tuning):
- **Clean Single-Star Pool ($N = 22$):** `peak_raw_adu <= 38,000 ADU`, `peak_snr >= 60`, finite `ruwe < 1.25`, `ipd_frac_multi_peak == 0`, `blended == 0`, `unreliable_astrometry == 0`, `g3_nss_or_dup == False`, `g4_nss == False`, `nn_gaia_sep_as >= 10.0"`, `edge_margin >= 30 pix`, `n_bad_core == 0`.
  - **Train ($N_{\rm train} = 14$):** Used exclusively for Stage A model selection and Stage B blind Audit prediction.
  - **Held-Out Audit ($N_{\rm audit} = 8$):** Strictly unseen during Stage A; evaluated blind in Stage B with zero refitting.
- **Excluded Positive Controls (Never in Plate Fits):**
  - Gaia-resolved binaries on the same exposure: `EPIC_211901735` ($\rho = 0.28''$), `EPIC_211892816` ($\rho = 0.81''$), `EPIC_211900225` ($\rho = 1.93''$).
  - High-RUWE / Gaia DR4 NSS unsaturated stars: `EPIC_211900755` (`ruwe = 5.83`), `FIELD_660995780388671488` (`ruwe = 2.93`), `FIELD_659494191102486912` (`g4_nss = True`), `FIELD_660995642949720832` (`g4_nss = True`).
  - Target-cutout local check (never in plate fit): SE field star `660995879171405952` (`16.2"` from target, `SNR ~ 67`, same 450x450 cutout).

---

## 3. Exact Full-Frame Integer Cutout Origin & 4-Microstep Parity Recovery
Because all 31 ExoFOP cutouts preserve the unmodified full-frame Cam 3 ZPN header (`CRPIX = (6013.0669, -1923.0614)`, `PV2_3 = -60.0`) and `wfcam211` proved `0.000 ADU` bit-for-bit identity on 3 overlapping star pairs, every cutout is an exact unresampled integer slice `full[Y0_c : Y0_c+ny, X0_c : X0_c+nx]`.
1. **Exact Stamp Origin inside Cutout:** `px_cut = round(cx_cutout - (cx_stamp - 60))`, `py_cut = round(cy_cutout - (cy_stamp - 60))` (verified exact integer to `<= 0.005 pix` across all stars).
2. **Mod-2 Microstep Parity Fingerprint `(px0, py0)`:** Anchored to `EPIC_211905604` (whose `NAXIS1 = 382 < 450` proves `X0 = 0` exactly), each cutout's 4-sublattice jitter vector `(x_k - x_mean, y_k - y_mean)` is matched across the 4 candidate parities `(px0, py0) in {(0,0),(1,0),(0,1),(1,1)}` against the Train median jitter template. This doubles the unambiguous integer-recovery period from `1.0 pix` (`201.6 mas`) to `2.0 pix` (`403.2 mas`).
3. **Integer Origin Unwrapping:** For any non-target star, `X0_c = 2 * round((X_wcs - x_cut - px0)/2) + px0` (and identically for `Y0_c`). For the **target cutout (`211904757I-kc20160122.fits`)**, `(X0_tgt, Y0_tgt) = (166, 1463)` and parity `(0, 1)` are locked **independently of the target** via its in-cutout SE field star `660995879171405952` (`rms = 0.0383` vs 2nd `0.1501`) and confirmed by the NE star `660995917827555584` (`(85.59, 442.71)` vs peak `(86, 443)`).

---

## 4. Frozen Primary Astrometric Model (Selected Strictly on 14 Train Stars)
1. **Gaia DR4 Propagation (ICRS, `2016.057370 Jyear TCB`):**
   - Rigorous 3D spherical propagation from `J2017.5 TCB` (`dt = -1.442630 yr`) including proper motion, radial-velocity perspective acceleration (`rv_used_in_astrometry` -> `radial_velocity` -> `0`), and barycentric Earth annual parallax (verified against Gaia DR4 transits in `long211`), projected into a gnomonic tangent plane centered on EPIC 211904757's J2017.5 ICRS coordinates (`+xi = East`, `+eta = North`, mas). Exact 5p covariance propagated to $2\times2$ $\mathbf{\Sigma}_{\mathrm{gaia},i}$.
2. **Primary Centroid Estimator (`C3_hyb4_fixjit`):**
   - Hybrid `v1.1` spatial elliptical Moffat + 2x-oversampled empirical residual ePSF (`wfcam_psf_core.py`, trained strictly on non-target reference stars; strict LOO for controls).
   - Joint 7-parameter weighted least-squares fit across all four `2x2` microstep sub-lattices: shared centroid `(xc, yc)`, four sub-lattice amplitudes `(A_0, A_1, A_2, A_3)`, and shared sky pedestal `b`, holding the global full-frame inter-microstep offsets `(dx_fp, dy_fp)` fixed at the reference-star median (strict LOO for controls). Photon centroid covariance $\mathbf{\Sigma}_{\mathrm{phot},i}$ taken directly from the Fisher inverse Hessian $(J^T J)^{-1}$ scaled via the exact local ZPN Jacobian.
   - *Train-LOO justification:* `C3_hyb4_fixjit` achieved the lowest 2D Train-LOO RMS (`6.61 mas` = `(5.33, 3.90) mas`, MAD `(6.04, 4.72) mas`), beating `C1_mof4_free` (`6.74`), `C2_hyb4_free` (`6.89`), and naive single-lattice fits (`7.29–7.51 mas`).
3. **Primary 2D Plate Model (`P2_quad`, Iterative WLS):**
   - Map measured full-frame `(X_c, Y_c)` through the verified header ZPN WCS (`w_cam3.pixel_to_world().icrs`) into the same gnomonic tangent plane `(xi_wcs, eta_wcs)`, then fit a 2D quadratic polynomial in normalized Cam 3 coordinates `xn = (X_c - 2048)/2048`, `yn = (Y_c - 2048)/2048` (`[1, xn, yn, xn^2, xn*yn, yn^2]`, `p = 6` params/axis) to `(xi_gaia - xi_wcs, eta_gaia - eta_wcs)` via inverse-variance WLS using weights $w_{i,\alpha} = 1 / (\sigma_{\mathrm{phot},i,\alpha}^2 + \sigma_{\mathrm{gaia},i,\alpha}^2 + \sigma_{\mathrm{floor},\alpha}^2)$.
   - *Color/DCR:* No free color term in the primary model (zenith $z = 1.49^\circ$, theoretical Mauna Kea $K$-band DCR $= 0.039\,\mathrm{mas}$, Train empirical slope $0.95 \pm 2.45,\; -1.55 \pm 2.27\,\mathrm{mas/mag}$, Spearman $p > 0.84$). Free `BP-RP` and `J-K` terms are mandatory signed sensitivity variants.
   - *Train-LOO justification:* `P2_quad` achieved `(5.33, 3.90) mas` Train-LOO RMS (vs `P1_lin` `24.8/28.4 mas`, `P_zpn9` `6.78/5.74 mas`, `P3_cub` `6.80/15.79 mas`) and `(8.03, 5.42) mas` in Leave-All-`x<500`-Out edge extrapolation, with target design leverage $h_{\rm target} = 0.251$ (`16 dof/axis`) on $N=22$.
4. **Empirical Floor, Finite-DOF Calibration & Audit Gate:**
   - **Stage B (Blind Audit Gate):** Evaluate the frozen 14-Train model on the 8 unseen Audit stars with zero refitting. Compute exact per-star predicted covariance $\mathbf{\Sigma}_{i,\mathrm{pred}} = \mathbf{\Sigma}_{\mathrm{phot},i} + \mathbf{\Sigma}_{\mathrm{gaia},i} + \mathbf{\Sigma}_{\rm floor,Train14} + \mathbf{\Sigma}_{\mathrm{plate},i}$ and Audit standardized $d^2_i$. Compute the empirical Audit-required floor $\sigma_{\rm floor,Audit8}$ that sets Audit mean $z_\alpha^2 = 1$.
   - **Stage C (Final 22-Star Refit & Conservative Floor):** Refit `C3_hyb4_fixjit + P2_quad` on all 22 clean non-target stars (`16 dof/axis`) with strict 22-star LOO calibration (`sigma_floor_LOO22`, matching mean $z_\alpha^2 = 1$, plus empirical off-diagonal correlation $\rho_{\rm floor}$). Define two frozen covariance matrices for the target residual $\mathbf{d}_{K-G} = \mathbf{r}_{\rm UKIRT,K} - \mathbf{r}_{\rm Gaia,G}$:
     - **Primary Calibrated Covariance ($\mathbf{\Sigma}_{\rm pri}$):** Uses `sigma_floor_LOO22` + exact plate propagation + photon + Gaia covariance.
     - **Conservative Floor Covariance ($\mathbf{\Sigma}_{\rm cons}$):** Inflates diagonal floor to $\max(\sigma_{\rm floor,LOO22},\; \sigma_{\rm floor,Audit8},\; \sigma_{\rm floor,boot84})$ (84th-percentile nonparametric bootstrap floor over the 22 LOO controls).
   - **Detection / Exclusion Thresholds (Exact Finite-DOF Hotelling $T^2$):**
     - With $\nu = N_{\rm ref} - p = 16$ degrees of freedom (`N = 22, p = 6`), a 2D offset $d^2 = \mathbf{d}^T \mathbf{\Sigma}^{-1} \mathbf{d}$ is evaluated against BOTH asymptotic $\chi^2_2$ and exact finite-DOF Hotelling $T^2 \sim \frac{2\nu}{\nu - 1} F_{2, \nu - 1}$:
       - $2\sigma$ equivalent ($\mathrm{FPF} = 4.55\times 10^{-2}$): $d^2_{\rm crit,Hot2} = 7.91$ (vs $\chi^2_2 = 6.18$).
       - $3\sigma$ equivalent ($\mathrm{FPF} = 2.70\times 10^{-3}$): $d^2_{\rm crit,Hot3} = 18.67$ (vs $\chi^2_2 = 11.83$), or empirical control-max-safeguarded conservative threshold $\tau_{\rm cons}^2 = \max(d^2_{\rm crit,Hot3},\; 1.15 \times \max_{k \in 22} d^2_k)$.

---

## 5. Pre-Registered Signed Sensitivity Matrix
All of the following variants are computed and reported verbatim alongside the primary result:
1. `V0_primary_all22`: `C3_hyb4_fixjit + P2_quad` WLS on all 22 clean stars (primary).
2. `V0b_primary_cons`: Same with conservative $\mathbf{\Sigma}_{\rm cons}$ floor.
3. `V1_train14_only`: Frozen 14-Train-only fit (zero Audit stars used in plate).
4. `V2_zpn9_phys`: Physical ZPN 9-parameter optical model (`6 affine + PV2_3 + CRPIX1/2`).
5. `V3_poly3_cub`: Cubic 2D polynomial (`p = 10/axis`, `12 dof/axis` on $N=22$).
6. `V4_quad_bprp`: `P2_quad` + free 2D linear `BP-RP` color term.
7. `V5_quad_jmk`: `P2_quad` + free 2D linear `J-K` color term.
8. `V6_hyb4_free`: `C2_hyb4_free` (free 4-sublattice centroids averaged).
9. `V7_mof4_free`: `C1_mof4_free` (parametric elliptical Moffat 4-sublattice centroids averaged).
10. `V8_naive_mof`: `C6_naive_mof` (single-lattice Moffat ignoring microsteps — quantifies microstep bias).
11. `V9_ols_equal`: Unweighted OLS `P2_quad`.
12. `V10_huber_wls`: Robust Huber-WLS (`f_scale = 1.345`) `P2_quad`.
13. `V11_leave_xlt500_out`: Edge-extrapolation test excluding all stars with `x < 500` (`N = 18` interior stars only).

---

## 6. Sub-Pixel Injection-Recovery, Gaia Absorption & Non-Double-Counting Plan
1. **Empirical K-Band Centroid Response $\boldsymbol{\mu}_K(\rho, \mathrm{PA}, \Delta K)$:** Inject real empirical same-exposure PSF (`EPIC_211905604` primary; `EPIC_211904735` red M-dwarf cross-check) with both `+` and `-` signs and sub-pixel phase jitter across $\rho \in \{0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 1.00, 1.20, 1.40\}''$, 12 PAs ($0^\circ\text{--}330^\circ$), and $\Delta K \in \{2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5\}\,\mathrm{mag}$, refitting the exact `C3_hyb4_fixjit` astrometric centroid pipeline on every injection to capture true PSF-core pull, turnover at $\rho \gtrsim 0.7''$, and PA anisotropy.
2. **Gaia DR4 Fitted Position Absorption $\mathbf{m}_G(\rho, \mathrm{PA}, \Delta G)$:** Evaluate exact net optical–IR offset $\boldsymbol{\mu}_{K-G} = \boldsymbol{\mu}_K - \mathbf{m}_G$ under three physical Gaia tracking regimes projected through `./astrom211/results/target_transits.csv`'s 47 exact transit epochs and scan angles $\psi_k$:
   - `G_primary`: Gaia tracks primary cleanly ($\mathbf{m}_G = \mathbf{0}$; appropriate for resolved/very faint blends).
   - `G_unres_phot`: Unresolved $G$-band photocenter $\Delta\mathbf{r}_G = \frac{f_G}{1+f_G}\boldsymbol{\rho}$ projected onto the 47 real AL scan angles and absorbed into Gaia's 6p position at `2016.0574`.
   - `G_al_ac_trans`: Anisotropic Gaia AF window transition (AL FWHM $\approx 0.18''$, AC window $\approx 0.70''$, evaluated along each transit's exact scan angle $\psi_k$ relative to companion PA $\theta$) to test for scan-angle-induced PA gaps.
3. **`wfcam211` Image-Reuse Covariance & Non-Double-Counted Decision Rule:**
   - Because `irpos211` and `wfcam211` reuse the exact same target UKIRT pixels, naïve multiplication of their likelihoods is **forbidden**.
   - Measure the empirical covariance $\mathrm{Cov}(T_{\rm wfcam}(\rho, \theta),\; d_\parallel(\theta) / \sigma_\parallel(\theta))$ and $\mathrm{Cov}(T_{\rm wfcam}(\rho, \theta),\; d_\perp(\theta) / \sigma_\perp(\theta))$ across all 22 strict-OOS controls at every separation $\rho \in [0.25'', 1.40'']$ and PA $\theta$.
   - Validate a strictly non-double-counted conservative combination rule (regime substitution: `irpos211` exclusively inside $\rho < \rho_{\rm split}$ where `wfcam211` has zero conservative power vs `wfcam211` exclusively outside, AND an empirical joint-control-calibrated max-detector / Bonferroni bound verified to preserve false-positive rate across all 22 controls).
