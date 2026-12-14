# Frozen Protocol: Same-Exposure UKIRT/WFCAM Cam 3 PSF Reconstruction & Companion Completeness for EPIC 211904757 / TIC 175264879

**Lock Timestamp (UTC):** 2026-12-14T04:08:00Z  
**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472` ($K_s = 11.249 \pm 0.016$, $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, $d = 79.43\,\mathrm{pc}$)  
**Parent Exposure Verified:** UKIRT WFCAM K-band `w20160122_02084_sf_st.fit[3]` (`OBSNUM=2084`, `GRPNUM=2084`, `TILENUM=2084`, `CAMNUM=3`, `DETECTID='RSC:H2:76'`, `OBJECT='K2C5:0_1:south_1_0'`, `MJD-OBS=57409.453403`, `DATE-OBS='2016-01-22T10:52:54.73'`, `NJITTER=2`, `NUSTEP=4`, `EXP_TIME=5.0 s`).  
**Epistemic Status:** The target cutout `./image211/data/exofop_ukirt/211904757I-kc20160122.fits` was previously inspected by an earlier team (`./image211/`, `./long211/`); accordingly, **no fresh blind discovery claims** are made. This protocol is frozen **prior to** any target-specific same-exposure PSF fitting, target residual inspection, or target injection-recovery with the newly assembled Cam 3 reference pool.

---

## 1. Data Provenance & Permitted Inputs
- **Target image (read-only):** `./image211/data/exofop_ukirt/211904757I-kc20160122.fits` (`SHA-256 = 92b9db7918669c476895f8e8b4df68c0318b137b2e71b6a369baeeba8b46c9ae`).
- **External reference/control images:** Public ExoFOP-TESS (migrated from ExoFOP-K2) UKIRT WFCAM K-band FITS cutouts (`*-kc20160122.fits`) for K2 targets falling inside the exact Cam 3 `[0..4096, 0..4096]` detector footprint, streamed in memory, strictly header-verified on all 14 exposure/detector/pawprint cards, and cropped to compact `121 x 121` float32 stamps (`./wfcam211/data/cam3_stamps_121x121_f32.npz`).
- **Static stellar catalogs only:** NASA Exoplanet Archive `k2targets`, MAST TIC v8.2 (2MASS $JHK_s$), ESA Gaia DR4 `gaiadr4.gaia_source` (static astrometry/photometry only, no epoch data, no RVs), Gaia DR4 `nss_*` and Gaia DR3 `non_single_star`/`duplicated_source` static flags.
- **Strictly excluded:** K2/TESS images or flux time series, Gaia epoch data, RVs, spectra, light curves, non-UKIRT images.

## 2. Exact Same-Exposure Verification & Clean Star Selection Cuts
Of 32 ExoFOP UKIRT K-band cutouts found in the Cam 3 footprint:
- **31 cutouts** pass all 14 exact header checks (`OBSNUM=2084`, `CAMNUM=3`, `MJD-OBS=57409.453403`, `PROV0000='w20160122_02084_sf_st.fit[3]: formed from imdither of:'`, `PROV0001`, `PROV0002`, `DETECTID='RSC:H2:76'`, `OBJECT='K2C5:0_1:south_1_0'`, `CRVAL1/2`). Three overlapping star pairs yield **0.000 ADU** bit-for-bit pixel difference across >14,000 overlapping pixels.
- **1 cutout** (`EPIC 211906187`) fails (`OBSNUM=2174`, `CAMNUM=2`, `MJD=57409.463`) and is excluded.
- Deduplicating by `gaia_dr4_id` (preferring `TARGET > EPIC_PRIMARY > FIELD_IN_CUTOUT`) yields 42 unique stars (1 target + 41 non-target stars).

A non-target star enters the **Clean Single-Star Pool** if and only if ALL catalog and non-target linearity criteria pass:
1. **Linear unsaturated regime:** `peak_raw_adu <= 38,000 ADU` (empirically below the WFCAM Hawaii-2 nonlinearity onset seen at `>= 41,000 ADU` in non-target zero-point and moment-FWHM curves).
2. **Sufficient S/N:** `peak_snr >= 60.0`.
3. **Gaia single-star purity:** finite `ruwe < 1.25`, `ipd_frac_multi_peak == 0`, `blended == 0`, `unreliable_astrometry == 0`, `g3_nss_or_dup == False`, `g4_nss == False`.
4. **Isolation & stamp integrity:** nearest Gaia DR4 neighbor `nn_gaia_sep_as >= 10.0"`, `edge_margin >= 30 pix`, `n_bad_core == 0`.

These pre-registered cuts yield **$N = 22$ clean same-exposure Cam 3 stars** (peak S/N `65–1721`, $K_s = 10.87\text{--}14.45$, $G_{\rm BP}-G_{\rm RP} = 0.84\text{--}3.55$, including 7 red M dwarfs with $G_{\rm BP}-G_{\rm RP} \ge 2.1$).

Three known Gaia-resolved binaries on the same exposure (`EPIC_211901735` at $0.28''$, `EPIC_211892816` at $0.81''$, `EPIC_211900225` at $1.93''$) are **strictly excluded** from training and clean null calibration, and reserved solely as independent out-of-sample positive-control sanity checks.

## 3. Frozen Stratified Train ($N=14$) / Held-Out Audit ($N=8$) Split
Assigned strictly from catalog properties (no image-residual inspection) across three disjoint strata:
- **Stratum 1 (High S/N, `peak_snr >= 350`, $N=7$, sorted by `peak_snr` descending):** indices `[2, 5]` -> **Audit (2)** (`FIELD_659494156742749056`, `EPIC_211896811`); remaining 5 -> **Train (5)** (`EPIC_211904395`, `EPIC_211905604`, `EPIC_211897691`, `EPIC_211901676`, `EPIC_211900459`).
- **Stratum 2 (Red M-dwarfs, `bp_rp >= 2.1`, $N=7$, sorted by `x_full_cam3` ascending):** indices `[0, 3, 5]` -> **Audit (3)** (`EPIC_211904735` at $85.8''$ from target, `FIELD_659489891838919552`, `EPIC_211893704`); remaining 4 -> **Train (4)** (`FIELD_659494564763459968`, `EPIC_211901458`, `EPIC_211894521`, `EPIC_211891961`).
- **Stratum 3 (Moderate-S/N blue/solar, `60 <= peak_snr < 350` & `bp_rp < 2.1`, $N=8$, sorted by `x_full_cam3` ascending):** indices `[1, 4, 7]` -> **Audit (3)** (`EPIC_211902786`, `FIELD_659494191102486656`, `FIELD_659477354830726272`); remaining 5 -> **Train (5)** (`FIELD_660996708101538560`, `EPIC_211902425`, `FIELD_659494947016731264`, `FIELD_659490995646856960`, `EPIC_211895812`).

**Audit Isolation Rule:** The 8 Held-Out Audit stars are **never** used to fit PSF templates, spatial polynomials, or model hyperparameters. All model-family selection uses strict Leave-One-Out (LOO) cross-validation on the 14 Train stars only.

## 4. Coordinate Geometry, ZPN Distortion & PSF Reconstruction
- **Local Astrometric Jacobian:** Derived analytically from the verified full-frame ZPN WCS (`PV2_3 = -60`) at each star's true detector coordinates `(x_full, y_full)` and cross-checked directly against Gaia DR4 2016.0574 positions across all Cam 3 stars. All separations (`arcsec`) and position angles (`PA`, degrees East of North) are transformed via the exact local Jacobian at EPIC 211904757 `(397.51, 1691.36)`.
- **Stamp Normalization & Centering:** `41 x 41` analysis stamp (`half = 20 pix = 4.03"`), sky subtracted using median in annulus $r \in [16, 26]\,\mathrm{pix}$, normalized by flux inside $r \le 10\,\mathrm{pix}$. Subpixel alignment via iterative empirical-PSF cross-correlation / least-squares shift (`scipy.ndimage.shift`, cubic spline `order=3`).
- **Candidate Same-Exposure PSF Models (selected strictly by Train-LOO residual RMS inside $r \le 10\,\mathrm{pix}$):**
  - `M0_mean`: SNR-capped inverse-variance weighted mean of the 14 Train stars (spatially constant).
  - `M1_linear_xy`: Pixel-wise weighted linear spatial polynomial $P(u,v \mid X,Y) = P_0 + P_x \tilde{X} + P_y \tilde{Y}$ in normalized full-frame Cam 3 coordinates `(X, Y)`.
  - `M2_linear_xy_color`: Adds a linear Gaia color term $+ P_c (\mathrm{BP-RP} - 1.5)$.
  - `M3_local_gauss`: Gaussian spatial-kernel weighted mean centered at `(X, Y)` with bandwidth $\sigma_{\rm sp} \in \{1000, 1500\}\,\mathrm{pix}$ (selected on Train LOO).
  - **Sensitivity Variant (not primary):** `M4_pca2` (mean + 2 spatial-PCA eigen-PSFs fit jointly with the companion) to test whether local PCA helps or suffers over-subtraction at $\rho < 0.6''$.

## 5. Proper Binary PSF Refit & Held-Out Residual Calibration
For any test star stamp $I$ and candidate companion separation $\rho$ and celestial PA $\theta$ (mapped via local Jacobian to exact pixel offset $(\Delta x, \Delta y)$):
1. **Single-Star Null Fit ($M_1$):** Joint weighted least-squares fit of $(x_1, y_1, F_1, b)$ minimizing $\chi^2_1 = \sum_{r \le 14} w_i [I_i - b - F_1 P(u_i - x_1, v_i - y_1)]^2$, using per-pixel variance $\sigma_i^2 = \sigma_{\rm sky}^2 + \max(I_i - b, 0) / g_{\rm eff}$ ($g_{\rm eff} = 4.5\,\mathrm{e^-/ADU}$).
2. **Joint Binary Refit ($M_2(\rho, \theta)$):** Simultaneously refit $(x_1, y_1, F_1, F_2, b)$ (explicitly capturing primary centroid and flux absorption at $\rho < 1\,\mathrm{FWHM}$!) with companion fixed at $(x_1 + \Delta x, y_1 + \Delta y)$ and **unconstrained signed flux** $F_2 \in (-\infty, +\infty)$, yielding signed contrast ratio $\hat{c}(\rho, \theta) = \hat{F}_2 / \hat{F}_1$ and exact formal propagated photon+sky uncertainty $\sigma_{\rm phot}(\rho, \theta)$ from the $5 \times 5$ Fisher/Gauss-Newton inverse Hessian.
3. **Held-Out Control Calibration:** Evaluate $M_2(\rho, \theta)$ across the exact `11 separations x 12 PAs` grid on all **8 Held-Out Audit controls** (and cross-check on Train LOO). Fit the empirical multiplicative PSF-mismatch variance floor $\sigma_{\rm sys}^2(\rho)$ (and PA-dependent $\sigma_{\rm sys}^2(\rho, \theta)$) via:
   $$\sigma_{\rm tot,k}^2(\rho, \theta) = \sigma_{\rm phot,k}^2(\rho, \theta) + \sigma_{\rm sys}^2(\rho, \theta),$$
   calibrated conservatively so that standardized Audit residuals $z_k = \hat{c}_k / \sigma_{\rm tot,k}$ match unit variance / empirical upper-quantile coverage, and explicitly auditing systematic trends against **S/N**, **color (`BP-RP`, `J-K`)**, **local ZPN distortion/radial optical distance $r_{\rm opt}$**, and **detector `(X, Y)` position** (Spearman rank tests + red-vs-blue comparison).
4. **Calibrated Detection Statistic & Conservative Thresholds:**
   - Primary statistic: $T(\rho, \theta) = \hat{c}(\rho, \theta) / \sigma_{\rm tot}(\rho, \theta)$ (with $\Delta\chi^2_{\rm cal}$ cross-check).
   - Two calibrated detection thresholds reported for full transparency:
     - **Conservative Primary Threshold ($\tau_{\rm cons}(\rho)$):** $\max\!\left(5.0,\; \tau_{\rm Student-t}(\mathrm{FPF}=2.87\times 10^{-7}),\; 1.15 \times \max_{k \in \mathrm{Audit},\,\theta} |T_k(\rho, \theta)|\right)$ — guaranteed zero false positives across all 8 Audit controls and 12 PAs with margin.
     - **Moderate Threshold ($\tau_{\rm 3\sigma}(\rho)$):** $\max\!\left(3.5,\; \tau_{\rm Student-t}(\mathrm{FPF}=1.35\times 10^{-3}),\; \mathrm{p99.5}_{k \in \mathrm{Audit}}(|T_k(\rho, \theta)|)\right)$ — 3-sigma-equivalent calibrated threshold for comparison with prior Mawet $3\sigma$ UKIRT limits.

## 6. Artificial `+` and `-` Companion Injection-Recovery & Completeness Grid
- **Evaluation Grid:**
  - Separations (11): $\rho \in \{0.25, 0.30, 0.40, 0.50, 0.60, 0.75, 1.00, 1.25, 1.50, 1.75, 2.00\}\,\mathrm{arcsec}$ ($19.9\text{--}158.9\,\mathrm{au}$ at $d = 79.43\,\mathrm{pc}$).
  - Position angles (12): $\mathrm{PA} \in \{0^\circ, 30^\circ, 60^\circ, \dots, 330^\circ\}$ (celestial East of North).
  - Contrasts (8 primary + 4 bracket = 12): $\Delta K \in \{1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0\}\,\mathrm{mag}$.
- **Anti-Inverse-Crime Empirical Injection:** Inject companions using an **independent real same-exposure star PSF** (primary: nearest high-SNR clean neighbor `EPIC_211905604` shifted via cubic spline; sensitivity check: red M-dwarf `EPIC_211904735` and model PSF), scaled to exact flux ratio $c_{\rm inj} = \pm 10^{-0.4 \Delta K}$ (**both `+` and `-` injections**).
- **Full Pipeline Refit on Every Injection:** Re-run the full $M_1$ + $M_2(\rho, \theta)$ joint binary PSF refit on every injected image to capture true centroid/flux absorption, throughput loss, and residual interaction.
- **Conservative PA-Dependent Completeness Definition:**
  - **Target-Direct Recovery:** Binary indicator of whether `+c` injection at $(\rho, \Delta K, \mathrm{PA})$ on EPIC 211904757 exceeds $\tau_{\rm cons}(\rho)$ (and `-c` drops below $-\tau_{\rm cons}(\rho)$), reporting explicit `+` vs `-` asymmetry diagnostic.
  - **Conservative Probabilistic PA-Dependent Completeness $C_{\rm cons}(\rho, \Delta K, \mathrm{PA})$:** Combines the measured throughput $\eta(\rho, \mathrm{PA})$ from full `+`/`-` refits on the target with the **calibrated Audit null distribution** (empirical + conservative $t$-distribution convolution over unknown PSF-mismatch phase at each PA, penalized by any local target residual bias), cross-checked directly against empirical `+`/`-` injection recovery across the 8 Held-Out Audit controls scaled to target S/N.

## 7. Failure & Incremental-Power Benchmark Criteria
- **Incremental Power Benchmark:** Directly compare our new same-exposure PSF-refit completeness against the prior single-cutout azimuthal-median UKIRT K-band analysis (`./image211/scripts/contrast_and_injection_recovery.py`, which had no valid recovery at $\rho < 0.6''$, failed 90% Mawet recovery inside $\sim 1.0''$, and reached only $\Delta K \approx 2.6\text{--}4.4\,\mathrm{mag}$ across $1.0''\text{--}2.0''$).
- **Honest Failure Rule:** If the same-exposure PSF fails to beat azimuthal-median subtraction on Audit controls or cannot achieve calibrated sensitivity in $\rho \in [0.25'', 2.0'']$, $\Delta K \in [1.5, 5.0]$, report the failure transparently without inventing sensitivity.

---

## 8. Protocol Amendment v1.1 (Locked Prior to Any Target PSF Evaluation)

**Justification (Train-Only Instrumental Discovery, Zero Target Peeking):**  
During Step 4 Train-LOO evaluation on the 14 Train stars, naive full-grid cubic-spline shifting (`v1.0`) exhibited `2.51%` round-trip peak error and `2.35%` core residual RMS (`9.1%` max). Diagnostic inspection of the 14 Train stars revealed the physical cause: `w20160122_02084_sf_st.fit[3]` is a `2x2` microstepped (`NUSTEP=4`) interleaved stack of four distinct 5-second exposures with `0.20–0.35 pix` (`40–70 mas`) inter-sublattice microstep jitter and `~5%` inter-sublattice seeing variation, plus optical coma/trefoil (`Z7=-405, Z8=+1450, AAMP=1526, TAMP=548` in header).

**Amended Primary PSF Model (`v1.1`, `M_hybrid_4microstep`):**
1. **Continuous Spatial Elliptical Moffat Core:** Fit `(FWHM, e1, e2, beta)` jointly across the 4 microstep sub-lattices `(x mod 2, y mod 2)` on the 14 Train stars only, and regress linearly on normalized Cam 3 detector coordinates `(X, Y)` using SNR-capped weights `w_i = 1 / (1/SNR_i^2 + 1/500^2)`.
2. **2x-Oversampled Empirical Residual ePSF:** Accumulate the normalized Moffat residuals of the 14 Train stars onto a `0.5 pix` oversampled map `R_emp(du, dv)` (`[-15..15]` pix, Gaussian kernel $\sigma = 0.65\,\mathrm{pix}$, tapered at $r \in [12, 14.5]\,\mathrm{pix}$), capturing common non-elliptical aberrations (coma/trefoil/wings) without spline peak-smearing.
3. **Joint 4-Sublattice Binary Refit ($M_2(\rho, \theta)$):** Simultaneously fit primary sub-lattice positions and amplitudes `(x_{1,k}, y_{1,k}, A_{1,k})` ($k=0..3$), shared sky pedestal $b$, and a **single shared signed companion contrast** $c = F_2 / F_1$ at fixed sky offset $(\Delta x, \Delta y)$ across all four sub-exposures via exact 14-parameter damped Gauss-Newton with full Fisher covariance propagation.
4. **Comparison Preserved:** On strict Train-LOO (`SNR >= 200`), `v1.1` reduces median `r <= 2"` RMS from `1.430%` (`v1.0`) to `0.896%` (`core`: `2.348% -> 1.458%`, `max`: `9.07% -> 5.44%`). Both `v1.1` (primary) and `v1.0` (baseline comparison) are evaluated out-of-sample on the 8 Held-Out Audit controls prior to any target measurement.

