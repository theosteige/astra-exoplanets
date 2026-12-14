# Frozen Astrometric Characterization Protocol: CFHT 2007.86 & UKIRT 2016.06 for EPIC 211904757 / TIC 175264879

**Target:** EPIC 211904757 / TIC 175264879 / Gaia DR4 `660995883467817472`  
**Coordinates (ICRS, J2017.5 TCB):** $\alpha_0 = 130.14671082072243^\circ$, $\delta_0 = +18.796492301973693^\circ$  
**Gaia DR4 6p Solution:** $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$, $\mu_{\alpha^*} = +48.27844 \pm 0.01130\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.23222 \pm 0.00727\,\mathrm{mas\,yr^{-1}}$, $\nu_{\rm eff}^{\rm pseudo} = 1.29321 \pm 0.00452\,\mu\mathrm{m}^{-1}$, `ruwe = 0.9810`, $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.4038$, $v_r^{\rm astro} = -63.181\,\mathrm{km\,s^{-1}}$  

---

## 1. Epistemic Status & Pre-Measurement Freeze

Both the CFHT MegaPrime 2007.86 CCD03 frames (`955441`, `955442`) and the ExoFOP UKIRT WFCAM 2016.06 cutout (`211904757I-kc20160122.fits`) have previously been inspected in separate static direct-imaging/PSF-subtraction analyses (`./image211/`, `./src/epic211_cfht.py`). Accordingly, this work is an **independent astrometric characterization of previously seen archival images**, not a prospectively blinded discovery test.

To prevent post-hoc tuning of astrometric choices on EPIC 211904757's offset relative to Gaia DR4, all method choices, sample cuts, timing/parallax conventions, distortion/color models, empirical floor calibrations, and covariance propagation formulas below are frozen and SHA-256 locked in `./long211/protocol.lock.json` **prior to measuring EPIC 211904757's astrometric position or computing its Gaia DR4 residual**. All method development and diagnostics prior to this lock excluded `source_id = 660995883467817472`.

No standalone planet validation or discovery claim is made here.

---

## 2. Inputs, Scope & Resource Governance

- **Permitted Read-Only Inputs:**
  - `./external_pixels/211904757/cfht/955441_0.083333.fits` (+ `.json`) and `955442_0.083333.fits` (+ `.json`) — CFHT MegaPrime `i.MP9702` 5.1 s CCD03 parent cutouts (2007-11-10).
  - `./image211/data/exofop_ukirt/211904757I-kc20160122.fits` (+ `download_meta.json`) — ExoFOP UKIRT WFCAM $K$-band cutout (2016-01-22).
  - `./astrom211/data/target_gaia_source.json`, `./astrom211/results/target_transits.csv`, `./astrom211/results/diagnostics_summary.json` — Gaia DR4 static 6p astrometry and epoch-astrometry design matrix diagnostics for covariance propagation.
  - `./long211/data/gaia_dr4_field_30arcmin.parquet` and `./long211/data/field_nss_flags.json` — Public static Gaia DR4 `GaiaSource` and 9 `Non-single_stars` table flags within $30' \times 30'$ of EPIC 211904757 retrieved from the ESA Gaia DR4 anonymous CDN VOParquet mirror (`region=1021`).
- **Exclusions:** Zero light curves, epoch photometry, RVs, spectra, git operations, subagents, external communications, or writes outside `./long211/`.
- **Runtime Governance:** Single numerical worker (`OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1`, DuckDB `threads=1`), `PYTHONDONTWRITEBYTECODE=1`, caches/tmp strictly under `./long211/`, local footprint $< 120\,\mathrm{MB}$, free disk $> 13\,\mathrm{GiB}$, zero private host paths in all deliverables.

---

## 3. Astrometric Conventions, Timing & Rigorous Propagation

1. **Reference Frame & Tangent Plane:**
   - Gaia DR4 ICRS at reference epoch `J2017.5 TCB` (`JD 2457936.875 TCB`, 1 Julian year = `365.25` days).
   - Gnomonic (TAN) projection centered at EPIC 211904757's J2017.5 ICRS position $(\alpha_0, \delta_0)$:
     $$\xi = \frac{\mathbf{u} \cdot \mathbf{p}_0}{\mathbf{u} \cdot \mathbf{r}_0}, \qquad \eta = \frac{\mathbf{u} \cdot \mathbf{q}_0}{\mathbf{u} \cdot \mathbf{r}_0}$$
     expressed in milliarcseconds (`mas`), with $+\xi =$ East ($\Delta\alpha^* = \Delta\alpha\cos\delta$) and $+\eta =$ North ($\Delta\delta$).
   - **Residual Sign Convention:** $\mathbf{d}_C = (\Delta\alpha^*, \Delta\delta)_{\rm obs - Gaia6p} = (\xi_{\rm obs} - \xi_{\rm Gaia6p},\, \eta_{\rm obs} - \eta_{\rm Gaia6p})$.

2. **Exposure Mid-Epoch & Time Scale:**
   - `MJD_mid_UTC = MJD-OBS + 0.5 * EXPTIME / 86400.0` (verified that CFHT `MJDEND` includes ~47 s readout overhead, whereas `EXPTIME = EXPMEAS = 5.10 s` is the measured shutter duration).
   - Converted rigorously from `UTC` to `TCB` via `astropy.time.Time(..., format='mjd', scale='utc').tcb`:
     - CFHT `955441`: `MJD_mid_UTC = 54414.5503313` $\to$ `t_TCB = 2007.857772` ($\Delta t = -9.642228\,\mathrm{yr}$).
     - CFHT `955442`: `MJD_mid_UTC = 54414.5509516` $\to$ `t_TCB = 2007.857774` ($\Delta t = -9.642226\,\mathrm{yr}$).
     - UKIRT `211904757I-kc20160122`: `MJD_mid_UTC = 57409.453432` (interleaved $2\times4\times5\,\mathrm{s}$ stack) $\to$ `t_TCB = 2016.057370` ($\Delta t = -1.442630\,\mathrm{yr}$).

3. **Rigorous 3D Epoch Propagation & Annual Parallax:**
   - Full spherical proper motion + perspective acceleration (radial proper motion $\mu_r = (v_r / 4.7404704635)\,\varpi$ using `rv_used_in_astrometry` falling back to `radial_velocity` else $0\,\mathrm{km\,s^{-1}}$):
     $$\mathbf{b}(t) = \mathbf{r}_0(1 + \mu_r \Delta t) + (\mu_{\alpha^*}\mathbf{p}_0 + \mu_\delta \mathbf{q}_0)\Delta t, \qquad \mathbf{u}_{\rm bary}(t) = \frac{\mathbf{b}(t)}{\|\mathbf{b}(t)\|}, \qquad \varpi(t) = \frac{\varpi}{\|\mathbf{b}(t)\|}.$$
   - Geocentric/barycentric annual parallax via `astropy.coordinates.get_body_barycentric('earth', t_tcb)` (in AU, ICRS):
     $$\mathbf{u}_{\rm app}(t) = \mathrm{norm}\!\left(\mathbf{u}_{\rm bary}(t) - \varpi(t)\,\mathbf{r}_\oplus(t)\right).$$
   - Sign and magnitude cross-checked directly against Gaia DR4 `EPOCH_ASTROMETRY` (`parallax_factor_al` across 47 transits: $r = 0.999999$, median Gaia-L2/Earth ratio $= 1.0105$). At CFHT 2007.8578, the target parallax factors are $(f_{\alpha^*}, f_\delta) = (+0.94620, -0.24956)$, producing a $+11.913\,\mathrm{mas}$ East and $-3.142\,\mathrm{mas}$ North apparent parallax shift.
   - Differential annual aberration and solar light deflection across the $6.5' \times 8.6'$ CCD03 field are linear to $< 0.001\,\mathrm{mas}$ and absorbed identically by the local polynomial plate transformation (verified quantitatively in code).

---

## 4. CFHT 2007.86 Reference Sample, Blind Controls & Color-Matched Controls

1. **Reference / Clean Control Selection (Identical for all field stars):**
   - Detector interior on CCD03 (`8261-14-4`): `55 <= x <= NAXIS1 - 55`, `30 <= y <= NAXIS2 - 30` (excluding 32-pix overscan strips and edge margins).
   - Gaia DR4 quality cuts:
     - `astrometric_params in {31, 95}` (full 5p/6p solution)
     - Absent from all 9 Gaia DR4 `Non-single_stars` tables
     - `unreliable_astrometry == False`, `blended == 0`, `ruwe < 1.25`, `ipd_frac_multi_peak == 0`, `astrometric_excess_noise < 0.5` mas
     - Propagated 1D Gaia DR4 epoch error at 2007.86 `< 3.0` mas
     - Finite `bp_rp` color
     - Nearest Gaia DR4 catalog neighbor separation `> 4.0"`
   - Image quality cuts (applied identically to reference stars and target):
     - Peak ADU `< 55,000` (strictly below `SATURATE = 66,467` ADU)
     - Peak sky-subtracted `SNR >= 40` (with `SNR >= 25` tested as a pre-registered sensitivity variant)
     - Moffat FWHM in `[1.8, 4.5]` pixels (`0.34"`–`0.84"`)
     - All pixels finite inside $25 \times 25$ (`half = 12`) stamp.
2. **Leave-One-Out (LOO) Blind Field Controls & Color-Matched Controls:**
   - Every clean reference star present in both `955441` and `955442` is evaluated via **strict leave-one-out**: excluded from both the empirical PSF template and the plate+color transformation of both frames.
   - **Color-Matched Control Subset:** Clean common field stars with $G_{\rm BP}-G_{\rm RP} \ge 1.9$ (spanning $\sim 1.9$–$2.9$, bracketing EPIC 211904757's $2.404$). Used to test for residual 2D color bias and excess red-star variance.

---

## 5. Frozen Centroiding, Plate/DCR Model & Pre-Registered Sensitivity Variants

1. **Primary Centroiding (`EmpPSF`):**
   - Initial center and flux via weighted 2D elliptical Moffat fit on $r \le 8.5\,\mathrm{pix}$ (pixel weights from local sky RMS in $r \ge 9\,\mathrm{pix}$ plus photon shot noise with `GAIN = 1.6047 e-/ADU`).
   - For each star $i$, build an out-of-sample spatially weighted empirical PSF template from all *other* bright clean field stars (`SNR >= 100`, strictly excluding star $i$ and EPIC 211904757): median-anchored $2.8\sigma$-clipped weighted average of flux-normalized, sub-pixel-centered stamps with weight $w_j = \sqrt{F_j} / (1 + (d_{ij}/1000\,\mathrm{pix})^2)$, truncated at $r \le 10.5\,\mathrm{pix}$ and normalized within $r \le 6\,\mathrm{pix}$.
   - Fit `(amp, dx, dy, bg)` by weighted nonlinear least squares over $r \le 7.5\,\mathrm{pix}$ using cubic-spline shifted template (`scipy.ndimage.shift`, order 3); extract formal centroid covariance from the Gauss-Newton Jacobian `(J^T J)^{-1}`.
2. **Primary Plate + 2D Chromatic Transformation (`deg3_col_huber`):**
   - Independently on `955441` and `955442`, map normalized detector coordinates $x_n = (x - 1055)/1000$, $y_n = (y - 1350)/1000$ and color $c = (G_{\rm BP}-G_{\rm RP}) - 1.5$ to tangent-plane $(\xi, \eta)$ via a full 3rd-order 2D spatial polynomial (10 terms) plus a free 2D linear color term (11 parameters per axis), simultaneously modeling MegaPrime off-axis optical distortion, atmospheric DCR (zenith PA $278.1^\circ$, $\sec z \approx 1.235$), and MegaPrime lateral chromatic aberration.
   - Fit by iteratively reweighted Huber-WLS ($k = 2.5$, 10 iterations) with base inverse-variance weights $w_i = 1 / (\sigma_{{\rm cent},i}^2 + \sigma_{{\rm Gaia},i}^2 + \sigma_0^2)$, $\sigma_0 = 6.0\,\mathrm{mas}$ (matching the empirical per-frame atmospheric image-motion floor).
3. **2-Frame Combination:**
   - Inverse-variance weighted mean of the two independent frame predictions $\hat{\mathbf{y}}_{955441}$ and $\hat{\mathbf{y}}_{955442}$ using each frame's formal + single-frame empirical floor covariance.
4. **Pre-Registered Sensitivity Variants (Diagnostic Robustness Checks Only):**
   - Centroiding: `Moffat2D`, `EllGauss2D`, `WinGauss` ($\sigma = 1.5\,\mathrm{pix}$).
   - Plate/distortion/chromatic: `deg2_col_huber`, `deg4_col_huber`, `deg3_col_amp_huber` (adding an Amp A/B step at `x = 1056`), `deg3_nocol_huber` (no color term, isolating DCR bias), `deg3_col_wls` (unclipped WLS), `deg3_col_snr25` (expanded `SNR >= 25` reference sample), `deg2_col_ampB_only` (single-amplifier `x > 1056` stars only).

---

## 6. Empirical Floor & Full Covariance Calibration

1. **Formal 2-Frame Covariance ($\mathbf{\Sigma}_{{\rm form},i}$):**
   - Sum of (a) centroid measurement covariance propagated through the local plate Jacobian, (b) plate+color model parameter covariance $\mathbf{X}_{k,i} \mathbf{\Sigma}_{\beta,k} \mathbf{X}_{k,i}^T$ (evaluated using Huber-WLS sandwich covariance), and (c) Gaia DR4 propagated 5p/6p epoch covariance $\mathbf{\Sigma}_{{\rm Gaia},i}(t_C)$ (including all off-diagonal `ra/dec/parallax/pmra/pmdec` correlations).
2. **2-Frame Empirical Floor ($\mathbf{\Sigma}_{\rm floor}$):**
   - Calibrated strictly on the non-target clean common field stars' strict-LOO 2-frame residuals $\mathbf{r}_{{\rm LOO},i}$ (which naturally capture both uncorrelated short-exposure atmospheric differential image motion and any frame-to-frame correlated distortion/chromatic systematics).
   - Compute the robust Huber-weighted sample covariance $\mathbf{S}_{\rm LOO}$ of $\mathbf{r}_{{\rm LOO},i}$, subtract the mean formal covariance $\bar{\mathbf{\Sigma}}_{\rm form}$ (projecting to positive semi-definite if needed), and solve for the scalar $\alpha > 0$ such that the empirical median of $d_i^2 = \mathbf{r}_{{\rm LOO},i}^T (\mathbf{\Sigma}_{{\rm form},i} + \alpha \mathbf{S}_0)^{-1} \mathbf{r}_{{\rm LOO},i}$ matches the exact 2D Gaussian median $2\ln 2 = 1.386294$ (verifying mean $d_i^2 \approx 2.0$ and empirical tail rate).
   - Also compute a **conservative bootstrap upper floor** (84th-percentile inflation across 2,000 resamples of the LOO controls) and cross-check directly on the color-matched red controls ($G_{\rm BP}-G_{\rm RP} \ge 1.9$) and on the explicit per-frame decomposition $(\mathbf{\Sigma}_1, \mathbf{\Sigma}_2, \mathbf{\Sigma}_{12})$.
3. **Joint Gaia DR4 + CFHT Covariance for Orbit Propagation & Likelihood Ratios:**
   - Because CFHT measurement errors are independent of Gaia DR4 epoch astrometry, the residual $\mathbf{d}_C = \mathbf{y}_C - \mathbf{X}_C \hat{\boldsymbol{\beta}}_G$ is orthogonal to the Gaia 6p residuals $\mathbf{r}_G$, with exact $2 \times 2$ covariance:
     $$\mathbf{\Sigma}_d = \mathbf{\Sigma}_C + \mathbf{X}_C \mathbf{\Sigma}_{\beta,G} \mathbf{X}_C^T,$$
     where $\mathbf{\Sigma}_C$ is the target's CFHT-only covariance (centroid + plate/color model + empirical floor) and $\mathbf{\Sigma}_{\beta,G}$ is Gaia DR4's 6p parameter covariance (cross-checked between static `GaiaSource` and `astrom211`'s calibrated 47-transit design matrix).
   - For any simulated companion orbit $\theta$ producing along-scan Gaia displacements $\mathbf{m}_G(\theta)$ (bandpass $G$) and 2D CFHT displacement $\mathbf{m}_C(\theta)$ (bandpass $i$, accounting for $f_{{\rm phot},i} \neq f_{{\rm phot},G}$), the exact joint profiled likelihood ratio factorizes via the block-Schur identity:
     $$\Delta\chi^2_{\rm joint}(\theta) = \Delta\chi^2_{\rm Gaia}(\theta) + \left(\mathbf{d}_C - \mathbf{m}_{C|G}(\theta)\right)^T \mathbf{\Sigma}_d^{-1} \left(\mathbf{d}_C - \mathbf{m}_{C|G}(\theta)\right) - \mathbf{d}_C^T \mathbf{\Sigma}_d^{-1} \mathbf{d}_C,$$
     where $\mathbf{m}_{C|G}(\theta) = \mathbf{m}_C(\theta) - \mathbf{X}_C \hat{\boldsymbol{\beta}}_{{\rm orb},G}(\theta) = \mathbf{m}_C(\theta) - \mathbf{A}_{C|G}\,\mathbf{m}_G(\theta)$. Both $\mathbf{\Sigma}_C$, $\mathbf{\Sigma}_d$, $\mathbf{X}_C$, and the exact $2 \times 47$ projection matrix $\mathbf{A}_{C|G}$ will be exported in machine-readable JSON/NPZ.

---

## 7. UKIRT 2016.06 Feasibility Audit

Prior to target astrometry, non-target reconnaissance established that the public ExoFOP UKIRT WFCAM $K$-band cutout (`211904757I-kc20160122.fits`, $90.8'' \times 90.8''$, epoch `2016.0574`) suffers from: (1) a $296.05''$ `CRPIX` WCS corruption, (2) no public parent tile on WSA (WSA public releases end at UKIDSS DR8, 2010), (3) only 3 non-target Gaia DR4 stars inside the cutout (one clipped 6.8 pix from the frame edge, one $G=17.82$, and one $G=20.90$ at $\mathrm{SNR}=10.6$ without `bp_rp`), leaving zero degrees of freedom for an independent affine/distortion plate calibration or empirical error floor, and (4) an epoch inside Gaia DR4's 2014.9–2019.9 baseline ($\Delta t = -1.44\,\mathrm{yr}$). We will document a quantitative diagnostic audit of the UKIRT cutout (pairwise NE–SE separation vs Gaia DR4 and uncalibrated shift-only transfer sensitivity) without including UKIRT in the calibrated long-baseline epoch test.
