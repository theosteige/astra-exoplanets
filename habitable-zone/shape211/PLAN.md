# Pre-Registered Analysis Plan: Independent Physically Calibrated K2 Pixel Photometry and Transit Shape Characterization for EPIC 211904757

- **Target:** EPIC 211904757 (TIC 175264879, Gaia DR4 660995883467817472; $K_p = 14.058$, $G = 14.660$, $T_{\mathrm{eff}} \approx 3522\text{ K}$, $\varpi = 12.590\text{ mas}$, $d \approx 79.1\text{ pc}$)
- **Signal under characterization:** $T_0 = 2308.504583\text{ BKJD}$ ($\text{BJD}_{\mathrm{TDB}} - 2454833$), $P = 26.67152436\text{ d}$ across K2 Campaigns 5, 16, and 18 (8 cycles: $j \in \{0, 1, 2, 36, 37, 38, 42, 43\}$).
- **Separate contaminating signal to mask:** Previously reported single/3-event dip at BKJD $2318.311$, $3301.962$, and $3453.293$ (hereafter `FORMER`).
- **Scope:** Strictly retrospective characterization on already-acquired K2 long-cadence target pixel files (`C5`, `C16`, `C18`). No independent re-detection claim, no validation claim, no new observations, no FPP rerun, and no tuning of pipeline choices on target event depth, SNR, shape, or FPP.

---

## 1. Blinding, Guarded Exclusion, and Disjoint Split Protocol

1. **Pre-unblinding SHA-256 lock:** This document (`PLAN.md`) is hashed (`PLAN.sha256`) before reading or inspecting any pixel flux values inside the target event windows.
2. **Guarded exclusion windows:**
   - **Target signal (8 events):** $t_j = 2308.504583 + 26.67152436\,j$ for $j \in \{0, 1, 2, 36, 37, 38, 42, 43\}$:
     - C5: $j=0$ ($2308.505$), $j=1$ ($2335.176$), $j=2$ ($2361.848$)
     - C16: $j=36$ ($3268.679$), $j=37$ ($3295.351$), $j=38$ ($3322.022$)
     - C18: $j=42$ ($3428.709$), $j=43$ ($3455.380$)
   - **FORMER signal (3 events):** BKJD $2318.311$ (C5), $3301.962$ (C16), $3453.293$ (C18).
   - **Guard radii:**
     - During *all* blinded development, pixel-flat/pointing training, and control scoring, a hard guard excludes $\pm 0.50\text{ d}$ around all 8 target events and all 3 `FORMER` events from every training set, and requires control window centers to be at least $\pm 0.80\text{ d}$ from every target and `FORMER` center (so a $\pm 0.25\text{ d}$ local analysis window never overlaps a $\pm 0.50\text{ d}$ protected zone).
     - During target extraction (post-lock), pixel-level pointing/flat models are trained **strictly excluding** $\pm 0.40\text{ d}$ around all 8 target events and all 3 `FORMER` events, plus $\pm 0.35\text{ d}$ around any local evaluation window center, guaranteeing zero transit self-fitting.
3. **Disjoint Calibration / Verification Split:**
   - Each campaign timeline is partitioned into contiguous non-overlapping 4.0-day blocks starting from campaign start $t_{\min}$.
   - Even blocks (`block_id % 2 == 0`) form the **Calibration (Cal)** split; odd blocks (`block_id % 2 == 1`) form the **Verification (Ver)** split.
   - To eliminate cross-block leakage at boundaries, control window centers must lie at least $0.30\text{ d}$ inside their assigned block (or a $\pm 0.35\text{ d}$ exclusion buffer around each evaluation window is strictly withheld from model training, and hyperparameter selection + error-scale derivation are performed on `Cal` ONLY, then evaluated frozen on `Ver` ONLY).
   - Additionally, to guarantee strict out-of-sample evaluation for global pointing/flat models, each candidate model is evaluated in **leave-block-out** mode (trained on all guarded non-event cadences outside the evaluated block's $\pm 0.35\text{ d}$ buffer, with hyperparameters tuned strictly on `Cal` blocks and frozen before scoring `Ver` blocks).

---

## 2. Inputs, Cadence Quality, and Physical Calibration

1. **Read-only archive inputs (EPIC 211904757 only):**
   - `k2/archive/combined/211904757/tpf_{5,16,18}.fits.gz`
   - `k2/archive/instrument/kplr14.2_2011265_prf.fits` (C5/C18, channel 46, mod 14 out 2) and `k2/archive/instrument/kplr08.4_2011265_prf.fits` (C16, channel 24, mod 8 out 4)
   - `k2/findings/secondary/211904757/camera/{gaia.csv,pixel_sources.csv,prf_sources.csv}` and `joint/summary.csv` (ephemeris and benchmark reference only; never used to tune extraction).
   - Published `k2/archive/everest_light/211904757_{5,18}.npz` and `k2/archive/test/211904757_ever16.fits.gz` used ONLY as an external precision reference benchmark (never mixed into our independent raw pixel extraction).
2. **Cadence quality and adverse-event preservation:**
   - Standard mission fatal bitmask `Q_MASK = 1130799` (preserving all viable cadences; bit `2048` impulsive outlier tracked as an explicit diagnostic flag, and thruster-fire bits `1048576` / `32` / `64` / `1081376` logged per cadence).
   - Valid finite `TIME`, finite pixel values in active stamp, and finite `POS_CORR1`, `POS_CORR2` with $|\mathrm{POS\_CORR}| < 3.0\text{ pix}$ (if `POS_CORR` is missing/extreme on an otherwise viable cadence, test self-centroid fallback as a sensitivity check while keeping standard quality flags explicit).
   - **No cherry picking:** All viable cadences in all 8 event windows are preserved in the exported time series, with explicit boolean flags for `near_reset` (cycle 0), `near_impulse` (cycle 1), `quality_bit2048`, and `wing_clip`. All downstream summaries report: (i) **All 8 events**, (ii) **Drop cycle 0 (reset-compromised)**, and (iii) **Drop cycles 0 & 1 (reset + flare/impulse)**.
3. **Physical photon-count, read-noise, background, and integration-smear budget:**
   - From TPF headers: `NUM_FRM = 270`, `INT_TIME = 6.019802903 s`, `READTIME = 0.518948526 s`, `FRAMETIM = 6.538751429 s`, `TIMEDEL = 0.0204335982 d` ($1765.463\text{ s}$), active integration $t_{\mathrm{int}} = N_{\mathrm{frm}} \times t_{\mathrm{frame}} = 1625.347\text{ s}$, `GAIN` ($113.99 / 112.82 / 113.99\text{ e}^-/\text{ADU}$), `READNOIS` ($85.47 / 86.70 / 85.47\text{ e}^-/\text{frame}$).
   - Independent local sky background $B_i$ per cadence estimated robustly from low-PRF outer stamp pixels (PRF weight $< 10^{-3}$), cross-checked against mission `FLUX_BKG` (and `FLUX + FLUX_BKG` verified against `RAW_CNTS` scaling).
   - Per-pixel physical variance in $(\text{e}^-/\text{s})^2$:
     $$\sigma_{i,p,\mathrm{phys}}^2 = \frac{\max(Y_{i,p} + B_{i,p}, 0)}{t_{\mathrm{int}}} + \frac{N_{\mathrm{frm}}\,\sigma_{\mathrm{read}}^2}{t_{\mathrm{int}}^2} + \frac{N_{\mathrm{frm}}\,\mathrm{GAIN}^2}{12\,t_{\mathrm{int}}^2} + \sigma_{B,i}^2$$
     explicitly compared against MAST `FLUX_ERR^2` and propagated analytically into every per-exposure flux uncertainty $\sigma_{\mathrm{phot},i}$.
   - **Integration smear:** All forward transit models integrate across the exact K2 cadence exposure: compare exact 270-frame comb integration ($270$ active windows of `INT_TIME` spaced by `FRAMETIM`, span $0.0204276\text{ d}$) against uniform boxcar over `TIMEDEL` ($0.0204336\text{ d}$) and quantify any sub-ppm difference; use 15-point Gauss-Legendre / supersampled integration matching TRICERATOPS (`exptime = 0.0204335982 d`, `nsamples >= 20`).

---

## 3. Candidate Raw-Pixel Photometry Families to Benchmark Blindly

All families operate strictly on the calibrated stamp pixels $Y_{i,p}$ (in $\text{e}^-/\text{s}$, from `FLUX` or `FLUX + FLUX_BKG - B_local`) with out-of-window training only:

1. **`SAP-CAL` (Physically Calibrated Aperture + Pointing/Time Flat):**
   - Mission aperture (`ap & 2`) and optimal SNR-selected circular/threshold apertures (radii $1.7, 2.2, 2.7\text{ pix}$), with independent local sky subtraction and ridge-regularized pointing+slow-time flat-field detrending (2D polynomial/B-spline in `(POS_CORR1, POS_CORR2)` + slow time cross-terms, trained strictly out-of-window with Huber IRLS).
2. **`PRF-PHYS` (Kepler Archived PRF Profile Likelihood + Flat Throughput Calibration):**
   - Evaluates the archived Kepler `2011265` channel PRF interpolated at the target detector position `(detx, dety)` and shifted by pointing $(\Delta x_i, \Delta y_i)$ (testing both `POS_CORR` and self-fitted 2D PRF centroids).
   - Solves exact $2\times 2$ weighted profile likelihood for $(a_i, b_i)$ per cadence using $\sigma_{i,p,\mathrm{phys}}^2$, then applies an out-of-window pointing+time throughput calibration $g(\mathbf{r}_i, t_i)$.
3. **`PIX-PL` (Empirical Pixel-Level Profile Likelihood with Low-Rank Pointing + Time Flat Calibration):**
   - Generative model: $Y_{i,p} = a_i M_p(\mathbf{r}_i, t_i) + b_i + \epsilon_{i,p}$.
   - On training cadences (strictly excluding guarded event/window zones), decomposes the pixel cube via alternating robust weighted least squares: a smooth stellar variability curve $S(t_i)$ (spline/Savitzky-like basis with knot spacing $\ge 1.5\text{ d}$, unable to fit $1.5\text{ h}$ events) times a low-rank pointing+time pixel flat model $M_p(\mathbf{r}_i, t_i) = \bar{M}_p(\mathbf{r}_i) + \sum_{k=1}^{K} U_{p,k} \phi_k(\mathbf{r}_i, t_i)$ (regularized ridge over 2D pointing polynomials/splines and slow-time interactions, with rank $K$ and ridge $\lambda$ tuned strictly on `Cal`).
   - At evaluation cadences, holds $\hat{M}_{i,p}$ fixed and extracts $(\hat{a}_i, \hat{b}_i)$ via exact $2\times 2$ inverse-variance profile likelihood, propagating exact photon+read+background variance AND calibration-parameter covariance.
4. **`PIX-PLD-PL` (Pixel Profile-Likelihood + Regularized Flux-Invariant Pixel-Ratio Roll Refinement):**
   - Starts from `PIX-PL` optimal flux $\hat{a}_i$ and applies a strongly regularized, out-of-window-trained linear/low-rank correction in the **flux-invariant normalized pixel fractions** $f_{i,p} = (Y_{i,p} - \hat{b}_i)/\sum_q (Y_{i,q} - \hat{b}_i)$ (top $K_{\mathrm{pld}}$ principal components of $f_{i,p}$ plus linear terms, with ridge penalty $\lambda_{\mathrm{pld}}$ tuned strictly on `Cal` and audited for zero transit leakage via pixel-level injections).

---

## 4. Blinded Evaluation Protocol, Synthetic Injections, and Selection Rule

1. **Phase-shifted null controls:**
   - Construct non-overlapping (or spaced by $0.60\text{ d}$) control window centers across C5, C16, and C18 strictly outside $\pm 0.80\text{ d}$ of all 8 target events and 3 `FORMER` events, split cleanly into `Cal` (even 4-day blocks) and `Ver` (odd 4-day blocks).
   - On each control window ($\pm 0.25\text{ d}$ wings with $\pm 0.065\text{ d}$ protected core; local linear baseline anchored in wings with symmetric $5\sigma$ MAD wing clipping), measure:
     - Single-cadence empirical residual scatter $\sigma_{\mathrm{cad}}$ (MAD-based and RMS), and ratio to physical photon+read floor $\sigma_{\mathrm{cad}} / \sigma_{\mathrm{phot}}$.
     - Fixed-template depth scatter $\sigma_{\delta}$ (MAD and Q68), 95th percentile $|\hat{\delta}|$ (`Q95`), mean bias $\bar{\delta}$, and sign symmetry ($+$ vs $-$ tail counts beyond $\pm 3\sigma$).
     - Lag-1, lag-2, lag-3 autocorrelation and red-noise inflation factor $\beta = \sigma_{\mathrm{binned}}(T_{14}) / (\sigma_{\mathrm{cad}}/\sqrt{N_{\mathrm{in}}})$.
2. **End-to-end pixel-level synthetic injections (matched stellar variability & $\pm$dimming):**
   - Directly inject synthetic transits **into the raw calibrated pixel cube** $Y_{i,p}^{\mathrm{inj}} = Y_{i,p} - \Delta(t_i)\,S_{\mathrm{pix},i,p}$ (scaling the true local stellar pixel profile $Y_{i,p} - \hat{b}_i$ at the real spacecraft pointing and real underlying stellar variability — preserving exact real stellar rotation, granulation, flares, and roll noise!).
   - Test **four** injection regimes on both `Cal` and `Ver` controls:
     1. **Positive dimming (`-1000 ppm`)** nominal trapezoid ($T_{14}=0.0624\text{ d}, \tau=0.20$) — measures transfer/attenuation factor $\eta_- = \mathrm{median}(\hat{\delta}_{\mathrm{inj}} - \hat{\delta}_0)/1000$, depth scatter, and transit leakage $1 - \eta_-$.
     2. **Negative brightening (`+1000 ppm`)** identical shape with reversed sign — verifies sign symmetry $|\eta_- - \eta_+| < 0.03$ and unbiased recovery.
     3. **Shape-fidelity injections** at 8-event stacks (realistic 8-event cohorts drawn from `Ver` blocks matching the exact C5/C16/C18 campaign counts `3+3+2` and cadence sampling): inject (a) box/U-shaped central planet ($\tau \approx 0.08$), (b) intermediate planet ($\tau \approx 0.20$), and (c) V-shaped grazing twin ($\tau \approx 0.48$) at `1000 ppm` apparent depth to verify unbiased recovery of ingress/egress shape without pipeline rounding or distortion.
     4. **Blank (`0 ppm`)** null 8-event stacks to verify false-shape and empirical error calibration.
3. **Hard Selection & Lock Criteria (evaluated on `Ver` after tuning hyperparameters on `Cal` ONLY):**
   - **Disqualification gates (transit leakage & symmetry):** Any candidate with $|\eta_- - 1| > 0.05$, $|\eta_+ - 1| > 0.05$, or $|\eta_- - \eta_+| > 0.03$ on `Ver` is disqualified (or penalized for attenuation).
   - **Primary selection metric on `Ver`:** Lowest empirical inverse-variance-weighted 8-event depth uncertainty (combining `Ver` control depth scale $\sigma_\delta / \eta$, tail robustness `Q95 / \eta`, and single-cadence residual precision $\sigma_{\mathrm{cad}} / \eta$, evaluated with equal-campaign weighting).
   - **Backup/companion deliverable:** Regardless of which pixel-level method wins (`PIX-PL`, `PIX-PLD-PL`, or `PRF-PHYS`), we ALSO export a clean, physically calibrated `SAP-CAL` series so downstream users have both the optimal PRF/pixel-likelihood series AND a transparent SAP-like series.
   - **Pipeline Lock:** Selected pipeline, hyperparameters, and empirically calibrated noise/covariance parameters (derived strictly from `Cal` and verified on `Ver`) are written to `./shape211/PIPELINE_LOCK.json` and SHA-256 hashed BEFORE unblinding any of the 8 target event windows.

---

## 5. Per-Exposure Error, Covariance, and Native TRICERATOPS Compatibility

1. **Complete per-exposure error decomposition** (for every cadence $i$):
   - $\sigma_{\mathrm{phot},i}$: physical photon + sky + read + quantization error propagated through the extraction weights.
   - $\sigma_{\mathrm{cal},i}$: pointing/flat calibration variance from parameter uncertainty of $M_p(\mathbf{r}_i, t_i)$ (and pointing jitter).
   - $\sigma_{\mathrm{excess},c}$: per-campaign empirical excess white scatter derived on `Cal` (verified on `Ver`) so $\sigma_{\mathrm{tot},i}^2 = \sigma_{\mathrm{phot},i}^2 + \sigma_{\mathrm{cal},i}^2 + \sigma_{\mathrm{excess},c}^2$.
   - **Correlated / red noise + local normalization covariance:**
     - Fit a stationary exponential (Matérn-1/2 / OU) red-noise kernel $K_{\mathrm{red}}(\Delta t) = \sigma_{\mathrm{red},c}^2 \exp(-|\Delta t| / \ell_c)$ on out-of-event `Cal` residuals (verified on `Ver` via multi-cadence binning and empirical 8-event depth dispersion).
     - Propagate local baseline normalization uncertainty explicitly: when delivering wing-anchored normalized flux $y_i = 1 + r_i$, the block covariance for event $e$ is
       $$\mathbf{\Sigma}_e = \mathrm{diag}(\sigma_{\mathrm{tot},i}^2) + \mathbf{K}_{\mathrm{red},e} + \mathbf{X}_e \mathbf{C}_{\mathrm{base},e} \mathbf{X}_e^\top$$
       plus exact analytic verification that fitting the raw local window with free baseline $(\alpha_e, \beta_e)$ matches the marginalized protected-core covariance likelihood to $< 10^{-4}\text{ ppm}$.
2. **Native TRICERATOPS export format:**
   - Phase-folded normalized time series (`time_d` relative to mid-transit, `flux` centered on `1.0`, `flux_err` per cadence, plus exact header/JSON scalar `flux_err_0_common` = empirically conservative scalar uncertainty inflated by red-noise + baseline factor $\beta_{\mathrm{eff}}$ so native TRICERATOPS `calc_probs(time, flux_0, flux_err_0, P_orb, exptime=0.0204335982, nsamples=20, dilution_corrected=...)` is never overconfident!).
   - Explicit aperture/PRF contamination accounting for Gaia DR4 neighbor `660995879171405952` ($16.1''$ SE, $\Delta G = 3.16\text{ mag}$, throughput $< 0.01$ in pipeline aperture and $< 10^{-3}$ in PRF weights).

---

## 6. Explicit Ingress/Egress Shape Measurement and Physical Distinguishability Evaluation

After unblinding with the locked pipeline:
1. **Model-independent trapezoid shape inference** (full covariance likelihood, exact K2 long-cadence integration smear, sampling $(T_0, P, T_{14}, \tau = T_{12}/T_{14}, \delta)$ with nested/MCMC + profile-likelihood scans over $\tau \in [0.02, 0.50]$):
   - Report posterior medians, 68%/95% credible intervals, and exact $\Delta \ln \mathcal{L}$ / $\Delta \chi^2$ profile across $\tau$ (flat-bottom U-shape $\tau \le 0.15$ vs intermediate vs V-shape $\tau \ge 0.45$), for All 8, Drop C5-0, and Drop C5-0&1.
2. **Physical limb-darkened transit modeling** (Mandel-Agol quadratic limb darkening for M2.5V host $T_{\mathrm{eff}} \approx 3520\text{ K}$, $u_1 \approx 0.43, u_2 \approx 0.30$ in Kepler bandpass, with sensitivity over realistic M-dwarf LD range; $R_\star \in [0.34, 0.44]\,R_\odot$, $M_\star \in [0.34, 0.44]\,M_\odot$, $\rho_\star \approx 5\text{--}10\text{ g cm}^{-3}$):
   - Directly fit three physical astrophysical hypotheses to the observed time-integrated light curve (using exact block covariance $\mathbf{\Sigma}$):
     - **H1 (Target-star non-grazing planet, TP):** $R_p/R_\star \sim 0.032$, $b < 0.85$ (note circular $T_{14} \approx 1.50\text{ h}$ vs $T_{\mathrm{circ}} \approx 2.8\text{--}3.2\text{ h}$ requires either $b \approx 0.82\text{--}0.88$ or eccentricity $e \gtrsim 0.4$).
     - **H2 (Unresolved high-impact grazing twin / EB, at $2P$ or $P$, diluted or undiluted):** Equal-luminosity or near-equal twin binary ($q \in [0.7, 1.0]$, $R_2/R_1 \in [0.7, 1.0]$, $F_2/F_1 \in [0.3, 1.0]$) grazing at high impact parameter $b \in [1.0, 1.0 + R_2/R_1)$ (and bound hierarchical grazing triple with dilution $D$) producing an apparent $\sim 1000\text{ ppm}$ dip and $T_{14} \approx 1.50\text{ h}$.
     - **H3 (Deep diluted ultracool-host transit/eclipse, UCD-D):** Unresolved late-M / L-dwarf ultracool companion ($M_{\mathrm{UCD}} \in [0.08, 0.15]\,M_\odot$, $R_{\mathrm{UCD}} \in [0.09, 0.16]\,R_\odot$, $\rho_{\mathrm{UCD}} \in [35, 110]\text{ g cm}^{-3}$, flux contribution $f_{\mathrm{UCD}} \in [0.002, 0.03]$ in Kepler bandpass) hosting a deep ($3\%\text{--}50\%$) planetary or brown-dwarf transit diluted to $\sim 1000\text{ ppm}$ by the brighter M2.5V primary.
3. **Distinguishability power & honesty test:**
   - Compute exact $\Delta \chi^2$ and Bayesian evidence ratio $\Delta \ln Z$ between H1, H2, and H3 on the observed data (under full covariance AND under common-error TRICERATOPS likelihood).
   - Perform a **synthetic distinguishability power study** (injecting true H1, H2, and H3 physical light curves onto real K2 `Ver` control windows at the exact 8-event cadence pattern and achieved noise level) to establish the *intrinsic statistical identifiability* of H1 vs H2 vs H3 from 29.4-min integrated K2 long-cadence shape alone — explicitly documenting where time-integration smear and photon noise fundamentally limit discrimination, with zero requirement to reject any hypothesis.
