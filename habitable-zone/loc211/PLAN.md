# Pre-Registered Protocol: Independent Calibrated K2 Pixel Localization of the 26.6715-day Signal on EPIC 211904757

- **Target:** EPIC 211904757 (TIC 175264879, Gaia DR4 `660995883467817472`, $K_p = 14.058$, $G = 14.660$, $d = 79.4\text{ pc}$, $\mu_{\alpha*} = +48.278\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.232\,\mathrm{mas\,yr^{-1}}$, $\varpi = 12.590\,\mathrm{mas}$ at `J2017.5`).
- **Signal characterized:** $T_0 = 2308.504583\text{ BKJD}$, $P = 26.67152436\text{ d}$, nominal $T_{14} = 0.06236\text{ d}$ ($1.50\text{ h}$), $\tau = T_{12}/T_{14} = 0.2065$, depth $\sim 1000\text{ ppm}$ across 8 K2 events: C5 ($j \in \{0,1,2\}$), C16 ($j \in \{36,37,38\}$), C18 ($j \in \{42,43\}$).
- **Excluded old-dip hypothesis (`FORMER`):** Hard $\pm 0.50\text{ d}$ mask around BKJD `2318.311` (C5), `3301.962` (C16), and `3453.293` (C18) excluded from all training, covariance estimation, and injection/control windows.
- **Epistemic scope:** Strictly retrospective sky-localization characterization on already spent local raw K2 C5/C16/C18 target pixel files, archived Kepler PRFs, local static metadata, and spent EPIC 211904757 analyses. No independent detection/recovery claim, no planet validation claim, no new observations, no external network, no FPP rerun, and **zero selection or tuning on target-window data**.

---

## 1. Blinding Guard, Inputs, and Disjoint Train / Audit Partition

1. **Pre-unblinding SHA-256 lock:** This document (`PLAN.md`) is hashed (`PLAN.sha256`) and UTC-timestamped (`PLAN.locked_utc`) before any tuning, blind injection benchmark, or unblinding.
2. **Hard programmatic blinding (`k2_data.py`):**
   - All development, covariance estimation, method comparison, hyperparameter tuning, and coverage calibration run under `allow_unblind=False`, which immediately overwrites every pixel `FLUX`, `FLUX_ERR`, and `sigma_phys` within $\pm 0.50\text{ d}$ of all 8 target events with `NaN` in memory.
   - Unblinding (`allow_unblind=True`) is programmatically gated on a frozen, SHA-256-verified `PIPELINE_LOCK.json` + `PIPELINE_LOCK.sha256`.
3. **Read-only local inputs (verified by SHA-256 in `INPUT_SHA256.txt`):**
   - `k2/archive/combined/211904757/tpf_{5,16,18}.fits.gz`
   - `k2/archive/instrument/kplr14.2_2011265_prf.fits` (C5/C18, Ch 46) and `k2/archive/instrument/kplr08.4_2011265_prf.fits` (C16, Ch 24)
   - `k2/findings/secondary/211904757/camera/gaia.csv` and spent reference metadata (`METHODS.md`, `camera/prf_*`, `shape211`, `image211`).
4. **Strictly disjoint `Train` vs `Audit` split:**
   - Each campaign's valid cadence timeline is partitioned into contiguous non-overlapping `4.0 d` blocks from $t_{\min}$.
   - Even blocks (`block_id % 2 == 0`) form **`Train`**; odd blocks (`block_id % 2 == 1`) form **`Audit`**.
   - Every candidate synthetic event center must lie $\ge 0.80\text{ d}$ from all 8 target events and all 3 `FORMER` events, and $\ge 0.25\text{ d}$ inside its assigned block.
   - All local pointing/time detrending models and spatio-temporal noise covariances for an evaluation window at $t_c$ strictly exclude $\pm 0.25\text{ d}$ around $t_c$, $\pm 0.50\text{ d}$ around all 8 target events, and $\pm 0.50\text{ d}$ around all 3 `FORMER` events.
   - Multi-event `8`-event synthetic cohorts (`3 C5 + 3 C16 + 2 C18`) are constructed **strictly inside `Train`** for tuning/calibration and **strictly inside `Audit`** (zero shared windows, zero shared cadences in evaluation windows) for frozen out-of-sample evaluation and coverage calibration audit.

---

## 2. Analytic Lower Bounds and Photon-Reuse Discipline

Before evaluating any estimator, we compute and record exact analytic Cramér-Rao Lower Bounds (CRLB) for the 8-event 1000 ppm signal using only event timestamps, WCS geometry, Kepler PRF, and masked OOT noise (`outputs/blinded_inspection.json`):
- **CRLB-0 (Pure photon + read + sky, known pointing):** $\sigma_E = 0.162''$, $\sigma_N = 0.165''$, $r_{68} = 0.247''$, $r_{95} = 0.400''$ ($\sigma_\delta = 75.2\text{ ppm}$).
- **CRLB-1 (Pure photon + read + sky + free 1D per-cadence roll shift):** $\sigma_E = 0.335''$, $\sigma_N = 0.201''$, $r_{68} = 0.404''$, $r_{95} = 0.701''$ ($\sigma_\delta = 75.5\text{ ppm}$), exploiting the $\sim 75^\circ$ roll-axis rotation between C5/C18 (PA $86\text{--}88^\circ \approx$ East) and C16 (PA $12.6^\circ \approx$ North).
- **CRLB-2 / CRLB-3 (Empirical masked OOT spatial / roll-correlated noise):** $r_{95} \approx 1.19''\text{--}1.39''$, directly explaining the earlier `METHODS.md` empirical $r_{95} \approx 1.31''$.
- **Proper-motion differential CRLB:** Across the 3-year C5$\to$C18 proper-motion drift ($0.313''$ SE), the maximum noiseless pure-photon $E[\Delta\chi^2]$ distinguishing *any* fixed-ICRS background star from *any* comoving source (profiling constant offset) is `0.742` ($0.86\sigma$), whereas a fixed background star at the `2007.86` CFHT target position ($0.79''\text{--}1.08''$ NW during K2) reaches $E[\Delta\chi^2] = 37.34$ ($6.1\sigma$).
- **Photon-reuse rule:** Every K2 pixel estimator operates on the same K2 photons; alternate estimators serve as diagnostics/robustness checks and are **never** multiplied together. Any claimed improvement over `METHODS.md` must come from genuinely lower out-of-sample `Audit` error (closer to CRLB-1/CRLB-0) verified on blind signed injections—not re-weighting or favorable target fit.

---

## 3. Geometry-Only Likelihood Ratio Separated from Transit Depth & Significance

For any sky-origin hypothesis $\theta$ — either:
- **Comoving offset** $\theta = (\Delta E, \Delta N)$ (constant relative to EPIC 211904757 across C5, C16, C18), or
- **Fixed-ICRS background star** $\theta_{\rm bg}(t_{\rm ref}) = (\Delta E_{\rm bg}, \Delta N_{\rm bg})$ at reference epoch $t_{\rm ref} \in \{2017.5\text{ (Gaia DR4)}, 2016.0587\text{ (UKIRT)}, 2007.8576\text{ (CFHT)}\}$, whose relative offset at event epoch $t_e$ is $\theta_e = \theta_{\rm bg}(t_{\rm ref}) - \vec{\mu}(t_e - t_{\rm ref})$ (plus explicit annual parallax $\pm 0.0126''$ sensitivity bound),

each event $e$ yields a stacked spatio-temporal residual vector $\mathbf{y}_e \in \mathbb{R}^{N_{t,e} N_{p,e}}$ (after exact linear nuisance marginalization of per-pixel local baseline and per-cadence uniform sky) with calibrated spatio-temporal covariance $\mathbf{\Sigma}_e$ and unit-fractional-missing-flux template $\mathbf{m}_e(\theta_e)$ (normalized to the campaign target flux $F_{\star,c}$ so a constant-depth transiting source produces common fractional missing flux $f$ across channels 46 and 24 while allowing completely unknown source brightness and unknown intrinsic eclipse depth!).

1. **Common unknown flux ($f \ge 0$ primary; free signed $f \in \mathbb{R}$ for blind $\pm 1000\text{ ppm}$ symmetry audit):**
   $$B(\theta) = \sum_{e=1}^{8} \mathbf{m}_e(\theta_e)^\top \mathbf{\Sigma}_e^{-1} \mathbf{y}_e, \qquad A(\theta) = \sum_{e=1}^{8} \mathbf{m}_e(\theta_e)^\top \mathbf{\Sigma}_e^{-1} \mathbf{m}_e(\theta_e)$$
   $$S(\theta) = \frac{[\max(0, B(\theta))]^2}{A(\theta)} \quad (\text{or } B(\theta)^2/A(\theta) \text{ signed}).$$
2. **Geometry-only log-likelihood ratio relative to target $\theta_0 = (0,0)$:**
   $$\Delta \chi^2_{\rm geom}(\theta; \theta_0) = S(\theta_0) - S(\theta) = \chi^2_{\rm prof}(\theta) - \chi^2_{\rm prof}(\theta_0)$$
   $$\ln \mathcal{L}_{\rm geom}^{\rm cal}(\theta; \theta_0) = -\frac{1}{2} \frac{\Delta \chi^2_{\rm geom}(\theta; \theta_0)}{\kappa_{\rm cal}}$$
   plus a heavy-tailed calibrated Student-$t$ effective log-likelihood ratio (fitted on `Train`, verified frozen on `Audit`) for honest tail probabilities. Notice $\ln \mathcal{L}_{\rm geom}(\theta_0; \theta_0) \equiv 0$: the $\sim 10\sigma$ transit detection significance $S(\theta_0)$ cancels identically and is never credited to any spatial hypothesis.
3. **Campaign-free unknown flux sensitivity check ($f_c$ free per campaign $c \in \{5, 16, 18\}$):**
   $$S_{\rm free-camp}(\theta) = \sum_{c \in \{5,16,18\}} \frac{[\max(0, B_c(\theta))]^2}{A_c(\theta)}$$
   explicitly decoupling pure within-campaign pixel geometry from inter-campaign amplitude consistency.

---

## 4. Candidate Estimators (Including Preserved Failure Modes)

All methods operate on the exact same raw calibrated core pixel cube ($r < 3.6\text{ pix}$, with smooth outer-pixel sky check) and local 5.5-day pointing+time detrending (excluding $\pm 0.25\text{ d}$ around $t_c$, $\pm 0.50\text{ d}$ around target & `FORMER` events):

1. **`M0_PRF_WHITE_BASE` (Baseline reproducing `METHODS.md`):** Collapsed-time matched filter `w`, single-cadence empirical residual covariance scaled by white factor `C * (w @ w)`, empirical target reference + Kepler 2011 PRF nonlinear template.
2. **`M1_DIAG_COV_FAIL` (Preserved Failure Mode #1 — No Spatial Pointing Coupling):** Same collapsed-time extraction, but purely diagonal pixel covariance (`diag(sigma_phys^2) * (w @ w)`), ignoring spatial pointing correlation across pixels.
3. **`M2_EMP2D_GRAD_FAIL` (Preserved Failure Mode #2 — Unregularized 2D Empirical OOT Gradient):** Linearized localization using unregularized 2D empirical OOT spatial derivatives $(\partial M/\partial x, \partial M/\partial y)$, explicitly documenting cross-roll secular collinearity failure in C16.
4. **`M3_HYBRID_WHITE` (Empirical-Anchored Hybrid PRF + White Temporal Covariance):** Empirical-anchored shifted-residual PRF + empirical OOT roll-axis gradient correction (smoothly tapered to PRF at $r > 1.4''$), paired with collapsed-time white covariance `C * (w @ w)`. Tests whether spatial PSF improvement alone helps without temporal covariance.
5. **`M4_JOINT_ST_PRF` (Joint Spatial+Temporal All-Pixels Covariance + Anchored PRF):** Exact full-window spatio-temporal GLS over all core pixels and all window cadences ($\pm 0.18\text{ d}$, $N_t \approx 17$), with **segment-aware spatio-temporal covariance** $\mathbf{\Sigma}_{\rm ST}$ combining:
   - per-pixel physical photon+read+sky variance,
   - roll-axis and cross-roll pointing-jitter modes $\mathbf{g}_{\rm roll}\mathbf{g}_{\rm roll}^\top \otimes \mathbf{K}_{\rm roll}(t,t') + \mathbf{g}_{\rm xroll}\mathbf{g}_{\rm xroll}^\top \otimes \mathbf{K}_{\rm xroll}(t,t')$ with separate within-segment vs across-thruster-reset temporal decay estimated on masked OOT data,
   - monopole variability mode $\mathbf{m}_0 \mathbf{m}_0^\top \otimes \mathbf{K}_{\rm mono}(t,t')$,
   - residual spatial covariance $\mathbf{C}_{\rm res}$ (shrunk toward diagonal for conditioning, tuned on `Train`),
   - exact linear marginalization of per-pixel local linear baseline $(\alpha_p + \beta_p t)$ (and segment-step nuisance check) + per-cadence uniform sky residual, plus anomaly downweighting for bit-2048/high-leverage cadences.
6. **`M5_JOINT_ST_HYBRID` (Joint Spatial+Temporal Covariance + Empirical-OOT Roll Hybrid PRF):** Combines the full segment-aware spatio-temporal covariance of `M4` with the empirical-OOT roll-gradient + shifted-residual-anchored PRF forward model of `M3`.
7. **`M6_JOINT_ST_ROLLGUARD` (Joint Spatial+Temporal Covariance + Enhanced Roll-Coupling Guard):** Same as `M5` but additionally marginalizes a local roll-dipole trend (or inflates the roll-mode prior variance by a `Train`-tuned factor $\gamma_{\rm roll} \ge 1$) to test whether guarding against unmodeled roll ramps (like C16) improves out-of-sample `Audit` `r95` and offset coverage.

---

## 5. Blind Raw-Pixel Injection Protocol & Out-of-Sample Coverage Calibration

All synthetic transits are injected **directly into raw calibrated TPF pixels** BEFORE detrending, covariance estimation, or localization, using a **realistic shifted-empirical-residual PSF** (avoiding the inverse crime of matching the idealized 2011 PRF!), plus a secondary pure-Kepler-PRF truth cross-check:
- **Amplitude & sign symmetry:** Both `-1000 ppm` (dimming) and `+1000 ppm` (brightening) on every `Train` and `Audit` cohort to test sign symmetry and zero leakage.
- **Radial & signed offsets:**
  - `r = 0.00"` (on-target comoving, $\pm 1000\text{ ppm}$): `N_train = 80` cohorts, `N_audit = 80` strictly disjoint cohorts.
  - Signed comoving offsets at `r in {0.25, 0.50, 0.75, 1.00, 1.50, 2.00}"` across 8 sky position angles (`0, 45, ..., 315 deg`): `N_train >= 96`, `N_audit >= 96` disjoint cohorts.
  - **Complete fixed-ICRS background paths:** Stationary sky positions anchored at `J2017.5` (`r = 0.00, 0.50, 1.00, 1.50"`) and at the `2007.86` CFHT target position (which sits `0.79"–1.08"` NW of the target across C5–C18!) with exact target proper motion subtracted at each K2 epoch (`N_audit >= 48` cohorts).
- **Out-of-sample calibration & selection gates:**
  1. Fit calibration inflation factor $\kappa_{\rm cal}$ (and effective 2D Student-$t$ $\nu_{\rm cal}$) **strictly on `Train` cohorts** so that calibrated `68%` and `95%` geometry-only likelihood-ratio regions achieve nominal coverage on `Train`.
  2. Freeze all hyperparameters and $(\kappa_{\rm cal}, \nu_{\rm cal})$ and evaluate **once on disjoint `Audit` cohorts**:
     - Empirical radial errors (`r68`, `r95`, `sigma_E`, `sigma_N`), bias, and sign symmetry (`|bias_dim + bias_bri|` and `|r95_dim - r95_bri|`).
     - Empirical out-of-sample coverage of calibrated `68%`, `90%`, `95%` regions at `r = 0"`, across `r = 0.25"–2.00"`, and on fixed-background paths.
     - Offset recovery accuracy (slope of recovered vs injected offset, bias, and geometry-only $\Delta\chi^2_{\rm geom}$ separation power against target $\theta_0 = (0,0)$).
  3. **Winner selection rule:** Among methods passing coverage (`95%` empirical coverage in `[0.90, 0.99]` on `Audit`), offset fidelity (`slope in [0.85, 1.15]` on `0.25"–1.50"`), and sign symmetry, select the method with the **lowest empirical `Audit` `r95` at `r = 0"` and highest calibrated offset-discrimination power at `0.50"–1.50"`**. If no new method beats `M0_PRF_WHITE_BASE` by $>5\%$ in `Audit` `r95` or coverage calibration, explicitly report **no improvement over baseline** and lock the best-calibrated method.

---

## 6. Post-Lock Unblinding & Reusable Likelihood Deliverables

Only after writing and SHA-256 hashing `PIPELINE_LOCK.json`:
1. Unblind the 8 target events with the locked pipeline and report:
   - Separated monopole depth/SNR vs **geometry-only likelihood ratio** $\ln \mathcal{L}_{\rm geom}(\theta; \theta_0)$ (common unknown flux AND campaign-free unknown flux).
   - Comoving offset MLE, calibrated 68%/90%/95% regions, and sensitivity across: All 8 events, Drop C5-0 (reset), Drop C5-0&1 (reset + flare), per-campaign (C5, C16, C18), leave-one-event-out jackknife, parallax $\pm 0.0126''$, and known `16.1"` Gaia neighbor exclusion.
   - Complete fixed-ICRS background star likelihood maps anchored to `J2017.5` (Gaia DR4), `J2016.059` (UKIRT WFCAM), and `J2007.858` (CFHT MegaPrime), explicitly showing the synergy with CFHT/WFCAM/Gaia contrast bounds without double-counting K2 photons.
2. Export compact, reusable CSV/JSON/NPZ likelihood grids, publication-quality diagnostic figures, concise `REPORT.md`, and complete relative-path `SHA256SUMS.txt` (`<55 MB` total disk, `<1 GB` RAM).
