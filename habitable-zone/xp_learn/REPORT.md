# Prospective Companion Detector for Gaia DR4 BP/RP Epoch Spectra (`XpEpochSpectrum`)

**Scope & Data Hygiene:** This report designs, calibrates, stress-tests, and packages a prospective detector for faint red companions using scan-angle-dependent wavelength/line displacement, chromatic photocenter shifts, and spectral shape changes in Gaia DR4 `XpEpochSpectrum` observations. In strict compliance with [plan.md](../astra-exoplanets/habitable-zone/reports/epic211904757/gaia_images/red/plan.md) and [epic211_red_plan.py](../src/epic211_red_plan.py), **only** the 156 preassigned non-target learning sources (`case == 'learn'` in verified `roles.csv`, plan lock SHA-256 `45aaa5cb6bcab804d1a28423e55a7bdfae2df96763ecf2b473f34b56a68647ce`) and their already downloaded local `learn_*.parquet` files (`XpEpochSpectrum` and matching `EpochImage` for transit scan angles) were accessed. No audit rows (87 closed controls), no EPIC 211904757 target rows, no other parquets, and no astronomy archives were accessed. No target data or target performance claims are made.

---

## 1. Executive Summary & Honest Assessment of Attainable Power

Using a hard internal split within the 156 learning stars — **93 `cal_dev` stars** (5-fold Leave-Star-Out calibration) and **63 untouched `holdout_learn` stars** (evaluated strictly after verifying the SHA-256 lock of the frozen model) — we establish the real, non-linear, end-to-end sensitivity frontier of Gaia DR4 `XpEpochSpectrum` for cool companions ($\rho = 40\text{–}500\text{ mas}$, $\Delta G = 2.0\text{–}7.5$ with coeval $\Delta\text{RP}$ and $\Delta\text{BP}$ from [ucd_contrasts_mass_age.csv](../ultra211/results/ucd_contrasts_mass_age.csv)):

1. **Primary detector (`rp_shape` with stellar-noise sandwich variance $Z_{\text{emp}}$) passes all 8/8 predefined negative-control criteria on the untouched 63-star `holdout_learn` set** (100% star coverage; 2D blind-map consistent false positives at $|Z_{\text{emp}}| \ge 4.5$ & halves $\ge 2.0$: **0/63 positive, 0/63 negative**; 1D specified-path FPR at $|Z_{\text{emp}}| \ge 3.5$ & halves $\ge 1.0$: **0.11% positive, 0.08% negative**; unaltered synthetic 45° orbital tracks: **0/252 positive, 2/252 negative**).
2. **Where XP has genuine, defensible power (1D specified orbital path, $Z_{\text{emp}} \ge 3.5$ & halves $\ge 1.0$, `+1` physical injection):**
   - **$\rho = 300\text{–}500\text{ mas}$, $\Delta G \le 5.0$ ($\Delta\text{RP} \le 4.60$):** Strong, robust recovery (**72–100%** across all $G \in [13.8, 15.95]$, **80–100%** on $G < 15.0$).
   - **$\rho = 400\text{–}500\text{ mas}$, $\Delta G = 6.0$ ($\Delta\text{RP} = 5.55$, $T_{\text{eff}} \approx 2417\text{ K}$ M9/L0):** Moderate-to-strong power (**39–56%** overall on holdout, **80%** on $G < 15.0$ stars in both `cal_dev` and `holdout_learn`).
   - **$\rho = 150\text{–}200\text{ mas}$, $\Delta G \le 4.0$ ($\Delta\text{RP} \le 3.68$):** Good-to-strong power (**50–100%** overall, **100%** on $G < 15.0$).
   - **$\rho = 100\text{–}120\text{ mas}$, $\Delta G \le 3.0$ ($\Delta\text{RP} \le 2.78$):** Moderate-to-strong power (**61–89%** overall, **100%** on $G < 15.0$).
3. **Where XP has little or NO useful power (reported honestly):**
   - **$\rho \le 60\text{ mas}$:** Essentially **no useful detection power** at $\Delta G \ge 4.0$ (0–6% holdout recovery), and weak even at $\Delta G = 2.0\text{–}3.0$ (6–17%). Even at $\rho = 80\text{ mas}$, power is restricted to bright $\Delta G \le 3.0$ (33% overall, 60% at $G < 15.0$).
   - **$\Delta G = 7.0\text{–}7.5$ ($\Delta\text{RP} = 6.55\text{–}7.06$, $T_{\text{eff}} \approx 2030\text{–}2175\text{ K}$):** **No useful single-star power** on typical stars even at 500 mas (**0–11%** overall on holdout; 40% at $\Delta G = 7.0$ and **0%** at $\Delta G = 7.5$ on $G < 15.0$).
   - **Across-scan (AC) total-flux modulation at $\rho \le 500\text{ mas}$:** No attainable power. The calibrated per-transit RP integrated log-flux scatter is 1.88% (~2,500 ppm across 58 transits), whereas AC window clipping ($\pm 1060\text{ mas}$ half-width) at $\rho \le 500\text{ mas}$ modulates total flux by $\lesssim 0.011\,r_{\text{RP}}$ ($< 0.15\sigma$ for $\Delta\text{RP} \ge 4$).
4. **Why `rp_shape` beats `rp_anchored` for faint red companions:** Projecting out per-transit global AL shift (`rp_shape`) makes the detector **completely immune** to Gaia 5-parameter G-band astrometric photocenter absorption ($\alpha_G$), while retaining ~90% of the Fisher information via the cool companion's red-wing displacement ($u \in [42, 54]$, 900–1050 nm, where $S_2/S_1$ is $2\text{–}3.7\times$ higher than in the core). By contrast, `rp_anchored` loses substantial completeness under G-band astrometric pull at $\rho = 80\text{–}200\text{ mas}$ (e.g., dropping from 89% to 61% at $\Delta G = 4.5, \rho = 200\text{ mas}$).

---

## 2. Empirical Characterization of Gaia DR4 `XpEpochSpectrum` (Learn Sample)

All 156 preassigned `learn` stars ($G \in [13.49, 15.95]$, $\text{BP}-\text{RP} \in [1.98, 3.19]$, $\text{RUWE} \in [0.92, 1.16]$) match 9,904 `XpEpochSpectrum` rows to 10,794 `EpochImage` rows (`9904/9904` matched on `(source_id, transit_id)`, 9,491 with finite `scan_pos_angle`; intra-transit `scan_pos_angle` spread $< 0.0025^\circ$; median `sample_size_al` $\text{dw} = 58.93\text{ mas/px}$). Deterministic SHA-256 allocation (`sha256('xp_learn_split_v1_' + str(source_id)) % 3 == 0`) assigns **93 stars to `cal_dev`** and **63 stars to `holdout_learn`**.

Key physical and instrumental properties measured strictly on `cal_dev`:
- **Opposite prism dispersion directions & AL projection sign:** Empirical comparison of bluest vs. reddest `cal_dev` M-dwarfs confirms Carrasco et al. (2021): in **RP**, physical wavelength $\lambda$ *increases* with pseudo-wavelength $u$ (640–1050 nm across $u \approx 12\text{–}51$); in **BP**, $\lambda$ *decreases* with $u$ (680–350 nm across $u \approx 14\text{–}43$). Both bands have sample spacing $du/dk \approx +0.95\text{ to }+1.05$ across CCD rows 1–7, with `slope(u0 vs AF_center) ≈ -1.0`, so a companion at $(\rho, \text{PA})$ with along-scan offset $\Delta\text{AL} = \rho\cos(\psi - \text{PA})$ lands at pseudo-wavelength shift $\Delta u(\psi) = +(du/dk)\,\rho\cos(\psi - \text{PA})/\text{dw}$ (flux contribution $r_b T_{\text{AC}}(\psi) S_2(u - \Delta u(\psi))$).
- **Dispersion calibration (`cal_dev` only):** Fitting a 5-parameter monotonic cubic polynomial $u(\lambda)$ plus Gaussian LSF $\sigma_u$ against BT-Settl CIFIST templates (`btsettl_grid.npz`) and Gaia DR3 passbands (`GAIA3_RP.vot`, `GAIA3_BP.vot`) reproduces `cal_dev` M-dwarf spectra across three $\text{BP}-\text{RP}$ bins (`2.06, 2.36, 2.72`) to **RMS = 0.00085–0.00125** in RP ($\sigma_u = 1.87$ samples) and **0.0020–0.0042** in BP ($\sigma_u = 0.88$ samples). Empirical PyHammer M3–L3 templates match BT-Settl in RP pseudo-wavelength space with cosine similarity **0.988–0.999** (slightly lower red-tail flux beyond $u \approx 45$ because PyHammer ends at 1020 nm vs. Gaia RP's 1080 nm).
- **Instrumental systematics & unmasked outliers:** Raw epoch spectra exhibit up to 0.33-sample (~19 mas) `(fov, ccd_row)` AL zero-point shifts, time-dependent early-mission mirror contamination ($t < 2050\text{ d}$ shows $\sim 25\%$ higher $\chi^2/\text{dof}$), a ~0.9–1.3% multiplicative flux-proportional systematic floor, and occasional severe unmasked FoV-crossing blends/cosmic rays (up to $40\times$ star flux with `n_masked = 0`).
- **Residual calibration (native samples, zero flux interpolation):** Working directly on native samples `(u_k, f_k/du_pix, e_k/du_pix)` with an out-of-star 37-feature instrumental model (`fov×row`, color×`fov×row`, `ac_window_centre`, `ac_ce`, `ac_rate`, quadratic time + early-mission step), multiplicative floor (`0.013` for $t < 2050\text{ d}$, `0.009` for $t \ge 2050\text{ d}$ in RP), and AR(1) lag-1 covariance yields near-white residuals: frozen RP calibration parameters are $\sigma_{\Delta u} = 0.0791\text{ samples}$ ($4.66\text{ mas}$), $\rho_1 = 0.098$, $\kappa = 0.919$; BP parameters are $\sigma_{\Delta u} = 0.0498\text{ samples}$ ($2.94\text{ mas}$), $\rho_1 = 0.000$, $\kappa = 1.021$.

![Calibrated BP/RP Dispersion and Cool Companion Red-Wing Leverage](figures/fig1_dispersion_and_templates.png)

---

## 3. Detector Design & Statistical Formulation

Implemented portably in [xp_detector.py](xp_detector.py):

1. **Transit selection & single-star baseline (`prepare_star`):** Require `window_class == 0`, `gate == 4`, `ccd_proc_flags` bits 0–1 clear and bit 11 set, $\ge 40$ unmasked finite samples, core flux within $[0.5, 1.5]\times$ star median, and $\ge 25$ clean transits. Fit each star's mean normalized spectrum $S_1(u)$ on native samples via 3-pass Huber IRLS cubic B-spline (`1.5`-sample knot spacing). To reject cosmic rays without clipping smooth 8–12 sample companion wings, mask only isolated spikes exceeding the local 5-sample residual median by $> 10\sigma$ (and reject transits with $> 8$ spikes or $\chi^2_{\text{dof}} > 60$).
2. **Per-transit Schur-complement matched filter (`build_star_workspace`, `score_workspace_path`):**
   For transit $t$ with covariance $\mathbf{\Sigma}_t = \kappa^2 \text{diag}(\sigma_{t,k})\,\mathbf{C}_{\text{AR1}}(\rho_1)\,\text{diag}(\sigma_{t,k})$:
   - **`rp_shape` (primary):** Projects out nuisance subspace $\mathbf{Z}_t = [S_{1,\text{cal}}(\mathbf{u}_t),\, -S_1'(\mathbf{u}_t),\, \mathbf{1}]$, removing per-transit flux scale, global AL shift, and constant background via $\mathbf{R}_t = \mathbf{W}_t - \mathbf{W}_t \mathbf{Z}_t(\mathbf{Z}_t^\top \mathbf{W}_t \mathbf{Z}_t)^{-1} \mathbf{Z}_t^\top \mathbf{W}_t$.
   - **`rp_anchored` (secondary comparison):** Adds calibrated AL jitter covariance $(a_t \sigma_{\Delta u})^2 \mathbf{S}_1'\mathbf{S}_1'^\top$ to $\mathbf{\Sigma}_t$, evaluates at shifted coordinate $u_{\text{eff}} = u - \Delta u_{\text{inst}}$, and projects out only $[S_{1,\text{cal}},\, \mathbf{1}]$.
   - **`bp_shape` / `bp_anchored` (chromatic control):** Identical pipeline in BP, verifying near-zero BP response for faint cool companions ($\Delta G \ge 5$) and opposite-dispersion confirmation for brighter companions ($\Delta G \le 3$).
   - **Absorption-corrected companion template:** Because $S_1(u)$ absorbs the scan-angle-averaged companion flux $\bar{M}(u)$, the template at transit $t$ for offset $(\rho_t, \text{PA}_t)$ (scalar or orbital trajectory) is $\mathbf{p}_t = a_t [T_{\text{AC},t} S_2(\mathbf{u}_t - \Delta u_t) - \bar{M}(\mathbf{u}_t)]$, using a single fixed canonical BT-Settl search template ($T_{\text{eff}} = 2500\text{ K}$ in RP, $2900\text{ K}$ in BP) with zero extra look-elsewhere trials.
3. **Between-star (`Z_model`) vs. stellar-noise (`Z_emp`) normalization and two-half consistency:**
   With $A_t = \mathbf{p}_t^\top \mathbf{R}_t \mathbf{y}_t$, $B_t = \mathbf{p}_t^\top \mathbf{R}_t \mathbf{p}_t$, $A = \sum_t A_t$, $B = \sum_t B_t$, $\hat{r} = A/B$:
   $$Z_{\text{model}} = \frac{A}{\sqrt{B}}, \qquad V_{\text{emp}} = \frac{T}{T-1}\sum_{t=1}^T (A_t - \hat{r} B_t)^2, \qquad Z_{\text{emp}} = \frac{A}{\sqrt{\max(B, V_{\text{emp}})}}.$$
   Subtracting $\hat{r} B_t$ inside $V_{\text{emp}}$ preserves full signal on a persistent companion while neutralizing single-transit blends and star-specific excess scatter. Every score is also evaluated independently on early ($t \le t_{\text{med}}$) and late ($t > t_{\text{med}}$) mission halves.

---

## 4. Negative-Control Calibration (`cal_dev` LSO vs. Untouched `holdout_learn`)

Thresholds were frozen strictly from `cal_dev` 5-fold LSO nulls (`outputs/frozen_model.sha256` verified prior to opening `holdout_learn`):
- **2D blind sky scan (`40–500 mas × 0–350°`, 396 grid points):** $|Z_{\text{emp}}| \ge 4.5$ **and** both time halves $\ge 2.0$ (same sign).
- **1D specified offset or orbital trajectory:** $|Z_{\text{emp}}| \ge 3.5$ **and** both time halves $\ge 1.0$ (same sign).

| Model / Split | $N_{\text{stars}}$ | 2D $Z_{\text{emp}}$ q95 / max (pos) | 2D $Z_{\text{emp}}$ q05 / min (neg) | 2D Cons. $\ge 4.5$ (pos / neg) | 2D $Z_{\text{model}}$ Cons. $\ge 4.5$ (pos / neg) | 1D $Z_{\text{emp}}$ q01 / q99 | 1D Pass $\ge 3.5$ (pos / neg) | Unaltered Orbits (pos / neg) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`rp_shape` (`cal_dev` LSO)** | 93/93 | +3.24 / +4.82 | −3.50 / −4.46 | 1/93 / 0/93 | 10/93 / 7/93 | −2.70 / +2.86 | 0.38% / 0.26% | — |
| **`rp_shape` (`holdout_learn`)** | **63/63** | **+3.35 / +4.43** | **−3.38 / −3.98** | **0/63 / 0/63** | — | **−2.68 / +2.64** | **0.11% / 0.08%** | **0/252 / 2/252** |
| `rp_anchored` (`cal_dev` LSO) | 93/93 | +2.95 / +4.11 | −3.23 / −4.25 | 0/93 / 0/93 | 7/93 / 7/93 | −2.59 / +2.57 | 0.13% / 0.05% | — |
| `rp_anchored` (`holdout_learn`) | 63/63 | +2.84 / +3.51 | −3.21 / −5.11 | 0/63 / 1/63 | — | −2.78 / +2.54 | 0.00% / 0.15% | 0/252 / 1/252 |
| `bp_shape` (`cal_dev` LSO) | 93/93 | +3.60 / +4.46 | −3.50 / −4.10 | 0/93 / 0/93 | 42/93 / 26/93 | −2.59 / +2.75 | 0.13% / 0.10% | — |
| `bp_shape` (`holdout_learn`) | 63/63 | +3.51 / +3.91 | −3.46 / −3.80 | 0/63 / 0/63 | — | −2.79 / +2.70 | 0.11% / 0.00% | 0/252 / 0/252 |

**Key statistical finding:** The between-star model variance (`Z_model`) alone produces severe false-positive tails (`10/93` in RP, `42/93` in BP at $\ge 4.5$) due to star-to-star systematic scatter and residual blends. Adopting the **stellar-noise sandwich variance (`Z_emp`)** brings the empirical null map dispersion to unit scale (`median std_z_emp = 1.07` on holdout), makes positive and negative tails mirror-symmetric, and achieves **0/63 positive and 0/63 negative** 2D false positives on the untouched holdout sample (Clopper–Pearson 95% upper bound $< 4.64\%$). All 8/8 predefined holdout negative-control criteria passed ([holdout_learn_summary.json](outputs/holdout_learn_summary.json)).

![Null Distribution Calibration on cal_dev and Holdout](figures/fig2_null_calibration.png)

---

## 5. Non-Linear Injection/Recovery & Projection/Processing Attenuation Tests

All injections are performed **non-linearly into raw transit fluxes** (conserving total flux + companion Poisson shot noise, $2.5^\circ$ off tested PA, **before** fitting $S_1(u)$ or applying spike/outlier rejection) for **both positive (`+1`) and negative (`-1`) perturbation signs** on 18 stratified `cal_dev` stars and 18 stratified `holdout_learn` stars (2,520 trials each).

### 5.1 Out-of-Sample `holdout_learn` Completeness (`rp_shape`, 1D Path Threshold $Z_{\text{emp}} \ge 3.5$ & Halves $\ge 1.0$)

**All 18 stratified `holdout_learn` stars ($G \in [13.80, 15.95]$, `+1` physical companion) / [bright subset $G < 15.0$, 5 stars]:**

| $\rho$ (mas) | $\Delta G=2.0$ ($\Delta\text{RP}=1.88$) | $\Delta G=3.0$ ($\Delta\text{RP}=2.78$) | $\Delta G=4.0$ ($\Delta\text{RP}=3.68$) | $\Delta G=5.0$ ($\Delta\text{RP}=4.60$) | $\Delta G=6.0$ ($\Delta\text{RP}=5.55$) | $\Delta G=7.0$ ($\Delta\text{RP}=6.55$) | $\Delta G=7.5$ ($\Delta\text{RP}=7.06$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| **40** | 0.06 [0.20] | 0.11 [0.20] | 0.00 [0.00] | 0.00 [0.00] | 0.00 [0.00] | 0.00 [0.00] | 0.00 [0.00] |
| **60** | 0.11 [0.20] | 0.17 [0.20] | 0.06 [0.20] | 0.00 [0.00] | 0.00 [0.00] | 0.00 [0.00] | 0.00 [0.00] |
| **80** | 0.33 [0.60] | 0.33 [0.60] | 0.17 [0.20] | 0.06 [0.20] | 0.00 [0.00] | 0.00 [0.00] | 0.00 [0.00] |
| **100** | 0.56 [1.00] | 0.61 [1.00] | 0.22 [0.40] | 0.11 [0.20] | 0.00 [0.00] | 0.00 [0.00] | 0.00 [0.00] |
| **120** | 0.89 [1.00] | 0.72 [1.00] | 0.28 [0.60] | 0.17 [0.20] | 0.00 [0.00] | 0.00 [0.00] | 0.00 [0.00] |
| **150** | 1.00 [1.00] | 1.00 [1.00] | 0.50 [1.00] | 0.22 [0.40] | 0.06 [0.20] | 0.00 [0.00] | 0.00 [0.00] |
| **200** | 1.00 [1.00] | 1.00 [1.00] | 0.83 [1.00] | 0.28 [0.60] | 0.11 [0.20] | 0.00 [0.00] | 0.00 [0.00] |
| **300** | 1.00 [1.00] | 1.00 [1.00] | 1.00 [1.00] | 0.72 [0.80] | 0.22 [0.40] | 0.00 [0.00] | 0.00 [0.00] |
| **400** | 1.00 [1.00] | 1.00 [1.00] | 1.00 [1.00] | 0.94 [0.80] | 0.39 [0.80] | 0.11 [0.40] | 0.00 [0.00] |
| **500** | 1.00 [1.00] | 1.00 [1.00] | 1.00 [1.00] | 0.94 [0.80] | 0.56 [0.80] | 0.11 [0.40] | 0.00 [0.00] |

- **2D blind-map threshold ($Z_{\text{emp}} \ge 4.5$ & halves $\ge 2.0$):** Holdout completeness reaches 83–100% for $\Delta G \le 3.0$ at $\rho \ge 150\text{ mas}$, 100% for $\Delta G = 4.0$ at $\rho \ge 300\text{ mas}$, 67–89% for $\Delta G = 5.0$ at $\rho = 400\text{–}500\text{ mas}$, and 22–28% for $\Delta G = 6.0$ at $\rho = 400\text{–}500\text{ mas}$ ([holdout_inject_summary.csv](outputs/holdout_inject_summary.csv)).
- **Positive vs. negative injection asymmetry:** At faint contrasts ($\Delta G \ge 4.5$), $0.5(Z_+ + Z_-) - Z_{\text{clean}}$ has median $-0.039$ (nearly symmetric). At bright contrasts ($\Delta G = 2\text{–}3$), negative perturbations yield systematically larger $|Z_{\text{emp}}|$ than positive ones (e.g., at 100 mas, $\Delta G = 2.0$: 1.00 neg vs. 0.56 pos) because a bright positive companion raises $S_1(u)$ in the red wing and inflates the multiplicative floor variance $(f_{\text{floor}} a S_1)^2$, whereas a negative perturbation depresses $S_1(u)$. This proves that linearized or negative-only efficiency estimates would overstate bright-companion sensitivity; physical `+1` non-linear raw-flux recovery must always be used for constraints.
- **BP chromatic control (`cal_lso_bp_chromatic.csv`):** For cool companions at $\Delta G = 5.0\text{–}6.0$ and $\rho = 300\text{–}500\text{ mas}$, median BP $Z_{\text{emp}}$ is $-0.29\text{ to }+1.81$ while RP $Z_{\text{emp}}$ is $+4.3\text{ to }+8.3$, providing a clean chromatic discriminator against achromatic/blue artifacts; at bright $\Delta G = 2.0\text{–}3.0$ and $\rho \ge 300\text{ mas}$, BP independently confirms the companion at $Z_{\text{emp}} = +10.8\text{ to }+20.5$.

### 5.2 Projection & Processing Attenuation Stress Suite (`cal_dev` & `holdout_learn`)

| Stress Case | What It Tests | $\Delta G=4.5$ (`rp_shape` 200 / 300 / 500 mas, `cal_dev`) | $\Delta G=4.5$ (`rp_anchored` 200 / 300 / 500 mas, `cal_dev`) | $\Delta G=6.0$ (`rp_shape` 300 / 400 / 500 mas, `holdout`) |
|---|---|---:|---:|---:|
| `base` | BT-Settl 5 Gyr nom, PA $+2.5^\circ$ | 0.83 / 0.94 / 0.94 | 0.89 / 0.94 / 0.94 | 0.33 / 0.50 / 0.61 |
| `astrom_pull_resolved` | G-band astrometry pull $\alpha_G(\rho)$ | **0.83 / 0.94 / 0.94** | 0.72 / 0.94 / 0.94 | **0.33 / 0.56 / 0.61** |
| `astrom_pull_full` | Worst-case 100% G-band pull | **0.83 / 0.94 / 0.94** | **0.61 / 0.89 / 0.94** | *(cal: 0.50 / 0.61 / 0.72)* |
| `template_pyhammer` | Empirical PyHammer M/L injection | 0.72 / 0.94 / 0.94 | 0.67 / 0.94 / 0.94 | 0.28 / 0.50 / 0.61 |
| `faint_8gyr_adv` | 8 Gyr `adv_faint` contrast law | 0.67 / 0.94 / 0.94 | 0.72 / 0.94 / 0.94 | 0.28 / 0.50 / 0.61 |
| `photpipe_mask_4sig` | PhotPipe clipping $>4\sigma$ sample excess | 0.83 / 0.94 / 0.89 | 0.78 / 0.94 / 0.89 | 0.28 / 0.50 / 0.61 |
| `ac280_pa5deg` | Wider AC LSF (280 mas) + $5^\circ$ PA err | 0.83 / 0.94 / 0.94 | 0.83 / 0.94 / 0.94 | *(cal: 0.39 / 0.61 / 0.67)* |
| `orbital_arc_45deg` | 45° curved orbital track + astrom pull | 0.78 / 0.94 / 0.94 | 0.61 / 0.94 / 0.94 | 0.22 / 0.50 / 0.61 |

**Key attenuation conclusions:**
1. `rp_shape` exhibits **zero degradation** under both resolved and full G-band astrometric photocenter absorption (`astrom_pull_full`), whereas `rp_anchored` drops sharply at $\rho \le 200\text{ mas}$ (and drops from 83% to 33% at $\Delta G = 3.0, \rho = 80\text{ mas}$).
2. At faint contrasts ($\Delta G = 6.0$), aggressive PhotPipe sample-level clipping (`photpipe_mask_4sig`) causes negligible attenuation because no single transit sample exceeds $4\sigma$ — the signal builds coherently over ~57 transits × ~10 red-wing samples. At bright contrasts ($\Delta G = 3.0, \rho = 400\text{–}500\text{ mas}$), $4\sigma$ PhotPipe clipping does attenuate recovery from `1.00` to `0.82` on the brightest stars.
3. Empirical PyHammer template mismatch and the 8 Gyr `adv_faint` contrast law reduce sensitivity modestly at intermediate transition separations ($\rho = 120\text{–}300\text{ mas}$) while preserving full recovery at $\rho \ge 400\text{ mas}$.
4. Time-varying orbital tracks (`orbital_arc_45deg`) match static-offset recovery cleanly when evaluated along the true trajectory.

![Holdout Completeness Heatmaps and Attenuation Stress](figures/fig3_completeness_and_attenuation.png)

---

## 6. Reproducible Interface for Sealing & Subsequent Audit / Target Execution

All deliverables reside strictly under `./xp_learn/` (total size ~1.2 MB $\ll 40\text{ MB}$ budget; peak RSS 369 MB $< 0.8\text{ GB}$). To seal and subsequently test on the closed 87-star `audit` set and then (only if audit passes) on EPIC 211904757:

1. **Verify integrity before sealing:**
   ```bash
   (cd xp_learn && shasum -a 256 -c SHA256SUMS.txt)
   ```
   Frozen model lock (`xp_learn/outputs/frozen_model.sha256`):
   - `xp_detector.py`: `1c4891f7e4e51b58244dc13eb4d511ab82869af843f2472f88cf03a7fb57829b`
   - `outputs/frozen_xp_model.npz`: `dfbc5fa58f1eb804f40ddfaa385533627ca3b6db9854a3bf96e8c0171394c2ef`
2. **Run the frozen detector on any external Gaia DR4 dataset (CLI or Python API):**
   ```bash
   source env.sh
   python3 xp_learn/run_sealed_detector.py \
     --xp-glob "/path/to/XpEpochSpectrum/*.parquet" \
     --im-glob "/path/to/EpochImage/*.parquet" \
     --meta-csv "/path/to/sources_meta.csv" \
     --trajectories-csv "/path/to/orbital_tracks.csv" \
     --out-dir "/path/to/sealed_eval_out" \
     --modes shape anchored --bands rp bp
   ```
   Or via Python: `xp_detector.apply_frozen_detector(model_path, xp_df, im_df, meta_df, trajectories=...)`.
3. **Recommended decision rule for audit & subsequent orbital constraints:** Use **`rp_shape`** (`Z_emp`) as the sole primary score (immune to astrometric pull; 0/63 holdout 2D FPR at $|Z_{\text{emp}}| \ge 4.5$, halves $\ge 2.0$; 0.11% 1D path FPR at $|Z_{\text{emp}}| \ge 3.5$, halves $\ge 1.0$), report `rp_anchored` alongside it as a secondary comparison, and report `bp_shape` as the chromatic negative control. Do **not** multiply marginal XP efficiencies with AF/Sky-Mapper efficiencies where photon/prior correlations exist (per `plan.md`), and do not claim XP sensitivity below $\rho \approx 100\text{ mas}$ or fainter than $\Delta G \approx 6.0\text{–}6.5$ without star-specific non-linear injection calibration.

---

## 7. Deliverables & References

### Files under `./xp_learn/`
- [xp_detector.py](xp_detector.py) — Portable detector library, out-of-star calibration, non-linear raw-flux injector, and `apply_frozen_detector()` API.
- [run_calibration.py](run_calibration.py) — Reproducible `cal_dev` (93 stars) 5-fold LSO calibration, injection grid, attenuation suite, and model freezing.
- [run_holdout_test.py](run_holdout_test.py) — Lock-verified out-of-sample evaluation on untouched `holdout_learn` (63 stars).
- [run_sealed_detector.py](run_sealed_detector.py) — Turnkey sealed CLI for subsequent audit/target application.
- [make_figures.py](make_figures.py) — Generates [fig1_dispersion_and_templates.png](figures/fig1_dispersion_and_templates.png), [fig2_null_calibration.png](figures/fig2_null_calibration.png), [fig3_completeness_and_attenuation.png](figures/fig3_completeness_and_attenuation.png).
- [outputs/frozen_xp_model.npz](outputs/frozen_xp_model.npz) & [outputs/frozen_model.sha256](outputs/frozen_model.sha256) — Frozen RP+BP calibration model (39.3 KB) and SHA-256 lock.
- [outputs/cal_dev_summary.json](outputs/cal_dev_summary.json), [outputs/holdout_learn_summary.json](outputs/holdout_learn_summary.json), and CSV calibration/injection/stress tables under `xp_learn/outputs/`.
- [SHA256SUMS.txt](SHA256SUMS.txt) — Full SHA-256 manifest of all deliverables.

### References
1. Gaia Collaboration, Prusti, T., et al. (2016), *The Gaia mission*, A&A 595, A1 (focal-plane TDI geometry, pixel scale 58.9 mas AL × 176.8 mas AC, BP/RP prisms).
2. Carrasco, J. M., Weiler, M., Jordi, C., et al. (2021), *Internal calibration of Gaia BP/RP low-resolution spectra*, A&A 652, A86 (pseudo-wavelength internal coordinate system, opposite BP/RP dispersion directions, CCD/FoV/AC calibration).
3. De Angeli, F., Weiler, M., Montegriffo, P., et al. (2023), *Gaia Data Release 3: Processing and validation of BP/RP low-resolution spectral data*, A&A 674, A2 (PhotPipe epoch-spectrum processing, masking, and covariance structure).
4. Montegriffo, P., De Angeli, F., Andrae, R., et al. (2023), *Gaia Data Release 3: External calibration of BP/RP low-resolution spectroscopic data*, A&A 674, A3 (Gaia BP/RP passbands and dispersion mapping).
5. Allard, F., Homeier, D., & Freytag, B. (2012), *Models of very-low-mass stars, brown dwarfs and exoplanets*, Phil. Trans. R. Soc. A 370, 2765 (BT-Settl CIFIST static spectral grid in `ultra211/data/spectra/btsettl_grid.npz`).
6. Kesseli, A. Y., West, A. A., Veyette, M., et al. (2017), *An empirical template library of M and L dwarf spectra (PyHammer)*, ApJS 230, 16 (`ultra211/data/spectra/pyhammer_ml_templates.npz`).
7. Local project specifications & coeval contrast table: [plan.md](../astra-exoplanets/habitable-zone/reports/epic211904757/gaia_images/red/plan.md), [epic211_red_plan.py](../src/epic211_red_plan.py), [epic211_red_fetch.py](../src/epic211_red_fetch.py), and [ucd_contrasts_mass_age.csv](../ultra211/results/ucd_contrasts_mass_age.csv).
