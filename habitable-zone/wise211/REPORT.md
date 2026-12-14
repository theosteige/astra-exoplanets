# Calibrated Multi-Epoch WISE/NEOWISE Differential Astrometry for EPIC 211904757 / TIC 175264879

**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472` ($\alpha = 130.14671082^\circ$, $\delta = +18.79649230^\circ$ at J2017.5 TCB; $\varpi = 12.5903 \pm 0.0204\,\mathrm{mas}$, $d = 79.43\,\mathrm{pc}$, $\mu_{\alpha^*} = +48.278\,\mathrm{mas\,yr}^{-1}$, $\mu_\delta = -92.232\,\mathrm{mas\,yr}^{-1}$, $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, $K_s = 11.249$, $W1 = 11.095$, $W2 = 10.946$)  
**Archives Evaluated:** Official IRSA NEOWISE-R L1b (`neowiser_p1bs_psd`, 2014–2024, 21 sky passes, 233 clean exposures), WISE AllSky 4-band & Post-Cryo 2-band L1b (`allsky_4band_p1bs_psd`, `allsky_2band_p1bs_psd`, 2010), Official IRSA unTimely (`neo7`, DOI `10.26131/IRSA580`, W1 & W2 separately across 16 epochs 2010–2020), CatWISE2020 (`catwise_2020`), and unWISE 2019 (`unwise_2019`).  
**Pre-Target Protocol Lock:** [`./wise211/PROTOCOL.md`](PROTOCOL.md) frozen and hashed in [`./wise211/protocol.lock.json`](protocol.lock.json) (`SHA-256 = 3c1d9509b2949feec3783552a2cc03797f90ab6127fbff5954d21af02c87b98d`, `2026-12-14T09:03:20Z`) **strictly prior to retrieving any target WISE astrometry or opening target HEALPix partition `healpix_k5=1174`**.  
**Scope & Epistemic Boundary:** Astrometric characterization only. Zero light curves, transit epochs/phases, RVs, spectra, K2/TESS data, or non-WISE target epochs accessed. Zero planet-validation claims are made.

---

## 1. Executive Summary & Scientific Verdict

1. **YES — Calibrated Multi-Epoch NEOWISE-R L1b Astrometry Is Strongly Powered for Very Red Companions ($\rho = 0.50''\text{--}1.35''$, $\Delta K_s = 3\text{--}5$, $\Delta G = 5\text{--}8$) Far Beyond Existing UKIRT & Gaia:**
   - Blind same-field control calibration (`N = 37` clean isolated Gaia DR4 stars within $20'$ of target) uncovered a static $+2.36\,\mathrm{mas\,arcmin}^{-1}$ ($+142\,\mathrm{mas\,deg}^{-1}$, $p = 1.05\times 10^{-171}$) 2MASS-vs-Gaia astrometric gradient across the field. Removing this 3-parameter WLS linear sky plate (`M1_lin_xy`, target leverage $h_{\rm tgt} = 0.0315$) with exact barycentric Earth parallax propagation ($\pm 12.6\,\mathrm{mas}$ quadrature shift) and balanced `(Spring + Fall)/2` scan-reversal averaging yields strict-LOO control precision at target brightness (`W1 in [9.5, 12.2]`, `N = 22`, zero outlier clipping) of **`(4.81, 9.16) mas`** ($\rho = -0.168$, MAD `(3.86, 6.15) mas`, `boot84` conservative `(5.38, 10.50) mas`, `0/22` control false positives at exact finite-sample $3\sigma$ Hotelling $d^2_{\rm crit} = 17.66$).
   - Because WISE's PSF (`FWHM = 6.1"` W1 / `6.4"` W2) leaves companions at `0.15"–1.35"` completely unresolved (2D profile-fit pull efficiency $\eta_+ = 0.999 \to 0.968$ vs UKIRT `irpos211`'s `0.34` at `1.0"` and `0.12` at `1.4"`), and ultracool companions have smaller $\Delta W1, \Delta W2$ than $\Delta K_s$, NEOWISE-R L1b unlocks massive new $3\sigma$ sensitivity right inside UKIRT's cool-blend blind spot:
     - **$M_2 = 0.080\,M_\odot$ ($\Delta K_s = 3.84, \Delta G = 6.33$):** At `0.70"`–`1.00"`, where UKIRT `irpos211` (`0.5%–1.4%`) and `wfcam211` (`0.3%–22.8%`) are nearly blind, WISE L1b achieves **`51.8%` (`88.3%` E–W) at `0.70"`**, **`84.1%` (`100%` E–W) at `1.00"`**, and **`97.5%` at `1.35"`** (signed target $\Delta\chi^2 \in [+13.0, +62.9]$ at `1.00"`).
     - **$M_2 = 0.076\,M_\odot$ ($\Delta K_s = 4.45, \Delta G = 7.34$):** Where UKIRT has `< 0.5%` (`1.00"`) and `11.1%` (`1.35"`), WISE L1b reaches **`45.6%` (`82.1%` E–W) at `1.00"`** and **`75.2%` (`99.5%` E–W) at `1.35"`** ($\Delta\chi^2 \in [+10.1, +50.6]$).
     - **$M_2 = 0.075\,M_\odot$ ($\Delta K_s = 4.78, \Delta G = 7.97$, hydrogen-burning limit):** Where UKIRT `irpos211` (`0.01%–0.03%`) and `wfcam211` (`0.05%–2.3%`) are noninformative, WISE L1b reaches **`28.9%` (`58.5%` E–W) at `1.00"`** and **`60.5%` (`94.7%` E–W, `47.3%` boot84) at `1.35"`** ($\Delta\chi^2 \in [+7.1, +38.0]$).
     - **Honest Substellar Floor ($M_2 \le 0.072\,M_\odot$, $\Delta K_s \ge 5.99, \Delta G \ge 9.33$):** Net shifts drop to $\le 11.3\,\mathrm{mas}$ ($\le 1.85\sigma$, `P_3s <= 2.1%`) — honestly noninformative for $3\sigma$ exclusion.

2. **EPIC 211904757 Shows Zero Multi-Epoch WISE $-$ Propagated Gaia DR4 Photocenter Offset:**
   - **Frozen Primary (`V0_L1b_primary`, NEOWISE-R 2014–2024, mean epoch `2019.224 TCB`, 233 clean exposures):**
     $$\Delta\alpha^* = -1.99 \pm 4.81\,\mathrm{mas}, \qquad \Delta\delta = -2.21 \pm 9.16\,\mathrm{mas}, \qquad \rho = -0.168$$
     Mahalanobis $= \mathbf{0.52\sigma}$ ($d^2 = 0.270$, $p_{\chi^2} = 0.874$, $p_{\rm Hotelling} = \mathbf{0.881}$, **27.3rd percentile** of clean controls; `boot84`: $0.46\sigma$, $p_{\rm Hot} = 0.905$).
   - **Independent Cross-Checks:** Shared-frame L1b (`V0g_L1b_per_frame`: `(+1.56, -2.14) mas`, `0.31σ`, $p_{\rm Hot} = 0.957$) and `V3_CatWISE2020` (`(-4.13, -1.20) ± (11.49, 11.58) mas`, **`0.37σ`, $p_{\rm Hot} = 0.939$, 4.5th pct.**) confirm zero offset. All 9 NEOWISE-R L1b variants span `0.31σ–1.65σ` ($p_{\rm Hot} \in [0.299, 0.957]$).
   - **Band-Separated Official unTimely (`neo7`, tile `1300p181`, 16 epochs 2010–2020, W1 & W2 separately):**
     - `V1_unTimely_W1`: `(-18.20, +2.47) ± (10.35, 11.07) mas` (`1.88σ`, $p_{\rm Hot} = 0.220$, 81.8th pct., `fracflux = 0.99962`).
     - `V2_unTimely_W2`: `(-23.70, -15.78) ± (17.92, 20.15) mas` (`1.87σ`, $p_{\rm Hot} = 0.231$, 85.0th pct., `fracflux = 0.99965`).
     - Internal `(W2 - W1) = (-5.50, -18.26) mas` (within `1σ` of control RMS `(20.7, 17.0) mas`).
     - **Diagnostic Explanation of the `crowdsource` Westward Fluctuation:** Both `unTimely` (`-18.2 / -23.7 mas`, driven by a `+34.9 mas` `FWD=1` minus `FWD=0` swing: `FWD=0` mean `-45.1 mas` vs `FWD=1` mean `-10.2 mas`) and `unWISE_2019` (`-24.5 / -16.4 mas`) run the exact same `crowdsource` fitter on resampled `2.75"` unWISE coadds, which exhibits a `24–41 mas` 1-pixel phase bias and `20–31 mas` scan-reversal scatter on clean controls. Because native-frame NEOWISE-R L1b has $2.2\times$ tighter RA precision ($\sigma_{\alpha^*} = 4.81\,\mathrm{mas}$), a genuine `-18 mas` astrophysical offset would appear at `3.75σ` in L1b instead of `-0.41σ` (`-1.99 mas`), confirming the `1.88σ` `unTimely` fluctuation is a `crowdsource` coadd systematic.

---

## 2. Blind Control Calibration, Systematics & Positive-Control Validation

![Control Calibration, Pixel-Phase Physics, 2D Validation, and Neighbor Blending](figures/fig1_controls_calibration_and_positives.png)

### 2.1 Key Instrumental & Astrometric Findings (Strictly Control-Derived)
1. **Barycentric Parallax Mandatory ($\pm 12.6\,\mathrm{mas}$):** Because WISE observes near $90^\circ$ solar elongation, every star sits near maximum parallax elongation with alternating sign every 6 months. Including exact barycentric Earth parallax reduces high-parallax control `dRA*` slope from $+1.0$ to $0.0$ and prevents spurious scan-reversal artifacts.
2. **NEOWISE-R L1b 2MASS-vs-Gaia Sky Gradient & Variance Budget:** Raw NEOWISE-R L1b shows a rock-steady `+2.36 mas/arcmin` (`+142 mas/deg`) `dDec` vs `RA` gradient across 2014–2024 (`2014–2017: +2.26`, `2017–2020: +2.51`, `2020–2024: +2.27 mas/arcmin`), reflecting static 2MASS zonal frame rotation relative to Gaia DR4. Removing `M1_lin_xy` collapses bright-control `dDec` MAD from `27.61` to `6.15 mas` (RMS `22.89 -> 9.02 mas`) and `dRA*` to `3.86 mas` MAD (`4.74 mas` RMS). Pass-level variance decomposition across 462 bright star-passes gives within-pass SEM `(16.9, 15.2) mas`, pass-to-pass RMS `(17.9, 16.4) mas`, lag-1 autocorrelation `(-0.011, -0.039)` (white across passes), expected 21-pass random SEM `(3.90, 3.57) mas`, and an empirical static star-to-star floor of `(2.7, 8.3) mas`. Post-plate LOO residuals show zero correlation with `BP-RP` ($p = 0.99, 0.60$), `pm_tot` ($p = 0.97, 0.48$), `xn` ($p = 0.84, 0.96$), or `yn` ($p = 0.88, 0.85$), and pass Shapiro-Wilk Gaussianity ($p = 0.39, 0.51$ on `W1 <= 12.5`).
3. **Official unTimely (`neo7`) `crowdsource` 1-Pixel Phase Bias:** On target-free `k5=1171` controls (confirmed identically on Stage 2a `k5=1174` controls, tile `1300p181`), `crowdsource` introduces a sinusoidal 1-pixel phase bias of `23.8 mas` (W1) and `19.5–41 mas` (W2) along `x_mod1` (Dec axis). Modeling per-epoch linear plate + 1st-harmonic pixel-phase strictly LOO yields bright floors (`W in [9.5, 12.6]`, `N = 20–22`) of **`(10.35, 11.07) mas` (W1)** and **`(17.92, 20.15) mas` (W2)**, with `corr(W1_dec, W2_dec) = +0.537` (`corr(W1_ra, W2_ra) = -0.024`).
4. **AllSky 2010 L1b Calibration Failure Mode (Documented):** Raw 2010 `allsky_4band` / `allsky_2band` carry a `+120 mas` frame offset relative to `neowiser_p1bs_psd` due to the older 2011 WCS pipeline; mixing them uncalibrated degrades precision. Independently calibrated `V0j_L1b_AllSky2010` yields `(16.2, 15.5) mas` floor (`(-18.63, +0.71) mas`, `1.17σ` on target).
5. **16" SE Neighbor (`660995879171405952`) & Proper-Motion Blending Audit:** Static CatWISE2020 measures the 16" SE neighbor at $W1 = 15.529 \pm 0.021$ ($\Delta W1 = +4.434$, flux ratio `1.68%`), $W2 = 15.978 \pm 0.071$ ($\Delta W2 = +5.032$, `0.97%`). Across 17 controls with Gaia neighbors at `10"–25"`, directional residuals show strong pull inside `10.0"–12.5"` (`med par = +21.3 mas`, `< 2.0` WISE FWHM) but drop to consistent-with-zero beyond `12.5"` (`+0.55 mas` in `12.5"–18.0"`, `-2.55 mas` in `18.0"–25.0"`). On EPIC 211904757, `303/303` raw L1b rows have `nb == 1`, unTimely `fracflux = 0.9996`, and the 10-year linear NEOWISE-R drift vs Gaia is `(-0.80 ± 1.07, +1.24 ± 1.05) mas/yr` (`-1.45 mas/yr` parallel to `PA = 157°`), proving **zero proper-motion blending contamination**.

### 2.2 Blind Positive-Control Validation (Same-Field Gaia Binaries)
| Gaia DR4 `source_id` | Sep (`"`) | $\Delta G$ | True PA | NEOWISE-R L1b $(\Delta\alpha^*, \Delta\delta)$ [mas] | L1b Amp [mas] | L1b PA | CatWISE2020 Amp / PA | Interpretation |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `659494191103169408` (`EPIC 211901735`) | 0.28 | +0.42 | 48.0° | `(+114.1, +86.4)` | **143.2** (`~20σ`) | **52.9°** (`+4.9°`) | 150.5 mas / 45.3° | Clean unresolved photocenter pull |
| `660991927801348480` | 0.45 | +1.69 | 39.2° | `(+88.8, +93.2)` | **128.8** (`~18σ`) | **43.6°** (`+4.4°`) | 118.0 mas / 41.6° | Clean unresolved photocenter pull |
| `659487181715908992` | 0.61 | **+4.44** | 138.4° | `(+68.1, -85.3)` | **109.1** (`~14σ`) | **141.4°** (`+3.0°`) | 70.8 mas / 152.3° | **Red companion directly recovered!** |
| `660995230632845184` | 1.69 | **+3.76** | 240.3° | `(-173.2, -98.1)` | **199.1** (`~28σ`) | **240.5°** (`+0.2°`) | 208.5 mas / 246.3° | **Confirms full pull out to 1.7"!** |
| `659491300587864576` | 1.94 | +7.71 | 347.8° | `(-5.6, +11.8)` | 13.1 (`~1.6σ`) | 334.5° (`-13.3°`) | 18.4 mas / 311.5° | Faint companion at detection threshold |

---

## 3. EPIC 211904757 Time Series & Complete 15-Variant Sensitivity Matrix

![Target Multi-Epoch Time Series and 15-Variant Sensitivity Matrix](figures/fig2_target_timeseries_and_sensitivity.png)

| Variant | $N_{\rm cal}$ | $\Delta\alpha^*$ [mas] | $\Delta\delta$ [mas] | $\sigma(\alpha^*, \delta)$ [mas] | $\rho$ | Mahal. | $p_{\rm Hot}$ | Ctrl Pct |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`V0_L1b_primary` (Frozen Primary)** | **22** | **-1.99** | **-2.21** | **(4.81, 9.16)** | **-0.168** | **0.52$\sigma$** | **0.881** | **27.3%** |
| `V0_L1b_primary_boot84` (Conservative) | 22 | -1.99 | -2.21 | (5.38, 10.50) | -0.168 | 0.46$\sigma$ | 0.905 | 27.3% |
| `V0b_L1b_W1le12p5` (Bright-only plate) | 26 | -2.74 | -1.07 | (6.34, 9.74) | +0.046 | 0.44$\sigma$ | 0.911 | 11.5% |
| `V0c_L1b_quad` (Quadratic sky plate) | 22 | -1.90 | -5.21 | (6.21, 9.71) | +0.076 | 0.60$\sigma$ | 0.847 | 36.4% |
| `V0d_L1b_w1mag` (`+ W1` magnitude term) | 22 | -3.49 | -0.60 | (4.74, 9.45) | -0.113 | 0.75$\sigma$ | 0.770 | 36.4% |
| `V0e_L1b_bprp` (`+ BP-RP` color term) | 22 | -2.02 | -3.89 | (5.18, 9.54) | -0.217 | 0.64$\sigma$ | 0.827 | 36.4% |
| `V0g_L1b_per_frame` (Shared-frame LOO) | 22 | +1.56 | -2.14 | (5.82, 9.29) | -0.336 | 0.31$\sigma$ | 0.957 | 9.1% |
| `V0h_L1b_Spring_only` / `V0i_L1b_Fall_only` | 22 | -7.14 / +2.81 | -8.68 / +4.10 | (6.69, 10.57) / (5.99, 8.94) | -0.34 / +0.06 | 1.65 / 0.64$\sigma$ | 0.299 / 0.826 | 68 / 27% |
| `V0j_L1b_AllSky2010` (2010 cryo/post-cryo) | 22 | -18.63 | +0.71 | (16.21, 15.52) | -0.228 | 1.17$\sigma$ | 0.534 | 59.1% |
| **`V1_unTimely_W1` (`neo7` W1-only, 16 ep)** | **22** | **-18.20** | **+2.47** | **(10.35, 11.07)** | **-0.466** | **1.88$\sigma$** | **0.220** | **81.8%** |
| **`V2_unTimely_W2` (`neo7` W2-only, 16 ep)** | **20** | **-23.70** | **-15.78** | **(17.92, 20.15)** | **-0.344** | **1.87$\sigma$** | **0.231** | **85.0%** |
| **`V3_CatWISE2020` (`ra_pm, dec_pm`, MJD 57170)** | **22** | **-4.13** | **-1.20** | **(11.49, 11.58)** | **+0.098** | **0.37$\sigma$** | **0.939** | **4.5%** |
| `V4_unWISE2019_W1` / `V5_unWISE2019_W2` | 27/26 | -24.51 / -16.42 | -27.84 / -42.41 | (17.97, 19.96) / (18.05, 24.12) | -0.12 / +0.08 | 2.08 / 1.92$\sigma$ | 0.155 / 0.202 | 89 / 77% |

---

## 4. Signal-Injection Response, Gaia Absorption & Comparison vs UKIRT/Gaia

![WISE L1b Cool-Companion Sensitivity vs UKIRT irpos211 and wfcam211](figures/fig3_cool_companion_power_vs_ukirt.png)

- **WISE 2D Profile-Fit Injection Response (`./wise211/results/wise_psf_injection_response_grid.csv`):** Averaging over sub-pixel dithers with `+` and `-` injections on a Moffat (`beta = 2.5`, `FWHM = 6.10"` W1 / `6.40"` W2, `fitr = 1.25 FWHM`) confirms nearly unity pull efficiency across the entire target range: $\eta_+ = 0.999$ (`0.15"`), `0.995` (`0.50"`), `0.990` (`0.70"`), `0.982` (`1.00"`), and `0.968` (`1.35"`), with `+`/`-` asymmetry $\le 0.014$.
- **Joint W1+W2 Band Weighting & Gaia DR4 Absorption:** Blind matched M-dwarf controls predict NEOWISE-R L1b Fisher weighting `f_W1 = 0.706, f_W2 = 0.294` (target's own median SNRs `58.6 / 46.1` give `0.640 / 0.360`, shifting predictions by $< 1.5\%$ — even higher in favor of W2!). Exact 47-transit Gaia DR4 absorption $\mathbf{A}_{W|G}$ (`2x47` matrix from `./astrom211/results/target_transits.csv`) reduces net shifts by `< 0.5 mas` for $\Delta G \ge 5.0$ under `G_al_ac_window` (and `< 3 mas` even under worst-case `G_unres_phot`).

### Head-to-Head 5 Gyr Cool/Ultracool Companion Power (`./ultra211` Contrasts, Exact $3\sigma$ Hotelling $d^2_{\rm crit}=17.66$)

| $M_2$ ($M_\odot$) | $\Delta G$ | $\Delta K_s$ | $\Delta W1 / \Delta W2$ | Sep (`"`) | Shift [mas] | L1b SNR | **WISE $P_{3\sigma}$ (E–W / `b84`)** | Signed $\Delta\chi^2_{\rm L1b}$ | UKIRT `irpos211` Q2 | UKIRT `wfcam211` cons. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.100` | 3.96 | 2.67 | 2.60 / 2.50 | `0.50 / 1.00` | 42.7 / 84.6 | 7.0 / 13.9 | **94% / 100%** (88% / 100%) | `[+19..+88]` / `[+82..+335]` | 79% / 54% | 1.3% / 98% |
| `0.090` | 4.85 | 3.07 | 2.97 / 2.87 | `0.50 / 0.70` | 31.1 / 43.4 | 5.1 / 7.1 | **74% / 95%** (62% / 89%) | `[+9.6..+49]` / `[+20..+92]` | 28% / 37% | 0.0% / 29% |
| `0.085` | 5.36 | 3.34 | 3.19 / 3.07 | `0.70 / 1.00` | 36.0 / 51.0 | 5.9 / 8.4 | **85% / 99%** (76% / 96%) | `[+13..+65]` / `[+28..+126]` | 13% / 4.2% | 12% / 74% |
| **`0.080`** | **6.33** | **3.84** | **3.60 / 3.48** | **`0.70 / 1.00 / 1.35`** | **25.1 / 35.5 / 47.3** | **4.1 / 5.8 / 7.8** | **52% / 84% / 98%** (88–100% E–W; 38/75/93% `b84`) | **`[+6..+33]` / `[+13..+63]` / `[+24..+109]`** | **1.4% / 0.5% / 0.1%** | **0.3% / 23% / 76%** |
| **`0.076`** | **7.34** | **4.45** | **4.06 / 3.92** | **`1.00 / 1.35`** | **23.8 / 31.6** | **3.9 / 5.2** | **46% / 75%** (82 / 100% E–W; 33 / 64% `b84`) | **`[+5.3..+30]` / `[+10..+51]`** | **< 0.1%** | **0.4% / 11%** |
| **`0.075`** | **7.97** | **4.78** | **4.24 / 4.06** | **`1.00 / 1.35`** | **20.4 / 27.1** | **3.4 / 4.5** | **29% / 61%** (59 / 95% E–W; 19 / 47% `b84`) | **`[+3.7..+22]` / `[+7.1..+38]`** | **< 0.1%** | **0.1% / 2.3%** |
| `0.074` | 8.46 | 5.16 | 4.50 / 4.29 | `1.35` | 21.7 | 3.6 | **35%** (68% E–W; 24% `b84`) | `[+4.2..+25]` | < 0.1% | 0.0% |
| `0.072` | 9.33 | 5.99 | 5.28 / 4.89 | `1.35` | 11.3 | 1.9 | 2.1% (4.8% E–W) | `[+0.8..+7.8]` | — | 0.0% |

---

## 5. Joint Orbital Modeling Interface, Non-Double-Counting & Explicit Limitations

- **Joint Orbital Modeling Bundle:** Load [`./wise211/results/wise_orbital_modeling_bundle.json`](results/wise_orbital_modeling_bundle.json), [`./wise211/results/wise_pa_response_and_exclusion_grid.csv`](results/wise_pa_response_and_exclusion_grid.csv), and [`./wise211/results/wise_physical_cool_blend_power.csv`](results/wise_physical_cool_blend_power.csv).
- **Mandatory Non-Double-Counting Rule:** Because NEOWISE-R L1b, unTimely W1/W2, and CatWISE2020 share WISE photons (control cross-correlation `r_Dec(L1b, CatWISE) = +0.561`, `r_Dec(W1, W2) = +0.479`), **downstream syntheses must use ONLY ONE WISE likelihood** (recommended primary: `V0_L1b_primary` at `2019.224 TCB`; or `unTimely 4D` when separate W1/W2 chromatic leverage is required), **never their product**. Because WISE photons are independent of UKIRT (`./wfcam211`, `./irpos211`) and Gaia (`./astrom211`), `V0_L1b_primary` combines cleanly with UKIRT (accounting for shared static Gaia DR4 reference position via the exported `2x47` absorption matrix $\mathbf{A}_{W|G}$).
- **Explicit Data Reuse & Limitations:**
  1. **Reused Read-Only Inputs:** Static Gaia DR4 parameters & 47-transit scan design (`./astrom211`), static 30' Gaia DR4 field & NSS flags (`./long211`), calibrated 5 Gyr UCD contrasts (`./ultra211`), comparison tables (`./irpos211`, `./wfcam211`), and pre-existing static AllWISE magnitudes in `./sed211/data/target_static_vizier.json` (documented prior exposure; unused in multi-epoch calibration).
  2. **Anisotropic Declination Floor (`9.16 mas` vs `4.81 mas` in RA):** Driven by static star-to-star Dec residuals (including retained bright control `659489518178180864` at `-24.4 mas` with zero outlier dropping); sensitivity is therefore ~1.9x stronger along E–W (`PA = 90°/270°`) than N–S (`PA = 0°/180°`), fully encoded in our 2D covariance.
  3. **Inner Separation & Substellar Limits:** Inside `0.15"–0.35"`, photocenter shifts for $\Delta K_s \ge 3.5$ fall below `12 mas` (`< 2σ`, where Gaia DR4 `astrom211` dominates out to ~`15–20 au` = `0.20"–0.25"`). Below $M_2 \le 0.072\,M_\odot$ ($\Delta K_s \ge 6.0, \Delta G \ge 9.3$), WISE L1b is honestly noninformative.
  4. **UnTimely `crowdsource` Floor:** UnTimely W1/W2 suffers from 1-pixel phase bias (`24–41 mas`) and larger scan-reversal scatter (`20–31 mas`), limiting standalone band-separated floors to `(10.4, 11.1) mas` (W1) and `(17.9, 20.2) mas` (W2).
- **Governance, Scripts & Provenance (`./wise211`):** [`PROTOCOL.md`](PROTOCOL.md), [`protocol.lock.json`](protocol.lock.json), [`MANIFEST.json`](MANIFEST.json), [`scripts/wise_astrom_core.py`](scripts/wise_astrom_core.py), [`scripts/01a_acquire_catwise_unwise_untimely_blind.py`](scripts/01a_acquire_catwise_unwise_untimely_blind.py), [`scripts/01b_acquire_l1b_controls_blind.py`](scripts/01b_acquire_l1b_controls_blind.py), [`scripts/02_calibrate_and_audit_controls_blind.py`](scripts/02_calibrate_and_audit_controls_blind.py), [`scripts/03a_stage2a_untimely_controls_k5_1174.py`](scripts/03a_stage2a_untimely_controls_k5_1174.py), [`scripts/03b_stage2b_unblind_target.py`](scripts/03b_stage2b_unblind_target.py), [`scripts/04_injection_gaia_absorption_and_comparison.py`](scripts/04_injection_gaia_absorption_and_comparison.py), [`scripts/05_make_figures_and_manifest.py`](scripts/05_make_figures_and_manifest.py).
