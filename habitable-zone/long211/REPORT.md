# Independent Long-Baseline Astrometric Epoch Prediction Test: CFHT 2007.86 & UKIRT 2016.06 vs. Gaia DR4 for EPIC 211904757 / TIC 175264879

**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472`  
**Gaia DR4 6p Reference (ICRS, J2017.5 TCB):** $\alpha_0 = 130.1467108207^\circ$, $\delta_0 = +18.7964923020^\circ$, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$ ($d = 79.43\,\mathrm{pc}$), $\mu_{\alpha^*} = +48.27844 \pm 0.01130\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.23222 \pm 0.00727\,\mathrm{mas\,yr^{-1}}$, $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, `ruwe = 0.9810`, $v_r^{\rm astro} = -63.18\,\mathrm{km\,s^{-1}}$  
**Pre-Measurement Protocol Lock:** [`PROTOCOL.md`](PROTOCOL.md) locked in [`protocol.lock.json`](protocol.lock.json) (`SHA-256 = 16444de63a3df4ef1c51ca2286c923599459b15526229ab76491701ff09b54ce`) prior to measuring the target's astrometric position or Gaia DR4 residual.  
**Epistemic Status & Scope:** Independent astrometric characterization of archival images already inspected in prior direct-imaging/PSF analyses (`./image211/`, `./src/epic211_cfht.py`). Uses only static images, static Gaia DR4 `GaiaSource`/`Non-single_stars` catalogs, and existing Gaia DR4 astrometry diagnostics for joint covariance. No light curves, epoch photometry, RVs, or spectra accessed; **no standalone planet validation or discovery claim is made**.

---

## 1. Executive Summary

1. **CFHT MegaPrime 2007.86 (`955441` + `955442`, $i.\mathrm{MP9702}$, $\Delta t = -9.6422\,\mathrm{yr}$ from J2017.5 TCB) Supports a Calibrated Independent Astrometric Epoch Prediction Test:**
   - Using two dithered $5.1\,\mathrm{s}$ CCD03 parent cutouts ($6.5' \times 8.6'$) tied strictly to clean, isolated, non-NSS Gaia DR4 field stars ($N = 42$ in `955441`, $N = 41$ in `955442`, $N_{\rm common} = 37$ strict leave-one-out controls including **$N = 12$ color-matched red M-dwarf controls** with $G_{\rm BP}-G_{\rm RP} \in [1.94, 2.71]$), our frozen out-of-sample empirical-PSF centroiding + cubic distortion + 2D linear color Huber-WLS model achieves **$(4.51, 4.06)\,\mathrm{mas}$ 2-frame LOO RMS** ($\mathrm{MAD} = (5.11, 4.09)\,\mathrm{mas}$).
   - **Calibrated EPIC 211904757 Offset at Epoch `2007.857773` TCB (`obs − Gaia DR4 6p`):**
     $$\Delta\alpha^* = +3.50 \pm 4.01\,\mathrm{mas}, \qquad \Delta\delta = +0.74 \pm 3.80\,\mathrm{mas}, \qquad \rho = +0.144$$
     - 2D Mahalanobis $d^2 = 0.765$ (**$0.87\sigma$**, $p = 0.682$, **29.7th percentile** of the 37 strict-LOO field controls).
     - Conservative bootstrap-p84 floor uncertainty: $(4.17, 3.95)\,\mathrm{mas}$ ($0.84\sigma$, $p = 0.702$).
     - Consistent across both individual frames (`955441`: $+8.13 \pm 5.52, -0.20 \pm 5.25\,\mathrm{mas}$; `955442`: $-5.18 \pm 6.33, +5.84 \pm 6.17\,\mathrm{mas}$) and across all 10 pre-registered color-calibrated sensitivity variants ($\Delta\alpha^* \in [-1.27, +3.66]\,\mathrm{mas}$, $\Delta\delta \in [-0.11, +2.36]\,\mathrm{mas}$, $0.31\text{--}1.19\sigma$, $p \in [0.49, 0.95]$).
   - **Critical Physical Systematics Quantified:**
     - **Parallax:** At `2007.8578` TCB, Earth is near quadrature relative to Cancer/Praesepe, yielding parallax factors $(f_{\alpha^*}, f_\delta) = (+0.94620, -0.24956)$ and a **$(+11.913, -3.142)\,\mathrm{mas}$** apparent shift for EPIC 211904757.
     - **2D Chromatic Photocenter Bias (DCR + Lateral Color):** Measured independently in both frames (`955441`: $+4.62 \pm 1.22\,\mathrm{mas/mag}$ East, $-0.11 \pm 1.29$ North; `955442`: $+7.45 \pm 1.68$ East, $-2.16 \pm 1.51$ North; combined $+5.60 \pm 0.98$ East, $-0.98 \pm 0.98$ North — aligned within **$1.8^\circ$** of the exact Mauna Kea anti-zenith atmospheric DCR direction at $\mathrm{PA} = 98.1^\circ$, $\sec z = 1.235$). Omitting the 2D color term biases EPIC 211904757 ($G_{\rm BP}-G_{\rm RP} = 2.404$) East by $+7.63\,\mathrm{mas}$ to $+11.13 \pm 6.35\,\mathrm{mas}$ ($1.75\sigma$).
     - **Optical Distortion & Error Budget:** MegaPrime CCD03 sits $0.46^\circ$ off-axis; linear WCS leaves $\sim 100\text{--}200\,\mathrm{mas}$ LOO residuals, collapsing to $4.1\text{--}4.5\,\mathrm{mas}$ with a cubic polynomial. The calibrated 2-frame error budget is dominated by short-exposure ($5.1\,\mathrm{s}$) uncorrelated atmospheric differential image motion ($\sim 6.3\,\mathrm{mas}$ per frame; frame-to-frame LOO correlation $\rho_{12} = (-0.038, +0.016)$), yielding a calibrated 2-frame empirical floor of $(3.41, 3.21)\,\mathrm{mas}$ plus $(2.1, 2.0)\,\mathrm{mas}$ plate/color-model covariance, vs. $0.3\,\mathrm{mas}$ photon centroiding and $0.12\,\mathrm{mas}$ Gaia DR4 propagation uncertainty.

2. **ExoFOP UKIRT WFCAM 2016.06 Cutout (`211904757I-kc20160122.fits`) Does NOT Support a Calibrated Independent Astrometric Test:**
   - The $90.8'' \times 90.8''$ cutout carries a **$296.10''$ `CRPIX` WCS corruption** (invalidating both absolute WCS and the ZPN `PV2_3 = -60` radial distortion center), has no public parent tile on WSA (public releases end at UKIDSS DR8, 2010), and contains **only 3 non-target Gaia DR4 stars** (one $G=14.48$ star clipped $5.8\,\mathrm{pix}$ from the frame edge, one $G=17.82$ star, and one $G=20.90$ detection at $\mathrm{SNR}=10.6$ without `bp_rp` and $52\text{--}61\,\mathrm{mas}$ centroid noise).
   - Pairwise NE–SE separation differs from the header linear CD matrix by $+449.3\,\mathrm{mas}$ ($+0.78\%$ ZPN scale distortion), leaving **zero degrees of freedom** for an independent affine/distortion fit, zero LOO error floor, and zero color controls. Moreover, its epoch (`2016.0574` TCB, $\Delta t = -1.443\,\mathrm{yr}$) lies inside Gaia DR4's 2014.90–2019.93 baseline, providing negligible long-baseline lever arm.

3. **Full Joint Covariance & Honest Power Assessment (Caveat: Underpowered Incrementally Over Gaia DR4 Epoch Astrometry):**
   - We export the exact $2\times2$ CFHT covariance $\mathbf{\Sigma}_C$, total residual covariance $\mathbf{\Sigma}_d = \mathbf{\Sigma}_C + \mathbf{X}_C \mathbf{\Sigma}_{\beta,G} \mathbf{X}_C^T$, design matrix $\mathbf{X}_C$, and $2\times47$ Gaia-absorption projection matrix $\mathbf{A}_{C|G}$ ([`results/joint_covariance_bundle.json`](results/joint_covariance_bundle.json), [`results/joint_covariance_matrices.npz`](results/joint_covariance_matrices.npz)), verifying exact Schur-complement joint likelihood-ratio factorization to $2.7 \times 10^{-11}$.
   - **Standalone against static Gaia DR4 6p**, CFHT 2007.86 places an independent $3\sigma$ proper-motion-anomaly ceiling of $1.21\,\mathrm{mas\,yr^{-1}}$ over $9.64\,\mathrm{yr}$ (independently excluding $47.5\%$ / $42.7\%$ of luminous and $88.0\%$ / $86.9\%$ of dark simulated companions at $2\text{--}5\,\mathrm{au}$ / $5\text{--}15\,\mathrm{au}$).
   - **Incrementally on top of Gaia DR4's 5.03-yr epoch astrometry (`./astrom211/`)**, CFHT 2007.86 is **underpowered** for smooth orbital curvature: its equivalent $1\sigma$ acceleration precision ($0.0840\,\mathrm{mas\,yr^{-2}}$) is **$5.3\times$ noisier** than Gaia DR4's 47-transit epoch acceleration precision ($0.0184, 0.0133\,\mathrm{mas\,yr^{-2}}$), adding only $+0.56\%$ ($5\text{--}15\,\mathrm{au}$) and $+0.18\%$ ($15\text{--}50\,\mathrm{au}$) to pure dynamical $3\sigma$ companion exclusion ($+0.74\%$ for dark companions at $15\text{--}50\,\mathrm{au}$).

---

## 2. Astrometric Conventions, Timing, Parallax & Propagation Verification

| Parameter | CFHT `955441` (`ccd03`) | CFHT `955442` (`ccd03`) | UKIRT `211904757I` |
| :--- | :---: | :---: | :---: |
| Filter / Detector | `i.MP9702` / MegaCam CCD03 | `i.MP9702` / MegaCam CCD03 | `K` / WFCAM Cam 3 |
| Cutout Shape / Active FOV | $2110 \times 2777$ ($6.3' \times 8.6'$) | $2112 \times 2654$ ($6.3' \times 8.2'$) | $450 \times 450$ ($90.8'' \times 90.8''$) |
| `MJD-OBS` (UTC) / `EXPTIME` | `54414.5503018` / `5.10 s` | `54414.5509221` / `5.10 s` | `57409.453403` / `5.0 s` ($2\times4$ stack) |
| Mid-Exposure Epoch (`Jyear TCB`) | `2007.857772` | `2007.857774` | `2016.057370` |
| $\Delta t$ from Gaia DR4 `J2017.5 TCB` | `-9.642228 yr` | `-9.642226 yr` | `-1.442630 yr` |
| Parallax Factors $(f_{\alpha^*}, f_\delta)$ | `(+0.94620, -0.24956)` | `(+0.94620, -0.24956)` | `(+0.10512, -0.01983)` |
| Target Parallax Shift $(\Delta\alpha^*_\varpi, \Delta\delta_\varpi)$ | `(+11.913, -3.142) mas` | `(+11.913, -3.142) mas` | `(+1.324, -0.250) mas` |
| Zenith Distance $z$ / $\sec z$ | $35.97^\circ$ / `1.2356` | $35.76^\circ$ / `1.2323` | $1.49^\circ$ / `1.0003` |
| Zenith PA (E of N) / Anti-Zenith Vector | $278.10^\circ$ / `(+0.990, -0.141)` | $278.07^\circ$ / `(+0.990, -0.140)` | $313.82^\circ$ / `(+0.722, -0.692)` |
| Ambient Met. ($P, T, \mathrm{RH}$) | `616.1 mb, 1.56°C, 7.4%` | `616.1 mb, 1.55°C, 7.4%` | `616.8 mb, 3.2°C, 21.4%` |

- **Timing Note:** CFHT primary headers list `MJDEND` ~52.5 s after `MJD-OBS`, which includes ~47 s detector readout; `EXPTIME = EXPMEAS = 5.10 s` is the measured shutter duration, so mid-exposure is `MJD-OBS + 0.5 * EXPTIME / 86400.0` converted rigorously from `UTC` to `TCB`.
- **Parallax Sign Verification:** Our barycentric Earth parallax projection $\Delta\mathbf{u} = -\varpi\,\mathbf{r}_\oplus(t)$ was cross-checked directly against Gaia DR4's `parallax_factor_al` across all 47 transits in `./astrom211/results/target_transits.csv`, yielding $r = 0.999999$ and median Gaia-L2/Earth ratio $= 1.0105$ (matching L2's $+1.0\%$ heliocentric distance).
- **3D Propagation & Higher-Order Astrometric Effects:** All stars are propagated from Gaia DR4 `J2017.5 TCB` with full spherical proper motion, radial-velocity perspective acceleration (`rv_used_in_astrometry` falling back to `radial_velocity`, else $0$), and annual parallax into a gnomonic tangent plane centered at EPIC 211904757's J2017.5 ICRS coordinates ($+\xi =$ East, $+\eta =$ North). Differential annual aberration across $4'$ is $24.1\,\mathrm{mas}$ linear (absorbed identically into the plate scale) with a quadratic residual of only $0.014\,\mathrm{mas}$; differential solar light deflection is $< 0.001\,\mathrm{mas}$.

---

## 3. CFHT 2007.86 Field Calibration, Distortion, 2D Chromatic Bias & Blind LOO Controls

We retrieved the complete static Gaia DR4 `GaiaSource` catalog (1,388 sources in a $30'\times30'$ box from ESA CDN `region=1021`) and cross-matched all 9 Gaia DR4 `Non-single_stars` tables (flagging 71 known binary/accelerating/resolved-pair field stars). Applying the frozen selection cuts (`PROTOCOL.md` §4: CCD03 interior avoiding 32-pix overscan, 5p/6p solution, non-NSS, `ruwe < 1.25`, `blended == 0`, `ipd_frac_multi_peak == 0`, `AEN < 0.5 mas`, propagated Gaia error `< 3 mas`, nearest Gaia neighbor `> 4"`, unsaturated `< 55 kADU`, peak `SNR >= 40`, Moffat FWHM $\in [1.8, 4.5]\,\mathrm{pix}$) yields **$N = 42$** (`955441`) and **$N = 41$** (`955442`) clean reference stars, with **$N_{\rm common} = 37$** clean controls present in both dithered frames — bracketing EPIC 211904757 in all four detector quadrants (`NE=3, NW=22, SE=5, SW=12` in `955441`) and spanning $G_{\rm BP}-G_{\rm RP} \in [0.60, 2.71]$ (including **$N = 12$ red M-dwarf controls** with $G_{\rm BP}-G_{\rm RP} \ge 1.9$).

![CFHT CCD03 Geometry and 2D Chromatic Shift](figures/fig1_cfht_distortion_and_dcr.png)

### 3.1 Optical Distortion & 2D Chromatic Shift (DCR + Lateral Color)

- **Optical Distortion:** The Elixir `ccd03` header supplies only a linear `RA---TAN` WCS (`CRPIX = (-1025.5, 9653.2)`, $0.46^\circ$ from the MegaCam optical axis) with zero distortion polynomials. On non-target stars, linear (`deg=1`) plate fits leave $(91, 198)\,\mathrm{mas}$ LOO MAD; quadratic (`deg=2`) drops residuals to $(4.9, 7.0)\,\mathrm{mas}$, and the frozen cubic (`deg=3`) + 2D color model achieves $(5.11, 4.09)\,\mathrm{mas}$ MAD and **$(4.51, 4.06)\,\mathrm{mas}$ RMS** across 37 strict drop-one LOO controls.
- **2D Chromatic Photocenter Bias:** Fitting a free linear color vector $(c_\xi, c_\eta)\cdot((G_{\rm BP}-G_{\rm RP}) - 1.5)$ detects a strong chromatic shift independently in both exposures:
  - `955441`: apparent detector shift $+4.62 \pm 1.22\,\mathrm{mas/mag}$ East ($3.79\sigma$), $-0.11 \pm 1.29\,\mathrm{mas/mag}$ North ($0.09\sigma$).
  - `955442`: apparent detector shift $+7.45 \pm 1.68\,\mathrm{mas/mag}$ East ($4.43\sigma$), $-2.16 \pm 1.51\,\mathrm{mas/mag}$ North ($1.43\sigma$).
  - Combined inverse-variance slope: **$+5.60 \pm 0.98\,\mathrm{mas/mag}$ East, $-0.98 \pm 0.98\,\mathrm{mas/mag}$ North** ($5.7\sigma$ in RA). Its position angle ($\mathrm{PA} = 99.9^\circ$) matches the exact Mauna Kea anti-zenith atmospheric DCR direction ($\mathrm{PA} = 98.1^\circ$) within **$1.8^\circ$**, and its amplitude corresponds to $\sim 8.5\,\mathrm{nm/mag}$ effective-wavelength reddening across `i.MP9702` under Edlén dry-air refractivity ($0.66\,\mathrm{mas/nm}$ at $P=616.1\,\mathrm{mb}, T=1.56^\circ\mathrm{C}, \tan z = 0.726$), with any sub-mas optical lateral chromatic aberration absorbed into the same 2D vector.
- **Amplifier Seam & Systematics Audit:** Testing a step across the CCD03 dual-amplifier boundary (`x = 1056`, `GAINA = 1.5555`, `GAINB = 1.6539`) yields consistent target offsets (`var06`: $+3.66, -0.03\,\mathrm{mas}$). Across the 37 strict-LOO controls, Spearman rank correlations of calibrated residuals against $G$, $G_{\rm BP}-G_{\rm RP}$, $\varpi$, $x$, $y$, and sub-pixel phases all yield $p \in [0.065, 0.968]$ (zero significant trends).

### 3.2 Empirical Error Floor, Repeatability, Normality & Color-Matched Controls

- **Frame-to-Frame Decomposition:** Between `955441` and `955442` (separated by $53.6\,\mathrm{s}$ and dithered by $(118, 122)\,\mathrm{pix}$), the per-frame difference divided by $\sqrt{2}$ has RMS $(6.73, 5.94)\,\mathrm{mas}$, while the frame-to-frame Pearson correlation of LOO residuals is $\rho_{12} = (-0.038, +0.016)$ — confirming that short-exposure ($5.1\,\mathrm{s}$) uncorrelated atmospheric differential image motion dominates single-frame scatter and averages down cleanly as $1/\sqrt{2}$ across the pair.
- **Calibrated $2\times2$ Empirical Floor:** Matching the median 2D Mahalanobis $d^2$ of the 37 strict-LOO controls to $2\ln 2 = 1.3863$ yields a 2-frame systematic floor of **$(3.41, 3.21)\,\mathrm{mas}$ ($\rho = -0.004$)** (conservative p84 bootstrap floor: $(3.60, 3.39)\,\mathrm{mas}$). With this floor:
  - Empirical mean $d^2 = 2.026$ (exact $\chi^2_2$ mean $= 2.000$), fraction $> \chi^2_{2,95\%} = 2/37 = 5.4\%$ (nominal $5.0\%$).
  - Shapiro-Wilk normality of standardized 1D LOO residuals: $W = 0.9855, p = 0.902$ ($\Delta\alpha^*$) and $W = 0.9855, p = 0.901$ ($\Delta\delta$).
  - Independent cross-check from explicit per-frame covariance decomposition $(\mathbf{\Sigma}_1, \mathbf{\Sigma}_2, \mathbf{\Sigma}_{12})$ gives target uncertainty $(4.07, 3.77)\,\mathrm{mas}$ vs. direct 2-frame calibration $(4.01, 3.80)\,\mathrm{mas}$ (agreement within $1.5\%$).
- **Color-Matched Red M-Dwarf Controls ($G_{\rm BP}-G_{\rm RP} \ge 1.9$, $N = 12$):** Mean LOO residual $= (+1.36 \pm 1.08,\; +0.12 \pm 1.31)\,\mathrm{mas}$ (zero bias), $\mathrm{MAD} = (4.63, 4.20)\,\mathrm{mas}$, median $d^2 = 1.32$ — confirming red M dwarfs have no excess residual scatter or bias once calibrated.
- **Excluded NSS Field-Star Sanity Check:** Evaluating the two unsaturated Gaia DR4 NSS field stars on CCD03 (`659494191100863360` and `659494191103169408`, a blended close pair excluded from the reference frame) out-of-sample yields large, highly repeatable offsets in both frames: $(-92, -100)\,\mathrm{mas}$ / $(-85, -97)\,\mathrm{mas}$ and $(+123, +97)\,\mathrm{mas}$ / $(+130, +99)\,\mathrm{mas}$, demonstrating clean recovery of genuine photocenter offsets.

---

## 4. EPIC 211904757 Measured 2007.86 Position & Sensitivity Variants

At epoch `2007.857773` TCB ($\Delta t = -9.642227\,\mathrm{yr}$), EPIC 211904757 (`peak = 35,452 / 26,608 ADU`, unsaturated, Moffat $\mathrm{FWHM} = 0.432'' / 0.481''$) is predicted by the Gaia DR4 6p solution to lie at tangent-plane $(\xi, \eta)_{\rm Gaia6p} = (-453.60, +886.17)\,\mathrm{mas}$ relative to J2017.5 ICRS. Our frozen primary measurement (`EmpPSF` + `deg3_col_huber`) yields:

| Measurement / Variant | $N_{\rm comm}$ | LOO MAD $(\alpha^*, \delta)$ [mas] | $\Delta\alpha^*$ [mas] | $\Delta\delta$ [mas] | $\sigma(\alpha^*, \delta)$ [mas] | Mahalanobis ($\sigma$) | $p$-value ($\chi^2_2$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Primary (`EmpPSF`, `deg3+col`, Huber)** | **37** | **(5.11, 4.09)** | **+3.50** | **+0.74** | **(4.01, 3.80)** | **0.87$\sigma$** | **0.682** |
| *Primary (conservative p84 floor)* | *37* | *(5.11, 4.09)* | *+3.50* | *+0.74* | *(4.17, 3.95)* | *0.84$\sigma$* | *0.702* |
| *Frame `955441` alone* | *42* | *—* | *+8.13* | *-0.20* | *(5.52, 5.25)* | *1.47$\sigma$ (1D)* | *—* |
| *Frame `955442` alone* | *41* | *—* | *-5.18* | *+5.84* | *(6.33, 6.17)* | *1.34$\sigma$ (2D)* | *—* |
| `var01`: `Moffat2D` centroid | 37 | (5.47, 4.72) | +3.43 | +2.36 | (4.06, 3.85) | 1.08$\sigma$ | 0.56 |
| `var02`: `EllGauss2D` centroid | 37 | (4.50, 4.41) | +3.52 | +1.46 | (3.81, 3.48) | 0.98$\sigma$ | 0.62 |
| `var03`: `WinGauss` centroid | 37 | (5.87, 4.66) | +2.68 | +1.76 | (4.84, 4.78) | 0.74$\sigma$ | 0.76 |
| `var04`: Quadratic (`deg2+col`) | 37 | (4.89, 7.02) | -1.27 | +1.01 | (4.15, 6.16) | 0.34$\sigma$ | 0.94 |
| `var05`: Quartic (`deg4+col`) | 37 | (2.89, 4.88) | +1.14 | -0.11 | (3.23, 4.59) | 0.38$\sigma$ | 0.93 |
| `var06`: With Amp A/B step (`x=1056`) | 37 | (3.75, 4.42) | +3.66 | -0.03 | (3.88, 3.66) | 0.97$\sigma$ | 0.63 |
| `var07`: **No color term (DCR bias)** | 37 | (7.29, 4.30) | **+11.13** | -0.30 | (6.35, 4.25) | **1.75$\sigma$** | 0.22 |
| `var08`: Pure WLS (no Huber clipping) | 37 | (5.11, 4.09) | +3.50 | +0.74 | (4.01, 3.80) | 0.87$\sigma$ | 0.68 |
| `var09`: Expanded `SNR >= 25` pool | 43 | (5.18, 5.56) | -0.93 | +1.17 | (4.96, 4.29) | 0.31$\sigma$ | 0.95 |
| `var10`: Amp B stars only (`deg2+col`) | 14 | (2.70, 5.21) | +2.60 | +0.98 | (2.56, 6.25) | 1.19$\sigma$ | 0.49 |

![CFHT LOO Controls, Covariance Calibration, and Sensitivity Variants](figures/fig2_cfht_loo_controls_and_target.png)

---

## 5. UKIRT 2016.06 ExoFOP Cutout Forensic Astrometric Audit

Our quantitative audit ([`results/ukirt_audit.json`](results/ukirt_audit.json)) establishes that `211904757I-kc20160122.fits` **cannot** support a calibrated independent astrometric epoch prediction test:

1. **Corrupted WCS & Unavailable Parent Tile:** The FITS header `CRPIX = (6013.07, -1923.06)` places EPIC 211904757 at a sky coordinate offset by **$296.10''$** (`-294.20"` RA, `+33.44"` Dec) and invalidates the ZPN (`PV2_3 = -60`) radial distortion origin. Public WFCAM Science Archive (WSA) releases end at UKIDSS DR8 (2010), so the 2016 PI K2 follow-up parent frame (`w20160122_02084_sf_st.fit[3]`, project `U/15B/NA04`) is not publicly served.
2. **Severe Reference-Star Deficit (0 dof):** Inside the $90.8'' \times 90.8''$ cutout, only **3 non-target Gaia DR4 stars** exist:
   - `660995917827555584` (NE, $G = 14.48$, `SNR = 656.5`): sits just **$5.8\,\mathrm{pix}$** ($1.2''$) from the top cutout edge, clipping PSF wings and sky annulus.
   - `660995879171405952` (SE, $G = 17.82$, `SNR = 67.3`): only unclipped moderate-SNR non-target star (`7.0, 7.2 mas` formal Moffat error).
   - `660995673013644416` ($G = 20.90$, `SNR = 10.6`, `BP-RP = None`): faint detection with `(61.0, 52.1) mas` centroid error and `(5.64, 2.52) mas` Gaia propagation error.
3. **Uncalibratable Distortion & Lack of Lever Arm:** The NE–SE pairwise angular separation in Gaia DR4 ($57{,}773.7\,\mathrm{mas}$) exceeds the header linear CD matrix prediction ($57{,}324.4\,\mathrm{mas}$) by **$+449.3\,\mathrm{mas}$ ($+0.78\%$ ZPN radial scale distortion)**. Uncalibrated single-star shift transfers with the header CD matrix therefore disagree by $>300\,\mathrm{mas}$ (`(-18.2, -90.0)` mas from SE vs. `(+285.1, +242.2)` mas from NE); a 0-dof 2-star similarity fit yields `(-65.8, +42.7)` mas, and a 0-dof 3-star affine fit yields `(+36.9, -18.4)` mas with $(25.8, 29.5)\,\mathrm{mas}$ formal noise alone and zero LOO floor. Finally, epoch `2016.0574` TCB ($\Delta t = -1.443\,\mathrm{yr}$) lies squarely inside Gaia DR4's 2014.90–2019.93 epoch baseline.

---

## 6. Joint Gaia DR4 + CFHT Covariance & Honest Orbit-Propagation Power Assessment

### 6.1 Exact Joint Covariance Bundle for Simulated Orbits & Likelihood Ratios

Because CFHT 2007.86 measurement errors are independent of Gaia DR4 epoch astrometry, the observed 2D offset $\mathbf{d}_C = \mathbf{y}_C - \mathbf{X}_C \hat{\boldsymbol{\beta}}_G = (+3.50, +0.74)\,\mathrm{mas}$ is orthogonal to Gaia DR4's 6p residuals $\mathbf{r}_G$, with exact total covariance:
$$\mathbf{\Sigma}_d = \mathbf{\Sigma}_C + \mathbf{X}_C \mathbf{\Sigma}_{\beta,G} \mathbf{X}_C^T,$$
where:
- **CFHT-only measurement covariance** ($\mathrm{mas}^2$):
  $$\mathbf{\Sigma}_C = \begin{pmatrix} 16.0750 & 2.1920 \\ 2.1920 & 14.4089 \end{pmatrix} \quad (\sigma = 4.009,\, 3.796\,\mathrm{mas},\; \rho = +0.144), \qquad \mathbf{\Sigma}_C^{\rm cons} = \begin{pmatrix} 17.4027 & 2.1876 \\ 2.1876 & 15.5889 \end{pmatrix}.$$
- **Gaia DR4 6p propagated covariance** at `2007.8578` TCB: static `GaiaSource` gives $\sigma_{\rm Gaia} = (0.111, 0.067)\,\mathrm{mas}$; `astrom211`'s calibrated 47-transit design matrix ($\sigma_{\rm floor,Gaia} = 34.4\,\mu\mathrm{as}$) gives $\sigma_{\rm Gaia}^{\rm cal} = (0.126, 0.077)\,\mathrm{mas}$ — contributing $< 0.1\%$ of total variance.
- **Total joint residual covariance** ($\mathrm{mas}^2$):
  $$\mathbf{\Sigma}_d = \begin{pmatrix} 16.0910 & 2.1916 \\ 2.1916 & 14.4148 \end{pmatrix} \quad (\sigma = 4.011,\, 3.797\,\mathrm{mas},\; \rho = +0.144).$$

For any simulated companion orbit $\theta$ producing along-scan Gaia displacements $\mathbf{m}_G(\theta)$ (47 transits, $G$-band photocenter factor $f_{{\rm phot},G}$) and 2D CFHT displacement $\mathbf{m}_C(\theta)$ ($i$-band photocenter factor $f_{{\rm phot},i}$), the exact joint profiled likelihood ratio factorizes via the block-Schur identity (numerically verified to $2.68 \times 10^{-11}$ in [`results/joint_covariance_bundle.json`](results/joint_covariance_bundle.json)):
$$\mathbf{m}_{C|G}(\theta) = \mathbf{m}_C(\theta) - \mathbf{A}_{C|G}\,\mathbf{m}_G(\theta), \qquad \Delta\chi^2_{\rm joint}(\theta) = \Delta\chi^2_{\rm Gaia}(\theta) + \left(\mathbf{d}_C - \mathbf{m}_{C|G}(\theta)\right)^T \mathbf{\Sigma}_d^{-1} \left(\mathbf{d}_C - \mathbf{m}_{C|G}(\theta)\right) - \mathbf{d}_C^T \mathbf{\Sigma}_d^{-1} \mathbf{d}_C,$$
where $\mathbf{A}_{C|G} = \mathbf{X}_C (\mathbf{X}_G^T \mathbf{C}_G^{-1} \mathbf{X}_G)^{-1} \mathbf{X}_G^T \mathbf{C}_G^{-1}$ ($2\times47$) is exported directly in [`results/joint_covariance_matrices.npz`](results/joint_covariance_matrices.npz).

### 6.2 Astrophysical Power & Explicit Caveats (Where Underpowered)

Evaluating 20,000 simulated bound companion orbits ($a \in [2, 150]\,\mathrm{au}$, $M_2 \in [0.10, 0.323]\,M_\odot$, $e \in [0, 0.85]$, isotropic orientations, [`results/orbit_power_check.json`](results/orbit_power_check.json)):

| Semi-Major Axis Bin | Frac. Unres. ($\rho < 0.25''$) | Gaia DR4 5yr Only (Lum.) | CFHT Standalone vs Gaia 6p (Lum.) | Joint Gaia+CFHT (Pure Dyn., Lum.) | $\Delta$ Excl. (Pure Dyn., Lum.) | CFHT Standalone (Dark) | $\Delta$ Excl. (Dark) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `2–5 au` | 100.0% | 98.12% | 47.53% | 98.12% | +0.00% | 88.03% | +0.00% |
| `5–15 au` | 98.1% | 86.66% | 42.65% | 87.22% | +0.56% | 86.91% | +0.08% |
| `15–50 au` | 33.9% | 29.72% | 2.66% | 29.90% | +0.18% | 16.76% | +0.74% |
| `50–150 au` | 3.3% | 1.02% | 0.02% | 1.02% | +0.00% | 0.28% | -0.02% |

![UKIRT Audit and Joint Orbit Exclusion Power](figures/fig3_ukirt_and_orbit_power.png)

**Key Caveats Preserved:**
1. **Incrementally Underpowered vs. Gaia DR4 Epoch Astrometry:** A $3.9\,\mathrm{mas}$ position measurement $9.64\,\mathrm{yr}$ prior to J2017.5 constrains smooth quadratic acceleration to $0.0840\,\mathrm{mas\,yr^{-2}}$ ($1\sigma$), which is **$5.3\times$ coarser** than Gaia DR4's 47-transit epoch astrometry ($0.0184, 0.0133\,\mathrm{mas\,yr^{-2}}$). Accordingly, while CFHT 2007.86 provides a clean, independent long-baseline consistency check ($1.21\,\mathrm{mas\,yr^{-1}}$ $3\sigma$ proper-motion anomaly ceiling), it adds $< 1\%$ incremental dynamical companion exclusion on top of `./astrom211/`.
2. **Resolved-Regime Photocenter Caveat:** For M-dwarf companions, $f_{{\rm phot},i}$ differs slightly from $f_{{\rm phot},G}$ (by $\Delta f \approx 0.013\text{--}0.023$ for $q \in [0.3, 0.9]$). Strictly inside the genuinely unresolved regime ($\rho < 0.25''$ at both epochs), this chromatic photocenter offset adds $+2.6\%$ exclusion at $15\text{--}50\,\mathrm{au}$. Applying the unresolved photocenter formula beyond $\rho \ge 0.25''$ ($a \gtrsim 20\text{--}30\,\mathrm{au}$, where Gaia's AF window and CFHT's $0.46''$ PSF transition toward resolved primary tracking) creates an unphysical chromatic shift artifact and **must not** be used in downstream orbit simulators without a resolved PSF/window model.
3. **Characterization of Previously Seen Images:** Although the astrometric methodology was locked before measuring the target's offset, the CFHT and UKIRT images were already inspected in earlier direct-imaging work, and this result is **not** a standalone planet validation.

---

## 7. Compact Portable Deliverables (`./long211`)

- **Governance & Provenance:** [`PROTOCOL.md`](PROTOCOL.md), [`protocol.lock.json`](protocol.lock.json), [`provenance.json`](provenance.json)
- **Portable Scripts:** [`scripts/astrom_core.py`](scripts/astrom_core.py), [`scripts/run_cfht_astrometry.py`](scripts/run_cfht_astrometry.py), [`scripts/run_ukirt_audit.py`](scripts/run_ukirt_audit.py), [`scripts/run_orbit_power_check.py`](scripts/run_orbit_power_check.py), [`scripts/make_figures_and_provenance.py`](scripts/make_figures_and_provenance.py)
- **Data & Machine-Readable Results:** [`data/gaia_dr4_field_30arcmin.parquet`](data/gaia_dr4_field_30arcmin.parquet), [`data/field_nss_flags.json`](data/field_nss_flags.json), [`results/cfht_summary.json`](results/cfht_summary.json), [`results/cfht_controls_loo.csv`](results/cfht_controls_loo.csv), [`results/cfht_sensitivity_variants.csv`](results/cfht_sensitivity_variants.csv), [`results/joint_covariance_bundle.json`](results/joint_covariance_bundle.json), [`results/joint_covariance_matrices.npz`](results/joint_covariance_matrices.npz), [`results/ukirt_audit.json`](results/ukirt_audit.json), [`results/orbit_power_check.json`](results/orbit_power_check.json)
- **Diagnostic Figures:** [`figures/fig1_cfht_distortion_and_dcr.png`](figures/fig1_cfht_distortion_and_dcr.png), [`figures/fig2_cfht_loo_controls_and_target.png`](figures/fig2_cfht_loo_controls_and_target.png), [`figures/fig3_ukirt_and_orbit_power.png`](figures/fig3_ukirt_and_orbit_power.png)
