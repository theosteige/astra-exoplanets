# Frozen Pre-Retrieval Protocol: ESO 60.A-9250(A) / UKIDSS GCS 2006 & 2009 UKIRT/WFCAM Characterization of EPIC 211904757

**Lock Status:** FROZEN PRIOR TO ANY PIXEL OR TARGET-BEARING IMAGE RETRIEVAL (zero pixels fetched; header-only geometry and static catalog metadata only).  
**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR3/DR4 `660995883467817472` = 2MASS `J08403514+1847490`  
- Gaia DR4 (ep `2017.5` Jyear TCB, MJD `57936.125`): $\alpha = 130.14671082^\circ$, $\delta = +18.79649230^\circ$, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$ ($d = 79.43\,\mathrm{pc}$), $\mu_{\alpha*} = +48.278 \pm 0.011\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.232 \pm 0.007\,\mathrm{mas\,yr^{-1}}$.  
- Static 2MASS / Gaia photometry: $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, $J = 12.038$ ($J_{\rm AB} = 12.98$), $H = 11.450$ ($H_{\rm AB} = 12.84$), $K_s = 11.249$ ($K_{\rm AB} = 13.15$).  
**Epistemic Boundary:** Independent static archival imaging characterization only. Zero discovery or planet-validation claims. Zero time-domain light curves, transit phases/epochs, RVs, spectra, K2/TESS data, or 2016 UKIRT pixels used. Zero queries to `arxiv.org`, OpenAlex, ESA Gaia TAP, MAST, or ExoFOP.

---

## 1. Header-Only 4-Detector Geometry Verification (Pre-Retrieval Proof)

Using strictly header-only ESO TAP (`dbo.raw`), ESO ASCII headers (`/hdr?DpId=...`), and public WSA `UKIDSSDR11PLUS` SQL metadata (`Multiframe`, `MultiframeDetector`, `CurrentAstrometry`, zero pixels):
1. **Central 4-Detector Gap Confirmed for `PRAESEPE:2_3:0_1`:** The pointing `2.29'` from EPIC 211904757 (`PRAESEPE:2_3:0_1`, listed in `./praesepe211/data/06_final_verifications.json`) places EPIC 211904757 deep inside WFCAM's `~12.8'` central detector gap (`-312.4"` to `-314.6"` outside nearest detector `CAM4` across all `2006-11-19`, `2006-11-20`, and `2009-05-03` bands). Adjacent pawprints `PRAESEPE:2_3:0_0` (`-247.5"` outside `CAM3`) and `PRAESEPE:2_3:1_1` (`-315.0"` outside `CAM1`) likewise miss in the inter-detector cross gaps.
2. **Adjacent Pawprint `PRAESEPE:2_3:1_0` Confirmed On-Chip (`CAM2`, `extNum=3`):** Offset `16.47'` NW (`tgt - tel = (+12.18', -11.14')`), `PRAESEPE:2_3:1_0` places EPIC 211904757 squarely inside `CAM2` (`287.6"`–`289.5"` = `4.8'` from nearest detector edge) across every `2006-11-19`, `2006-11-20`, and `2009-05-03` ESO `60.A-9250(A)` observing block, matching 1-to-1 by `obsNum`, `mjdObs`, and `project` (`U/UKIDSS/GCS11`, `U/UKIDSS/GCS22`) to public CASU-reduced `UKIDSSDR11PLUS` stacks/leavstacks in WSA.

---

## 2. Strict Data Boundaries (In-Scope vs. Excluded)

### Permitted In-Scope Frames (`PRAESEPE:2_3:1_0`, `CAM2` / `extNum=3`, ESO `60.A-9250(A)` / UKIDSS GCS 2006 & 2009 ONLY)
| Label | UT Date | Band | WSA `mfID` | File (`CAM2`) | FrameType | ESO `obsNum` (`N`) | Sampling & Exp | Header FWHM (`"`) | `abSatMag` (AB) | Target AB | Pre-Retrieval Status |
|---|---|---|---|---|---|---|---|---:|---:|---:|---|
| **`K06`** | `2006-11-19` | `K` | `1581972` | `w20061119_02439_sf_st.fit` | `leavstack` | `2439..2446` (`8`) | `0.2011"/pix`, `nu=4, nj=2`, `8×5 s` | **`0.691"`** | `12.97` | `13.15` | **PRIMARY** (sharpest, microstepped, predicted unsaturated) |
| `K06a/b` | `2006-11-19` | `K` | `1584063/1584581` | `w20061119_02439/43_sf.fit` | `leav` | `2439..2446` (`4+4`) | `0.2011"/pix`, `nu=4, nj=1`, `4×5 s` | `~0.69"` | — | `13.15` | Diagnostic jitter-stability check only |
| **`J09`** | `2009-05-03` | `J` | `2448817` | `w20090503_00543_st.fit` | `stack` | `543..546` (`4`) | `0.4023"/pix`, `nu=1, nj=4`, `4×10 s` | `0.892"` | `12.68` | `12.98` | **SECONDARY NIR** (independent 2009 epoch, predicted unsaturated) |
| **`H06`** | `2006-11-19` | `H` | `1584106` | `w20061119_02334_st.fit` | `stack` | `2334..2337` (`4`) | `0.4022"/pix`, `nu=1, nj=4`, `4×10 s` | `0.793"` | `13.17` | `12.84` | **GATED NIR** (predicted near/above saturation; admit ONLY if controls prove linearity at `H=11.45`) |
| `Y06` | `2006-11-20` | `Y` | `1587808` | `w20061120_02125_st.fit` | `stack` | `2125..2126` (`2`) | `0.4022"/pix`, `nu=1, nj=2`, `2×20 s` | `0.698"` | `12.63` | `~13.5` | Optional same-epoch internal chromatic check (`K06 − Y06`) |
| `Z06` | `2006-11-20` | `Z` | `1585478` | `w20061120_02092_st.fit` | `stack` | `2092..2093` (`2`) | `0.4022"/pix`, `nu=1, nj=2`, `2×20 s` | `0.747"` | `12.65` | `~13.8` | Optional same-epoch internal chromatic check (`K06 − Z06`) |

### Strictly Excluded Data
- **`2010-02-11` UKIDSS GCS33** (`mfID=3295918`, `3295916`, `3295924`) and **`deepleavstack`** (`mfID=1000000008875`, combining 2006+2010): outside the `2006-11-19,20` & `2009-05-03` scope (and `abSatMag=13.74` heavily saturated at `K_AB=13.15`).
- **All 2016 UKIRT pixels** (`./image211/`, `./wfcam211/` pixel arrays) and all non-`60.A-9250(A)` projects (e.g. UHS, 2012 `CMC705708`, etc.). Only published/reported summary numbers from `./wfcam211/REPORT.md` and `./irpos211/REPORT.md` are used for final benchmark comparison.

---

## 3. Staged Blind Retrieval & Strictly Non-Target Field Control Design

Retrieval proceeds via WSA `GetImage` (`0.6' × 0.6'` = `36" × 36"`, `±18"` cutouts) in **two strictly separated stages**:
- **Stage 1 (Strictly Non-Target Control Retrieval & Calibration):** Fetch cutouts ONLY for the `41` non-target stars in `./wfcam06/data/cam2_frozen_catalog.csv`. Every single non-target star lies `>= 52.4"` from EPIC 211904757, guaranteeing **`>= 34"` empty-sky buffer** and **zero target-bearing pixels retrieved** during control calibration!
- **Stage 2 (Pre-Unblind Lock & Target Retrieval):** Only after all linearity thresholds, PSF models, astrometric plates, systematic noise floors, Held-Out Audit metrics, and positive-control recoveries are computed and hashed into `calibration.lock.json`, retrieve the target cutouts (`EPIC 211904757`) for the frames passing the Stage 1 linearity gate.

### Frozen Static Control Split (`./wfcam06/data/cam2_frozen_catalog.csv`, 100% Gaia DR4-anchored)
All clean single-star controls satisfy static catalog cuts: `sep_tgt >= 50"`, `edge_margin >= 20"`, `K ∈ [10.8, 14.3]`, `RUWE_max < 1.25`, `IPD_fmp == 0`, `blended == 0`, `unreliable_astrometry == 0`, `Dup == 0`, `NSS == 0` (DR3 & DR4), `nn_gaia >= 8.0"`, `e_pm <= 0.25 mas/yr`. Deterministically stratified by `(S1_BRIGHT: K<=12.2, S2_RED: BP-RP>=2.0, S3_MOD: K>12.2)`, sorted by `x_k06`, assigning `rank % 3 == 1` to **AUDIT**:
- **`TRAIN` ($N = 23$):** Used for PSF model fitting, spatial regression, and LOO model selection (5 red M dwarfs `BP-RP >= 2.0`).
- **`AUDIT` ($N = 11$):** Strictly held-out controls unseen during model selection, used to calibrate unbiased PSF-mismatch floors (`σ_sys`) and verify astrometric plate generalization across all 4 quadrants of `CAM2` (2 red M dwarfs `BP-RP >= 2.0`).
- **`BRIGHT_LINEARITY_PROBE` ($N = 2$, `K = 10.39, 10.50`):** Used strictly with `TRAIN` bright stars to measure the empirical Hawaii-2 peak-ADU saturation/nonlinearity knee in `K06`, `H06`, `J09`, `Y06`, `Z06`.
- **`POSITIVE_CONTROL` ($N = 5$):** Excluded from training/null calibration; reserved for blind recovery checks (`659494500340131712` `0.208"` red binary, `659494191100863360` `0.277"` binary, `659489208940466944` `1.030"` red binary, `659491300587864576` `1.942"` binary, `660995780388671488` `RUWE=3.56` binary).

### Linearity / Saturation Gate (Calibrated on Non-Target Controls Only)
For each band (`K06`, `H06`, `J09`, `Y06`, `Z06`), measure raw peak ADU (`peak_raw`), aperture magnitude residual `m_inst - m_2MASS`, and Moffat FWHM vs brightness across non-target controls. A frame passes the **Unsaturated Linearity Gate** for EPIC 211904757 if and only if:
1. Non-target controls at EPIC 211904757's band magnitude have `peak_raw <= 38,000 ADU` (`< 85%` of header `avSaturLevel`),
2. Photometric ZP residual stays within `|Δm| <= 0.06 mag` of the faint-star linear plateau (no core compression), AND
3. Core FWHM shows `< 5%` broadening relative to fainter unsaturated controls.
Any band failing this gate (predicted: `H06`) is flagged saturated/nonlinear and excluded from primary PSF-contrast and astrometry claims.

---

## 4. Quantitative Analysis Design & Pre-Retrieval Predictions

### 4.1 Direct Matched-Control PSF Subtraction & Binary Refit (`K06` primary; `J09` secondary)
- **Microstep Physics (`K06`, `nuStep = 4`):** Following the instrumental model validated on WFCAM in `wfcam211`, test strictly on `TRAIN` LOO:
  - `M0_moffat_const`: Spatially constant 4-sublattice elliptical Moffat + 2x-oversampled empirical residual ePSF `R_emp(du, dv)`.
  - `M1_hybrid_xy`: Linear spatial elliptical Moffat `(FWHM, e1, e2, beta)(X, Y)` + 2x-oversampled `R_emp(du, dv)` with joint 4-sublattice registration.
  - `M2_hybrid_xy_color`: Adds linear `BP-RP` color dependence.
  Select the winner strictly by `TRAIN` LOO residual RMS (`r <= 2.0"`), then freeze and evaluate blindly on `AUDIT` ($N=11$) and `POSITIVE_CONTROL` ($N=5$).
- **Joint Binary Refit $M_2(\rho, \theta)$:** Fit unconstrained signed contrast $\hat{c}(\rho, \theta) = F_2/F_1$ simultaneously with primary `(x_{1,k}, y_{1,k}, A_{1,k})` and sky $b$ across:
  - **Separations (13):** $\rho \in \{0.12, 0.16, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.65, 0.80, 1.00, 1.50\}\,\mathrm{arcsec}$ (explicitly covering the target `0.12"–0.65"` window plus outer anchor to `1.50"`).
  - **PAs (12):** $0^\circ, 30^\circ, \dots, 330^\circ$ (celestial East of North, via exact local ZPN WCS Jacobian).
  - **Calibration:** $\sigma_{\rm tot}^2 = \sigma_{\rm phot}^2 + \sigma_{\rm sys}^2(\rho, \theta)$ calibrated conservatively on `AUDIT` (`max(σ_audit, σ_oos_all)`), with conservative threshold $\tau_{\rm cons}(\rho) = \max(5.0, \tau_t(\mathrm{FPF}=2.87\times 10^{-7}), 1.15 \max_{\rm Audit} |T|)$ and $3\sigma$-equivalent $\tau_{3\sigma}(\rho)$.
- **Anti-Inverse-Crime Sign-Symmetric (`+`/`-`) Injections:** Inject an independent high-SNR clean same-chip star PSF (nearest clean bright control, cross-checked against a red M-dwarf control) with both `+c` and `-c` across $\Delta K \in \{1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0\}$, re-running the full binary refit on every injection to measure throughput $\eta_+, \eta_-$, `+`/`-` asymmetry, and PA-dependent conservative completeness $C(\rho, \Delta K, \mathrm{PA})$.

### 4.2 Chromatic Astrometry (`K06 − Gaia DR4 G`, `J09 − Gaia DR4 G`, plus `K06 − Z06/Y06`)
- **Exact Epoch & Barycentric Parallax Propagation:** Propagate every Gaia DR4 position from `J2017.5 TCB` to the exact `MJD-OBS` of each frame including linear proper motion AND exact Earth barycentric parallax vector (`astropy.coordinates.get_body_barycentric('earth', t)` — crucial because `2006-11-19` and `2009-05-03` sit near opposite quadratures, shifting EPIC 211904757 by `~+11.8 mas` and `~-12.5 mas` in RA!).
- **Centroid & ZPN-Residual Plate Model:** Measure centroids via the frozen 4-sublattice hybrid PSF (`K06`) or elliptical Moffat (`J09`, `Y06`, `Z06`). Fit ZPN-residual WLS polynomial plates (`P1_lin`, `P2_quad`, `P3_cub`, plus `BP-RP` color/DCR sensitivity check) selected by `TRAIN` LOO and verified blindly on `AUDIT` ($N=11$) and `POSITIVE_CONTROL` ($N=5$). Propagate exact 2D Hotelling $T^2$ finite-sample covariance (plus `boot84` conservative floor).
- **Sign-Symmetric (`+`/`-`) Centroid-Pull Injections & Cool-Blend Power:** Inject `+c` and `-c` real-star PSFs across `0.12"–1.00"` and $\Delta K \in [1.5, 5.0]$, evaluate net chromatic pull $\boldsymbol{\mu}_{\rm net} = \boldsymbol{\mu}_{\rm IR} - \mathbf{A}_{\rm IR|G}\boldsymbol{\mu}_G$ using `./ultra211` calibrated 5 Gyr contrasts ($\Delta G, \Delta J, \Delta K_s$), and report exact $2\sigma$ and $3\sigma$ Hotelling detection probabilities and signed target $\Delta\chi^2$.

### 4.3 Explicit Pre-Retrieval Quantitative Predictions (Falsifiable Before Seeing Any Target Pixel)
1. **Linearity:** `K06`, `J09`, `Y06`, `Z06` pass the linearity gate at EPIC 211904757's magnitude; `H06` (`abSatMag=13.17` vs `H_AB=12.84`) is predicted to fail or sit marginally at the Hawaii-2 saturation knee.
2. **PSF Contrast (`0.12"–0.65"`, `ΔK = 3–5`):** `K06` (`FWHM = 0.691"`, `19%` sharper than 2016 `0.857"`) will improve direct PSF contrast over 2016 `wfcam211` by `~0.4–1.0 mag` at `0.35"–0.65"` (reaching `ΔK_90% ~ 1.5–2.8`), but direct PSF subtraction alone will **not** reach `ΔK = 3–5` inside `0.12"–0.65"`.
3. **Chromatic Astrometry (`K06 − G`):** With `N = 34` 4-quadrant controls and `0.691"` seeing, `K06 − G` will achieve a calibrated floor of `~3.0–5.5 mas/axis`, giving strong $3\sigma$ sensitivity for `ΔK ~ 2.5–3.2` at `0.35"–0.65"`, moderate leverage around `ΔK ~ 3.5`, and an honest noninformative / `< 2σ` bound at `ΔK = 4.0–5.0` or inside `0.12"–0.20"`.
4. **Non-Double-Counting & 2016 Limits:** Same-epoch `K06` PSF contrast and `K06` astrometry reuse identical pixels and will be audited for control covariance and NEVER multiplied (strict Regime Substitution / Bonferroni bound). `K06` (`2006.88`) and `J09` (`2009.34`) are independent earlier epochs and will **not** overwrite 2016 UKIRT (`wfcam211`/`irpos211`) limits; any improvement is reported as an epoch-explicit independent bound (and only combined with 2016 if orbital motion / epoch assumptions are explicitly modeled downstream).
