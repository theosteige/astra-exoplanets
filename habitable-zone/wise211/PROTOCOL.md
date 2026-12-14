# Pre-Target Frozen Protocol: Multi-Epoch WISE/NEOWISE Differential Astrometry for EPIC 211904757

- **Target:** EPIC 211904757 / TIC 175264879 / Gaia DR4 `660995883467817472`
  - Static Gaia DR4 (J2017.5 TCB, from `./astrom211/data/target_gaia_source.json`): $\alpha = 130.1467108207^\circ$, $\delta = +18.7964923020^\circ$, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$, $\mu_{\alpha^*} = +48.2784 \pm 0.0113\,\mathrm{mas\,yr}^{-1}$, $\mu_\delta = -92.2322 \pm 0.0073\,\mathrm{mas\,yr}^{-1}$, $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, $K_s = 11.249$, static AllWISE $W1 = 11.095 \pm 0.023$, $W2 = 10.946 \pm 0.021$ (archived in `./sed211/data/target_static_vizier.json`).
  - Nearest Gaia DR4 neighbor: `660995879171405952` at $\rho = 16.09''$ (J2017.5; shrinking from $16.8''$ in 2010 to $15.4''$ in 2024 as target moves at $104.1\,\mathrm{mas\,yr}^{-1}$ toward $\mathrm{PA} = 152.4^\circ$), $\mathrm{PA} = 157^\circ$, static CatWISE2020 $W1 = 15.529 \pm 0.021$ ($\Delta W1 = +4.434$, flux ratio `1.68%`), $W2 = 15.978 \pm 0.071$ ($\Delta W2 = +5.032$, flux ratio `0.97%`).
- **Scope & Epistemic Boundary:** Strictly multi-epoch WISE/NEOWISE differential astrometric characterization relative to propagated static Gaia DR4. Zero light curves, transit epochs/phases, RVs, spectra, K2/TESS data, or non-WISE target epochs are used. No planet-validation claim is made.
- **Strict Pre-Lock Blinding Guarantee:** Prior to locking this document's SHA-256 digest in `./wise211/protocol.lock.json`, **ZERO new target WISE astrometry** has been queried, downloaded, or inspected:
  - IRSA TAP queries (`catwise_2020`, `unwise_2019`) enforced server-side exclusion `(ABS(ra - 130.14671082) > 0.009 OR ABS(dec - 18.79649230) > 0.009)` ($\pm 32.4''$ box around target; verified `min sep = 52.51"`).
  - Official IRSA unTimely (`neo7`, DOI `10.26131/IRSA580`) was queried strictly from physically separate S3 partition `healpix_k5=1171` (`min sep = 85.11"`; target resides in `healpix_k5=1174`, which has NOT been opened).
  - Official IRSA L1b (`neowiser_p1bs_psd`, `allsky_4band_p1bs_psd`, `allsky_2band_p1bs_psd`) was queried strictly for 57 non-target local controls (`min sep = 146.98"`).
  - Documented prior exposure: `./sed211/data/target_static_vizier.json` already held a static single-epoch AllWISE catalog entry for EPIC 211904757 (`W1 = 11.095, W2 = 10.946`); no multi-epoch NEOWISE-R L1b, unTimely, CatWISE2020, or unWISE_2019 target rows existed locally or were queried prior to lock.

---

## 1. Scientific Question & Control-Calibrated Feasibility

Can public WISE/NEOWISE multi-epoch differential astrometry constrain very red / ultracool companions at $\rho \in [0.15'', 1.35'']$ ($\Delta K_s = 3\text{--}5\,\mathrm{mag}$, $\Delta G = 5\text{--}8\,\mathrm{mag}$) beyond existing UKIRT (`./irpos211`, `./wfcam211`) and Gaia (`./astrom211`)?

Blind control calibration on same-field clean isolated stars (`N = 37` L1b controls, `N = 22` target-magnitude matched `W1 in [9.5, 12.2]`; `N = 32` target-free `k5=1171` unTimely controls; `N = 55` CatWISE2020 controls) demonstrates:

1. **NEOWISE-R L1b (`neowiser_p1bs_psd`, 2014–2024, 21 sky passes, ~230 exposures/star) IS POWERED:**
   - Removing the static $+2.36\,\mathrm{mas\,arcmin}^{-1}$ 2MASS-vs-Gaia sky gradient (`p = 1.05e-171`) via a 3-parameter same-field WLS linear plate (`M1_lin_xy`) yields strict-LOO control precision at target brightness (`W1 in [9.5, 12.2]`, `N = 22`, zero outlier removal) of **`RMS = (4.74, 9.02) mas`**, **`MAD = (3.86, 6.15) mas`**, correlation $\rho = -0.17$, isotropic equivalent **`7.20 mas`**, target design leverage $h_{\rm tgt} = 0.0315$, Shapiro-Wilk Gaussianity $p = (0.391, 0.506)$ on `W1 <= 12.5` (`N = 26`).
   - Because WISE's PSF (`FWHM = 6.1"` W1 / `6.4"` W2) leaves companions at `0.15"–1.35"` completely unresolved (centroid pull efficiency $\approx 1.00$ vs UKIRT's `0.34` at `1.0"` and `0.12` at `1.4"`), and ultracool companions have smaller $\Delta W1, \Delta W2$ than $\Delta K_s$, blind pre-unblinding expected SNR reaches **`5.1–6.9σ`** at $M_2 = 0.080\,M_\odot$ ($\Delta K_s = 3.84, \Delta G = 6.33$, `1.0"–1.35"`), **`3.4–4.6σ`** at $0.076\,M_\odot$ ($\Delta K_s = 4.45, \Delta G = 7.34$), and **`2.9–4.0σ`** at $0.075\,M_\odot$ ($\Delta K_s = 4.78, \Delta G = 7.97$, up to `4.5–6.1σ` along E–W where $\sigma_{\alpha^*} = 4.8\,\mathrm{mas}$).
2. **Official IRSA unTimely (`neo7`, 2010–2020, 16 epochs, W1 & W2 separately) Exhibits a `28–41 mas` `crowdsource` Pixel-Phase Bias That Must Be Modeled:**
   - On `k5=1171` controls (tile `1300p181`), `crowdsource` introduces a `28 mas` (W1) / `41 mas` (W2) sinusoidal 1-pixel phase bias along Dec (`x_mod1`). Removing per-epoch linear sky plate + 1st-harmonic pixel-phase strictly LOO reduces bright `k5=1171` (`N = 12–13`) scatter to **`W1: MAD = (6.13, 7.56) mas, RMS = (8.42, 14.36) mas`** and **`W2: MAD = (9.88, 21.24) mas, RMS = (21.71, 29.19) mas`**. Expanding controls to the full 30' tile (`k5=1171 + k5=1174`, Stage 2a) prior to target unblinding will lock the final band-separated `W1` and `W2` floors and 4D covariance.
3. **Positive Controls Validated Blind:** All 4 resolved same-field Gaia binaries with $\Delta G \le 4.5$ are blindly recovered in NEOWISE-R L1b at **`14σ–28σ`** and within **`0.2°–4.9°`** of true Gaia PA: `659494191103169408` (`0.28"` $\to$ `143.2 mas`, $\Delta\mathrm{PA} = +4.9^\circ$), `660991927801348480` (`0.45"` $\to$ `128.8 mas`, $+4.4^\circ$), `659487181715908992` (`0.61"`, $\Delta G = +4.44 \to$ `109.1 mas`, $+3.0^\circ$), and `660995230632845184` (`1.69"`, $\Delta G = +3.76 \to$ `199.1 mas`, $+0.2^\circ$).
4. **Directional Neighbor-Blending Audit (`10"–25"`):** Controls with neighbors at `10.0"–12.5"` show strong centroid pull (`med par = +21.3 mas`), dropping to consistent-with-zero at `12.5"–18.0"` (`+0.55 mas`) and `18.0"–25.0"` (`-2.55 mas`). EPIC 211904757's neighbor at `15.4"–16.8"` (`ΔW1 = +4.43, ΔW2 = +5.03`) is outside the L1b profile-fit radius and is explicitly audited via 10-year proper-motion-blending drift `(sl_a, sl_d)` along `PA = 157°` and cross-checked against simultaneously deblended `unTimely` (`crowdsource`).

---

## 2. Frozen Astrometric Propagation & Quality Cuts

1. **Gaia DR4 Propagation (`wise_astrom_core.py`):** Exact unit-vector spherical proper motion from `J2017.5 TCB` (`MJD 57935.625`) to each observation's `mjd` (`L1b`) or `MJDMEAN` (`unTimely`) **plus exact barycentric Earth parallax** (`astropy.coordinates.get_body_barycentric('earth')`), verified on high-parallax controls (`slope = +1.0` removed to zero). For time-averaged catalogs (`CatWISE2020` at `MJD 57170.0`, `unWISE_2019` at empirical effective epoch), parallax is omitted because balanced ascending/descending passes average parallax to `< 1 mas` (quantified explicitly).
2. **NEOWISE-R & AllSky L1b Cuts:** `sep < 2000 mas`, `qual_frame > 0`, `qi_fact >= 0.9`, `saa_sep >= 5.0`, `moon_masked[:2] == '00'`, `cc_flags[:2] == '00'`, `nb == 1`, `w1sat == 0`, `w2sat == 0`, per-star `3.5 * MAD` clip on `(dra, ddec)`.
3. **unTimely (`neo7`) Cuts:** `sep < 2500 mas`, `is_primary == 1`, `coadd_id == '1300p181'`, `fracflux > 0.90`, `qf > 0.90`, `flags_unwise == 0`, `>= 10` epochs (`>= 4` each of `FORWARD=0` and `FORWARD=1`).
4. **CatWISE2020 Cuts:** `sep < 2000 mas`, `ab_flags == '00'`, `nb == 1`, `w1sat == 0`, `w2sat == 0`, `w1mpro in [9.0, 13.2]`.

---

## 3. Frozen Primary Estimator, Thresholds & Sensitivity Matrix

### 3.1 Frozen Primary (`V0_L1b_primary`)
- **Dataset:** NEOWISE-R L1b (`neowiser_p1bs_psd`, 2014–2024, 21 sky passes).
- **Per-Star Estimator:** Balanced scan-direction mean $\bar{\mathbf{r}} = \frac{1}{2}(\bar{\mathbf{r}}_{\rm Spring} + \bar{\mathbf{r}}_{\rm Fall})$, canceling alternating-sign scan-reversal bias (`Spring - Fall`) to first order.
- **Same-Field Reference Frame:** 3-parameter WLS linear sky plate `M1_lin_xy` (`[1, xn, yn]`, weights $w_i = (\mathrm{SEM}_i^2 + 5.0^2)^{-1}$) trained on all `N = 37` clean isolated same-field controls (`W1 in [9.0, 13.0]`, `nn >= 15"`, Gaia clean single).
- **Target Covariance & Thresholds (Locked Strictly From Blind Controls, Zero Outlier Clipping):**
  - Empirical bright-control covariance (`N = 22`, `W1 in [9.5, 12.2]`) inflated by plate-prediction factor `(1 + h_tgt) = 1.0315`:
    $$\boldsymbol{\Sigma}_{\rm L1b,primary} = \begin{pmatrix} (4.81)^2 & -0.171 \cdot 4.81 \cdot 9.16 \\ -0.171 \cdot 4.81 \cdot 9.16 & (9.16)^2 \end{pmatrix}\,\mathrm{mas}^2$$
  - Conservative sensitivity covariance (`W1 <= 12.5`, `N = 26` + `boot84` bootstrap upper 84th percentile) reported alongside primary.
  - **Hotelling $T^2$ Thresholds ($\nu = 22 - 3 = 19$ dof, $F_{2, 18}$):**
    - $2\sigma$ ($p = 0.0455$): $d^2_{\rm crit} = 6.95$ ($T = 2.64$)
    - **$3\sigma$ detection threshold ($p = 0.00270$): $d^2_{\rm crit} = 15.90$ ($T = 3.99$)**
    - Pre-lock verification on all `N = 22` bright blind controls: **`0/22`** exceed $3\sigma$ Hotelling (`max d^2 = 7.42`).
- **Joint W1+W2 Effective Photocenter Weighting:** $f_{W1} = 0.706$, $f_{W2} = 0.294$ (derived from blind matched M-dwarf control median `w1snr = 54.80`, `w2snr = 37.10`, `FWHM = 6.1"/6.4"`), bracketed by pure `W1` (`1.0, 0.0`) and pure `W2` (`0.0, 1.0`).

### 3.2 Frozen Band-Separated Multi-Epoch Estimator (`V1_unTimely_W1`, `V2_unTimely_W2`, 4D Joint)
- **Stage 2a (Control-Only Expansion Before Target Unblinding):** Read `healpix_k5=1174` from IRSA S3 `unTimely neo7` with explicit DuckDB spatial exclusion `NOT (ABS(ra - 130.14671082) < 0.009 AND ABS(dec - 18.79649230) < 0.009)` ($\pm 32.4''$ box). Verify `k5=1174` controls match `k5=1171` controls, then freeze the combined `1300p181` same-field `ep_lin_xy + phase1` reference frame and empirical 4D covariance $\boldsymbol{\Sigma}_{\rm ut,4D}$ strictly on controls prior to unblinding EPIC 211904757.

### 3.3 Pre-Registered Sensitivity & Diagnostic Matrix (Evaluated in One Pass)
1. `V0_L1b_primary`: NEOWISE-R `M1_lin_xy` (`N=37`, bright `N=22` covariance)
2. `V0b_L1b_W1le12p5`: Fit `M1_lin_xy` strictly on bright `W1 <= 12.5` (`N=26`)
3. `V0c_L1b_quad`: `M4_quad_xy` 6-term quadratic sky plate
4. `V0d_L1b_w1mag`: `M2_lin_xy_w1` adding linear W1 magnitude term
5. `V0e_L1b_bprp`: `M3_lin_xy_bprp` adding linear `BP-RP` color term
6. `V0f_L1b_per_pass`: Per-pass `P1` LOO averaged across 21 passes
7. `V0g_L1b_per_frame`: Per-frame `(scan_id, frame_num)` LOO + `M1_lin_xy`
8. `V0h_L1b_Spring_only` & `V0i_L1b_Fall_only`: Alternating-sign scan-reversal test (`Spring - Fall`)
9. `V0j_L1b_AllSky2010`: Independently calibrated 2010 AllSky 4-band + 2-band L1b
10. `V0k_L1b_All2010_2024`: Inverse-variance combined NEOWISE-R + AllSky 2010
11. `V1_unTimely_W1` & `V2_unTimely_W2` & `V12_unTimely_4D`: Separate W1, W2, internal `(W2 - W1)`, and 4D joint covariance
12. `V3_CatWISE2020`: `ra_pm, dec_pm` (`M1_lin_xy`) + differential PM `(pmra, pmdec)`
13. `V4_unWISE2019_W1` & `V5_unWISE2019_W2`: Static band-separated cross-check
14. **Target-Specific 16" SE Blending Diagnostic:** Measure 10-year NEOWISE-R linear drift `(sl_a, sl_d)` projected parallel/perpendicular to `PA = 157°`, plus unTimely `fracflux` in W1 and W2.

---

## 4. Non-Double-Counting & Joint Orbital Modeling Export

Because L1b, unTimely, and CatWISE2020 share WISE sky exposures (blind control cross-correlation `r_Dec(L1b, CatWISE) = +0.561`, `r_Dec(W1, W2) = +0.479`), **downstream syntheses MUST NOT multiply their likelihoods**. We export:
- Calibrated 2D `V0_L1b_primary` offset + covariance (`mean_epoch = 2019.3`) AND calibrated 4D `unTimely` `(W1, W2)` offsets + `4x4` covariance (`mean_epoch = 2015.6`), each with exact 47-transit Gaia DR4 absorption matrices $\mathbf{A}_{W|G}$ (`G_primary`, `G_al_ac_window`, `G_unres_phot`).
- Signal-injection response grids in mas vs separation (`0.15"–1.35"`), PA (`0°–330°` in `30°` steps), and contrast ($\Delta K_s = 2.0\text{--}5.5$, $\Delta G = 3.0\text{--}8.0$, plus physical 5 Gyr companions from `./ultra211/results/ucd_contrasts_mass_age.csv`), accounting for exact WISE PSF centroid response (`~1.00` unresolved core + PSF wing check) and Gaia absorption.
- Explicit side-by-side comparison with `./irpos211` (UKIRT K−G), `./wfcam211` (UKIRT PSF), and `./astrom211` (Gaia DR4).
