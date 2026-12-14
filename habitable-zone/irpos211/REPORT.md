# Calibrated Same-Exposure UKIRT/WFCAM K-Band Minus Gaia DR4 G-Band Astrometry for EPIC 211904757 / TIC 175264879

**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472` ($G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, $K_s = 11.249$, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$, $d = 79.43\,\mathrm{pc}$)  
**Verified Parent Frame:** UKIRT/WFCAM Cam 3 $K$-band `w20160122_02084_sf_st.fit[3]` (`OBSNUM=2084`, `CAMNUM=3`, `DETECTID='RSC:H2:76'`, `MJD-OBS=57409.453403`, mid-exposure epoch **`2016.057370 Jyear TCB`**, $\Delta t = -1.442630\,\mathrm{yr}$ from Gaia DR4 `J2017.5 TCB`, `NJITTER=2`, `NUSTEP=4`, `EXP_TIME=5.0 s`, zenith distance $z = 1.49^\circ$, $\sec z = 1.0003$).  
**Pre-Audit & Pre-Target Protocol Lock:** [`PROTOCOL.md`](PROTOCOL.md) locked in [`protocol.lock.json`](protocol.lock.json) (`SHA-256 = 327ede87beba9014947bca8ad95a0339933780687326b89042882036b50224fc`) strictly from the 14 `TRAIN` stars (zero Audit or Target peeking) prior to Audit and Target evaluation.  
**Epistemic Status & Scope:** Retrospective archival characterization only; zero network requests, zero light curves, spectra, RVs, or timing data accessed. Because the target UKIRT cutout was previously inspected in `./image211/`, `./long211/`, and `./wfcam211/`, **no fresh blind discovery or planet-validation claims are made**.

---

## 1. Executive Summary & Honest Verdict

1. **Same-Exposure Cam 3 Recovers ~4.4–6.3 mas Optical–Infrared Astrometry (Fixing the Earlier `long211` Cutout Impasse):**
   - Although all 31 ExoFOP Cam 3 cutouts carry the unmodified full-frame ZPN header (`CRPIX = (6013.0669, -1923.0614)`, `PV2_3 = -60.0`), `wfcam211` proved `0.000 ADU` bit-for-bit overlap identity across independent cutouts—proving every cutout is an exact unresampled integer slice `full[Y0:Y0+ny, X0:X0+nx]`.
   - Using the `2x2` microstep (`NUSTEP=4`) sub-lattice jitter (`40–70 mas`) anchored to edge-clamped `EPIC_211905604` (`NAXIS1 = 382` $\Rightarrow X_0 = 0$ exactly) recovers each cutout's exact mod-2 parity `(px0, py0)`, doubling the unambiguous integer period to `2.0 pix` (`403.2 mas`). Independently of the target, the in-cutout SE (`660995879171405952`, $16.2''$ away) and NE (`660995917827555584`, $52.4''$ away) stars lock the target cutout origin to `(X0_tgt, Y0_tgt) = (166, 1463)`, parity `(0, 1)`—subsequently confirmed identically by EPIC 211904757's own microstep fingerprint (`rms = 0.0515` vs 2nd `0.1374`).
   - Across all $N = 22$ clean same-exposure Cam 3 controls (strict 22-star LOO), our frozen 4-microstep Hybrid `v1.1` centroid (`C3_hyb4_fixjit`) + quadratic ZPN-residual WLS plate (`P2_quad`, `dof = 16`) achieves **`(6.26, 6.10) mas`** total calibrated $1\sigma$ precision at EPIC 211904757 (floor `(5.53, 5.39) mas`, `boot84` conservative `(7.15, 6.97) mas`, zero $>3\sigma$ LOO outliers, $\max d^2 = 7.64 = 2.76\sigma$). Our pre-registered cubic 4-quadrant variant (`P3_cub`, `dof = 12`), which removes the SE-corner cubic optical distortion uncovered during blind Audit-8, achieves **`(4.80, 4.36) mas`** (floor `(3.67, 3.32) mas`, `boot84` `(5.37, 4.88) mas`, $\max d^2 = 5.88 = 2.42\sigma$, isotropic $\rho = +0.074$).

2. **EPIC 211904757 Shows Zero Optical–Infrared Photocenter Offset (`UKIRT K − Gaia DR4 G`):**
   - **Frozen Primary (`V0_primary_all22`, `P2_quad`, `dof = 16`):**
     $$\Delta\alpha^* = -4.05 \pm 6.26\,\mathrm{mas}, \qquad \Delta\delta = +2.09 \pm 6.10\,\mathrm{mas}, \qquad \rho = -0.280$$
     Mahalanobis $= \mathbf{0.67\sigma}$ ($d^2 = 0.448$, $p_{\chi^2} = 0.799$, $p_{\rm Hotelling} = 0.813$, **27.3rd percentile** of the 22 strict-LOO controls; `boot84` conservative: $0.58\sigma$, $p_{\rm Hotelling} = 0.853$).
   - **Cubic 4-Quadrant Variant (`V3_poly3_cub`, `dof = 12`):**
     $$\Delta\alpha^* = +1.95 \pm 4.80\,\mathrm{mas}, \qquad \Delta\delta = -0.01 \pm 4.36\,\mathrm{mas}, \qquad \rho = +0.074 \quad (\mathbf{0.41\sigma},\; p_{\rm Hotelling} = 0.927,\; \mathbf{4.5\text{th pct.}})$$
   - **All 16 pre-registered & diagnostic variants** (including Train-14 only, physical `ZPN9`, `BP-RP` and `J-K` color terms, free 4-sublattice Hybrid/Moffat, naive Moffat, OLS, Huber-WLS, and pure `x < 500` edge-extrapolation holdout) span **$0.09\sigma\text{--}1.03\sigma$** ($p_{\rm Hotelling} \in [0.621, 0.997]$).
   - **Positive-Control Verification:** Same-exposure $0.28''$ Gaia binary `EPIC_211901735` (shared cutout origin) is blindly recovered at **`136.7 mas`, `PA = 224.7°` (`39.8σ`, within `3.3°` of true Gaia companion `PA = 227.9°`)**; unresolved `ruwe = 5.83` binary `EPIC_211900755` is blindly recovered at **`34.3 mas` (`8.8σ`)**.

3. **Honest Bound on Cool-Blend Power (`0.15"–1.40"`, $\Delta K \approx 3\text{--}5$, $\Delta G \approx 4\text{--}8$):**
   - **Strong genuine gain inside `wfcam211`'s `0.20"–0.70"` blind spot for $\Delta K \approx 2.0\text{--}3.2$ ($M_2 \gtrsim 0.090\,M_\odot$):** Full empirical `+`/`-` injection-recovery shows the $K$-band centroid pull efficiency falls from `0.98` (`0.15"`) $\to$ `0.78` (`0.50"`) $\to$ `0.60` (`0.70"`) $\to$ `0.34` (`1.00"`) $\to$ `0.12` (`1.40"`), peaking in net astrometric signal right at **$\rho = 0.60''\text{--}0.70''$ (`48–56 au`)**. Where `wfcam211` PSF subtraction had `0%–1%` conservative completeness:
     - $\Delta K = 2.5, \Delta G = 6.0$ at $0.40''\text{--}0.60''$: `irpos211` reaches **`81%–97%`** (`Q2`) / **`98%–100%`** (`C3`) at conservative $3\sigma$ Hotelling (`SNR = 5.2–6.5` in `Q2`, `6.8–8.5` in `C3`).
     - $\Delta K = 3.0, \Delta G = 6.0$ (`~0.090 Msun`) at $0.50''\text{--}0.70''$: net shift **`23–25 mas`**, **`SNR = 3.6–4.2`** (`Q2`) / **`4.8–5.5`** (`C3`), giving **`36%–46%`** (`Q2`) / **`65%–77%`** (`C3`) at $3\sigma$ Hotelling (**`87%–92%`** at $2\sigma$, signed target $\Delta\chi^2 \in [+7.0, +20.6]$ in `Q2`).
   - **Honest Noninformative Regime at Fainter Contrasts ($\Delta K \approx 3.8\text{--}5.0$, $M_2 \le 0.080\,M_\odot$):**
     - At $\Delta K = 3.5, \Delta G = 6.0$ (`0.085 Msun` borderline): peak pull is `16.1 mas` (`SNR = 2.7 Q2 / 3.5 C3`), yielding only `6%–13%` at $3\sigma$ (`50%–75%` at $2\sigma$ — modest likelihood leverage, not a $3\sigma$ exclusion).
     - At $\Delta K = 4.0$ (`0.080 Msun`, $\Delta K = 3.84, \Delta G = 6.33$): peak pull is `10.3–11.9 mas` (`SNR = 1.7–2.0 Q2 / 2.3–2.6 C3`, `< 2%` at $3\sigma$).
     - At $\Delta K = 4.5\text{--}5.0$ (`0.075 Msun`, $\Delta K = 4.78, \Delta G = 7.97$): peak pull is only **`4.1–6.5 mas`** ($\le 1.1\sigma$) — **honestly noninformative** against our `4.4–6.3 mas` astrometric floor.
   - **Strict Non-Double-Counting With `wfcam211`:** Empirical control correlation between `wfcam211` $T_{\rm cal}(\rho, \mathrm{PA})$ and `irpos211` $z_{\rm ast,\parallel}(\mathrm{PA})$ across all 22 OOS controls is consistent with zero everywhere ($|r_\parallel| \le 0.043$, all permutation $p \ge 0.146$; MC photon-noise contribution $\le 0.007$), because `wfcam211` projects out rigid image motion while `irpos211` is dominated by atmospheric/plate jitter. Even so, because both reuse the same target pixels, **naïve likelihood multiplication is forbidden**. We validate **Rule A (Strict Regime Substitution: `irpos211` ONLY at `0.15"–0.70"` vs `wfcam211` ONLY at `>= 0.75"`)** and **Rule B (Arbitrary-Correlation-Safe Bonferroni $3\sigma$ Split)**, both yielding `0/22` control false positives.

---

## 2. Blind Audit, Edge Extrapolation, Microstep Bias & Positive Controls

![Cam 3 Layout, 2D Controls/Target/Positives, and 16-Variant Sensitivity](figures/fig1_cam3_astrometry_and_controls.png)

### 2.1 Four-Microstep Physics & Sub-Pixel Phase Audit
- WFCAM's `2x2` microstepped stack exhibits `40–70 mas` (`0.20–0.35 pix`) global inter-sublattice offsets (`(0,0): (-18.5, +3.8)`, `(1,0): (+24.9, -18.6)`, `(0,1): (-6.5, -1.4)`, `(1,1): (-4.0, +16.2) mas`) plus `~6–10 mas` zero-sum star-to-star inter-sublattice jitter (spatially correlated on $\sim 1'\text{--}3'$ atmospheric tip-tilt scales). Fitting each sub-lattice separately amplifies random inter-sublattice jitter into `~18–22 mas` anticorrelated residuals ($r = -0.88$ to $+0.94$), whereas joint 4-sublattice averaging (`C3_hyb4_fixjit`) cancels the zero-sum jitter cleanly.
- Anti-inverse-crime sub-pixel phase test (injecting independent `EPIC_211905604` real PSF across a $5\times 5$ phase grid spanning $[0, 2)^2$ on the `2x2` microstep cell): `C3_hyb4_fixjit` yields RMS phase bias **`(0.040, 0.094) mas`** (peak-to-peak `(0.143, 0.290) mas`), improving over naive single-lattice Moffat (`(0.059, 0.131)` RMS, `(0.210, 0.414)` PTP; naive Moffat also shifts EPIC 211904757's $\Delta\delta$ by `+2.24 mas`).

### 2.2 Stage B Blind Audit Findings (8 Unseen Audit Stars, Zero Refitting)
Evaluating the frozen Train-14 `P2_quad` model (`Train-14 LOO RMS = (5.34, 4.20) mas`, floor `(3.95, 2.33) mas`) blindly on the 8 held-out Audit stars exposed two important instrumental/geometric facts:
1. **Plate-Guided Mod-2 Unwrapping Requirement:** Raw header ZPN `X_true - X_wcs` crosses `-1.00 pix` in the SE quadrant (`-1.09` to `-1.59 pix`), causing naive header-referenced `round((X_wcs - x_cut - px0)/2)` to wrap by `-2.0 pix` (`-403.2 mas`) on the 3 SE-quadrant Audit stars. Guiding mod-2 unwrapping with the Train-14 linear shift (`x_pred = x_wcs + dx_lin_train`) eliminates all wraps cleanly without using any Audit data.
2. **SE-Corner Cubic Optical Distortion & Edge Extrapolation:** The 5 Audit stars inside the Train-covered half of Cam 3 match Train-14 cleanly (`1.45–2.99σ`, including red M-dwarf neighbor `EPIC_211904735` at $85.8''$ from target: `(-3.30, -4.15) mas`, `1.54σ`, and target-cutout SE neighbor `660995879171405952` at $16.2''$ from target: `(-6.82 ± 8.63, -4.55 ± 7.43) mas`, `1.02σ`). However, Train-14 had **zero stars** in the `(X > 2400, Y > 2400)` SE quadrant, so `P2_quad` extrapolated into that empty corner with `-14.0`, `-16.3`, and `-69.2 mas` at `FIELD_659477354830726272` (`X=3767, Y=3296`, `3.50σ`), revealing real `~10–30 mas` cubic distortion across all 4 quadrants. Refitting across all 22 stars (`16 dof/axis`) conservatively absorbs this into `P2_quad`'s `(5.53, 5.39) mas` floor (`max = 2.76σ`), while pre-registered `P3_cub` (`12 dof/axis`) removes it cleanly (`floor = (3.67, 3.32) mas`, `max = 2.42σ`, `Shapiro p = 0.53, 0.93`). At EPIC 211904757 (`x = 397.5, y = 1691.4`, bracketed on the left edge by `EPIC_211905604` at `x = 158` and `FIELD_660996708101538560` at `x = 164`), design leverage is modest ($h = 0.251$ in `P2_quad`, $0.635$ in `P3_cub`), and even holding out **all 4 stars at $x < 500$** (`V11_leave_xlt500_out`) yields `(+1.99 ± 8.31, +3.54 ± 10.85) mas` (`0.43σ`).

### 2.3 Positive Controls (Blind Train-14 Plate)
| Star ID | Type / Gaia Properties | Cutout Origin | Measured $K - G$ ($\Delta\alpha^*, \Delta\delta$) [mas] | Amp [mas] | Obs PA [deg] | Signif. | Physical Interpretation |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`EPIC_211901735`** | `0.28"` Gaia bin (`PA=227.9°`, $\Delta G=-0.42$) | Shared clean | `(-96.1, -97.3)` | **136.7** | **224.7°** | **39.8$\sigma$** | Clean photocenter pull (`~0.5 * 280 mas`), **within `3.3°` of true PA**! |
| **`EPIC_211900755`** | Unresolved `RUWE = 5.83` binary | Self-parity | `(-31.3, -13.9)` | **34.3** | 246.0° | **8.8$\sigma$** | Clean blind recovery of unresolved optical–IR binary offset! |
| **`EPIC_211892816`** | `0.81"` equal-$K$ bin (`PA=321°`, $\Delta G=+0.07$, $\Delta(\text{BP-RP})=+1.04$) | Self-parity | `(+118.3, -127.7)` | 174.1 | 137.2° | **10.2$\sigma$** | Equal-K `4-pix` double peak pulls centroid `> 1.0 pix`, aliasing mod-2 self-unwrap by `2 pix` (still `10.2σ`). |
| `EPIC_211900225` | `1.93"` faint bin ($\Delta G = +7.71$, `2.35 FWHM`) | Self-parity | `(-5.9, -3.0)` | 6.6 | 243.4° | 1.7$\sigma$ | Null as expected for faint resolved companion outside core. |
| `FIELD_660995780388671488` | High `RUWE = 2.93` | Self-parity | `(+14.6, -1.6)` | 14.7 | 96.4° | 2.6$\sigma$ | Marginal astrometric-binary offset. |
| `FIELD_659494191102486912` / `660995642949720832` | Gaia DR4 `nss` (`g4_nss=True`) | Shared clean | `(-4.5, +3.4)` / `(-1.3, -8.8)` | 5.7 / 8.9 | — | 1.5$\sigma$ / 2.6$\sigma$ | Tight orbits (`a << 10 au`) have small instantaneous `K-G` separation. |

---

## 3. Target Measurement, Error Budget & Signed 16-Variant Sensitivity Matrix

- **Target Error Budget (`V0_primary_all22` / `V3_poly3_cub`):** Photon centroiding (`(0.34, 0.33) mas`) and Gaia DR4 5p propagation at $\Delta t = -1.4426\,\mathrm{yr}$ (`(0.025, 0.014) mas`) are negligible (`< 0.4%` of variance). Total uncertainty is governed by the empirical short-exposure atmospheric/distortion floor (`(5.53, 5.39) mas` in `P2_quad`; `(3.67, 3.32) mas` in `P3_cub`) plus 2D plate-model covariance (`(2.91, 2.83) mas` in `P2_quad`; `(3.07, 2.80) mas` in `P3_cub`).
- **Color / DCR:** Theoretical Mauna Kea $K$-band DCR at $z = 1.49^\circ$ ($\tan z = 0.026$) is **`0.039 mas`** (`0.026 mas/mag BP-RP`). Across all 22 LOO controls in `P3_cub`, Spearman tests against `BP-RP`, `J-K`, `x_full`, `y_full`, `r_opt`, `peak_snr`, `x_mod1`, `y_mod1`, `x_mod2` all yield $p \in [0.19, 0.98]$ (one marginal `y_mod2 vs xi` $p = 0.015$, Bonferroni $p = 0.30$, while direct phase injection proves `< 0.1 mas` RMS bias). Red M-dwarf controls ($N = 7$, `BP-RP >= 2.1`) show zero bias: mean `(+1.49, -1.78) mas` (`P2_quad`) and `(+0.65, -1.90) mas` (`P3_cub`, median $d^2 = 1.55$).

| Variant | $N_{\rm ref}$ | dof | Floor $(\alpha^*, \delta)$ [mas] | $\Delta\alpha^*$ [mas] | $\Delta\delta$ [mas] | $\sigma(\alpha^*, \delta)$ [mas] | Mahalanobis | $p_{\rm Hotelling}$ | Ctrl Pct |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`V0_primary_all22` (Frozen Primary $P_2$)** | **22** | **16** | **(5.53, 5.39)** | **-4.05** | **+2.09** | **(6.26, 6.10)** | **0.67$\sigma$** | **0.813** | **27.3%** |
| `V0b_primary_cons_boot84` | 22 | 16 | (6.34, 6.18) | -4.05 | +2.09 | (7.15, 6.97) | 0.58$\sigma$ | 0.853 | 18.2% |
| `V1_train14_only` (Zero Audit stars) | 14 | 8 | (4.22, 2.27) | +0.43 | -0.05 | (5.15, 2.86) | 0.09$\sigma$ | 0.997 | 0.0% |
| `V2_zpn9_phys` (Physical ZPN 9p) | 22 | 35 | (19.52, 6.92) | +7.84 | +0.06 | (19.52, 6.92) | 0.40$\sigma$ | 0.927 | 9.1% |
| **`V3_poly3_cub` (Cubic 4-Quadrant $P_3$)** | **22** | **12** | **(3.67, 3.32)** | **+1.95** | **-0.01** | **(4.80, 4.36)** | **0.41$\sigma$** | **0.927** | **4.5%** |
| `V3b_poly3_cub_boot84` | 22 | 12 | (4.12, 3.74) | +1.98 | +0.03 | (5.37, 4.88) | 0.37$\sigma$ | 0.940 | 4.5% |
| `V4_quad_bprp` ($P_2 + G_{\rm BP}-G_{\rm RP}$) | 22 | 15 | (5.55, 5.56) | -5.36 | +1.87 | (6.46, 6.45) | 0.83$\sigma$ | 0.729 | 36.4% |
| `V5_quad_jmk` ($P_2 + J-K_s$) | 22 | 15 | (5.15, 5.36) | -5.90 | +2.80 | (5.92, 6.16) | 1.03$\sigma$ | 0.621 | 40.9% |
| `V4b_cub_bprp` ($P_3 + G_{\rm BP}-G_{\rm RP}$) | 22 | 11 | (3.86, 3.54) | +1.22 | -0.89 | (5.46, 5.03) | 0.29$\sigma$ | 0.962 | 4.5% |
| `V6_hyb4_free` (Free 4-sub Hybrid) | 22 | 16 | (5.49, 5.29) | -4.44 | +2.06 | (6.21, 5.98) | 0.73$\sigma$ | 0.783 | 31.8% |
| `V7_mof4_free` (Free 4-sub Moffat) | 22 | 16 | (5.47, 5.34) | -4.98 | +3.80 | (6.18, 6.04) | 0.92$\sigma$ | 0.681 | 36.4% |
| `V8_naive_mof` (Single-lattice Moffat) | 22 | 16 | (5.45, 5.36) | -4.41 | +4.33 | (6.17, 6.06) | 0.92$\sigma$ | 0.677 | 31.8% |
| `V9_ols_equal` / `V10_huber_wls` | 22 | 16 | (5.47, 5.40) | -4.04 | +2.08 | (6.20, 6.12) | 0.67–0.68$\sigma$ | 0.813 | 22.7–27.3% |
| `V11_leave_xlt500_out` (Pure edge extrap.) | 18 | 12 | (4.39, 5.81) | +1.99 | +3.54 | (8.31, 10.85) | 0.43$\sigma$ | 0.918 | 11.1% |
| `V12_no_se_corner_N21` (Drop far-SE star) | 21 | 15 | (4.67, 3.42) | -2.14 | -0.12 | (5.36, 3.96) | 0.41$\sigma$ | 0.924 | 9.5% |

---

## 4. Empirical Injection-Recovery, Gaia Absorption & PA-Gap Audit

![Empirical K-G Injection Response, Gaia Absorption, and 5 Gyr Cool-Blend SNR](figures/fig2_injection_response_and_gaia_absorption.png)

- **Anti-Inverse-Crime Empirical Injections (2,304 full `C3_hyb4_fixjit` refits):** Injecting real same-exposure `EPIC_211905604` PSFs with `+`/`-` signs and shot noise across `12 seps × 12 PAs × 8 ΔK` agrees with red M-dwarf PSF `EPIC_211904735` to `0.6%` (`median ratio = 1.0056`, range `[0.983, 1.020]`) and with direct injections into 3 Held-Out Audit controls to `4%` (`median = 0.960`, IQR `[0.892, 0.983]`). `+`/`-` asymmetry stays small (`0.43–1.46 mas` across `0.15"–0.70"` at $\Delta K = 3.5$).
- **Gaia DR4 Fitted-Position Absorption (47 Real Transits):** Projecting companion AL perturbations through EPIC 211904757's exact $2\times 47$ Gaia 6p absorption operator $\mathbf{A}_{K|G}$ at `2016.0574` TCB reveals:
  - Gaia's 47-transit scan angles have a `2.28x` directional anisotropy ($\langle\cos^2(\mathrm{PA}-\psi_k)\rangle = 0.305$ at $\mathrm{PA} = 105^\circ$ vs `0.695` at $\mathrm{PA} = 15^\circ$).
  - For **cool blends with $\Delta G \ge 5.0$** ($f_G \le 0.01$), Gaia absorption differs by `< 2.5 mas` across `G_primary`, `G_al_ac_window`, and `G_unres_phot` (at $0.50'', 0.090\,M_\odot$, `G_primary` and `G_al_ac_window` agree to `< 0.3 mas` because Gaia's narrow $0.18''$ AL LSF already resolves $0.50''$, while worst-case unresolved `G_unres_phot` reduces $\mu_{\rm net}$ by `5.7 mas`).
- **PA-Gap Audit:** Because EPIC 211904757's `V0_primary_all22` residual sits at `(-4.05, +2.09) mas` (`PA = 297°`), signed target $\Delta\chi^2$ is smallest around `PA ≈ 300°` and largest around `PA ≈ 60°–120°` (e.g., at `0.50", ΔK=3.0, ΔG=6.0`: $\Delta\chi^2_{\rm Q2} \in [+7.00, +20.65]$, `SNR ∈ [3.38, 4.35]`; under `P3_cub`: $\Delta\chi^2_{\rm C3} \in [+18.43, +30.17]$, `SNR ∈ [4.65, 5.62]`). No zero-sensitivity PA blind spot exists in either model, though `PA ~ 300°` (`Q2`) / `60°` (`C3`) is the weakest direction and must be respected via the full 2D signed covariance.

### 5 Gyr Physical Cool/Ultracool Companion Power (`ultra211` Contrasts, `G_al_ac_window`)

| $M_2$ ($M_\odot$) | $\Delta K_s$ | $\Delta G$ | Best $\rho$ (`"`) | Net $|\boldsymbol{\mu}_{K-G}|$ [mas] | `Q2` SNR | `Q2` $P_{2\sigma} / P_{3\sigma}$ | Signed $\Delta\chi^2_{\rm Q2}$ (`min..max`) | `C3` SNR | `C3` $P_{2\sigma} / P_{3\sigma}$ | Honest Regime Verdict |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `0.120` | 2.10 | 2.92 | `0.70` (`0.30`) | 54.8 (31.6) | 9.14 (5.28) | **100% / 100%** (99% / 80%) | `[+56.8..+104.2]` (`[+12.5..+40.3]`) | 12.04 (6.95) | **100% / 100%** (100% / 98%) | Strong $3\sigma$ exclusion down to `0.25"` |
| `0.100` | 2.67 | 3.96 | `0.70` (`0.50`) | 33.5 (31.0) | 5.59 (5.17) | **100% / 89%** (99% / 79%) | `[+19.0..+40.5]` (`[+14.0..+35.7]`) | 7.37 (6.81) | **100% / 99%** (100% / 98%) | Strong $3\sigma$ exclusion across `0.40"–1.00"` |
| `0.090` | 3.07 | 4.85 | `0.70` (`0.50`) | 23.5 (21.8) | 3.93 (3.64) | **88% / 37%** (82% / 28%) | `[+8.0..+20.9]` (`[+5.8..+18.5]`) | 5.17 (4.79) | **99% / 67%** (97% / 53%) | Strong likelihood / moderate $3\sigma$ power (`0.5"–0.8"`) |
| `0.085` | 3.34 | 5.36 | `0.70` (`0.50`) | 18.6 (17.2) | 3.10 (2.87) | 66% / 13% (58% / 9%) | `[+4.1..+13.9]` (`[+2.9..+11.9]`) | 4.08 (3.77) | 88% / 28% (82% / 18%) | Moderate $2\sigma$ / likelihood leverage only |
| `0.080` | 3.84 | 6.33 | `0.70` (`0.50`) | 11.9 (11.0) | 1.98 (1.83) | 26% / 1.4% (22% / 0.9%) | `[+0.8..+6.5]` (`[+0.4..+5.5]`) | 2.61 (2.41) | 42% / 2.1% (34% / 1.2%) | Weak likelihood leverage; **no $3\sigma$ power** |
| `0.075` | 4.78 | 7.97 | `0.70` (`0.50`) | 5.0 (4.6) | 0.84 (0.77) | 4.6% / 0.0% (4.1% / 0.0%) | `[-0.4..+1.7]` (`[-0.4..+1.5]`) | 1.11 (1.02) | 5.3% / 0.0% (4.5% / 0.0%) | **Noninformative** (signal $\le 1\sigma$ floor) |

---

## 5. `wfcam211` Image-Reuse Covariance Audit & Non-Double-Counted Decision Rule

![Image-Reuse Covariance Audit and Non-Double-Counted Regime Substitution](figures/fig3_wfcam_covariance_and_regime_substitution.png)

1. **Empirical Control Covariance (`N = 22` Strict-OOS Controls, `0.25"–2.00"`):** Across all 11 separations, directional Pearson correlation between `wfcam211` $T_{\rm cal}(\rho, \mathrm{PA})$ and `irpos211` $z_{\rm ast,\parallel}(\mathrm{PA})$ stays within $r_\parallel \in [-0.007, +0.043]$ (`Q2`, all 5,000-draw star-permutation $p \ge 0.146$) and $r_\parallel \in [-0.017, +0.023]$ (`C3`, all $p \ge 0.535$). Pure Monte Carlo photon-noise coupling on EPIC 211904757 (`120 draws`) is $r_{\rm phot} = +0.093\text{--}+0.123$, diluted by $\sigma_{\rm phot}/\sigma_{\rm tot} = 0.057$ to an effective total correlation contribution of **$\le 0.007$**.
2. **Mandatory Non-Double-Counting Rules (Validated at `0/22` Control False Positives):** Because `irpos211` and `wfcam211` reuse the exact same target UKIRT pixel array, **downstream orbit/FPP syntheses must NEVER multiply their likelihoods at the same $(\rho, \mathrm{PA}, \Delta K)$**. Two strictly conservative, non-double-counted rules are exported in [`results/non_double_counted_joint_rule_table.csv`](results/non_double_counted_joint_rule_table.csv):
   - **Rule A (Recommended Primary — Pre-Determined Regime Substitution):** Substitute **`irpos211` ONLY** inside $\rho \in [0.15'', 0.70'']$ (`12–56 au`) and **`wfcam211` ONLY** for $\rho \ge 0.75''$ (`60–159 au`). Selected purely from null-free expected power, this unlocks `+47% to +94%` $3\sigma$ completeness gain at $\Delta K = 2.5$ (`0.30"–0.60"`) and `+21% to +45%` (`Q2`) / `+41% to +75%` (`C3`) at $\Delta K = 3.0$ (`0.40"–0.60"`) with **zero image double-counting**.
   - **Rule B (Arbitrary-Correlation-Safe Bonferroni Max-Detector):** Split $3\sigma$ FPF equally ($\alpha_{\rm each} = 0.00135 \Rightarrow$ Hotelling $T^2_{\rm crit} = 22.61$ for `Q2`, `27.90` for `C3`; `0/22` control FPs), or bound joint likelihood ratio conservatively by $\mathrm{LR}_{\rm joint} \ge \max(\mathrm{LR}_{\rm irpos}, \mathrm{LR}_{\rm wfcam})$ (never their product).

---

## 6. Explicit Limitations & Portable Deliverables (`./irpos211`)

- **Limitations Preserved:** (1) Retrospective characterization of a previously inspected target image; no standalone validation or discovery claim. (2) Astrometric precision (`4.4–6.3 mas`) is fundamentally limited by short-exposure (`2×5 s` per microstep) atmospheric differential image motion and Cam 3 wide-field distortion across $N = 22$ field stars, rendering `irpos211` **noninformative** for $\Delta K \gtrsim 4.0\text{--}5.0$ (`M2 <= 0.075–0.080 Msun`). (3) Blind Audit-8 revealed `~10–30 mas` cubic distortion in the empty SE corner; reporting both frozen `P2_quad` (primary) and `P3_cub` (cubic variant) brackets this systematic transparently (`6.0 mas` $\Delta\alpha^*$ shift, both $< 0.7\sigma$ from zero). (4) Because `EPIC_211892816` showed self-parity mod-2 wrapping for offsets $> 1.0\,\mathrm{pix}$ (`> 200 mas`), independent in-cutout anchoring (verified here via SE & NE field stars) is essential for large-offset immunity.
- **Governance & Manifest:** [`PROTOCOL.md`](PROTOCOL.md), [`protocol.lock.json`](protocol.lock.json), [`MANIFEST.json`](MANIFEST.json).
- **Portable Pipeline (`python -B`, single thread, zero network):** [`scripts/irpos_core.py`](scripts/irpos_core.py), [`scripts/01_train_diagnostics.py`](scripts/01_train_diagnostics.py), [`scripts/02_blind_audit_and_positives.py`](scripts/02_blind_audit_and_positives.py), [`scripts/03_calibrate_and_unblind_target.py`](scripts/03_calibrate_and_unblind_target.py), [`scripts/04_injection_recovery_and_gaia_absorption.py`](scripts/04_injection_recovery_and_gaia_absorption.py), [`scripts/05_wfcam_covariance_and_joint_rule.py`](scripts/05_wfcam_covariance_and_joint_rule.py), [`scripts/06_make_figures_and_manifest.py`](scripts/06_make_figures_and_manifest.py).
- **Machine-Readable Evidence & Response Tables:** [`results/stageB_blind_audit8.csv`](results/stageB_blind_audit8.csv), [`results/stageB_positive_controls.csv`](results/stageB_positive_controls.csv), [`results/all22_controls_loo.csv`](results/all22_controls_loo.csv), [`results/target_sensitivity_variants.csv`](results/target_sensitivity_variants.csv), [`results/target_irpos_summary.json`](results/target_irpos_summary.json), [`results/ukirt_k_centroid_response_grid.csv`](results/ukirt_k_centroid_response_grid.csv), [`results/irpos_pa_response_and_exclusion_grid.csv`](results/irpos_pa_response_and_exclusion_grid.csv), [`results/irpos_physical_cool_blend_power.csv`](results/irpos_physical_cool_blend_power.csv), [`results/wfcam_irpos_control_covariance.csv`](results/wfcam_irpos_control_covariance.csv), [`results/non_double_counted_joint_rule_table.csv`](results/non_double_counted_joint_rule_table.csv), [`results/wfcam_covariance_and_joint_rule_summary.json`](results/wfcam_covariance_and_joint_rule_summary.json).
- **Figures:** [`figures/fig1_cam3_astrometry_and_controls.png`](figures/fig1_cam3_astrometry_and_controls.png), [`figures/fig2_injection_response_and_gaia_absorption.png`](figures/fig2_injection_response_and_gaia_absorption.png), [`figures/fig3_wfcam_covariance_and_regime_substitution.png`](figures/fig3_wfcam_covariance_and_regime_substitution.png).
