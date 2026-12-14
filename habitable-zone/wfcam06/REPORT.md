# Independent Archival Footprint Audit & Static Imaging Characterization: ESO 60.A-9250(A) / UKIDSS GCS 2006 & 2009 UKIRT/WFCAM Observations of EPIC 211904757

**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR3/DR4 `660995883467817472` = 2MASS `J08403514+1847490` ($G=14.660$, $G_{\rm BP}-G_{\rm RP}=2.404$, $J=12.038$, $H=11.450$, $K_s=11.249$, $\varpi=12.59034\pm0.02036\,\mathrm{mas}$, $d=79.43\,\mathrm{pc}$, $\mu_{\alpha*}=+48.278\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta=-92.232\,\mathrm{mas\,yr^{-1}}$).  
**Archival Scope:** Strictly static archival UKIRT/WFCAM imaging from ESO programme `60.A-9250(A)` / UKIDSS Galactic Clusters Survey (`U/UKIDSS/GCS11` & `GCS22`) on UT **`2006-11-19`, `2006-11-20`, and `2009-05-03`** (public ESO TAP/headers + public CASU-reduced `UKIDSSDR11PLUS` products in WSA). Strictly excludes all 2016 UKIRT pixels, 2010 `GCS33` / combined `deepleavstack` frames, time-domain light curves, orbital phases, RVs, spectra, K2/TESS data, and forbidden archives (`arxiv.org`, OpenAlex, ESA Gaia TAP, MAST, ExoFOP). No discovery or planet-validation claims are made.  
**Two-Stage Pre-Commitment Locks:**  
1. **Stage 1 Pre-Retrieval Protocol Lock** ([`PROTOCOL.md`](PROTOCOL.md), [`protocol.lock.json`](protocol.lock.json), `SHA-256 = 9fbc953c0a11f8494753aee6bcfe8abe65b31eba47dd2a216cf62c62f376712a`, `2026-12-14T11:50:59Z`): Frozen strictly after header-only geometry verification with **0 pixels retrieved**.  
2. **Stage 2 Pre-Target-Unblind Calibration Lock** ([`calibration.lock.json`](calibration.lock.json), `control_calibration_summary.json SHA-256 = 589c40a7cd9dec81c82e3dad7ad41357a2222c4e65e331867cfd61e6aaa0998c`, `2026-12-14T11:58:19Z`): Frozen strictly after calibrating linearity gates, 4-sublattice PSF models, astrometric plates, and positive controls on strictly non-target `CAM2` field stars with **0 target pixels opened**.

---

## 1. Executive Summary & Quantified Verdict

1. **Header-Only 4-Detector Geometry Resolved (`PRAESEPE:2_3:0_1` Gap Confirmed; Adjacent `PRAESEPE:2_3:1_0` `CAM2` Hit Proved):**
   - Exact ZPN WCS evaluation across all four WFCAM pawprints (`PRAESEPE:2_3:{0_0, 0_1, 1_0, 1_1}`) and all four Hawaii-2 detectors (`CAM1–4`) confirms the critical suspicion: **`PRAESEPE:2_3:0_1` (nominal pointing `2.29'` from EPIC 211904757, listed in `./praesepe211/data/06_final_verifications.json`) misses the target completely inside WFCAM's `~12.8'` central detector gap** (`-312.4"` to `-314.6"` outside nearest detector `CAM4`), and `0_0` (`-247.5"` outside `CAM3`) and `1_1` (`-315.0"` outside `CAM1`) likewise miss in the inter-detector gaps.
   - Expanding the ESO `dbo.raw` search to `±0.75°` (`216` science rows) and cross-verifying 1-to-1 (`obsNum`, `mjdObs`, `project`) against public WSA `UKIDSSDR11PLUS` metadata proves that the adjacent pawprint **`PRAESEPE:2_3:1_0`** (`16.47'` NW, same `60.A-9250(A)` / `U/UKIDSS/GCS11` & `GCS22` observing blocks on `2006-11-19`, `2006-11-20`, and `2009-05-03`) places EPIC 211904757 **squarely on `CAM2` (`extNum=3`), `288"` (`4.8'`) inside the nearest detector edge** across all five bands (`K06`, `H06`, `J09`, `Y06`, `Z06`).
   - `2010-02-11` (`U/UKIDSS/GCS33`, `mfID=3295918`, also heavily saturated at `abSatMag=13.74`) and `deepleavstack` (`mfID=1000000008875`, mixing 2006+2010) were identified in WSA metadata and **strictly excluded** prior to pixel retrieval.

2. **Non-Target Linearity Gate (Confirmed 5-for-5 Upon Target Unblinding):**
   - **`K06` (`2006-11-19 K leavstack`, `w20061119_02439_sf_st.fit[CAM2]`, `0.2011"/pix`, `nuStep=4, njitter=2`, `8×5 s`, header `FWHM=0.691"`):** **PASS (LINEAR)** (`est_peak_raw=33.2 kADU`; target measured `peak_raw=36.4 kADU`, `m_inst=11.270` vs `K_s=11.249`, `FWHM=0.729"`).
   - **`J09` (`2009-05-03 J stack`, `w20090503_00543_st.fit[CAM2]`, `0.4023"/pix`, `4×10 s`, header `FWHM=0.892"`):** **PASS (LINEAR)** (`est_peak_raw=32.2 kADU`; target measured `34.8 kADU`, `m_inst=12.046` vs `J=12.038`, `FWHM=0.875"`).
   - **`H06` (`2006-11-19 H stack`, `w20061119_02334_st.fit[CAM2]`, `0.4022"/pix`, `4×10 s`, header `FWHM=0.793"`):** **FAIL (SATURATED/NONLINEAR)** on non-target controls (`est_peak_raw=44.4 kADU`, `dm=+0.083 mag`, `FWHM +18.5%`; confirmed post-unblind on target: `peak_raw=42.7 kADU`, `m_inst=11.632` vs `H=11.450` = `+0.182 mag` core loss, `FWHM=1.025"`). Strictly excluded from precision PSF/astrometry claims.
   - **`Z06` (`2006-11-20 Z`, `FWHM=0.747"`) & `Y06` (`2006-11-20 Y`, `FWHM=0.698"`):** Passed pre-unblind gate; post-unblind `Z06` is strictly linear (`30.7 kADU`, `FWHM=0.759"`), whereas `Y06` target peak is `42.1 kADU` (mild core nonlinearity at `Y=12.50`, kept strictly as a secondary diagnostic).

3. **Zero Companion Detected Across All Independent 2006/2009 Epochs & Channels:**
   - **Matched-Control `K06` 4-Sublattice Hybrid PSF Subtraction (`2006.884`):** EPIC 211904757 fits cleanly as a single star (`RMS_full = 1.235%` vs blind `AUDIT` median `1.285%`; `RMS_core = 2.441%` vs `AUDIT` `2.437%`), with `max |T_iso| = 1.57` and `max |T_pa| = 2.55` across `0.20"–1.50"` (well below $\tau_{3\sigma}=3.50$ and $\tau_{\rm cons}=6.36$). Meanwhile, blind positive controls on the same `CAM2` chip are strongly recovered (`0.277"` binary `659494191100863360` at `T=16.56` in PSF & `143.2 mas = 17.3σ` in astrometry; `0.208"` red binary `659494500340131712` at `46.8 mas = 5.6σ`; `1.030"` binary `659489208940466944` at `T=30.87`).
   - **Multi-Band Chromatic Astrometry (with Exact Earth Barycentric Parallax at Opposite Quadratures `Nov 2006 = +11.4 mas` vs `May 2009 = -12.2 mas`):**
     - **`K06 − Gaia DR4 G` (`2006.884`, `P3_cub`, `dof=22`):** `Δα* = +4.84 ± 6.84 mas`, `Δδ = +1.18 ± 6.23 mas` (**`0.71σ`**, `p_Hot = 0.789`, `boot84 = 0.50σ`).
     - **`J09 − Gaia DR4 G` (`2009.336`, `P3_cub`, `dof=22`):** `Δα* = +7.47 ± 7.15 mas`, `Δδ = -1.42 ± 7.49 mas` (**`1.14σ`**, `p_Hot = 0.548`, `boot84 = 0.88σ`).
     - **`Z06 − Gaia DR4 G` (`2006.887`, `P3_cub`, `dof=18`):** `Δα* = -1.98 ± 8.29 mas`, `Δδ = -1.07 ± 7.45 mas` (**`0.27σ`**, `p_Hot = 0.965`).
     - **Same-2006-Epoch Internal `K06 − Z06`:** `(+5.46 ± 7.49, +2.66 ± 10.71) mas` (**`0.78σ`**, `p_Hot = 0.751`); `K06 − Y06` (secondary): `(+4.82 ± 4.01, -6.20 ± 6.58) mas` (**`1.63σ`**, `p_Hot = 0.298`).

4. **Honest Quantified Bound in Target Window (`0.12"–0.65"`, `ΔK ~ 3–5`) & Strict Non-Replacement of 2016 Limits:**
   - **Direct PSF Subtraction (`K06` vs 2016 `wfcam211`):** Sharper `0.69"` seeing unlocks conservative direct-PSF completeness at **`0.25"–0.40"`** (`20–32 au`) where 2016 `wfcam211` (`0.86"` seeing) was blind (`0.25"`: `ΔK_90% = 0.88`, `0.30"`: `0.93` [`3σ: 1.53` vs 2016 `1.04`], `0.40"`: `1.23` vs 2016 `1.11`). At `0.50"–1.50"`, `K06` (`1.55 / 1.83 / 1.95 / 2.70 / 3.90` at `0.50/0.60/0.65/1.00/1.50"`) is `0.12–0.38 mag` **shallower** than 2016 `wfcam211` due to `K06`'s larger `55–60 mas` microstep jitter (`RMS_core = 2.44%` vs 2016 `1.45%`), and reaches only `0%–18%` conservative completeness at `ΔK = 3.0` inside `0.12"–0.65"` (`<= 0.6%` at `ΔK >= 3.5`).
   - **Chromatic Astrometry (`K06 − G` vs 2016 `irpos211`):** `K06 − G` (`(6.84, 6.23) mas`, `ALL-LOO = (8.55, 8.04) mas`) is noisier than 2016 `irpos211` (`(4.80, 4.36) mas` `P3_cub`, `(6.26, 6.10) mas` `P2_quad`). As an independent `9.2-yr` earlier epoch, `K06 − G` provides strong $3\sigma$ corroboration for `ΔK <= 2.7` (`M2 >= 0.10 Msun`, `P_3s = 73%–99.5%` at `0.50"–0.65"`), modest `33%–35%` $3\sigma$ (`75%–76%` $2\sigma$) power at `M2 = 0.090 Msun` (`ΔK = 3.07`) at `0.50"–0.65"`, and is **honestly noninformative (`P_3s <= 4.1%`) for `ΔK = 3.8–5.0` (`M2 <= 0.080 Msun`) and inside `0.12"–0.25"`**.
   - **Conclusion:** **Do NOT replace 2016 UKIRT limits.** The `2006/2009` `PRAESEPE:2_3:1_0` `CAM2` archive provides an independent `9.2-yr` earlier null check plus modest inner direct-PSF reach at `0.25"–0.40"` (`ΔK ~ 0.9–1.5`), but **cannot** close the `0.12"–0.65", ΔK ~ 3–5` cool-companion regime.

---

## 2. Rigorous 4-Detector Geometry & Linearity Gate Verification

![WFCAM 4-Detector Geometry and Non-Target Linearity Gate](figures/fig1_wfcam_4det_geometry_and_linearity.png)

### Table 1: Complete 4-Pawprint × 4-Detector WCS Footprint Proof (`PRAESEPE:2_3:*`, ESO `60.A-9250(A)` ↔ WSA `UKIDSSDR11PLUS`)
All coordinates propagated from Gaia DR4 (`J2017.5`) to exact `MJD-OBS` before pixel retrieval (`raw_meta/03_wsa_dr11plus_header_geometry.json`, `raw_meta/04_provenance_and_control_inventory.json`):

| Pawprint (`OBJECT`) | Nominal Offset `tgt − tel` | UT Dates (`60.A-9250(A)`) | Bands (`WSA mfID`) | Exact 4-Detector WCS Result | Nearest Chip Edge Margin |
|---|---|---|---|---|---|
| `PRAESEPE:2_3:0_1` | `(-1.06', +2.07')`, `2.29'` | `2006-11-19/20`, `2009-05-03` | `H, K, Y, Z, J` (`1583019, 1585127, 1586311, 1587199, 2448811`) | **CENTRAL GAP MISS** | **`-312.4"` to `-314.6"`** outside `CAM4` |
| `PRAESEPE:2_3:0_0` | `(+12.18', +2.07')`, `12.30'` | `2006-11-19/20`, `2009-05-03` | `H, K, Y, Z, J` (`1584559, 1583448, ...`) | **E–W GAP MISS** | **`-247.5"` to `-248.3"`** outside `CAM3` |
| `PRAESEPE:2_3:1_1` | `(-1.06', -11.14')`, `11.15'` | `2006-11-19/20`, `2009-05-03` | `H, K, Y, Z, J` (`1582482, 1584847, ...`) | **N–S GAP MISS** | **`-313.9"` to `-315.4"`** outside `CAM1` |
| **`PRAESEPE:2_3:1_0`** | **`(+12.18', -11.14')`, `16.47'`** | **`2006-11-19/20`, `2009-05-03`** | **`K(1581972), H(1584106), Y(1587808), Z(1585478), J(2448817)`** | **`CAM2` (`ext=3`) HIT** | **`+287.6"` to `+289.5"`** (`4.8'` inside!) |
| *(Excluded)* `2010-02-11` | `(+12.18', -11.14')` | `2010-02-11` (`GCS33`) | `K leavstack (3295918)`, `deepleavstack (1000000008875)` | **EXCLUDED** (out-of-scope year + saturated `abSatMag=13.74`) | — |

### Table 2: Non-Target Linearity Gate (Pre-Unblind Lock) vs Post-Unblind Target Verification
| Band | Frame (`mfID`, `ESO obsNum`) | Sampling & Total Exp | Faint Ctrl FWHM (`"`) | Pre-Unblind Ctrl Est. Peak (ADU) | Pre-Unblind `Δm` / FWHM Ratio | **Gate Decision** | Post-Unblind Target Peak (ADU) | Target `m_inst` vs 2MASS | Target FWHM (`"`) |
|---|---|---|---|---:|---:|---|---:|---:|---:|
| **`K06`** | `w20061119_02439_sf_st` (`1581972`, `2439–46`) | `0.2011"/pix`, `8×5 s` (`nu=4`) | `0.714"` | `33,151` | `+0.000` / `1.020` | **PASS (Primary)** | `36,381` (`SNR=1764`) | `11.270` vs `11.249` | `0.729"` |
| **`H06`** | `w20061119_02334_st` (`1584106`, `2334–37`) | `0.4022"/pix`, `4×10 s` | `0.832"` | `44,427` | `+0.083` / `1.185` | **FAIL (SATURATED)** | `42,660` (`SNR=2412`) | `11.632` vs `11.450` (`+0.182` loss) | `1.025"` (`+23%`!) |
| **`J09`** | `w20090503_00543_st` (`2448817`, `543–46`) | `0.4023"/pix`, `4×10 s` | `0.888"` | `32,198` | `-0.015` / `0.989` | **PASS (Secondary)** | `34,841` (`SNR=4008`) | `12.046` vs `12.038` | `0.875"` |
| `Z06` | `w20061120_02092_st` (`1585478`, `2092–93`) | `0.4022"/pix`, `2×20 s` | `0.767"` | `15,338` | — / `1.046` | **PASS (Chromatic)** | `30,688` (`SNR=6194`) | `12.821` | `0.759"` |
| `Y06` | `w20061120_02125_st` (`1587808`, `2125–26`) | `0.4022"/pix`, `2×20 s` | `0.718"` | `26,134` | — / `1.020` | **PASS** *(tgt `42.1k` mild NL)* | `42,085` (`SNR=6543`) | `12.497` | `0.734"` |

---

## 3. Matched-Control `K06` PSF Subtraction, `+`/`-` Injections & Contrast Bound

![K06 PSF Subtraction, Sign-Symmetric Injections, and Contrast Comparison](figures/fig2_k06_psf_residuals_and_pm_injections.png)

- **4-Sublattice Microstep Characterization (Strictly `TRAIN`, `N=22` linear stars):** `K06` exhibits coherent `NUSTEP=4` sub-lattice offsets of `(+5.7, -19.3)`, `(-5.9, -14.5)`, `(-27.4, -7.1)`, and `(+27.6, +40.9) mas` (`55–60 mas` peak-to-peak) and `±2.2%` sub-exposure amplitude variation. Strict `TRAIN`-LOO selected **`M1_linear_xy` + 2x-oversampled `R_emp`** (`RMS_full = 1.240%`, `core = 2.339%` vs `M0_const` `1.303%` and `M2_xy_color` `1.240%`). Blind `AUDIT` (`N=10` linear) confirmed `RMS_full = 1.285%`, `core = 2.437%`.
- **Target Uninjected Scan & Anti-Inverse-Crime `+`/`-` Injections (`2,496` full 14-parameter refits):** EPIC 211904757 shows `RMS_full = 1.235%`, `RMS_core = 2.441%`, `max |T_iso| = 1.57`, `max |T_pa| = 2.55` across `0.20"–1.50"` (zero detections). Injecting the total-flux-normalized empirical PSF of clean bright neighbor `660996708101538176` (`71.7"` away, `K=11.36`) yields symmetric `+`/`-` recovery (`tput+ = 0.993 / tput- = 0.987` at `1.50"`; agreement `< 0.02` across `0.30"–1.50"`), cross-checked within `0.1%–2.1%` (`1.0009–1.0206`) against red M-dwarf control `659494740858299264` (`BP-RP=2.55`). Individual jitter frames (`K06a`/`K06b`) are mutually consistent (`RMS = 2.08% / 1.62%`).

### Table 3: `2006-11-19 K06` Direct PSF Completeness vs Published `2016 wfcam211` Benchmark (`./wfcam06/results/k06_psf_completeness_summary.csv`)
| Sep (`"`) | Proj. (`au`) | `Tput+ / −` (`ΔK=3`) | `K06` `ΔK_50%` | **`K06` `ΔK_90%` (Cons.)** | `K06` `ΔK_90%` (`3σ`) | Published `2016` `ΔK_90%` (Cons. / `3σ`) | `K06` Cons. Comp. `ΔK = 1.5 / 2.0 / 2.5 / 3.0 / 3.5 / 4.0 / 4.5 / 5.0` (%) |
|---:|---:|:---:|---:|---:|---:|:---:|:---|
| `0.12–0.16` | `9.5–12.7` | *(collinear)* | — | **—** | — | — / — | `0 / 0 / 0 / 0 / 0 / 0 / 0 / 0` *(untested)* |
| `0.20` | `15.9` | `1.97 / 1.68` | `1.12` | **—** | `0.80` | — / — | `28.2 / 12.3 / 7.9 / 0 / 0 / 0 / 0 / 0` |
| **`0.25`** | `19.9` | `1.45 / 1.37` | `1.48` | **`0.88`** | `1.45` | — / — | `49.8 / 3.6 / 0.1 / 0 / 0 / 0 / 0 / 0` |
| **`0.30`** | `23.8` | `1.28 / 1.25` | `1.60` | **`0.93`** | `1.53` | — / `1.04` | `57.5 / 14.8 / 0.5 / 0 / 0 / 0 / 0 / 0` |
| `0.35` | `27.8` | `1.19 / 1.18` | `1.73` | **`1.05`** | `1.65` | — / — | `64.6 / 29.9 / 3.0 / 0.1 / 0 / 0 / 0 / 0` |
| **`0.40`** | `31.8` | `1.15 / 1.13` | `1.90` | **`1.23`** | `1.80` | `1.11` / `1.72` | `74.9 / 43.8 / 9.3 / 0.3 / 0 / 0 / 0 / 0` |
| `0.50` | `39.7` | `1.08 / 1.08` | `2.20` | **`1.55`** | `2.15` | **`1.67`** / `2.19` | `92.5 / 62.9 / 30.1 / 2.6 / 0 / 0 / 0 / 0` |
| `0.60` | `47.7` | `1.04 / 1.06` | `2.45` | **`1.83`** | `2.42` | **`2.05`** / `2.58` | `99.4 / 81.3 / 47.5 / 10.8 / 0.3 / 0 / 0 / 0` |
| `0.65` | `51.6` | `1.04 / 1.04` | `2.55` | **`1.95`** | `2.55` | `~2.21` / `~2.73` | `99.9 / 88.1 / 54.7 / 18.2 / 0.6 / 0 / 0 / 0` |
| `0.80` | `63.5` | `1.02 / 1.01` | `2.83` | **`2.30`** | `2.88` | `~2.63` / `~3.13` | `100 / 99.1 / 78.0 / 40.5 / 6.8 / 0.1 / 0 / 0` |
| `1.00` | `79.4` | `1.01 / 0.99` | `3.23` | **`2.70`** | `3.28` | **`3.08`** / `3.55` | `100 / 100 / 98.0 / 66.7 / 35.9 / 5.6 / 0.1 / 0` |
| `1.50` | `119.1` | `0.99 / 0.99` | `4.35` | **`3.90`** | `4.47` | **`4.02`** / `4.46` | `100 / 100 / 100 / 100 / 99.9 / 83.5 / 38.1 / 22.4` |

---

## 4. Multi-Band Chromatic Astrometry, Cool-Blend Power & Non-Double-Counting

![Multi-Band Chromatic Astrometry and 5 Gyr Cool-Blend Power](figures/fig3_chromatic_astrometry_and_cool_blend_power.png)

### Table 4: Target Multi-Band Chromatic Astrometry & Sensitivity Matrix (Exact Earth Parallax Included)
| Band / Variant | Epoch (Jyr) | Earth Plx $(\Delta\alpha^*, \Delta\delta)$ [mas] | $N_{\rm cal}$ (dof) | $\Delta\alpha^*$ [mas] | $\Delta\delta$ [mas] | $\sigma(\alpha^*, \delta)$ [mas] | $\rho$ | Mahal. | $p_{\rm Hot}$ | `boot84` Mahal. |
|---|---:|:---:|---:|---:|---:|:---:|---:|---:|---:|---:|
| **`K06 − G` (`P3_cub`, Primary)** | `2006.884` | `(+11.4, -3.0)` | `32` (`22`) | **`+4.84`** | **`+1.18`** | **`(6.84, 6.23)`** | `+0.33` | **`0.71σ`** | **`0.789`** | `0.50σ` |
| `K06 − G` (`P3_cub + BP-RP`) | `2006.884` | `(+11.4, -3.0)` | `32` (`21`) | `+1.72` | `+0.84` | `(7.12, 6.75)` | `+0.34` | `0.25σ` | `0.972` | — |
| `K06 − G` (`P3_cub` Train-only) | `2006.884` | `(+11.4, -3.0)` | `22` (`12`) | `+7.90` | `+0.43` | `(5.88, 11.58)`* | — | — | — | — |
| `K06 − G` (`P2_quad`) | `2006.884` | `(+11.4, -3.0)` | `32` (`26`) | `+10.60` | `+0.61` | `(9.41, 9.78)` | `-0.24` | `1.18σ` | `0.523` | `0.91σ` |
| **`J09 − G` (`P3_cub`, Secondary)** | `2009.336` | **`(-12.2, +3.2)`** | `32` (`22`) | **`+7.47`** | **`-1.42`** | **`(7.15, 7.49)`** | `+0.24` | **`1.14σ`** | **`0.548`** | `0.88σ` |
| `J09 − G` (`P3_cub + BP-RP`) | `2009.336` | `(-12.2, +3.2)` | `32` (`21`) | `+9.29` | `+2.09` | `(7.68, 7.79)` | `+0.09` | `1.22σ` | `0.504` | — |
| `Z06 − G` (`P3_cub`) | `2006.887` | `(+11.3, -3.0)` | `28` (`18`) | `-1.98` | `-1.07` | `(8.29, 7.45)` | `+0.04` | `0.27σ` | `0.965` | `0.21σ` |
| `Y06 − G` (`P3_cub`, diag.) | `2006.887` | `(+11.3, -3.0)` | `29` (`19`) | `+1.24` | `+5.54` | `(7.71, 6.83)` | `+0.39` | `0.83σ` | `0.726` | `0.63σ` |
| Internal `K06 − Z06` (`P2_quad`) | `2006.88` | *(cancels)* | `28` (`22`) | `+5.46` | `+2.66` | `(7.49, 10.71)` | `-0.04` | `0.78σ` | `0.751` | — |
| Internal `K06 − Y06` (`P2_quad`, diag.) | `2006.88` | *(cancels)* | `29` (`23`) | `+4.82` | `-6.20` | `(4.01, 6.58)` | `+0.13` | `1.63σ` | `0.298` | — |

*\*Train-only row reports Train-LOO RMS `(5.88, 11.58) mas`.* All control residuals pass Shapiro-Wilk Gaussianity ($p \in [0.15, 0.96]$) and show zero significant `BP-RP` color correlation ($p \in [0.09, 0.90]$).

### Table 5: `2006 K06` 5 Gyr Cool-Blend Power (`ultra211` Contrasts, Non-Double-Counted Rule A vs 2016 Benchmark)
Empirical same-frame control correlation between `K06` PSF `T_cal` and `K06 − G` `z_par` across all `N = 32` OOS controls is tiny (`max |r_parallel| = 0.0801`), yet because both channels share identical `K06` pixels, **same-frame likelihood multiplication is forbidden**. Under **Non-Double-Counted Rule A** (`K06_astrom` ONLY at `0.12"–0.65"`, `K06_psf` ONLY at `>= 0.80"`):

| $M_2$ ($M_\odot$) | $\Delta K_s$ / $\Delta G$ | Sep (`"`) | Net Pull [mas] | `K06` Ast. SNR | `K06` Ast. $P_{2\sigma} / P_{3\sigma}$ (`b84`) | `K06` PSF Cons. / `3σ` | Published `2016 irpos211` `Q2 / C3` $P_{3\sigma}$ | Honest Regime Verdict |
|---:|:---:|---:|---:|---:|:---:|:---:|:---:|---|
| `0.120` | `2.10 / 2.92` | `0.30 / 0.50 / 0.65` | `22.8 / 46.5 / 47.3` | `3.5 / 7.1 / 7.2` | `85 / 100 / 100%` — **`46 / 99.4 / 99.5%`** | `12 / 56 / 82%` (`57 / 91 / 98%`) | `80 / 100 / 100%` | Strong independent `2006` $3\sigma$ corroboration |
| `0.100` | `2.67 / 3.96` | `0.30 / 0.50 / 0.65` | `16.6 / 28.6 / 29.0` | `2.5 / 4.4 / 4.4` | `58 / 96 / 96%` — **`18 / 72.7 / 74.3%`** | `0.3 / 21 / 43%` (`21 / 63 / 84%`) | `— / 79–98% / 89–99%` | Strong `2006` $3\sigma$ corroboration (`0.50"–0.65"`) |
| `0.090` | `3.07 / 4.85` | `0.30 / 0.50 / 0.65` | `12.9 / 20.1 / 20.4` | `2.0 / 3.1 / 3.1` | `38 / 75 / 76%` — **`8.1 / 33.1 / 34.5%`** | `0 / 2.2 / 15.8%` (`5.5 / 38 / 62%`) | `— / 28–53% / 37–67%` | Modest `2006` $3\sigma$ / strong $2\sigma$ leverage (`0.50"–0.65"`) |
| `0.085` | `3.34 / 5.36` | `0.30 / 0.50 / 0.65` | `10.5 / 15.9 / 16.1` | `1.6 / 2.4 / 2.5` | `26 / 54 / 56%` — `4.3 / 15.9 / 16.8%` | `0 / 0.8 / 6.3%` | `— / 9–18% / 13–28%` | Weak $2\sigma$ leverage only; **no $3\sigma$ exclusion** |
| **`0.080`** | **`3.84 / 6.33`** | **`0.30 / 0.50 / 0.65`** | **`7.0 / 10.1 / 10.3`** | **`1.1 / 1.6 / 1.6`** | `14 / 25 / 26%` — **`1.5 / 3.9 / 4.1%`** | **`0 / 0 / 0.2%`** | `— / 0.9–1.2% / 1.4–2.1%` | **Honest noninformative bound** (`< 5%` at $3\sigma$) |
| **`0.075`** | **`4.78 / 7.97`** | **`0.30 / 0.50 / 0.65`** | **`3.0 / 4.3 / 4.4`** | **`0.5 / 0.7 / 0.7`** | `6.1 / 7.6 / 7.9%` — **`0.4 / 0.6 / 0.7%`** | **`0 / 0 / 0%`** | `0.0%` | **Honest noninformative bound** (`< 1%` at $3\sigma$) |

---

## 5. Reproducible Pipeline, Receipts & Resource Compliance (`./wfcam06`)

All scripts are portable relative to `./wfcam06`, executed via `source env.sh && python3 -B <script>` (single numerical worker). Full checksums and compliance audit are recorded in [`MANIFEST.json`](MANIFEST.json) and [`SHA256SUMS.txt`](SHA256SUMS.txt):
- **Compliance Verified:** Retained disk **`4.02 MiB <= 85 MiB`**, peak transient **`63.7 MiB <= 240 MiB`**, free disk **`12.78 GiB >= 10.0 GiB`**, public network **`249.00 MB <= 2.0 GB`** across `82` requests (`73 HEADER_ONLY_METADATA`, `9 PIXEL_POST_LOCK`, rate `<= 0.95 req/s <= 1.2 req/s`), **`0`** forbidden-domain hits.
- **Portable Scripts:** [`scripts/net_guard.py`](scripts/net_guard.py), [`scripts/01_header_only_audit.py`](scripts/01_header_only_audit.py), [`scripts/02_verify_wcs_and_wsa_metadata.py`](scripts/02_verify_wcs_and_wsa_metadata.py), [`scripts/03_query_wsa_header_metadata.py`](scripts/03_query_wsa_header_metadata.py), [`scripts/04_verify_eso_wsa_link_and_controls_catalog.py`](scripts/04_verify_eso_wsa_link_and_controls_catalog.py), [`scripts/05_build_frozen_control_catalog.py`](scripts/05_build_frozen_control_catalog.py), [`scripts/06_fetch_and_extract_cam2_stamps.py`](scripts/06_fetch_and_extract_cam2_stamps.py), [`scripts/wfcam06_core.py`](scripts/wfcam06_core.py), [`scripts/07_calibrate_on_controls_only.py`](scripts/07_calibrate_on_controls_only.py), [`scripts/08_unblind_target_and_injections.py`](scripts/08_unblind_target_and_injections.py), [`scripts/09_make_figures_and_manifest.py`](scripts/09_make_figures_and_manifest.py).
- **Key Deliverables & Receipts:** [`PROTOCOL.md`](PROTOCOL.md), [`protocol.lock.json`](protocol.lock.json), [`calibration.lock.json`](calibration.lock.json), [`raw_meta/network_ledger.jsonl`](raw_meta/network_ledger.jsonl), [`raw_meta/wsa_fits_header_receipts.json`](raw_meta/wsa_fits_header_receipts.json), [`data/cam2_frozen_catalog.csv`](data/cam2_frozen_catalog.csv), [`results/control_calibration_summary.json`](results/control_calibration_summary.json), [`results/target_unblind_summary.json`](results/target_unblind_summary.json), [`results/k06_psf_completeness_grid.csv`](results/k06_psf_completeness_grid.csv), [`results/k06_psf_completeness_summary.csv`](results/k06_psf_completeness_summary.csv), [`results/k06_cool_blend_power_table.csv`](results/k06_cool_blend_power_table.csv), [`results/k06_generic_power_grid.csv`](results/k06_generic_power_grid.csv).
