# TESS Sector 72 Raw-Pixel Background & Color Constraint Follow-Up: EPIC 211904757 (TIC 175264879)

> **Non-Discovery & Scope Statement:** The original SPOC Sector 72 quality-zero PDC and SAP test failed coverage (`usable=false`, 0/173 near-transit samples with `QUALITY=0`, all carrying `QUALITY=4096` and absent `PDCSAP_FLUX`). That original test failure is **retained**. Raw `SAP_FLUX` was briefly examined previously; therefore this follow-up is **never an independent detection, discovery, or validation claim**. It tests whether control-calibrated raw pixel background treatment yields informative **signed depth** and **color/dilution** constraints on the single predicted visit, while documenting all calibration failures, line-of-sight systematics, and statistical power.

---

## 1. Executive Summary

- **Protocol & Blinding Discipline:** All ephemerides and shapes were verified against the frozen `prediction.json` (`SHA-256: 977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3`, 20/20 constituent input digests verified). An immutable Stage 1 protocol (`PROTOCOL_STAGE1.md`, `protocol_stage1.json`, `receipts/stage1_lock.json`) was UTC-stamped (`2026-12-14T05:11:04Z`) **before** any TPF download. Calibration was executed strictly blinded to `TIC 175264879` inside `E_target` (`BTJD [3261.7230, 3262.4230]`, 504 cadences programmatically set to `NaN`). Code, primary model choice (`M5_psf_plane_quad`), and empirical noise parameters were sealed in an immutable Stage 2 lock (`receipts/stage2_lock.json`, `2026-12-14T05:23:46Z`) **before** unblinding `E_target` (`2026-12-14T05:23:53Z`).
- **Control-Calibrated Pipeline Validation (`q=4096` works for deep signals):** On the exact same **Camera 2, CCD 2** during the exact same Orbit 1 `q=4096` straylight episode (6.6 hours before our target's visit), the blind-selected primary model (`M5_psf_plane_quad`) cleanly recovers the real known exoplanet transit **G 9-40 b cycle 132 (`BTJD 3261.7986`)** at `3,030 ± 616 ppm` raw (`z_cal = +4.91`, crowding-corrected `3,064 ± 623 ppm`), consistent with its clean `q=0` cycles 133/135/136 (`2,570 ± 269 ppm` raw). All three same-CCD null controls at `BTJD 3262.0730` (`z_cal = -0.13, -0.35, +1.19`) and all 12 same-CCD blank-pixel control apertures (`max|z_raw| = 1.98`) are consistent with zero.
- **Primary Unblinded Signed Depth (`TIC 175264879`, `BTJD 3262.073033`, `M5_psf_plane_quad`):**
  - Raw aperture depth: **`-2,247 ± 2,931 ppm`** (`se_raw = 2,561 ppm`, `locked_scale_cal = 1.1448`, **`z_cal = -0.77`**, empirical straylight tails `p_dip = 0.822`, `p_bright = 0.200`).
  - Crowding-corrected (`CROWDSAP = 0.85082281`): **`δ_T = -2,641 ± 3,445 ppm`**.
  - **1-sided upper bounds on dimming:** `δ_T < +3,026 ppm` (`95% CL`, `+3,006 ppm` MC) and `δ_T < +5,374 ppm` (`99% CL`, `+5,408 ppm` MC); two-sided 95% interval `[-9,394, +4,094] ppm`.
  - **Unweighted diagnostic (`M2_plane_quad`):** `δ_raw = +47 ± 3,554 ppm` (`δ_T = +56 ± 4,177 ppm`, `z_cal = +0.01`, `p_dip = 0.511`, `p_bright = 0.511`). Across all 9 models, `z_cal in [-0.77, +0.61]`.
- **Color & Cooler Secondary Dilution Bounds (`R_TK = δ_T / δ_K2`):**
  - Comparing to `δ_K2 = 1,002 ± 106 ppm` gives **`R_TK = -2.63 ± 3.45`** (MC 95% upper bound **`R_TK < 3.03`**, 99% upper bound **`R_TK < 5.48`**; unweighted `M2_plane_quad` 95% upper bound `R_TK < 6.9`).
  - **What is vs. is not constrained:** The single TESS S72 visit is **completely consistent with the nominal 1,002 ppm K2 signal (`1.06σ`)** and has **0% 3σ detection power** for a 1,000 ppm transit (and only 1% even in clean `q=0` data). Using Planck Kepler-vs-TESS bandpasses for a `3500 ± 80 K` primary, physical cooler bound M-dwarf companions (`Teff,B = 1800–3400 K`) predict `R_TK = 1.01–1.99` (`δ_T = 1,016–1,992 ppm`, at most `1.34σ` from our measurement). Thus **this single visit CANNOT exclude a realistic cooler M-dwarf bound secondary host (the ~19.4% TRICERATOPS FPP scenario)**. It genuinely bounds only **extreme chromatic/red false positives** (`R_TK > 3.0–5.5`, `δ_T > 3,000–5,400 ppm`, where 3σ detection power rises from 45% at 10,000 ppm to 80% at 15,000 ppm and 100% at 20,000 ppm).

---

## 2. Cryptographic Timing & Custody Chain

All timestamps are UTC; all digests are SHA-256 (`receipts/stage1_lock.json`, `receipts/tpf_fetch_receipts.json`, `receipts/stage2_lock.json`, `receipts/replay_receipt.json`):

| Stage | UTC Timestamp | Key Verified SHA-256 Digest(s) | Status |
| :--- | :--- | :--- | :--- |
| Frozen K2 Forecast (`prediction.json`) | `2026-12-14T00:20:37Z` | `977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3` | 20/20 inputs verified |
| **Stage 1 Pre-Data-Fetch Lock** | `2026-12-14T05:11:04Z` | `PROTOCOL_STAGE1.md`: `6af795bf...`; `protocol_stage1.json`: `02ad8425...` | Immutable (`chmod 444`), 0 data files |
| S72 TPF Stream-Fetch & Reduction | `2026-12-14T05:11:50Z`–`05:13:01Z` | 6 SPOC 120-s TPFs, `276.96 MB` network -> `47.52 MB` `.npz` | SAP diff `6.6e-8..1.65e-7` |
| Phase 2 Blind Calibration | `2026-12-14T05:21:59Z` | `calibration_summary.json`: `470dd298...` | 504 `E_target` cadences verified `NaN` |
| **Stage 2 Pre-Unblinding Lock** | `2026-12-14T05:23:46Z` | `stage2_lock.json`: `e71efa8f...`; `tess72_core.py`: `7550a2c1...` | Immutable (`chmod 444`), 0 unblinded files |
| Stage 3 Unblinded Target Measurement | `2026-12-14T05:23:53Z`–`05:24:07Z` | `measure_target_unblinded.py`: `4859f263...` | Verified Stage 1 + Stage 2 locks |

**Resource Audit:** Total network `276.96 MB` (`<= 1.2 GB`), total retained `./tess72` footprint `~47.7 MB` (`< 140 MB`), peak RSS `0.512 GiB` fetch / `0.336 GiB` calibration / `0.256 GiB` unblinded (`< 0.9 GiB`), free disk `>= 13.2 GiB` (`>= 12.5 GiB`), single numerical worker (`*_NUM_THREADS=1`), `PYTHONDONTWRITEBYTECODE=1`, zero absolute paths in deliverables.

---

## 3. Failures, Systematics & Lessons from Blind Calibration

We report **all** failures and diagnostic discoveries explicitly:

1. **Retained Original SPOC Test Failure:** All 144 cadences within `|t - tc| <= 0.10 d` (and 288/403 cadences within `±0.28 d`) carry `QUALITY=4096` (Straylight) and absent `PDCSAP_FLUX`. The `q=4096`-only sub-window (`x <= +0.119 d`) also **failed eligibility** (`q4096_only_subwindow_usable=false`, only 14 right-wing cadences beyond `+0.10 d`, below the required 25). Measuring the single visit therefore requires spanning the `q=4096 -> q=0` transition at `BTJD ~ 3262.192`.
2. **Linear Local Detrending Failed Blind Calibration:** On Target Orbit 2 straylight (`BTJD 3274.52–3275.60`), linear baselines systematically failed null centering (`M0_spoc`: `med_z = -0.66`, recovery asymmetry `0.20`; `M1_const`: `med_z = -0.69`; `M2_plane`: `med_z = -0.44`) because straylight background curvature biases a linear fit toward spurious brightening. Adding a local quadratic baseline (`M2_plane_quad`, `M5_psf_plane_quad`) eliminated this bias (`med_z = -0.06` and `+0.012`) and restored dimming/brightening symmetry (`asym = 0.05`).
3. **Static Neighbor-Halo Pedestal Caught & Fixed Blind:** Clean Orbit 1 `11×11` median imaging of `TIC 175264879` (`f_star_med = 458.6 e-/s`, 6-pixel `A_spoc`) revealed bright field neighbors at `(r=7, c=6)` (`405 e-/s`) and `(r=2, c=9)` (`260 e-/s`) leaving a static `+7.9 e-/s/pix` (`+9.9 e-/s/pix` interpolated to `A_spoc`) pedestal in `B_sky` above SPOC `FLUX_BKG`. Without anchoring this time-constant zero-point pedestal on `T_clean_cal`, local sky subtraction over-subtracted the baseline by `~60 e-/s`, inflating fractional depths by `+15.1%`. Clean-pedestal anchoring restored exact baseline photometry (`|frac_bias| < 1e-4` on matched-template injections; `gain/inj = 0.998` on individual 4,096-draw posterior injections) while preserving 100% of time-varying 2D planar straylight subtraction.
4. **Known-Planet Controls:**
   - `G 9-40 b` (Cam 2 CCD 2, `T=11.52`): Clean `q=0` (`c133,135,136`) recovered at `2,570 ± 269 ppm` (`M5_psf_plane_quad`) and `2,727 ± 278 ppm` (`M2_plane_quad`), matching SPOC (`2,657 ± 264 ppm`). Orbit 1 `q=4096` **cycle 132 (`BTJD 3261.7986`)** recovered at `3,030 ± 616 ppm` (`z_cal = +4.91`).
   - `K2-264 b` (Cam 2 CCD 2, `T=14.49`, faint/uncertain K2 clock): Null even in clean `q=0` SPOC (`-1,815 ± 2,245 ppm`). In Orbit 2 `q=4096` cycle 372, linear `M2_plane` produced a spurious `z_raw = -3.59` artifact, reduced to `z_raw = -1.91` (`z_cal = -1.17`) by `M5_psf_plane_quad`.
   - `HD 260655 b/c` (Cam 1 CCD 1, `T=7.90`, 23-pix saturated/bright aperture): `M2_plane_quad` matches SPOC (`536 ± 31 ppm` vs `534 ± 29 ppm`), while `M5_psf_plane_quad` has higher pointing-jitter noise on `T=7.9` (`81 ppm`) — illustrating why PSF weighting helps background-dominated faint stars (`T=13.5`) but not bright jitter-dominated stars.
5. **Line-of-Sight & Target Blank-Pixel Systematics in `E_target`:**
   - Sky background during `E_target` was elevated ~2× (`358 e-/s/pix`, peak `453 e-/s/pix`, vs clean `175 e-/s/pix`) with moderate spatial gradient (`4.8 e-/s` across the stamp). The `q=4096 -> q=0` boundary flux step on `M5_psf_plane_quad` was `-150 ± 1,809 ppm` (no step).
   - **Caution on target blank pixels:** Although all 4 disjoint blank-pixel patches on `TIC 175264879`'s stamp pass the `|z_cal| < 3` gate (`z_cal = -0.66, -1.78, -0.55, -0.03`, `max|z_cal| = 1.78`), **all four share a negative sign** (median `-2,036 ppm`). This could be chance or a modest (~`0.5–1σ`) stamp-wide residual curvature during Orbit 1 straylight; accordingly, we emphasize the conservative unweighted `M2_plane_quad` (`+56 ± 4,177 ppm`) alongside the locked primary `M5_psf_plane_quad` (`-2,641 ± 3,445 ppm`).
   - Per-pixel breakdown inside the 6-pixel `A_spoc` (`tables/target_event_per_pixel_localization.csv`) shows all pixels within `|z_raw| <= 1.61` (peak pixel `(4,4)`: `-1,777 ± 1,105 ppm`, `z=-1.61`; outer pixels `(4,3)`: `+1,394 ± 1,080 ppm`, `(5,5)`: `+562 ± 1,114 ppm`). No localized deep eclipse appears on the target or toward the 16" SE neighbor `TIC 175264881`.

---

## 4. Signed Comparison Summary

Full machine-readable tables: `tables/signed_comparison_summary.csv`, `tables/target_event_all_models.csv`, `tables/target_event_posterior_variants.csv`, `tables/calibration_controls_at_target_timing.csv`.

| Group / Subject | TIC | Cam/CCD | BTJD | Model | `n_q4096` (core) | `δ_raw` (ppm) | `σ_cal,raw` (ppm) | `z_cal` | `δ_corr` (ppm) | `σ_cal,corr` (ppm) |
| :--- | :---: | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Target `E_target` (Primary)** | **175264879** | **2/2** | **3262.0730** | **`M5_psf_plane_quad`** | **144** | **`-2247`** | **`2931`** | **`-0.77`** | **`-2641`** | **`3445`** |
| Target `E_target` (Unweighted diag.) | 175264879 | 2/2 | 3262.0730 | `M2_plane_quad` | 144 | `+47` | `3554` | `+0.01` | `+56` | `4177` |
| Target `E_target` (Core 4-pix diag.) | 175264879 | 2/2 | 3262.0730 | `M2_core_quad` | 144 | `-2362` | `3432` | `-0.69` | `-2776` | `4033` |
| Target `E_target` (SPOC baseline*) | 175264879 | 2/2 | 3262.0730 | `M0_spoc` | 144 | `+1857` | `3193` | `+0.58` | `+2182` | `3753` |
| Target Blank Patches (4 patches) | 175264879 | 2/2 | 3262.0730 | `M5_psf_plane_quad` | 144 | `-2036` (med) | `3259–3418` | `-1.78..-0.03` | — | — |
| Target Phase 0.5 (Orb2 stray exit) | 175264879 | 2/2 | 3275.4088 | `M5_psf_plane_quad` | 130 | `+1011` | `2917` | `+0.35` | `+1188` | `3428` |
| Same-CCD Control (`G 9-40`, null) | 203214081 | 2/2 | 3262.0730 | `M5_psf_plane_quad` | 144 | `-97` | `762` | `-0.13` | — | — |
| Same-CCD Control (`K2-124`, null) | 197221381 | 2/2 | 3262.0730 | `M5_psf_plane_quad` | 130 | `-2354` | `6654` | `-0.35` | — | — |
| Same-CCD Control (`K2-264`, null) | 184914317 | 2/2 | 3262.0730 | `M5_psf_plane_quad` | 144 | `+12222` | `10291` | `+1.19` | — | — |
| Off-CCD Control (`HD 260655`, `q=0`) | 307809773 | 1/1 | 3262.0730 | `M5_psf_plane_quad` | 0 | `-148` | `319` | `-0.46` | — | — |
| Off-CCD Control (`K2-332`, `q=4096`) | 330621494 | 3/2 | 3262.0730 | `M5_psf_plane_quad` | 144 | `+1681` | `23053` | `+0.07` | — | — |
| **Positive Control (`G 9-40 b` c132)** | **203214081** | **2/2** | **3261.7986** | **`M5_psf_plane_quad`** | **143** | **`+3030`** | **`616`** | **`+4.91`** | **`+3064`** | **`623`** |
| Positive Control (`G 9-40 b` `q=0`) | 203214081 | 2/2 | 3267–3285 | `M5_psf_plane_quad` | 0 | `+2570` | `269` | `+9.54` | `+2599` | `272` |

*\*`M0_spoc` failed blind calibration (`stray_all_med_z = -0.66`, `asym = 0.20`); shown for reference only. Sensitivity across all 6 K2 posterior variants (`quadratic`, `robust`, `unclipped`, `sff`, `pdc`) on `M5_psf_plane_quad` gives `z_cal in [-0.78, -0.45]`.*

---

## 5. Symmetric Pixel-Level Injections & Statistical Power

Full tables: `tables/calibration_primary_injections_power.csv` (non-event straylight & clean holdout) and `tables/target_event_injections.csv` (direct injections into `E_target` pixels).

- **Exact Linearity & Dimming/Brightening Symmetry (`M5_psf_plane_quad`):**
  - Matched-template PSF pixel injections (`±1,000` to `±20,000 ppm`): `gain/inj = +1.000` in Orbit 2 straylight and clean holdout, and `+0.99992` directly on `E_target` pixels.
  - Individual 4,096-draw K2 posterior injections (including cycle-117 timing jitter): `gain/inj = +0.998` for **both** dimming (`+1,011 ppm`) and brightening (`-1,011 ppm`).
  - Spatially **uniform-flux** pixel injections across `A_spoc` (`±2,500` to `±10,000 ppm`): `gain/inj = +0.7873` (exact analytical factor `1 / (N_ap * sum(w_psf^2)) = 0.7874`), confirming `M5_psf_plane_quad` attenuates spatially uniform background artifacts by 21.3% relative to true PSF-weighted stellar transits.
  - Sharp single-trapezoid PSF injections (zero timing jitter): `gain/inj = +1.116`, quantifying the expected sharpness gain relative to the timing-smeared cycle-117 posterior-mean template.
- **3σ Detection Power (`M5_psf_plane_quad`, PSF-Matched):**

| True Target Depth `|δ_true|` (ppm) | Orbit 2 Straylight Power (`+` / `-`) | Orbit 2 Clean Holdout Power (`+` / `-`) | Straylight Median `|z_cal|` |
| :---: | :---: | :---: | :---: |
| `1,000` (nominal K2 posterior) | `0.00 / 0.00` | `0.00 / 0.00` (`0.01` draws) | `0.32 / 0.29` |
| `2,500` | `0.00 / 0.00` | `0.00 / 0.00` | `0.70 / 0.68` |
| `5,000` | `0.00 / 0.00` | `0.04 / 0.21` | `1.32 / 1.32` |
| `10,000` | `0.45 / 0.45` | `0.67 / 0.75` | `2.59 / 2.66` |
| `15,000` | `0.80 / 0.80` | `1.00 / 1.00` | `4.05 / 4.08` |
| `20,000` | `1.00 / 1.00` | `1.00 / 1.00` | `5.46 / 5.56` |

---

## 6. Color / Cooler Secondary Dilution Bounds

Full grid: `tables/target_color_dilution_bounds.csv`.

- **Measured Color Ratio:** `R_TK = δ_T / δ_K2 = -2.63 ± 3.45`, with Monte Carlo 1-sided upper bounds **`R_TK < 3.03` (95% CL)** and **`R_TK < 5.48` (99% CL)** under locked primary `M5_psf_plane_quad` (and `R_TK < 6.9` at 95% CL under unweighted `M2_plane_quad`).
- **Dilution Bounds vis-à-vis Cooler Bound Secondary (`Teff,A = 3500 ± 80 K`):**
  - Integrated Planck Kepler/TESS surface-brightness ratio `f_T / f_K` rises from `1.027` (`Teff,B = 3400 K`) to `1.157` (`3000 K`), `1.332` (`2600 K`), `1.587` (`2200 K`), and `1.997` (`1800 K`).
  - For a planet/EB transiting a cooler secondary B (`R_TK = [f_T/(1+f_T)] / [f_K/(1+f_K)] <= f_T/f_K`), **no physical bound M-dwarf secondary (`Teff,B >= 1800 K`, `f_K >= 0.005`) exceeds `R_TK = 1.99` (`δ_T = 1,992 ppm`, `1.34σ` tension)** in blackbody passbands. Even allowing ~20–30% additional molecular-band reddening for very late M dwarfs, **the single Sector 72 visit does not exclude the bound-secondary false-positive hypothesis at 95% CL**.
  - For a planet transiting primary A diluted by a cooler secondary B (`R_TK = (1+f_K)/(1+f_T) in [0.67, 1.00]`), predicted `δ_T = 669–1,002 ppm` (`0.96–1.06σ` tension) is completely consistent with the measurement.
  - Only **extreme red chromatic blends** (`R_TK > 3.0` at 95% CL, `R_TK > 5.5` at 99% CL, e.g., deep heavily reddened background EBs with `δ_T >= 5,400 ppm`) are constrained by this single TESS visit.

---

## 7. Reproduction & Scripts (Relative Paths Only)

Run from the workspace root with `source ./env.sh`:

1. **Offline replay & integrity verification** (zero network; verifies Stage 1 lock, TPF `.npz` digests, Stage 2 lock, exact numerical reproduction of all 9 models, and resource/path audits):
   ```bash
   source ./env.sh && python3 ./tess72/scripts/offline_replay.py
   ```
   Add `--full` to also replay the full blind calibration script offline.
2. **Re-download from public STScI/MAST S3** (verifies Stage 1 lock and raw FITS SHA-256 digests against `receipts/tpf_fetch_receipts.json`):
   ```bash
   source ./env.sh && python3 ./tess72/scripts/redownload_s72_tpfs.py --force
   ```
