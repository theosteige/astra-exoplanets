# Retrospective Stellar-Continuum Activity and Baseline Uncertainty Diagnostic for EPIC 211904757 (K2 Campaign 16 & Frozen LCO Calendar)

> **Scope & Non-Validation Statement:** This document is an **independent retrospective stellar-activity and continuum baseline uncertainty diagnostic** using strictly already-seen K2 photometry of EPIC 211904757 (`FCOR`, `PDC`, `K2SFF`, `SAP`, and `HORNE`) and frozen calendar-only LCO metadata (`LCO.json`, `windows.csv`). **No LCO or PTF images, fluxes, or photometric measurements were accessed; no validation claim is made; and no likelihoods are combined.** All target transit windows (`±0.30 d` around `BKJD = 2308.504583 + 26.67152436 * n`) and the separate FORMER event (`±0.50 d` around `BKJD = 3301.962`) were masked and discarded immediately upon loading and were never used for tuning, GP fitting, flare thresholds, or placebo truth.

---

## 1. Executive Answer: Is a 1000 ppm Dip Measurable with Five 150 s Frames in One 16-Minute Burst and No Same-Night Baseline?

**Short answer: No—not reliably as a standalone single-burst detection, and catastrophically not if referenced to an unmodeled multi-week or multi-detector flat baseline.** Even under the most favorable same-detector local affine baseline (`fl12` Feb 4 & Feb 6, or closest 4 `fl12` visits), a single 16-minute ground burst with **no same-night out-of-transit baseline** faces three compounding barriers:

1. **Stellar-continuum baseline error depends strongly on the baseline estimator (empirical C16 withheld placebos, flare-clipped):**
   - **Other detectors' 232 exposures (`Dec 19 – Feb 13`, 55.7 d span):** **Unviable.** Empirical C16 blind continuum RMS is **2,492 ppm** (`FCOR`) to **5,912 ppm** (`K2SFF`), and retrospectively at `2018-02-05` the burst sits **`+2,845 ± 119 ppm` (`FCOR`)** to **`+5,363 ± 128 ppm` (`K2SFF`)** brighter than the 232-exposure mean (SNR ≤ 0.40; ~82% chance of measuring the wrong sign on a true 1000 ppm dip, even *before* cross-detector zero-point offsets).
   - **Flat mean of the other 32 `fl12` exposures (`Jan 29 – Feb 11`, 13 d span):** **Marginal to poor.** Empirical C16 blind continuum RMS is **416–570 ppm** across the three roll-detrended pipelines (`FCOR`: 570 ppm, `HORNE`: 494 ppm, `K2SFF`: 416 ppm; 95th percentile `|err|` up to **1,113 ppm**; flare-inclusive 1-cadence RMS **701 ppm**). Allowing a conservative `1.35×` K2 preprocessing attenuation factor pushes the stellar-only floor to **~770–800 ppm** (stellar-only SNR ≈ **1.3**; 3σ detection power **3%**). At the *specific* epoch `2018-02-05`, the near-symmetric `fl12` calendar (`mean Δt = +0.306 d`) happened to cancel much of the linear drift, leaving a smaller retrospective offset of **`+146 ± 121 ppm` (`FCOR`)**, **`-163 ± 130 ppm` (`K2SFF`)**, and **`+52 ± 138 ppm` (`HORNE`)**, though a blind test cannot rely on fortuitous epoch cancellation.
   - **Local affine interpolation (`fl12` Feb 4 & Feb 6, `±1.00 d`) or closest-4 `fl12` affine fit (`Feb 3, 4, 6, 8`):** **Dramatically reduces smooth stellar drift** to **134–185 ppm** (`Feb 4 & 6`) and **169–204 ppm** (`closest 4 affine`) across `FCOR`/`K2SFF`/`HORNE` (retrospective `2018-02-05` offsets: `+11 ± 127` / `-19 ± 139` / `+155 ± 156 ppm` for Feb 4 & 6; `+55 ± 123` / `+15 ± 131` / `+57 ± 145 ppm` for closest-4 affine). Under a `1.35×` K2 attenuation allowance, stellar continuum alone is **~180–300 ppm** (flare-clipped) or **~390–450 ppm** (flare-inclusive 1-cadence).
2. **Irreducible no-same-night ground systematic floor (`σ_night`):** Because all 5 in-transit frames fall inside one 15.45-minute burst (`N_night = 1`), any night-to-night differential photometric zero-point drift `σ_night` (atmospheric extinction/color terms, PSF/aperture variations, flat-field/pointing drift, comparison-star drift) enters the burst-minus-baseline contrast with a multiplier $\sqrt{1 + \sum_m W_m^2} \in [1.07, 1.225]$—it **cannot be averaged below `1.0 × σ_night`** regardless of how many reference nights are used. With 500 ppm/frame white noise and even an optimistic `σ_night = 300 ppm` (0.33 mmag) on a 1 m Sinistro camera, single-burst SNR for a 1000 ppm dip drops to **2.0–2.1** (`P(3σ) = 15%`); at a realistic `σ_night = 500 ppm` (0.54 mmag), SNR drops to **1.4–1.5** (`P(3σ) = 6%`, wrong-sign probability **7–9%**); at `σ_night = 1000 ppm` (1.09 mmag), SNR is **0.8** (`P(3σ) = 1%`, wrong-sign probability **21–22%**).
3. **Active flaring in EPIC 211904757:** Strictly out-of-mask C16 `FCOR` photometry exhibits **18 confirmed astrophysical flare episodes** (`q == 0` or multi-cadence decay, `0.25/day`, `≥1223 ppm` in 29.4-min K2 bins) plus **11 additional positive spikes** (5 single-cadence `bit2048=1`, 6 `HORNE`-dropped/quality-flagged; `0.40/day` total). Flares occurring during a 16-minute burst are amplified in 150 s exposures relative to 29.4-min K2 bins (moderated by the redder Sloan `i'` passband), can mask a transit if occurring during the burst, or can mimic a dip if elevating one of only 2–4 reference nights.

**Bottom line:** A 5-frame, 16-minute ground burst with no same-night baseline **cannot robustly detect or confirm a 1000 ppm dip on its own**, though a local same-detector affine baseline (`fl12` closest-4 affine or Feb 4 & 6 affine) can serve as a **low-SNR consistency/upper-limit check** (limiting deep `≳2000–3000 ppm` eclipses) provided conservative stellar-continuum uncertainty (`300–450 ppm` for local affine; `800 ppm` for flat 32-frame mean) is added in quadrature with empirically measured ground night-to-night systematics.

---

## 2. Provenance, Masking, and Exact BKJD Mapping Audit

All computations were produced by the portable single-worker script [run_diagnostic.py](run_diagnostic.py) (`OMP_NUM_THREADS=1`, Python 3.12.13, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3; runtime **101.5 s**, peak RSS **730.7 MB < 800 MB**, total `./burst211/` storage **1.24 MB < 30 MB**, free disk **12.71 GiB ≥ 10.4 GiB**). Full machine-readable provenance is recorded in [provenance.json](provenance.json).

### 2.1 Allowed Inputs & SHA-256 Digests

| Input Key | Absolute Path | Size (bytes) | SHA-256 |
|---|---|---:|---|
| `FCOR` | [FCOR_timeseries.csv.gz](../burst211/input/FCOR_timeseries.csv.gz) | 162,225 | `991c6a11a2c0311b232ef9f1cf06e1c3abef6a422e6872b0dee89b4249406b44` |
| `PDC` | [PDC_timeseries.csv.gz](../burst211/input/PDC_timeseries.csv.gz) | 157,810 | `e3d4a7ccfbee717b1c009d86098f379c5fb33822e28bdc301cd8eb2833981f69` |
| `K2SFF` | [K2SFF_timeseries.csv.gz](../burst211/input/K2SFF_timeseries.csv.gz) | 147,096 | `b481020e6f6aa6f329fc1d86c81aeb7013fdc9af881e48c75cd4708e9e61ee54` |
| `SAP` | [SAP_timeseries.csv.gz](../burst211/input/SAP_timeseries.csv.gz) | 166,099 | `a7be065924e98ce6d20937df0f8bc39faf0a8c7d664d026787581cb1e6c4ad7d` |
| `HORNE` | [full_lc_primary_horne.csv.gz](../shape211/exports/full_lc_primary_horne.csv.gz) | 435,702 | `61494a4fef5b3155fcda9754a987f5e5bb517610a013093493cb6b58f5857e4f` |
| `LCO_JSON` | [LCO.json](../reports/epic211904757/external/praesepe/LCO.json) | 91,005 | `a5f9d74f8127e001b65da9cfb52ff950cae3448afb815dd72ad12e5bed3e2da1` |
| `WINDOWS_CSV` | [windows.csv](../reports/epic211904757/external/praesepe/windows.csv) | 190,358 | `3d5dc3128eedece8175816942e96d44ade6cf43caaab5877ce848c7fcaf491a7` |

*(Note: `FCOR`/`PDC`/`K2SFF`/`SAP` derived timeseries live at `./burst211/input/*timeseries.csv.gz`; the mirror directory under `./burst211/input/` omits the compressed derived timeseries as noted in its README.)*

### 2.2 Strict Event Masking in K2 Campaign 16

- **Target events masked (`±0.30 d`):** Cycle 36 (`BKJD 3268.679460`), Cycle 37 (`BKJD 3295.350984`), Cycle 38 (`BKJD 3322.022509`).
- **Separate FORMER event masked (`±0.50 d`):** `BKJD 3301.962000` (`[3301.4620, 3302.4620]`).
- **C16 cadence counts:** Exactly **128 cadences** (`81` target-mask + `47` FORMER-mask) were discarded in every pipeline before analysis (`FCOR`: 3,517 unmasked / 3,645 total; `PDC`: 3,501 / 3,629; `K2SFF`: 3,205 / 3,333; `SAP`: 3,512 / 3,640; `HORNE`: 3,512 / 3,640).

### 2.3 Exact BKJD Mapping & LCO Calendar Geometry

Selecting `archive == "LCO"` and `model == "candidate"` from `windows.csv` yields **269 rows** mapping 1-to-1 onto indices `0..268` of `LCO.json["records"]` (all `TELID=1m0a`, `FILTER=ip` [Sloan *i'*], `EXPTIME=150.0 s`, `RLEVEL=91`, `PROPID=KEY2017AB-003c`, covering `POINT(130.146463 18.796941)`):

- **Exact BKJD verification:** Recomputing mid-exposure `BJD_TDB - 2454833.0` from `DATE_OBS + EXPTIME/2` (UTC → TDB + barycentric light-travel time at ICRS `RA = 130.146463°`, `Dec = +18.796941°`) reproduces `windows.csv["bkjd"]` to **`[-1.261, +2.278] ms`** (median `+0.018 ms`) for a geocentric observer, and **`[+10.955, +22.314] ms`** for topocentric site coordinates (`coj`, `lsc`, `elp`, `cpt`). `mjd_utc_start` matches `DATE_OBS` to `±4.3 ms`.
- **Simultaneous overlap with K2 C16:** All 269 LCO exposures (`BKJD 3273.9543–3329.6533`, `2017-12-19` to `2018-02-13`) lie **100% inside K2 Campaign 16** (`BKJD 3262.4678–3342.0230`).
- **Detector breakdown:**
  - `fl12` (`coj`, Siding Spring): **37 exposures** across **8 nightly bursts** (`2018-01-29` to `2018-02-11`, `BKJD 3315.0248–3328.0236`): 5 in-transit frames on `2018-02-05` (`12:22:07–12:37:34 UTC`, span **15.45 min**, `BKJD 3322.0227–3322.0317`, `+0.28` to `+13.23 min` from Cycle 38 mid-transit `3322.022509`, `prob=1.000`, `nominal_loss_ppm = 992–1002`), plus **32 out-of-burst frames** across 7 other nights (5 frames each on Jan 29, Feb 3, Feb 4, Feb 6, Feb 8, Feb 11; 2 frames on Feb 10).
  - **Other 5 detectors (232 exposures across 47 visits):** `fl03` (`lsc`, 89), `fl05` (`elp`, 68), `fl15` (`lsc`, 50), `fl16` (`cpt`, 20), `fl06` (`cpt`, 5 at `BKJD 3322.3689–3322.3778`, `+0.351 d` = +8.4 h after Cycle 38). Exactly **5 of the 232** (`fl03` on `2018-01-16`, `BKJD 3301.674`) fall inside the `±0.50 d` FORMER mask; the remaining **227** are unmasked.

---

## 3. Cross-Pipeline K2 C16 Variability & Preprocessing Attenuation

![C16 Cross-Pipeline Continuum and Zoomed fl12 Span](figures/fig1_c16_cross_pipeline_and_fl12.png)

Comparing all five pipelines on common flare-clipped unmasked C16 cadences (`N = 3,168` full C16; `N = 649` inside `[3314, 3329]` BKJD; full table in [cross_pipeline_bandpass.csv](tables/cross_pipeline_bandpass.csv)) cleanly separates **shared astrophysical variability**, **K2 roll residuals**, and **long-term detrending attenuation/drift divergence**:

| Timescale Band (Gaussian filter) | Region | `FCOR` RMS (ppm) | `PDC` RMS (ratio) | `K2SFF` RMS (ratio) | `HORNE` RMS (ratio) | `SAP` RMS (ppm) | `r(FCOR, K2SFF)` | `r(FCOR, HORNE)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `< 0.1 d` (white/short) | Full C16 | 256.2 | 726.0 (2.83×) | 345.7 (1.35×) | 293.8 (1.15×) | 12,905 | +0.70 | +0.86 |
| `0.1–0.5 d` | Full C16 | 75.1 | 498.6 (6.64×) | 96.7 (1.29×) | 106.0 (1.41×) | 10,011 | +0.67 | +0.67 |
| `0.5–2.0 d` | Full C16 | 246.9 | 342.3 (1.39×) | 182.7 (0.74×) | 251.1 (1.02×) | 4,403 | +0.62 | +0.72 |
| `2.0–6.0 d` | Full C16 | 806.0 | 428.6 (0.53×) | 604.7 (0.75×) | 586.1 (0.73×) | 4,723 | +0.72 | +0.57 |
| `6.0–15 d` | Full C16 | 1,222.1 | 354.4 (0.29×) | 1,417.0 (1.16×) | 1,074.8 (0.88×) | 9,658 | +0.39 | +0.29 |
| `> 15 d` (slow drift) | Full C16 | 571.9 | 260.5 (0.46×) | 5,030.0 (8.79×) | 943.8 (1.65×) | 16,371 | +0.90 | −0.56 |
| `2.0–6.0 d` | `fl12` `[3314,3329]` | 364.8 | 353.8 (0.97×) | 615.7 (1.69×) | 367.5 (1.01×) | 4,266 | **+0.96** | **+0.97** |
| `6.0–15 d` | `fl12` `[3314,3329]` | 660.4 | 375.5 (0.57×) | 872.6 (1.32×) | 168.6 (0.26×) | 1,443 | **+0.94** | **+0.90** |
| `> 15 d` (slow drift) | `fl12` `[3314,3329]` | 263.0 | 43.5 (0.17×) | 1,027.4 (3.91×) | 412.6 (1.57×) | 582 | +1.00 | **−0.99** |

Key cross-pipeline findings:
- **Strong shared multi-day continuum (`2–15 d`):** Inside the `fl12` window `[3314, 3329]`, `FCOR`, `K2SFF`, `PDC`, and `HORNE` correlate at **`r = +0.90` to `+0.97`** on `2–6 d` and `6–15 d` timescales—confirming genuine common-mode continuum modulation—while differing markedly in amplitude due to K2 preprocessing attenuation vs slow drift leakage.
- **Pipeline attenuation & drift regimes:**
  - `SAP` is dominated by K2's 6-hr thruster sawtooth (`10,000–13,000 ppm`) and a `+50,000 ppm` aperture step at the mid-campaign roll reversal (`BKJD ~3296`), rendering raw `SAP` unusable as a direct stellar continuum proxy.
  - `PDC` retains large residual K2 roll jitter (`499–726 ppm` at `<0.5 d`, inflating its GP SE across the masked gap to `~990 ppm`) while **heavily attenuating `6–15 d` variability to `0.29×` (`0.57×` in `[3314, 3329]`)** via Cotrending Basis Vectors (CBVs).
  - `K2SFF` removes the 6-hr roll sawtooth cleanly (`cadence wn ≈ 323 ppm`) but leaks a large monotonic `>15 d` drift (`+21,000 ppm` across C16; `+7,900 ppm` across the 13-day `fl12` span, `8.79×` `FCOR` at `>15 d`).
  - `HORNE` suppresses the `6–15 d` ramp inside `[3314, 3329]` to `0.26×` `FCOR` (with an oppositely signed `>15 d` mode, `r = −0.99`), leaving the `fl12` span nearly flat (`±180 ppm`) while preserving ~150 ppm `~0.5–1 d` structure.
  - `FCOR` (EVEREST PLD+GP) exhibits the lowest short-timescale noise (`256 ppm` `<0.1 d`, `75 ppm` `0.1–0.5 d`), preserves a smooth ~18–40 d modulation (`+3,630 ppm` rise across `fl12` Jan 29 → Feb 11 with downward curvature), and is adopted as our primary reference pipeline while carrying **all three roll-clean pipelines (`FCOR`, `K2SFF`, `HORNE`)** plus `PDC`/`SAP` and an explicit **K2 attenuation allowance (`1.35×`, tested up to `1.75×`)**.

---

## 4. Estimated Continuum Near All 37 `fl12` Exposures & Burst-vs-Baseline Contrasts

A 2-component Matérn-3/2 + white-noise Gaussian Process was fitted via marginal likelihood strictly on flare-clipped, out-of-mask C16 cadences (`stride=3`), then conditioned on **all** clean unmasked C16 cadences to obtain exact joint posterior means and covariances across all 269 LCO timestamps (full per-exposure tables: [fl12_37_exposures_continuum.csv](tables/fl12_37_exposures_continuum.csv) and [lco_all_269_exposures_continuum.csv](tables/lco_all_269_exposures_continuum.csv)). Nonparametric Gaussian-weighted local linear (`±0.75 d`) and local quadratic (`±1.50 d`) regressions were computed as cross-checks.

### 4.1 Nightly Summary of the 37 `fl12` Exposures (GP Continuum Relative to C16 Masked Median, ppm)

| UTC Date (`fl12` / `coj`) | `n` | Mid BKJD | `Δt` vs C38 (d) | Masked? | `FCOR` GP (ppm) | `K2SFF` GP (ppm) | `HORNE` GP (ppm) | `PDC` GP (ppm) | `SAP` lin0.75 (ppm)* |
|---|---:|---:|---:|:---:|---:|---:|---:|---:|---:|
| `2018-01-29` | 5 | `3315.0293` | `−6.993` | No | `+639 ± 80` | `+3,670 ± 79` | `−100 ± 55` | `−650 ± 46` | `+15,072` |
| `2018-02-03` | 5 | `3320.0157` | `−2.007` | No | `+2,524 ± 83` | `+6,729 ± 77` | `+203 ± 55` | `−541 ± 47` | `+20,259` |
| `2018-02-04` | 5 | `3321.0261` | `−0.996` | No | `+2,885 ± 80` | `+7,348 ± 75` | `−61 ± 54` | `+42 ± 67` | `+25,134` |
| **`2018-02-05` (BURST)** | **5** | **`3322.0272`** | **`+0.005`** | **Yes (`±0.30 d`)** | **`+3,178 ± 118`** | **`+8,001 ± 128`** | **`+90 ± 87`** | **`−89 ± 993`** | **`+29,854`** |
| `2018-02-06` | 5 | `3323.0356` | `+1.013` | No | `+3,453 ± 80` | `+8,697 ± 76` | `−73 ± 55` | `+715 ± 76` | `+20,165` |
| `2018-02-08` | 5 | `3325.0042` | `+2.982` | No | `+3,904 ± 81` | `+9,777 ± 77` | `+33 ± 56` | `+987 ± 23` | `+19,887` |
| `2018-02-10` | 2 | `3327.0043` | `+4.982` | No | `+4,347 ± 80` | `+11,183 ± 78` | `+141 ± 54` | `+1,424 ± 20` | `+25,693` |
| `2018-02-11` | 5 | `3328.0191` | `+5.997` | No | `+4,269 ± 80` | `+11,566 ± 78` | `+180 ± 54` | `+928 ± 81` | `+31,997` |

*\*`SAP` reflects K2 roll/aperture systematics (`±18,800 ppm` GP SE) and is included strictly for cross-pipeline completeness.*

### 4.2 Burst (`2018-02-05`, 5 Frames) Minus Baseline Contrasts (`Δc = c_burst − c_ref`, ppm)

Full 60-row matrix (including local linear, local quadratic, raw & placebo-calibrated GP SEs, and `SAP`) is in [burst_vs_baseline_contrasts.csv](tables/burst_vs_baseline_contrasts.csv). **Sign convention:** `Δc > 0` means the star was intrinsically **brighter** at the `2018-02-05` burst than at the baseline (which partially **cancels/masks** a negative transit dip); `Δc < 0` means **dimmer** (which **mimics/deepens** a dip).

| Baseline Estimator (`c_ref`) | Same Det? | Ref Frames (Visits) | `night_sys` Mult. | `FCOR` GP `Δc ± σ_cal` (ppm) | `K2SFF` GP `Δc ± σ_cal` (ppm) | `HORNE` GP `Δc ± σ_cal` (ppm) | `PDC` GP `Δc` (lin0.75) (ppm) | C16 Blind Placebo RMS `FCOR`/`K2SFF`/`HORNE` (ppm) |
|---|:---:|---:|---:|---:|---:|---:|---:|---:|
| **`fl12` Feb 4 & Feb 6 (affine)** | Yes | 10 (2) | `1.225` | **`+11 ± 127`** | **`−19 ± 139`** | **`+155 ± 156`** | `−465` (`−138`) | **134 / 163 / 185** |
| **`fl12` closest 4 (affine)** | Yes | 20 (4) | `1.120` | **`+55 ± 123`** | **`+15 ± 131`** | **`+57 ± 145`** | `−309` (`−212`) | **169 / 183 / 204** |
| `fl12` closest 4 (quad) | Yes | 20 (4) | `1.345` | `−4 ± 132` | `−42 ± 144` | `+180 ± 164` | `−533` (`−100`) | 139 / 169 / 193 |
| `fl12` closest 4 (mean) | Yes | 20 (4) | `1.118` | `−12 ± 123` | `−135 ± 131` | `+63 ± 145` | `−375` (`−267`) | 216 / 219 / 232 |
| **`fl12` other 32 (mean)** | Yes | 32 (7) | `1.073` | **`+146 ± 121`** | **`−163 ± 130`** | **`+52 ± 138`** | `−369` (`−268`) | **570 / 416 / 494** |
| `fl12` other 7 nights (mean) | Yes | 32 (7) | `1.069` | `+33 ± 121` | `−422 ± 130` | `+43 ± 138` | `−467` (`−377`) | 673 / 538 / 577 |
| `fl12` other 32 (affine) | Yes | 32 (7) | `1.073` | `+233 ± 121` | `+24 ± 130` | `+56 ± 138` | `−323` (`−211`) | 528 / 363 / 460 |
| All-det closest 4 (affine)* | No | 20 (4) | `1.126` | `+24 ± 120` | `−9 ± 135` | `+132 ± 146` | `−147` (`−19`) | 122 / 146 / 162 |
| All-det closest 4 (mean)* | No | 20 (4) | `1.118` | `+98 ± 120` | `+153 ± 135` | `+131 ± 145` | `−64` (`+15`) | 149 / 180 / 177 |
| **Other det 232 (mean)*** | No | 232 (47) | `1.011` | **`+2,845 ± 119`** | **`+5,363 ± 128`** | **`−352 ± 87`** | `−192` (`−205`) | **2,492 / 5,912 / 359** |
| Other det 227 unmasked (mean)* | No | 227 (46) | `1.011` | `+2,739 ± 119` | `+5,305 ± 128` | `−323 ± 87` | `−180` (`−221`) | — |
| Other det inside `[3314,3329]`* | No | 70 (13) | `1.038` | `−185 ± 119` | `−794 ± 128` | `−3 ± 86` | `−200` (`−363`) | — |

*\*Multi-detector baselines additionally require cross-detector ground zero-point calibration (`fl03`/`fl05`/`fl06`/`fl15`/`fl16` → `fl12`), which is not included in the K2 stellar-continuum numbers above.*

![Retrospective Contrasts and Empirical C16 Placebo Distributions](figures/fig2_contrasts_and_placebo_distributions.png)

---

## 5. Empirical Withheld Placebo Episodes & Variability / Attenuation Injection Tests

### 5.1 Withheld Placebo Validation (C16 Primary + C5 & C18 Generalization)

Sliding the exact `fl12` 8-night relative timing pattern (`Δt = −7.00, −2.01, −1.00, [0.00], +1.01, +2.98, +4.98, +6.00 d`) across all strictly out-of-mask epochs in C16 (`N = 187` grid epochs at `0.25 d` step; `24` quasi-independent `2 d`-thinned epochs) and out-of-campaign checks in C5 (`N = 94–99`) and C18 (`N = 50–57`) yields (full table in [placebo_summary.csv](tables/placebo_summary.csv)):

1. **GP Masked-Gap Calibration (`±0.30 d` withheld):** Across the 187 C16 withheld-gap placebos, the 2-component GP achieves empirical standardized residual RMS **`z_rms = 0.92–0.96` (`FCOR`)** and **`0.98–1.04` (`K2SFF`)**, verifying near-exact uncertainty calibration (~120–139 ppm RMS across the `0.60 d` gap). `HORNE` shows mild under-dispersion (`z_rms = 1.54–1.62`), which our empirical calibration inflates to `138–156 ppm`. `PDC` is over-dispersed (`z_rms = 0.60–0.69`) because its `0.06 d` roll jitter averages down across `±0.10 d` truth bins.
2. **Multi-Campaign Consistency of Blind-Ground Stellar Error (Flare-Clipped RMS, ppm):**
   - `fl12_affine_feb4_feb6`: `FCOR` **134** (C16), **119** (C5), **135** (C18); `HORNE` **185** (C16), **189** (C5), **176** (C18); `K2SFF` **163** (C16), **190** (C5), **138** (C18).
   - `fl12_closest4_affine`: `FCOR` **169** (C16), **139** (C5), **161** (C18); `HORNE` **204** (C16), **219** (C5), **173** (C18); `K2SFF` **183** (C16), **273** (C5), **175** (C18).
   - `fl12_other32_mean`: `FCOR` **570** (C16, 95% `|err|` **1,113**), **294** (C5), **341** (C18); `HORNE` **494** (C16), **515** (C5), **578** (C18); `K2SFF` **416** (C16), **618** (C5), **544** (C18).
   - **Unclipped 1-cadence C16 placebo RMS (`FCOR`, capturing real unclipped flares + single-cadence noise):** rises to **442 ppm** (`Feb 4 & 6 affine`), **388 ppm** (`closest 4 affine`), **701 ppm** (`other 32 mean`), and **2,427 ppm** (`other 232 mean`).

### 5.2 K2 Attenuation Transfer & Synthetic Variability Injection Tests

![K2 Attenuation Transfer and 1000 ppm Dip Measurability](figures/fig3_attenuation_injections_and_measurability.png)

- **K2 Detrending Attenuation Transfer ([k2_attenuation_transfer.csv](tables/k2_attenuation_transfer.csv)):** Injecting 2,000 ppm sinusoids onto the C16 timestamps demonstrates that detrending filters preserve `P ≤ 10 d` modes at `T(P) ≥ 0.98`, whereas at `P = 15–40 d` moderate-to-aggressive high-pass/CBV detrending attenuates amplitudes to `T(25 d) = 0.54–0.93` and `T(40 d) = 0.28–0.68` (implying `1.1×–3.5×` inflation of suppressed long-period modes, consistent with our empirical `PDC/FCOR = 0.29–0.57` and `HORNE/FCOR = 0.26` ratios in the `6–15 d` band).
- **Synthetic Variability Injection ([variability_injection_summary.csv](tables/variability_injection_summary.csv)):** Injecting synthetic sinusoids (`P = 2–18 d`, `A = 1000–3000 ppm`) and Matérn-3/2 GP spot processes (`ℓ = 1.5–15 d`, `σ = 1000–4000 ppm`) onto masked C16 `FCOR` shows:
  - For slow/medium rotational modes (`P ≥ 8 d` or `ℓ ≥ 5 d`), `fl12_affine_feb4_feb6` suppresses blind continuum error by **3×–8×** relative to `fl12_other32_mean` (e.g., `P = 18 d, A = 3000 ppm`: **187 ppm** vs **1,574 ppm**; `ℓ = 15 d, σ = 4000 ppm`: **187 ppm** vs **962 ppm**), and our GP interpolates across the `±0.30 d` mask with **<25 ppm bias** and **129–227 ppm RMS**.
  - Conversely, if rapid `P = 2–4 d` variability of `1000–1500 ppm` existed, **all** multi-night baselines without same-night data fail (`1,133–1,614 ppm` blind RMS; note C16 `0.5–2.0 d` RMS in EPIC 211904757 is much smaller, `247 ppm` across C16 and `36 ppm` inside `[3314, 3329]`).
- **1000 ppm Transit Measurability Grid ([measurability_1000ppm_grid.csv](tables/measurability_1000ppm_grid.csv)):** Using empirical C16 `FCOR` placebo residuals (`×1.35` attenuation allowance, `500 ppm/frame` white noise when `σ_night > 0`):

| Baseline Estimator | `σ_night` (ppm) | Stellar RMS (ppm) | Total RMS `σ_tot` (ppm) | Single-Burst SNR (1000 ppm) | `P(>2σ)` | `P(>3σ)` | `P(wrong sign)` | `P_null(≥1000 ppm)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `fl12_affine_feb4_feb6` | 0 (star only) | 180 | 180 | 5.56 | 1.00 | 1.00 | 0.000 | 0.000 |
| `fl12_affine_feb4_feb6` | 300 | 180 | 495 | 2.02 | 0.49 | 0.15 | 0.025 | 0.019 |
| `fl12_affine_feb4_feb6` | 500 | 180 | 694 | 1.44 | 0.28 | 0.06 | 0.077 | 0.072 |
| `fl12_affine_feb4_feb6` | 1000 | 180 | 1,270 | 0.79 | 0.11 | 0.01 | 0.220 | 0.212 |
| `fl12_closest4_affine` | 300 | 227 | 476 | 2.10 | 0.48 | 0.15 | 0.023 | 0.012 |
| `fl12_closest4_affine` | 500 | 227 | 651 | 1.54 | 0.29 | 0.06 | 0.072 | 0.051 |
| `fl12_closest4_affine` | 1000 | 227 | 1,169 | 0.86 | 0.12 | 0.01 | 0.213 | 0.179 |
| `fl12_other32_mean` | 0 (star only) | 764 | 764 | 1.31 | 0.13 | 0.03 | 0.171 | 0.062 |
| `fl12_other32_mean` | 500 | 764 | 968 | 1.03 | 0.11 | 0.01 | 0.215 | 0.094 |
| `fl12_other32_mean` | 1000 | 764 | 1,339 | 0.75 | 0.08 | 0.01 | 0.281 | 0.178 |
| `other_det_232_mean` | 0–1000 | 3,367 | 3,367–3,532 | 0.28–0.30 | 0.00 | 0.00 | 0.84–0.85 | 0.01–0.03 |

---

## 6. Flare & Impulsive-Outlier Caveats

Full catalog of all 29 out-of-mask C16 `FCOR` positive episodes (`>4.5 MAD = 1,223 ppm` above 2-pass `±0.50 d` rolling median) is in [flare_catalog_c16.csv](tables/flare_catalog_c16.csv):

- **Strong positive-to-negative asymmetry (`12.3:1`):** 37 positive outlier cadences vs only 3 negative outlier cadences across `71.86` effective unmasked days (`0.404 episodes/day` total). Cross-matching `HORNE` quality/bit-2048 flags separates:
  - **18 confirmed astrophysical flares** (`q == 0` or multi-cadence exponential decay, peak `+1,255` to `+5,589 ppm`, rate **`0.250/day`**; e.g., `BKJD 3303.9725` `+5,589 → +1,730 → +961 ppm`, `BKJD 3263.0400`, `BKJD 3310.2871`, `BKJD 3309.4493`).
  - **5 single-cadence `bit2048 == 1` spikes** with no `+1`-cadence decay tail (`BKJD 3300.4576` `+34,902 ppm`, `BKJD 3322.8140` `+7,599 ppm`, `BKJD 3318.4817` `+5,451 ppm`, `BKJD 3335.4225` `+5,133 ppm`, etc.)—potentially cosmic rays or ultra-brief flares.
  - **6 `HORNE`-dropped/quality-flagged extreme spikes** (including `BKJD 3262.7335` `+50,201 ppm` and `BKJD 3307.0992` `+11,978 ppm`).
- **Proximity to LCO visits:**
  - `BKJD 3322.8140` (`+7,599 ppm` `FCOR`, `+8,712 ppm` `HORNE`, `bit2048=1`) occurred **5.2 hours before** the `fl12` `2018-02-06` reference visit (`+18.9 h` after the `2018-02-05` burst). Its `+1` K2 cadence immediately returned to baseline (`−232 ppm`), indicating no multi-hour decay tail reaching Feb 6, though it illustrates the need to check within-visit frame scatter and reject impulsive single-frame outliers in ground photometry.
  - Among other detectors, `fl05` on `2018-01-21` sits `+0.3–0.6 h` from a `+1,385 ppm` flare (`BKJD 3306.9153`) and `−4.0 h` from a `+11,978 ppm` spike (`BKJD 3307.0992`).
- **Two countervailing ground-vs-K2 flare effects:**
  1. **Cadence dilution (amplifies ground flares):** LCO exposures (`150 s`) are `11.8×` shorter than K2 long-cadence bins (`29.4 min`), so a brief 3–5 min impulsive flare diluted to 500–1,000 ppm in K2 reaches several thousand ppm in 1–2 ground frames (detectable via intra-burst median/MAD clipping), whereas a 30–90 min flare decay tail biases all 5 frames in a 16-minute burst uniformly.
  2. **Passband contrast (`Kp` vs Sloan `i'`):** Cool starspots have mildly lower contrast in `i'` than in `Kp` (~0.7–0.9×), while hot `~9000–10,000 K` flare continua are substantially bluer (~0.2–0.5× in `i'` vs `Kp`), partially mitigating—but not eliminating—flare contamination in `i'`.
- **Asymmetric risk:** For confirmed astrophysical flares (`≥1000 ppm` in K2, `0.25/day`, 1 h effective window), `P(≥1 flare)` is **`1.0%`** during the burst (causes a **false negative** / masks transit), **`2.1%`** across 2 reference nights (`Feb 4 & 6`), and **`7.0%`** across 7 reference nights (`other 32`—elevates baseline and causes a **false positive** dip).

---

## 7. Recommendations for an Independent Ground Blind Test (Uncertainties & Sign Conventions)

> **Independence Guardrail:** Do **NOT** combine K2 and ground likelihoods, and do **NOT** tune ground reduction choices on the `2018-02-05` burst photometry. Freeze the baseline estimator, rejection rules, and uncertainty budget *before* unblinding the ground burst.

### 7.1 Explicit Sign Conventions

Let $F_{\text{burst}}$ be the robust (e.g., median or Huber-mean) differential flux of the 5 `fl12` frames on `2018-02-05` (`BKJD 3322.0227–3322.0317`) and $F_{\text{ref}}$ be the baseline flux predicted at $t_{\text{burst}} = 3322.027174$ from strictly out-of-transit reference frames:

1. **Relative flux anomaly (ppm):**
   $$\Delta f_{\text{obs}} \equiv \left(\frac{F_{\text{burst}} - F_{\text{ref}}}{F_{\text{ref}}}\right) \times 10^6 \quad [\text{ppm}]$$
   - **Transit dip is NEGATIVE** ($\Delta f_{\text{obs}} \approx -1000\text{ ppm}$ for a 1000 ppm transit with zero continuum offset).
2. **Apparent transit depth / flux loss (ppm):**
   $$\hat{\delta}_{\text{obs}} \equiv -\Delta f_{\text{obs}} = \left(\frac{F_{\text{ref}} - F_{\text{burst}}}{F_{\text{ref}}}\right) \times 10^6 \quad [\text{ppm}]$$
   - **Transit dip is POSITIVE** ($\hat{\delta}_{\text{obs}} \approx +1000\text{ ppm}$).
3. **Differential magnitude ($\Delta m$, mmag):**
   $$\Delta m_{\text{obs}} \equiv -2.5 \log_{10}\!\left(\frac{F_{\text{burst}}}{F_{\text{ref}}}\right) \times 10^3 \approx +1.08574 \times 10^{-3} \, \hat{\delta}_{\text{obs}} \quad [\text{mmag}]$$
   - **Transit dip is POSITIVE** ($\Delta m_{\text{obs}} \approx +1.086\text{ mmag}$).
4. **Relationship to stellar continuum offset $\Delta c_{\text{cont}} \equiv c(t_{\text{burst}}) - c_{\text{ref}}$ (reported in Section 4):**
   $$\Delta f_{\text{obs}} = \Delta c_{\text{cont}} - \delta_{\text{transit}} + \varepsilon_{\text{ground}}, \qquad \hat{\delta}_{\text{obs}} = \delta_{\text{transit}} - \Delta c_{\text{cont}} - \varepsilon_{\text{ground}}$$
   - If a retrospective consistency check ever subtracts a K2-estimated continuum offset $\Delta c_{\text{cont}}$, the continuum-adjusted depth is $\hat{\delta}_{\text{adj}} = \hat{\delta}_{\text{obs}} + \Delta c_{\text{cont}}$ (i.e., a **positive** $\Delta c_{\text{cont}}$ means the star was brighter at burst, so adding $\Delta c_{\text{cont}}$ recovers the partially masked dip).

### 7.2 Recommended Conservative Stellar-Continuum Uncertainty Budget (`σ_star`)

From [blind_test_recommendations.csv](tables/blind_test_recommendations.csv), the **total ground blind-test 1σ uncertainty** on $\hat{\delta}_{\text{obs}}$ should be assembled in quadrature as:
$$\sigma_{\text{total}} = \sqrt{\sigma_{\text{star}}^2 + \left(M_{\text{frame}}\,\sigma_{\text{frame}}\right)^2 + \left(M_{\text{night}}\,\sigma_{\text{night}}\right)^2}$$
where $\sigma_{\text{night}}$ MUST be measured empirically from the scatter of the **out-of-transit nights** (after subtracting the chosen baseline trend) and comparison check stars, never assumed to be zero:

| Baseline Estimator (Priority Order for Blind Ground Test) | Same Det? | `M_night` | Conservative Blind `σ_star` (Clipped, `×1.35` Atten.) | Conservative Blind `σ_star` (Flare-Inclusive) | Retrospective K2-Anchored 3-Pipe `σ_star`* | Recommendation |
|---|:---:|---:|---:|---:|---:|---|
| **1. `fl12_closest4_affine` (Feb 3, 4, 6, 8 linear)** | Yes | `1.120` | **300 ppm** | **400 ppm** | 150 ppm | **Preferred primary blind baseline:** cancels linear drift, uses 4 reference nights (lower `M_night` and 2× better flare/outlier robustness than 2 nights). |
| **2. `fl12_affine_feb4_feb6` (Feb 4 & 6 linear)** | Yes | `1.225` | **250 ppm** | **450 ppm** | 200 ppm | **Preferred secondary / sensitivity check:** lowest clipped continuum RMS (134–185 ppm), but higher `M_night` and vulnerable if either Feb 4 or Feb 6 has a ground systematic or flare. |
| 3. `fl12_closest4_mean` (Feb 3, 4, 6, 8 mean) | Yes | `1.118` | 350 ppm | 450 ppm | 200 ppm | Acceptable sensitivity check only; sensitive to linear drift across `±2–3 d`. |
| 4. `fl12_other32_affine` (all 7 nights linear) | Yes | `1.073` | 750 ppm | 750 ppm | 175 ppm | Vulnerable to curvature across 13 days (`528 ppm` blind RMS in `FCOR`). |
| 5. `fl12_other32_mean` (all 32 frames flat mean) | Yes | `1.073` | **800 ppm** | **800 ppm** | 225 ppm | **Not recommended as primary blind baseline:** blind continuum RMS alone is 416–570 ppm (95% `|err|` > 1,100 ppm). |
| 6. `fl12_other7nights_mean` (7 nights equal mean) | Yes | `1.069` | 950 ppm | 950 ppm | 275 ppm | Worse time asymmetry (`Δt_mean = +0.57 d`); avoid. |
| 7. `all_closest4_affine` / `mean` (multi-detector) | No | `1.126` | 250 ppm + `σ_det` | 350–400 ppm + `σ_det` | 150–175 ppm + `σ_det` | Requires independent cross-detector zero-point uncertainty `σ_det` (`fl06` has only 1 visit, so its zero-point cannot be tied empirically!). |
| 8. `other_det_232_mean` (232 non-`fl12` frames) | No | `1.011` | **≥ 3,400 ppm** + `σ_det` | **≥ 3,400 ppm** + `σ_det` | 2,875 ppm + `σ_det` | **Do NOT use as a flat baseline** (`+2,845` to `+5,363 ppm` continuum offset + cross-detector offsets). |

*\*Shown strictly as a retrospective diagnostic of K2 cross-pipeline & masked-gap uncertainty across `FCOR`/`K2SFF`/`HORNE`; do not use K2 to alter or combine with an independent blind ground likelihood.*

---

## 8. Deliverables Index (All Inside `./burst211/`)

- **Portable code:** [run_diagnostic.py](run_diagnostic.py)
- **Provenance & audits:** [provenance.json](provenance.json)
- **Tables:**
  - [fl12_37_exposures_continuum.csv](tables/fl12_37_exposures_continuum.csv)
  - [lco_all_269_exposures_continuum.csv](tables/lco_all_269_exposures_continuum.csv)
  - [burst_vs_baseline_contrasts.csv](tables/burst_vs_baseline_contrasts.csv)
  - [cross_pipeline_bandpass.csv](tables/cross_pipeline_bandpass.csv)
  - [placebo_summary.csv](tables/placebo_summary.csv)
  - [k2_attenuation_transfer.csv](tables/k2_attenuation_transfer.csv)
  - [variability_injection_summary.csv](tables/variability_injection_summary.csv)
  - [measurability_1000ppm_grid.csv](tables/measurability_1000ppm_grid.csv)
  - [flare_catalog_c16.csv](tables/flare_catalog_c16.csv)
  - [blind_test_recommendations.csv](tables/blind_test_recommendations.csv)
- **Figures:**
  - [fig1_c16_cross_pipeline_and_fl12.png](figures/fig1_c16_cross_pipeline_and_fl12.png)
  - [fig2_contrasts_and_placebo_distributions.png](figures/fig2_contrasts_and_placebo_distributions.png)
  - [fig3_attenuation_injections_and_measurability.png](figures/fig3_attenuation_injections_and_measurability.png)
