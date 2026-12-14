# Static Imaging & Blended-Source Audit: EPIC 212609826

- **Target**: EPIC 212609826 / TIC 178927572 / Gaia DR4 `3623596635563322112` / 2MASS `J13184159-1022026` / PS1 `95551996731719522` / VST-ATLAS `J131841.57-102202.59`
- **Reference Astrometry (ICRS, Epoch 2017.5, Gaia DR4)**: `RA = 199.673117372°`, `Dec = -10.367396820°`, `pmRA = -41.367 ± 0.020 mas/yr`, `pmDec = +1.371 ± 0.017 mas/yr`, `parallax = 14.7231 ± 0.0353 mas` (`d = 67.92 ± 0.16 pc`; projected scale `1.00" = 67.92 AU`).
- **Pre-Registration & Provenance Locks**:
  - Reference `forecast.json` SHA-256: `516fd9873f799b86bfdff1c6a8402a0ba3f1ddd961663a5978a8d6ed888a03e3`
  - Reference `protocol.md` SHA-256: `700d693579dd83f6fe3dd6d8dc7f09db5ddfb8649f0d84e7affae1bcdecfd8af`
  - Pre-registered `registration.json` SHA-256 (locked prior to all network queries): `b38c13cd665658dbec161d80505f39072b67f639b9b714858d322b34088b5cb8`
  - Pre-registered `registration.md` SHA-256: `e8fd6903077f0a43f57e9a2364a98b518811d828ace18381bbba7a5b257c07f9`
- **Blinding & Scope Compliance**: Strictly static archival images and static source catalogs only. Zero access to Gaia epoch photometry/astrometry/images, spectra, radial velocities, or Kepler/K2/TESS/ground time-series light curves. This audit constrains resolved and partially resolved blended sources; it **does not** constitute candidate validation.

---

## 1. Executive Summary

1. **No High-Resolution AO/Speckle or Space-Based Imaging Exists**: Exhaustive metadata queries across MAST, ESO (`ivoa.obscore` and `dbo.raw`), CADC (`ivoa.ObsCore`), KOA (`koa_nirc2`), ExoFOP-TESS/K2, and VizieR (`B/wds`, `B/int4`, Robo-AO K2, SOAR, El-Badry+ wide binaries) confirm **zero** HST, JWST, Keck/NIRC2, VLT/SPHERE/NACO/HAWK-I, CFHT, Gemini, Subaru, or speckle/AO observations of EPIC 212609826. *(Note: anonymous access to `archive.gemini.edu` returned HTTP 403 login-required; Gemini public holdings were checked via CADC `ivoa.ObsCore` with zero hits.)*
2. **Highest-Resolution Public Archival Images Identified & Retrieved**:
   - **ESO VST-ATLAS OmegaCAM (`0.213"/pix`, single-epoch 90–100s)**: `z` (`FWHM = 0.628"`), `i` (`0.689"`), `r` (`0.813"`), `g` (`1.092"`). Completely unsaturated, high SNR (`464–1814`), sub-percent empirical PSF subtraction residuals (`0.32%–0.48%` in `r, i, z`).
   - **ESO VISTA/VHS VIRCAM (`0.341"/pix`, single-epoch 30s & 60s NIR)**: `H` (`0.835"`), `Ks` (`0.878"` 30s / `0.936"` 60s tile), `J` (`0.886"`). Completely unsaturated, high SNR (`528–2184`), providing critical near-infrared leverage against red bound M-dwarf/substellar companions.
   - **Legacy Survey DR10 / DECam (`0.262"/pix`, deep multi-year coadd)**: `g` (`1.260"`), `r` (`1.118"`), `i` (`0.995"`). **Data-quality catch**: `DECaLS z` is **core-saturated/clipped** (`12.8 nMgy` vs Tractor model `155.4 nMgy`) and excluded from all contrast curves; `DECaLS i` exhibits multi-year proper-motion coadd broadening (`FWHM_tgt = 1.122"` vs `FWHM_fld = 0.995"`) and is excluded from the inner envelope (`r < 1.8"`).
   - **Pan-STARRS1 (`0.250"/pix`, stacks)**: `g, r, i, z, y` (`0.919"–1.176"`), all unsaturated.
   - **SkyMapper DR4**, **2MASS Atlas (`J, H, Ks`, `2.8"–3.0"` FWHM)**, and **STScI DSS POSS-I (`1954.39`) & POSS-II (`1995.41`, `1997.32`)**. SDSS DR17 has zero footprint coverage at this sky position.
3. **No Resolved Blended Companion Detected (`0.2"–8.9"`)**:
   - Empirical field-star PSF subtraction across all 16 clean optical/NIR channels shows **zero** repeatable residual companions above `3.5σ` anywhere in `0.2"–5.0"`, including at the K2 difference-image PRF offset positions (`Combined: +0.28" E, +0.74" N`; `C6: +0.41" E, +1.94" N`; `C17: +0.70" E, -0.09" N`).
   - Nearest cataloged neighbor in any survey is `8.91"` SW (`VST-ATLAS J131841.10-102208.53` / PS1 `95551996712367497`, extended galaxy, `i = 21.98`, `Δi = +6.70 mag`), followed by `9.59"` ESE (`i = 21.05`, `Δi = +5.75 mag`). Nearest Gaia DR4 neighbor is `36.96"` away (`G = 19.31`).
4. **Empirical PSF Injection-Recovery Contrast Limits & Surviving Blind Zones (`0.2"–3.0"`)**:
   - Nominal K2 transit depth `~5800 ppm` requires a blended eclipsing binary no fainter than **`ΔKp ≤ 5.585 mag`** (100% total eclipse upper bound) or **`ΔKp ≤ 4.832 mag`** (50% equal-mass EB).
   - Using physically consistent bandpass translations anchored to the target's synthetic Kepler magnitude (`Kp_syn = 15.85`, avoiding the ~0.87 mag bright bias in EPIC's J-band-proxy `kepmag = 14.978`) and split-PSF-hardened empirical injection-recovery:
     - **Blue background G2V EB**: 50% (90%) excluded to `ΔKp = 4.83` (50% EB) beyond **`0.75"` (`0.78"`)**, and to `ΔKp = 5.585` (100% EB) beyond **`1.00"` (`1.35"`)**.
     - **Intermediate background K2V EB**: excluded to `ΔKp = 4.83` beyond **`0.78"` (`0.82"`)**, and to `ΔKp = 5.585` beyond **`1.45"` (`1.65"`)**.
     - **Same-color M4.5V companion**: excluded to `ΔKp = 4.83` beyond **`0.80"` (`0.95"`)**, and to `ΔKp = 5.585` beyond **`2.30"` (`2.65"`)**.
     - **Red bound M6V companion**: excluded to `ΔKp = 4.83` beyond **`0.75"` (`0.80"`)**, and to `ΔKp = 5.585` beyond **`1.15"` (`1.20"`)** (via `PS1 z` + `VST-ATLAS z/i` + `VISTA/VHS H/Ks`).
   - **CRITICAL HONEST LIMITATION (Unsolved Parameter Space)**: Ground-based seeing-limited imaging (`0.63"` best FWHM) **cannot** exclude faint blended eclipsing binaries (`ΔKp ≈ 3.0–5.58 mag`) inside **`r ≲ 0.8"–1.2"`** (up to `~2.3"` for extreme 100%-depth same-color M4.5V EBs), and provides **no credible imaging constraint inside `r < 0.20"` (`< 13.6 AU` projected)**!
5. **Gaia DR4 Static Environment, CMD, & 1954 POSS-I Proper-Motion Checks**:
   - Gaia DR4 static astrometry/IPD is clean (`RUWE = 0.9968`, `AEN = 0.000 mas`, `ipd_frac_multi_peak = 0`, `ipd_gof_harmonic_amplitude = 0.0497` = 17th percentile of surrounding field stars; `0` rows in `gaiadr4.gaia_source_environment`). However, low RUWE/IPD does **not** exclude equal-mass twins (`q ≈ 1`), faint blends (`ΔG > 3`), short-period (`P < 50 d`), or wide (`> 0.15"`) binaries.
   - On the empirical Gaia DR4 nearby M-dwarf CMD (`N = 2000`, `d < 83 pc`), EPIC 212609826 (`M_G = 11.892` at `BP - RP = 3.060`) sits `+0.025 mag` from the single-star main-sequence median (`11.867`), `0.778 mag` fainter than the equal-mass binary locus (`11.114`), disfavoring a solar-metallicity equal-mass twin (subject to `±0.35–0.5 mag` metallicity scatter; insensitive to `Δm ≥ 2.5`).
   - Archival **POSS-I (`1954.39`)** confirms the `2.59"` westward proper motion (`-41.4 mas/yr`) over 63 years with no residual source at the K2-epoch coordinate (`K2_resSNR = -0.40` Red, `+1.54` Blue). However, because POSS-I FWHM is `4.25"–4.38"`, `2.59"` is only **`0.59–0.61 FWHM`** (wing-blended), so POSS-I cannot rule out faint background EBs near `Kp ≈ 20.5–21.4`.

---

## 2. Archive Holdings & Data Quality Inventory

| Archive / Survey | Query Scope | Holdings Found | Best Empirical FWHM | Pixscale | Used in Contrast Curves? | Notes / Caveats |
|---|---|---|---:|---:|---|---|
| **ESO VST-ATLAS (OmegaCAM)** | Phase 3 `ivoa.obscore` (30") | `u, g, r, i, z` (SODA cutouts) | `0.628"` (`z`), `0.689"` (`i`), `0.813"` (`r`) | `0.213"` | **Yes** (`z, i, r, g`) | Primary sharpest single-epoch optical data; unsaturated; `0.32%–0.48%` PSF rms |
| **ESO VISTA/VHS (VIRCAM)** | Phase 3 `ivoa.obscore` (30") | `Y, J, H, Ks` 30s pawprints + 60s tiles | `0.835"` (`H`), `0.878"` (`Ks`), `0.886"` (`J`) | `0.341"` | **Yes** (`H, Ks, J`, 60s `Ks`) | Primary sharpest NIR data; unsaturated; strong leverage on red companions |
| **Legacy Survey DR10 (DECam)** | Viewer API & Tractor | 69 exposures; `g, r, i, z` static coadds | `0.995"` (`i`), `1.118"` (`r`), `1.260"` (`g`) | `0.262"` | **Partial** (`g, r`; `i` only `≥1.8"`) | **`z` EXCLUDED (core saturated: 12.8 vs 155 nMgy)**; `i` PM-broadened in multi-year coadd |
| **Pan-STARRS1 (GPC1)** | `ps1filenames` / `fitscut` | `g, r, i, z, y` stacks & warps | `0.919"` (`y`), `0.925"` (`z`), `1.047"` (`r`) | `0.250"` | **Yes** (`g, r, i, z, y`) | All 5 bands unsaturated; independent epoch (~2012.5); strong `z` (`SNR=2368`) |
| **SkyMapper DR4** | SIAP + TAP (30") | `g, r, i, z` (`146×146` cutouts) | `~1.5"–2.2"` | `0.497"` | No (superseded) | Small FOV (`72"`), coarser pixels/seeing; catalog confirms `class_star = 0.989` |
| **2MASS Atlas** | IRSA SIA (`J, H, Ks`) | `J, H, Ks` (epoch ~1999) | `2.79"–2.97"` | `1.000"` | No (superseded) | `<3` isolated PSF stars in 4' cutout; superseded by `0.83"–0.89"` VISTA/VHS |
| **STScI DSS (POSS-I / II)** | `dss_search` (5'×5') | `poss1_red/blue` (1954.39), `poss2_red/ir` (1995/97) | `3.14"–4.38"` | `1.01"–1.70"` | Multi-epoch PM test only | `2.59"` baseline = `0.59–0.61` POSS-I FWHM (wing-blended); photographic nonlinearity |
| **SDSS DR17** | SkyServer SQL | **0 objects** | — | — | No | Outside SDSS imaging footprint |
| **HST / JWST / CFHT / Subaru / Gemini** | MAST + CADC `ObsCore` (non-TESS/K2) | **0 optical/NIR high-res images** | — | — | No | Only wide-field MACHO, IRAS, OMM/CPAPIR, VLASS, ASKAP/RACS |
| **VLT AO/Imaging (ESO raw)** | `dbo.raw` (3' box, non-spectral) | **0 raw imaging frames** | — | — | No | Confirmed no SPHERE/NACO/HAWK-I/FORS2 |
| **Keck NIRC2 (KOA)** | `koa_nirc2` (3' cone) | **0 frames** | — | — | No | Confirmed no Keck NIRC2 AO |
| **ExoFOP / WDS / Speckle / Robo-AO / SOAR** | Local ExoFOP + VizieR CfA (2') | **0 holdings / 0 companions** | — | — | No | Checked `B/wds`, `B/int4`, `J/AJ/156/83`, `J/AJ/159/19`, `J/MNRAS/506/2269` |

---

## 3. Empirical PSF Modeling, Calibration & Non-Optimistic Injection Methodology

### 3.1 Empirical PSF Construction & Target Morphology Check
For every usable image cutout, isolated Gaia DR4 field stars (`RUWE < 1.25`, `ipd_frac_multi_peak = 0`, nearest Gaia neighbor `> 6"`, `G < 19.8`, peak SNR `> 15`, unsaturated, outlier-clipped in FWHM and ellipticity) were used to construct a **4× oversampled empirical PSF (`ePSF`)** via subpixel cubic-spline registration and sigma-clipped median stacking (`N* = 7–14` clean field stars per image). Target morphology matches the field-star PSF across all sharp single-epoch bands:

| Dataset | Epoch | `N*` | Field FWHM (`"`) | Target FWHM (`"`) | Target `e` (Field `e`) | Target Peak SNR | Target PSF RMS (Ctrl Med) | Max Residual SNR (`0.4"–5.0"`) |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| `vst_atlas_z` | 2013.5 | 11 | `0.628 ± 0.014` | `0.630` | `0.02` (`0.03`) | `1518.8` | `0.0048` (`0.0220`) | `2.79` |
| `vst_atlas_i` | 2014.2 | 12 | `0.689 ± 0.016` | `0.703` | `0.13` (`0.13`) | `1814.2` | `0.0032` (`0.0121`) | `3.25` |
| `vst_atlas_r` | 2014.2 | 12 | `0.813 ± 0.005` | `0.809` | `0.27` (`0.26`) | `464.3` | `0.0047` (`0.0144`) | `2.38` |
| `vst_atlas_g` | 2013.5 | 9 | `1.092 ± 0.021` | `1.106` | `0.02` (`0.02`) | `107.9` | `0.0122` (`0.0195`) | `2.34` |
| `vhs_h` (30s) | 2011.1 | 11 | `0.835 ± 0.015` | `0.809` | `0.07` (`0.07`) | `1269.6` | `0.0088` (`0.0344`) | `3.48` |
| `vhs_ks` (30s) | 2011.1 | 7 | `0.878 ± 0.026` | `0.889` | `0.04` (`0.06`) | `527.5` | `0.0154` (`0.0421`) | `2.88` |
| `vhs_tile_ks` (60s) | 2011.1 | 11 | `0.936 ± 0.042` | `0.935` | `0.03` (`0.05`) | `1011.2` | `0.0086` (`0.0290`) | `2.09` |
| `vhs_j` (30s) | 2011.1 | 10 | `0.886 ± 0.030` | `0.897` | `0.09` (`0.09`) | `938.3` | `0.0076` (`0.0302`) | `3.54` |
| `ps1_z` | 2012.6 | 11 | `0.925 ± 0.037` | `0.929` | `0.02` (`0.03`) | `2367.9` | `0.0029` (`0.0130`) | `3.27` |
| `decals_g` | ~2018 | 11 | `1.260 ± 0.013` | `1.293` | `0.02` (`0.02`) | `600.3` | `0.0034` (`0.0084`) | `4.28` (coadd ring) |
| `decals_r` | ~2018 | 10 | `1.118 ± 0.034` | `1.258` | `0.01` (`0.02`) | `793.1` | `0.0103` (`0.0068`) | `3.84` (coadd ring) |

No residual peak exceeds `3.55σ` in any single-epoch image (`VST-ATLAS`, `VISTA/VHS`, `PS1 z/r/y`), and no minor `3.2–4.3σ` noise fluctuation repeats at the same `(sep, PA)` across any two bands (see [01_multiband_stamps_and_residuals.png](plots/01_multiband_stamps_and_residuals.png)).

### 3.2 Injection-Recovery & Anti-Optimism Safeguards
Every contrast limit was measured via direct injection of flux-scaled empirical PSFs + conservative Poisson shot noise into the **actual target image**, evaluated across 15 separations (`0.20"–5.00"`), 12 uniform PAs (`0°–330°` in `30°` steps), and 3 K2 PRF priority PAs (`12.0°`, `20.5°`, `97.1°`):
1. **Mandatory 1-PSF Re-fit**: Every injected image undergoes a full nonlinear `(x, y, flux, bkg)` single-PSF re-fit prior to residual analysis, explicitly capturing **centroid pulling and companion flux absorption**.
2. **Resolved / Wing Regime (`r ≥ 0.80 × FWHM`)**: Matched-filter residual peak within `0.5 × FWHM` of injected position must exceed **both** (a) the Mawet et al. (2014) Student-$t$ 5σ-equivalent empirical annular noise threshold (`tau_5 = 5.2–7.7`, pooling leave-one-out control-star wing residuals and never below the target's own annular scatter) **and** (b) `1.25×` the maximum uninjected residual peak in that target annulus.
3. **Sub-FWHM 2-PSF Regime (`0.30 × FWHM ≤ r < 0.80 × FWHM`, sharpest single-epoch images only)**: Blind 4-PA-initialized 2-PSF vs 1-PSF fit calibrated strictly against `1.5×` the maximum leave-one-out control-star and uninjected-target residual improvement (`S21_thresh`, `D21_thresh`), requiring recovered position within `max(0.25", 0.45 r)` and recovered contrast within `±1.1 mag`.
4. **Independent Split-PSF Mismatch Hardening (`04b_subfwhm_psf_mismatch_stress.py`)**: To defeat template self-injection optimism, we split the field stars into two **disjoint** halves (injecting half B, fitting with half A). This reduced `vst_atlas_z` at `0.20"` from `0.99` to `0.34 mag`, reduced `vst_atlas_r` at `0.30"` from `1.88` to `1.56 mag`, and marked `vhs_tile_ks` at `0.30"` as **unresolved** (`NaN`), while confirming `0.30"–0.50"` stability within `~0.1 mag` for `vst_atlas_z/i`. All reported sub-FWHM limits take the **more conservative (minimum)** of full-PSF and split-PSF values.
5. **Physically Consistent Bandpass Translation (Correcting EPIC `kepmag` Bias)**: EPIC lists `kepmag = 14.978` (estimated from a `J`-band polynomial in 2015), which is `~0.87 mag` brighter than the true synthetic Kepler bandpass (`430–890 nm`) magnitude `Kp_syn ≈ 15.85` implied by EPIC 212609826's observed `Gaia G = 16.052`, `r = 16.895`, `i = 15.305`, `z = 14.572`. Using `Kp_syn = 15.85` prevents an artificial `~0.9 mag` optimistic inflation of blue-band (`g, r`) limits against background G/K stars.

---

## 4. Quantitative Empirical Contrast Curves (`0.20"–5.00"`)

### 4.1 Native-Band Empirical 50% / 90% Contrast Limits (Split-PSF Hardened)

| Sep (`"`) | Proj. (`AU`) | `VST-ATLAS z` (`0.63"`) | `VST-ATLAS i` (`0.69"`) | `VST-ATLAS r` (`0.81"`) | `VHS H` (`0.83"`) | `VHS Ks 60s` (`0.94"`) | `PS1 z` (`0.93"`) | `DECaLS g` (`1.26"`) | `DECaLS r` (`1.12"`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.20` | `13.6` | `0.34 / 0.33` | `UNRES` | `UNRES` | `UNRES` | `UNRES` | `UNRES` | `UNRES` | `UNRES` |
| `0.30` | `20.4` | `1.88 / 1.68` | `2.25 / 1.71` | `1.56 / 0.98` | `0.13 / UNRES` | `UNRES` | `UNRES` | `UNRES` | `UNRES` |
| `0.40` | `27.2` | `2.44 / 2.34` | `2.69 / 2.38` | `2.38 / 2.14` | `1.00 / 0.88` | `1.19 / 0.78` | `UNRES` | `UNRES` | `UNRES` |
| `0.50` | `34.0` | `2.72 / 2.62` | `3.12 / 2.62` | `2.69 / 2.62` | `1.50 / 1.38` | `1.69 / 1.59` | `UNRES` | `UNRES` | `UNRES` |
| `0.65` | `44.1` | `4.13 / 3.95` | `4.59 / 4.42` | `3.09 / 3.00` | `1.97 / 1.97` | `2.25 / 2.25` | `UNRES` | `UNRES` | `UNRES` |
| `0.80` | `54.3` | `4.22 / 4.03` | `4.83 / 4.70` | `4.41 / 4.23` | `4.03 / 3.67` | `3.33 / 3.19` | `4.31 / 4.22` | `UNRES` | `UNRES` |
| `1.00` | `67.9` | `4.27 / 4.13` | `5.02 / 4.88` | `4.59 / 4.50` | `4.13 / 3.84` | `3.66 / 3.48` | `4.78 / 4.70` | `UNRES` | `2.95 / 2.82` |
| `1.25` | `84.9` | `4.83 / 4.69` | `5.16 / 4.98` | `4.69 / 4.50` | `4.27 / 4.04` | `3.61 / 3.47` | `5.34 / 5.25` | `4.03 / 3.66` | `3.09 / 3.00` |
| `1.50` | `101.9` | `5.06 / 4.88` | `5.16 / 4.98` | `4.83 / 4.59` | `4.27 / 4.03` | `3.56 / 3.56` | `5.16 / 4.98` | `4.08 / 3.85` | `3.19 / 3.09` |
| `1.80` | `122.3` | `5.06 / 4.80` | `5.11 / 4.97` | `5.30 / 4.98` | `4.22 / 3.95` | `3.56 / 3.38` | `5.34 / 5.17` | `4.36 / 4.03` | `3.52 / 3.38` |
| `2.20` | `149.4` | `5.02 / 4.70` | `5.25 / 5.06` | `5.11 / 4.97` | `3.98 / 3.76` | `3.61 / 3.56` | `5.53 / 5.34` | `4.41 / 4.32` | `4.22 / 4.03` |
| `2.60` | `176.6` | `5.25 / 5.06` | `5.72 / 5.53` | `5.25 / 5.06` | `3.94 / 3.75` | `3.94 / 3.75` | `5.72 / 5.54` | `4.59 / 4.50` | `4.97 / 4.59` |
| `3.00` | `203.8` | `5.02 / 4.88` | `5.86 / 5.63` | `5.48 / 5.26` | `3.94 / 3.67` | `3.94 / 3.75` | `6.09 / 5.82` | `4.92 / 4.70` | `5.67 / 5.35` |
| `5.00` | `339.6` | `5.25 / 4.97` | `5.91 / 5.63` | `5.95 / 5.73` | `4.03 / 3.84` | `4.03 / 3.84` | `6.14 / 5.91` | `5.81 / 5.54` | `6.56 / 6.38` |

*(Full 16-channel table including worst-PA, K2-PRF-quadrant limits, apparent magnitude limits, and Student-$t$ thresholds in [contrast_curves_hardened.csv](results/contrast_curves_hardened.csv).)*

### 4.2 Kepler $K_p$-Equivalent Contrast Envelope (50% / 90% Completeness)

Target blend depth `~5800 ppm` corresponds to **`ΔKp ≤ 5.585 mag`** (100% total eclipse) and **`ΔKp ≤ 4.832 mag`** (50% equal-mass EB):

| Sep (`"`) | Blue bg `G2V` (`ΔKp` 50% / 90%) | Intermediate bg `K2V` (`ΔKp` 50% / 90%) | Same-color `M4.5V` (`ΔKp` 50% / 90%) | Red bound `M6V` (`ΔKp` 50% / 90%) | Dominant Band(s) |
|---:|---|---|---|---|---|
| `0.20` | `UNRESOLVED` | `UNRESOLVED` | `0.34 / 0.33` | `0.79 / 0.78` | `vst_atlas_z` |
| `0.30` | `2.55 / 1.97` | `2.34 / 1.76` | `2.25 / 1.71` | `2.40 / 2.12` | `vst_atlas_r`, `i`, `z` |
| `0.40` | `3.37 / 3.13` | `3.16 / 2.92` | `2.69 / 2.38` | `2.89 / 2.79` | `vst_atlas_r`, `i`, `z` |
| `0.50` | `3.68 / 3.53` | `3.47 / 3.32` | `3.12 / 2.62` | `3.27 / 3.08` | `vst_atlas_r`, `i`, `z` |
| `0.65` | `4.10 / 3.99` | `4.19 / 4.02` | `4.59 / 4.42` | `4.74 / 4.57` | `vst_atlas_i`, `z` |
| `0.80` | **`5.40 / 5.22`** | **`5.19 / 5.01`** | **`4.83 / 4.70`** | **`4.98 / 4.85`** | `vst_atlas_r`, `i` |
| `1.00` | **`5.58 / 5.49`** | **`5.37 / 5.28`** | **`5.02 / 4.88`** | **`5.23 / 5.15`** | `vst_atlas_r`, `i`, `ps1_z` |
| `1.25` | **`5.86 / 5.49`** | **`5.47 / 5.28`** | **`5.34 / 5.25`** | **`5.79 / 5.70`** | `decals_g`, `ps1_z`, `vst_atlas_i` |
| `1.50` | **`5.91 / 5.68`** | **`5.61 / 5.37`** | **`5.16 / 4.98`** | **`5.61 / 5.43`** | `decals_g`, `vst_atlas_r/i`, `ps1_z` |
| `1.80` | **`6.29 / 5.97`** | **`6.08 / 5.76`** | **`5.34 / 5.17`** | **`5.79 / 5.62`** | `vst_atlas_r`, `ps1_z` |
| `2.20` | **`6.24 / 6.15`** | **`5.89 / 5.75`** | **`5.53 / 5.34`** | **`5.98 / 5.79`** | `decals_g`, `ps1_z` |
| `2.60` | **`6.52 / 6.33`** | **`6.03 / 5.84`** | **`5.77 / 5.54`** | **`6.17 / 5.99`** | `ps1_g`, `decals_i`, `ps1_z` |
| `3.00` | **`6.75 / 6.53`** | **`6.45 / 6.13`** | **`6.09 / 5.83`** | **`6.54 / 6.27`** | `decals_g/r/i`, `ps1_z` |

Visualizations: [02_empirical_contrast_curves.png](plots/02_empirical_contrast_curves.png) and [04_polar_sensitivity_k2_prf.png](plots/04_polar_sensitivity_k2_prf.png). Azimuthal checks at the exact K2 PRF offset PAs (`12°`, `20.5°`, `97.1°`) show no directional sensitivity blind spot.

---

## 5. Gaia DR4 Environment, Empirical CMD, Multi-Epoch Proper Motion & Field Contamination

1. **Gaia DR4 Static Astrometry & IPD (`3623596635563322112`)**:
   - `RUWE = 0.9968` (down from `1.1251` in DR3; `382` good AL observations across `28` visibility periods; `astrometric_gof_al = -0.063`, `astrometric_excess_noise = 0.000 mas`).
   - `ipd_frac_multi_peak = 0`, `ipd_frac_odd_win = 0`, `ipd_gof_harmonic_amplitude = 0.0497` (**16.9th percentile** among the 71 other Gaia DR4 stars within `240"` — cleaner than 83% of field stars).
   - `gaiadr4.gaia_source_environment`: **0 rows** for `3623596635563322112` (confirmed active table in the surrounding `30'` field with companions down to `0.081"`).
   - **Honest Gaia caveats**: Gaia source resolution falls off inside `~0.7"–1.0"` for `ΔG > 2` and `~1.5"–2.5"` for `ΔG ≈ 4–5.5`; low RUWE/AEN does **not** exclude equal-mass (`q ≈ 1`) twins (zero photocenter wobble), faint blends (`ΔG > 3`), very short-period (`P < 50 d`), or wide (`> 0.15"`) companions, nor static background stars inside `~0.7"`.
2. **Gaia DR4 Empirical Nearby M-Dwarf CMD (`N = 2000`, `d < 83 pc`, `RUWE < 1.15`)**:
   - EPIC 212609826 (`M_G = 11.892`, `M_Ks = 7.935` at `BP - RP = 3.060`) sits **`+0.025 mag`** from the single-star median ridge (`M_G = 11.867`, `q16 = 11.521`, `q84 = 12.149`, single-star scatter `~0.28 mag`) and **`0.778 mag` fainter** than the equal-mass binary sequence (`11.114`).
   - **Caveat**: Metallicity spread (`±0.3 dex` → `±0.35–0.5 mag`) limits photometric binary exclusion to nearly equal-mass companions (`q ≳ 0.7`), and CMD photometry has zero sensitivity to `Δm ≥ 2.5` (`Δm = 5.58` adds only `0.006 mag`).
3. **1954 POSS-I & 1995/1997 POSS-II Proper-Motion Clearance**:
   - Between POSS-I (`1954.39`) and the K2 midpoint (`2016.9`), EPIC 212609826 moved **`2.59"` West** (`-41.37 mas/yr`), verified directly in the plate centroids (measured `2.83"–2.88"` E vs predicted `2.61"` E).
   - Residual flux at the K2-epoch sky coordinate after subtracting the target profile shows no detection (`K2_resSNR = -0.40` in POSS-I Red, `+1.54` in POSS-I Blue; `-0.79` in POSS-II Red; `-0.35` in POSS-II IR).
   - **Honest limitation**: Because POSS-I FWHM is `4.25"–4.38"`, the `2.59"` motion is only **`0.59–0.61 FWHM`** (wing-blended), and photographic plate limits (`RP ≲ 19.9`, `BP ≲ 21.0–21.5`) do **not** rule out faint background eclipsing binaries near `Kp ≈ 20.5–21.4` sitting directly behind EPIC 212609826 during K2 (see [03_multiepoch_dss_and_gaia_cmd.png](plots/03_multiepoch_dss_and_gaia_cmd.png)).
4. **30" Multi-Catalog Field Inventory**:
   - Zero cataloged sources within `8.9"` across Gaia DR4, PS1 DR2, VST-ATLAS DR4, SkyMapper DR4, 2MASS, and AllWISE.
   - All 17 faint catalog entries between `8.91"` and `30"` are fainter than `i = 21.05` (`Δi ≥ +5.75 mag`) and lie far outside K2's PRF 95% containment (`1.13"–1.64"` combined).

---

## 6. Honest Binary-Scenario Synthesis & Remaining Gaps

- **What static archival imaging credibly rules out**:
  - Any resolved blended source capable of producing the ~5800 ppm K2 signal (`ΔKp ≤ 4.83` for 50% EB) beyond **`~0.8"–1.0"`** (`54–68 AU`) across all colors, and even extreme 100%-depth EBs (`ΔKp ≤ 5.585`) beyond **`1.0"` (blue bg G2V)**, **`1.2"` (red bound M6V)**, **`1.5"` (K2V bg)**, and **`2.3"` (same-color M4.5V)**.
  - Any cataloged contaminant inside K2's aperture (`< 8.9"` empty; nearest source `8.91"` is `Δi = +6.7 mag`).
  - Bright unresolved companions (`Δm ≲ 2.2–3.1` at `0.3"–0.5"` in `VST-ATLAS i/z/r`) and solar-metallicity equal-mass photometric twins (CMD + Gaia DR4 `RUWE = 0.997` + `IPD_mp = 0`).
- **What remains UNCONSTRAINED by static archival imaging**:
  1. **Inside `0.20"` (`< 13.6 AU` projected)**: Completely unconstrained by ground seeing-limited images (only indirectly constrained by Gaia DR4 RUWE/IPD/CMD, which leave large blind zones for `ΔG > 2.5–3`, short-period `P < 50 d`, or face-on/hierarchical triples, and stationary faint background stars behind the target).
  2. **Between `0.20"` and `0.80"` (`14–54 AU`)**: Faint blended EBs with `ΔKp ≈ 2.5–5.58 mag` remain allowed!
  3. **Between `0.80"` and `2.3"` (`54–156 AU`)**: Extreme-depth (`50%–100%` eclipse, `ΔKp ≈ 4.8–5.58 mag`) same-color M-dwarf EBs between `0.8"–2.3"` (and extreme-depth `K2V` bg EBs between `1.0"–1.5"`) remain partially allowed.
  4. **Dedicated high-resolution follow-up required to close the `0.05"–1.2"` gap**: Ground-based speckle (e.g., Gemini `Alopeke`/`Zorro`, WIYN `NESSI`, SOAR) or NIR adaptive optics (Keck `NIRC2`, VLT `SPHERE`/`ERIS`) — or space-based `HST`/`JWST` — would be needed to probe `Δm ~ 5–6 mag` across `0.1"–1.0"`.

---

## 7. Reproducibility & File Manifest

- **Replay Runner**: `python3 replay.py` (offline deterministic replay from `raw_data/`), `python3 replay.py --verify` (SHA-256 verification), `python3 replay.py --fetch` (full online re-query).
- **Receipts**: [results/catalog_query_receipts.json](results/catalog_query_receipts.json), [results/catalog_query_receipts_part2.json](results/catalog_query_receipts_part2.json), [results/cutout_download_receipts.json](results/cutout_download_receipts.json), [results/cutout_download_receipts_part2.json](results/cutout_download_receipts_part2.json).
- **Primary Outputs**: [summary.json](summary.json), [results/contrast_curves_hardened.csv](results/contrast_curves_hardened.csv), [results/contrast_envelope_hardened.json](results/contrast_envelope_hardened.json), [results/empirical_psf_summary.json](results/empirical_psf_summary.json), [results/multiepoch_gaia_sed_audit.json](results/multiepoch_gaia_sed_audit.json), [SHA256SUMS.txt](SHA256SUMS.txt).
- **Resource Footprint**: `~34 MB` raw downloads in ignored `raw_data/` (`< 200 MB` cap), `> 17 GiB` free disk (`> 14 GiB` cap), strictly sequential (`1` connection).
