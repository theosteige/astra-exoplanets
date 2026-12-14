# Adversarial TRICERATOPS Statistical Validation Feasibility Assessment (K2 Exploratory Only)

**Target:** EPIC 212609826 / TIC 178927572 / Gaia DR4 3623596635563322112  
**Mission / Data Scope:** K2 Campaign 6 + Campaign 17 only (exploratory; all TESS, RV, ground photometry, and new external imagery remained strictly sealed)  
**Provisional K2 Clock:** $T_0 = 2387.440488$ BKJD, $P = 17.95116078258$ d, $D \approx 1.13$ h ($0.04691$ d), depth $= 0.00578$  
**Package:** Unmodified `triceratops` (`mission="K2"`, `parallel=False`, `drop_scenario=[]`, `contrast_curve_file=None`) in read-only `$PREV/.validation/bin/python`  
**Compute Envelope:** Single numerical worker, single-thread BLAS/Numba, peak RSS = **496.2 MB** (< 0.6 GB), total scratch footprint = **1.4 MB**

---

## 1. Bottom-Line Feasibility Verdict

**NOT VALIDATABLE FROM K2 DATA ALONE (FEASIBILITY = FAIL / INSUFFICIENT).**

Across all 26 configurations tested (spanning $2 \times 10^6$ pooled baseline draws, noise levels from 1238 to 3091 ppm, alternative detrendings, K2 pipelines, campaign splits, stellar parameter assumptions, Galactic background models, priors, supersampling, and apertures):

- **Baseline pooled FPP ($N_{\rm eff} = 2{,}000{,}000$, 10 seeds $\times$ 200k):** **`0.2293 ± 0.0100`** (jackknife SE; per-seed range `[0.1887, 0.2754]`).
- **Range across all detrended K2 sensitivity cases (default priors, correct K2 cadence):** **`FPP = 0.151 – 0.259`** (15–26%), exceeding standard statistical validation thresholds ($\text{FPP} < 0.015$ or $< 0.01$) by more than an order of magnitude.
- **Flat planet radius prior (`flatpriors=True`):** **`FPP = 0.388 ± 0.039`**.
- **Nearby False Positive Probability (`NFPP`):** **`0.0000`** across every configuration, including an extreme 36-pixel ($r = 3.35$ pix) wide aperture, because the nearest resolved catalog star (TIC 952846215 / Gaia DR4 3623596631267533952, $G = 19.31$, $T = 18.47$) lies $36.7''$ (~8–9 K2 pixels) away (`fluxratio` $\approx 2 \times 10^{-25}$ in the actual 6- and 7-pixel optimal apertures).

This target must **not** be reported as statistically validated or confirmed on K2 data.

---

## 2. Why Statistical Validation Fails on K2 Data Alone

In the pooled $N_{\rm eff} = 2{,}000{,}000$ baseline (`PDC_C6+17_h5_clip`, $\sigma_{\rm white} = 1546$ ppm, true-pointing TRILEGAL v1.6, actual C6 6-pix + C17 7-pix optimal apertures):

| Scenario | Pooled Probability | Role in FPP |
|---|---:|---|
| `TP` (planet on target) | `0.6557` | True planet |
| `PTP` (planet on primary of bound binary) | `0.1136` | True planet (diluted) |
| `DTP` (planet on target diluted by background star) | `0.0014` | True planet (diluted) |
| **`STP` (planet on bound secondary companion)** | **`0.1723`** | **#1 FP (75.1% of FPP)** |
| **`EBx2P` (grazing twin EB at $2P$ on target)** | **`0.0330`** | **#2 FP (14.4% of FPP)** |
| **`PEBx2P` (grazing twin EB at $2P$ with bound tertiary)** | **`0.0137`** | **#3 FP (6.0% of FPP)** |
| **`SEBx2P` (grazing twin EB at $2P$ on bound secondary)** | **`0.0094`** | **#4 FP (4.1% of FPP)** |
| `BEB + BEBx2P` (background EBs, true TRILEGAL) | `0.00074` | Negligible (0.3% of FPP) |
| `EB + PEB + SEB + DEB + DEBx2P + BTP` | `0.00016` | Negligible (0.07% of FPP) |
| **Total `FPP`** | **`0.2293 ± 0.0100`** | **~15–23× above 1–1.5% gate** |

Two physical bottlenecks prevent validation from K2 alone:

1. **Unconstrained bound M+M binarity (`STP = 17.2%`):** Without high-resolution AO/speckle imaging (`contrast_curve_file=None`, TRICERATOPS default unresolved radius $2.2'' \approx 150$ AU at $d = 68.2$ pc) or RV multiplicity limits, a bound M-dwarf companion ($0.10$–$0.18\,M_\odot$) contributes a large fraction of the system light and can host a $2.5$–$3.5\,R_\oplus$ transiting planet matching the 5800 ppm, 1.13 h dip. (Even though Gaia DR4 RUWE $= 0.997$ disfavors some intermediate-separation binaries, inferring an ad hoc contrast curve from RUWE is forbidden and still leaves close and wide separations unconstrained.)
2. **Severe K2 long-cadence shape smearing (`EBx2P + PEBx2P + SEBx2P = 5.6%`):** The transit duration ($1.13$ h) is only $2.3$ K2 long-cadence exposures (`TIMEDEL = 0.020434 d = 29.42 min`), yielding just 21 in-transit cadences across 9 transits. Integration smearing erases flat-bottom vs. V-shaped discrimination (consistent with the grazing impact parameter $b \approx 0.86$ in the companion physical fits), leaving grazing twin eclipsing binaries at $2P = 35.90$ d completely viable.

---

## 3. Finite Monte Carlo Variability (`suite_a_mc_runs.csv`)

Because grazing twin-EB configurations (`EBx2P`, $b \approx 1.55$–$1.85$) occupy a very narrow sliver of uniform $\cos i$ draws, TRICERATOPS exhibits substantial seed-to-seed variance even at large $N$:

| Ensemble | $N$ / seed | Seeds | $N_{\rm eff}$ | Seed FPP Mean ± SD | Seed FPP [Min, Max] | Seed `EBx2P` [Min, Max] | Pooled FPP ± JK SE |
|---|---:|---:|---:|---|---|---|---|
| `mc_50k_x5` | 50,000 | 5 | 250,000 | `0.2736 ± 0.0287` | `[0.2390, 0.2989]` | `[0.0004, 0.1218]` | `0.2704 ± 0.0132` |
| `mc_200k_x10` | 200,000 | 10 | 2,000,000 | `0.2311 ± 0.0322` | `[0.1887, 0.2754]` | `[0.0023, 0.0770]` | `0.2293 ± 0.0100` |

Individual $N = 200{,}000$ runs swing by $\pm 0.032$ in FPP and by $>30\times$ in `P(EBx2P)`. Pooling $K$ independent equal-$N$ runs via $\ln \bar{Z}_s = \operatorname{logsumexp}_k(\ln Z_s^{(k)}) - \ln K$ yields an exact unbiased $N_{\rm eff} = 2{,}000{,}000$ estimate while staying under 485 MB RAM.

---

## 4. Sensitivity Matrix Summary (`all_sensitivity_summary.csv`)

All sensitivity runs used $N = 100{,}000 \times 3$ seeds ($N_{\rm eff} = 300{,}000$ pooled), `parallel=False`, `drop_scenario=[]`, `contrast_curve_file=None`:

- **White/red noise (`1238`–`3091` ppm):** `FPP` moves only from `0.216` (`oot_rms = 1238 ppm`) to `0.201` (`2x white = 3091 ppm`), while non-twin `EB` rises from `~0` to `0.003` as the `1.5*sigma` secondary-eclipse cut relaxes. The bottleneck is prior/degeneracy-limited, not solely white-noise-limited.
- **Detrending & phase window:** Removing positive flare clipping (`pdc_h5_noclip`: `0.218`), dropping harmonic rotation modeling (`pdc_h0_poly2`: `0.209`), or changing the window (`±0.12 d`: `0.219`; `±0.22 d`: `0.230`) leaves FPP $\approx 0.21$–$0.23$.
- **Campaigns & pipelines:** `pdc_c6_only` (`0.151 ± 0.007`), `pdc_c17_only` (`0.237 ± 0.009`, with non-twin `EB = 0.019`), `k2sff_c6+17` (`0.217 ± 0.008`), `alt_everest_k2phot` (`0.234 ± 0.011`). Un-detrended raw `sap_raw_undiluted` fails catastrophically (`FPP = 1.000`, `PEB = 0.99998`) because uncorrected 6-hr K2 thruster roll (`oot_rms = 13,917 ppm`) overwhelms the Gaussian likelihood.
- **Alternate stellar assumptions:**
  - Gaia DR4 (`M=0.185, R=0.216, Teff=3203 K, plx=14.7231`): `FPP = 0.213 ± 0.014`.
  - Warm $T_{\rm eff}$ upper bound (`Teff = 3435 K`, same M/R): **bit-identical** (`0.213 ± 0.014`) because TRICERATOPS's `ldc_kepler.csv` clamps all $T_{\rm eff} < 3500$ K to the `3500 K` node.
  - Lower stellar density (`M=0.165, R=0.224`): `FPP = 0.259 ± 0.015` (`EBx2P = 0.068`).
  - Higher stellar density (`M=0.206, R=0.210`): `FPP = 0.176 ± 0.027` (`STP = 0.152`, `EBx2P = 0.013`).
  - Warmer main-sequence alternate (`M=0.280, R=0.290, Teff=3435 K`): `FPP = 0.197 ± 0.049` (`STP = 0.067`, `EBx2P = 0.104`, high seed variance `[0.122, 0.299]`).
- **Galactic background & bandpass:**
  - True-pointing TRILEGAL v1.6 (`(l,b) = (313.84°, +51.93°)`, 538 stars $T \ge 14.67$): `BEB+BEBx2P = 0.00074`, `FPP = 0.229`.
  - Empirical Gaia DR3 (`469` stars $T \ge 14.67$, sensitivity only): `BEB+BEBx2P = 0.00068`, `FPP = 0.215 ± 0.010` — closely consistent with true-pointing TRILEGAL.
  - `KEPMAG = 14.978` vs `Tmag = 14.669` bandpass-offset diagnostic: `BEB+BEBx2P = 0.00089`, `FPP = 0.215 ± 0.010`.
- **Priors & cadence:** `flatpriors=True` raises `FPP` to `0.388 ± 0.039`; `nsamples=40` confirms numerical convergence (`0.2147` vs `0.2149`); omitting K2 long-cadence `exptime` (leaving TESS 2-min `0.00139 d`) erroneously doubles FPP to `0.453 ± 0.044`.

---

## 5. Honest Audit of Upstream TRICERATOPS Bugs & Missing Prerequisites

### Upstream Package Bugs / Limitations Encountered (Unmodified Package)
1. **Critical RA-units bug in `triceratops.funcs.query_TRILEGAL` (`funcs.py:632`):** The TRILEGAL 1.6 HTML form expects `eq_alpha` in **hours**, not degrees, but `query_TRILEGAL(RA, Dec)` submits `RA` in degrees verbatim. For EPIC 212609826 (`RA = 199.6733°`), `199.6733 % 24 = 7.6733 h` maps to Galactic latitude $b = +5.94^\circ$ (Galactic plane: **7,618 stars**, `BEB+BEBx2P = 0.0088`, `DTP = 0.0187` — a **12–13× inflation**!) instead of true $b = +51.93^\circ$ (Virgo: **563 stars**). We obtained the genuine true-pointing TRILEGAL v1.6 catalog without modifying the package by calling unmodified `query_TRILEGAL(ra_deg / 15.0, dec_deg, verify_ssl=True)` using an AIA-completed CA bundle in `./k2_fpp/cache/ca_bundle.pem` (keeping full TLS verification active).
2. **`parallel=True` bug (`likelihoods.py:416`):** `k[(k - 1.0) < 1e-6] *= 0.999` omits `np.abs(...)`, perturbing all $k < 1$ models by 0.1% and inflating memory; all production runs therefore used `parallel=False`.
3. **Cool M-dwarf limb-darkening grid floor:** `ldc_kepler.csv` bottoms out at `Teff = 3500 K` (`logg = 5.0`), clamping EPIC 212609826 ($3158$–$3435$ K) to `3500 K`.
4. **Kepler vs. TESS bandpass in `mission="K2"`:** Flux ratios in `calc_depths`, `trilegal_results`, and `flux_relation` still use TESS-band relations (`Tmag`), not Kepler `Kp`.
5. **Secondary eclipse check (`likelihoods.py:145, 260`):** `secdepth < 1.5 * sigma` compares an un-binned secondary depth against single-cadence `sigma` (~1546 ppm) rather than the phase-folded secondary-eclipse uncertainty across 9 transits, and `lnZ_BEB` (`marginal_likelihoods.py:2163`) samples background EB mass ratios using the target mass `M_s` rather than the background primary mass.

### Missing Prerequisites for Any Future Statistical Validation
1. **Independent detection verification:** K2 C17 secondary K2SFF missed the preregistered gate ($z = 2.47 < 3.5$); all K2 data are exploratory. Independent confirmation in sealed photometry (e.g., TESS / ground transit at higher cadence) is required first.
2. **Higher-cadence transit photometry ($\le 2$ min):** Required to resolve ingress/egress and break the grazing `EBx2P` ($b \sim 1.6$) vs. transiting planet degeneracy.
3. **High-resolution speckle/AO imaging contrast curve** (and/or multi-epoch RV): Essential to rule out bound M-dwarf companions inside $2.2''$ that currently drive `STP = 17.2%` and `PEBx2P + SEBx2P = 2.3%`.
4. **Full-phase secondary-eclipse & odd-even photometry limits** at the folded SNR level, rather than single-cadence K2 long-cadence scatter.

---

## 6. Hash-Verified Portable Products in `./k2_fpp`

All code, cached static catalog/background tables, folded baseline light curve, run tables, and SHA-256 digests are in `./k2_fpp/manifest_sha256.json`:
- Code: `k2_inputs.py`, `triceratops_harness.py`, `pilot.py`, `suite_a_mc.py`, `suite_b_sensitivity.py`, `make_manifest.py`
- Portable inputs: `baseline_folded_lc_pdc.csv`, `tic_40arcsec.csv`, `pilot_stars_60arcsec.csv`, `212609826_TRILEGAL.csv` (true pointing), `212609826_gaia_background.csv` (empirical sensitivity), `212609826_TRILEGAL_unmodified_deg_bug.csv` (bug diagnostic)
- Results: `pilot_summary.csv`, `suite_a_mc_runs.csv`, `suite_a_mc_summary.json`, `suite_b1_runs.csv`, `suite_b1_summary.csv`, `suite_b2_runs.csv`, `suite_b2_summary.csv`, `all_sensitivity_summary.csv`, `ASSESSMENT_REPORT.md`, `manifest_sha256.json`
