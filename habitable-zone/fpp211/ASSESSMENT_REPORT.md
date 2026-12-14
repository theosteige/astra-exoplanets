# Statistical Validation Audit & Adversarial TRICERATOPS Assessment (K2 Only)

**Target:** EPIC 211904757 / TIC 175264879 / Gaia DR2/DR3/DR4 660995883467817472  
**Coordinates (Gaia DR4, epoch 2017.5):** $\alpha = 130.14671082^\circ$, $\delta = +18.79649230^\circ$; Galactic $(l, b) = (206.90^\circ, +32.22^\circ)$; $\mu_\alpha^* = +48.28$, $\mu_\delta = -92.23\text{ mas yr}^{-1}$  
**Mission / Data Scope:** Cached K2 Campaign 5, Campaign 16 (recovered holdout), and Campaign 18 long-cadence photometry and TPFs only; static public catalogs (TIC v8.2, Gaia DR3/DR4, 2MASS, WISE, ExoFOP) and genuine TRILEGAL v1.6 only. No external light curves, RV, spectroscopy, or high-resolution imaging were used.  
**Joint 8-Transit K2 Ephemeris (C5+C16+C18 EVEREST FCOR, supersampled):** $T_0 = 2308.5064651$ BKJD, $P = 26.67147589$ d, $T_{14} = 0.06062$ d ($1.455$ h, $b = 0.882$ at circular TIC density $a/R_\star = 75.60$), K2-LC-smeared peak depth $= 1001.9$ ppm (instantaneous $= 1015.0$ ppm, $(R_p/R_\star)^2 = 1178$ ppm, $R_p \approx 1.28\,R_\oplus$ at $b = 0.882$; discovery C5+C18 ephemeris $T_0 = 2308.5048524$ BKJD, $P = 26.6714961$ d also tested).  
**Package:** Unmodified `triceratops` v1.1.0 (`mission="K2"`, `parallel=False`, `drop_scenario=[]`, `contrast_curve_file=None`) in read-only `$PREV/.validation/bin/python`.  
**Compute Envelope:** Single numerical worker, single-thread BLAS/Numba, peak RSS = **515.3 MB** (< 1.2 GB), total `./fpp211` footprint < **1 MB** (< 175 MB).

---

## 1. Bottom-Line Validation Verdict

**NOT STATISTICALLY VALIDATED ON K2 DATA ALONE (FAILS STRICT `FPP < 0.01` GATE BY ~20×).**

Across **35 TRICERATOPS configurations** spanning **$13{,}550{,}000$ total Monte Carlo draws** (3,000,000 pooled baseline draws + 250,000 convergence block + 10,200,000 across 34 adversarial sensitivity configurations, plus pilot benchmarks):

- **Baseline Pooled FPP ($N_{\rm eff} = 3{,}000{,}000$, 15 seeds $\times$ 200k, C5+C16+C18 EVEREST FCOR):** **`0.19578 ± 0.01278`** (jackknife SE; per-seed mean `0.2015 ± 0.0527`, range `[0.1272, 0.3090]`). Even the lowest individual 200k seed (`0.1272`) exceeds `0.01` by >12×.
- **Range Across All Detrended K2 Sensitivity Cases (33 configurations covering noise, detrending, ephemeris, campaigns, pipelines, stellar calibrations, backgrounds, priors, cadence, and apertures):** **`FPP = 0.1885 – 0.3304`** (18.9%–33.0%; raw uncorrected SAP yields `0.6489`).
- **Baseline Pooled NFPP (actual K2 6/7/6-pixel optimal apertures, and circular $r \le 2.5$ pix apertures):** **`0.00000`** (`< 0.001`). However, for wider apertures ($r \ge 3.0$ pix at epoch 2017.5 or the full K2 TPF stamp), nearest neighbor TIC 175264881 ($T = 17.20$, $\sim 16.2''$ at epoch 2017.5) activates and drives `NFPP = 0.00155 – 0.00674` (and `0.31 – 0.43` after correcting an upstream TRICERATOPS nearby-star Jacobian bug) — a scenario that we **objectively rule out** using the 6–7 pixel K2 optimal-aperture PDCSAP depth match and K2 centroid localization (Section 5).
- **Crucial Physical Distinction:** **`STP` (a transiting planet orbiting an unresolved bound secondary M-dwarf companion) accounts for `0.1935` — 98.8% of the entire FPP.** All eclipsing-binary scenarios combined (`EB + EBx2P + PEB + PEBx2P + SEB + SEBx2P + DEB + DEBx2P + BEB + BEBx2P`) sum to only **`0.0022` (0.22%)**, and total planetary probability (`TP + PTP + DTP + STP + BTP`) is **`99.78%`**. Thus K2 data strongly indicate a real transiting planet in the EPIC 211904757 system, **but cannot validate that it orbits the primary star (nor validate an Earth-sized $1.15$–$1.28\,R_\oplus$ radius) without high-resolution imaging and/or RV multiplicity constraints.**

No statistical validation claim should be made from K2 data alone.

---

## 2. Scenario Evidence Breakdown (`suite_a_mc_summary.json`)

In the pooled $N_{\rm eff} = 3{,}000{,}000$ baseline (`FCOR_C5+16+18_d1_clip`, $\sigma_{\rm white} = 275.6$ ppm, true-pointing TRILEGAL v1.6, local hash-verified C5/C16/C18 TPFs and optimal apertures):

| Scenario | Pooled Probability | Share of FPP | Role |
|---|---:|---:|---|
| `TP` (planet on target) | `0.68224` | — | True planet on primary |
| `PTP` (planet on primary of bound binary) | `0.12047` | — | True planet (diluted) |
| `DTP` (planet on target + unresolved bg star) | `0.00150` | — | True planet (diluted) |
| **Total True Planet on Target (`TP + PTP + DTP`)** | **`0.80422`** | — | **80.42%** |
| **`STP` (planet on bound secondary companion)** | **`0.19351`** | **98.84%** | **#1 FP (dominant bottleneck)** |
| `EBx2P` (grazing twin EB at $2P = 53.34$ d) | `0.00085` | 0.44% | #2 FP |
| `SEBx2P` (grazing twin EB at $2P$ on secondary) | `0.00050` | 0.25% | #3 FP |
| `PEBx2P` (grazing twin EB at $2P$ + bound tertiary) | `0.00048` | 0.25% | #4 FP |
| `BEB + BEBx2P` (background EBs, true TRILEGAL) | `0.00034` | 0.18% | #5 FP |
| `BTP` (planet on background star) | `0.00009` | 0.05% | Negligible |
| `EB + PEB + SEB + DEB + DEBx2P` | `< 1e-6` | ~0% | Negligible |
| **Total `FPP`** | **`0.19578 ± 0.01278`** | **100%** | **~19.6× above 0.01 gate** |
| **Total `NFPP` (K2 optimal apertures)** | **`0.00000`** | — | **Passes `< 0.001` gate** |

### Why `STP` Dominates (98.8% of FPP)
1. **Unconstrained bound M+M companions inside $2.2''$ ($\approx 174$ AU at $d = 79.0$ pc):** With `contrast_curve_file=None`, TRICERATOPS allows bound companions ($M_2 \in [0.10, 0.32]\,M_\odot$, $R_2 \in [0.12, 0.34]\,R_\odot$) at projected separations up to $2.2''$ ($\log_{10} P_{\max} \approx 5.93$–$6.17$). Such companions contribute 10%–50% of the system flux.
2. **Favorable transit duration and planet-radius prior on a denser secondary:** For the primary ($M_\star = 0.323\,M_\odot$, $R_\star = 0.341\,R_\odot$, $a/R_\star = 75.60$), the circular equatorial transit duration is $T_{14}(b=0) = 2.70$ h. The observed duration ($1.455$ h, ~3.0 K2 long cadences) is only 54% of $T_{14}(b=0)$, requiring a high impact parameter ($b \approx 0.88$) on the primary (`TP`/`PTP`). On a smaller, denser bound secondary ($M_2 \approx 0.14$–$0.22\,M_\odot$, $R_2 \approx 0.17$–$0.25\,R_\odot$), the same 1.45 h duration occurs at a comfortable $b \approx 0.4$–$0.6$ (higher geometric transit probability and cleaner chord match), while the diluted 1000 ppm depth requires only a $1.7$–$2.8\,R_\oplus$ planet — sitting directly inside the flat peak ($0.5$–$3.0\,R_\oplus$) of TRICERATOPS's M-dwarf planet-radius prior before the steep $R^{-7}$ cutoff above $3\,R_\oplus$.

---

## 3. Finite Monte Carlo Variability & Convergence (`suite_a_mc_runs.csv`)

Because both high-$b$ `TP` chords and ultra-narrow grazing twin-EB (`EBx2P`) inclinations occupy tiny slices of $\cos i$ at $a/R_\star \approx 76$–$150$, individual TRICERATOPS runs show substantial seed-to-seed variance:

| Ensemble | $N$ / seed | Seeds | $N_{\rm eff}$ | Seed FPP Mean ± SD | Seed FPP [Min, Max] | Pooled FPP ± JK SE | Pooled `STP` | Pooled `EBx2P` |
|---|---:|---:|---:|---|---|---|---|---|
| `mc_50k_x5` | 50,000 | 5 | 250,000 | `0.1721 ± 0.0984` | `[0.0744, 0.3162]` | `0.15619 ± 0.03390` | `0.1527` | `0.0001` |
| `mc_200k_x15` | 200,000 | 15 | 3,000,000 | `0.2015 ± 0.0527` | `[0.1272, 0.3090]` | `0.19578 ± 0.01278` | `0.1935` | `0.0009` |

Pooling $K$ independent equal-$N$ runs via $\ln \bar{Z}_s = \operatorname{logsumexp}_k(\ln Z_s^{(k)}) - \ln K$ reduces the Monte Carlo standard error to `±0.0128` while staying at 515 MB peak RAM.

---

## 4. Adversarial Sensitivity Matrix (`all_sensitivity_summary.csv`)

All 34 Suite B sensitivity configurations ran 3 independent seeds at $N = 100{,}000$ ($N_{\rm eff} = 300{,}000$ pooled, `parallel=False`, `drop_scenario=[]`, `contrast_curve_file=None`). Because Suite B shares the same 3 seeds across configs, relative comparisons have very high precision while the Suite A 3M run anchors the absolute baseline (`0.1958 ± 0.0128`):

- **Noise scaling (`232.5`–`551.2` ppm):** `FPP` is virtually invariant across `noise_oot_mad` (`0.2601`), `noise_oot_rms` (`0.2646`), `1.25x` (`0.2660`), `1.50x` (`0.2645`), and `2.00x` (`0.2543`), while `BEB+BEBx2P` rises smoothly from `0.0002` to `0.0017` and `EBx2P+PEBx2P` rises from `0.001` to `0.006`. The bottleneck is structural/prior-driven (`STP`), not white-noise-limited.
- **Detrending, windows & ephemeris:** Removing positive flare clipping (`fcor_d1_noclip`, including the +4521 ppm C5 cyc 1 flare: `0.2640`), using quadratic OOT detrending (`fcor_d2_clip`: `0.2663`), changing phase windows (`±0.12 d`: `0.2641`; `±0.28 d`: `0.2657`), or switching to the C5+C18 discovery ephemeris (`fcor_ephem_disc`: `0.2797`) leaves `FPP = 0.264–0.280`.
- **Campaign splits & alternate K2 pipelines:**
  - `fcor_c5_c18_only` (5 transits): `0.2591 ± 0.0255` (`STP = 0.244`, `PEBx2P = 0.009`)
  - `fcor_c16_only` (3 holdout transits): `0.2673 ± 0.0089` (`STP = 0.265`)
  - `k2sff_c5+16+18` ($\sigma = 315.5$ ppm): `0.2616 ± 0.0494` (`STP = 0.255`)
  - `pdc_c5+16+18_white` ($\sigma = 372.9$ ppm): `0.2632 ± 0.0098` (`STP = 0.247`, `EBx2P = 0.006`)
  - `pdc_c5+16+18_ootrms` ($\sigma = 568.5$ ppm, reflecting C16 PDC scale inflation): `0.2606 ± 0.0081` (`STP = 0.234`, `EBx2P = 0.015`)
  - `sap_raw_undiluted` (negative control, uncorrected C16 thruster roll): `0.6489 ± 0.0092` (`EBx2P = 0.337`)
- **Stellar calibration (`TIC v8.2`, `Gaia DR4` raw & bias-corrected, `Mann+15/19`, `Huber+16`):**
  - Gaia DR4 raw (`plx = 12.59034`, `M = 0.3239`, `R = 0.3411`, `Teff = 3522 K`): `0.2606 ± 0.0321`
  - Gaia DR4 zero-point corrected (`plx = 12.6580`, bias `-0.0676` mas, `M = 0.3223`, `R = 0.3396`): `0.2684 ± 0.0323`
  - Gaia DR4 `[Fe/H] = -0.34` (`R = 0.3349`): `0.2771 ± 0.0426`
  - Low density ($-2\sigma\,M / +2\sigma\,R$: `M = 0.283`, `R = 0.361`, below $M_s = 0.30$): `0.2609 ± 0.0747`
  - High density ($+2\sigma\,M / -2\sigma\,R$: `M = 0.364`, `R = 0.320`, above $M_s = 1/3$): `0.2276 ± 0.0558` (primary duration shrinks toward 1.45 h, mildly lowering `STP` to `0.225` — still >22× above 0.01)
  - ExoFOP Huber et al. (2016) (`M = 0.332`, `R = 0.302`, `Teff = 3732 K`): `0.2279 ± 0.0372`
  - `M = 0.335` (`sample_q` bug boundary isolation): `0.2595 ± 0.0599`
- **Galactic background & bandpass:**
  - True-pointing TRILEGAL v1.6 (`(l, b) = (206.90°, +32.22°)`, 586 stars $T \ge 13.484$): `BEB+BEBx2P = 0.0004` (`0.00034` in 3M baseline)
  - Empirical Gaia DR3 (`475` stars $T \ge 13.484$): `BEB+BEBx2P = 0.0003`, `FPP = 0.2638`
  - Upstream buggy-RA-deg TRILEGAL v1.6 (`(l, b) = (216.71°, +51.82°)`, 328 stars — **44% undercount**): `BEB+BEBx2P = 0.0002` (~2× undercount of background EBs)
  - `KEPMAG = 14.058` bandpass-offset diagnostic: `BEB+BEBx2P = 0.0003`, `FPP = 0.2639`
- **Priors & cadence integration:**
  - `flatpriors=True`: `FPP = 0.1885 ± 0.0290` (`STP = 0.165`, `PEBx2P = 0.011`, `BEB+BEBx2P = 0.0028` — lower `STP` than default priors because flat $R_p$ removes the M-dwarf small-planet peak that boosts `STP`, while raising EB/BEB; still ~19× above 0.01!)
  - `nsamples=40`: `0.2640` vs `0.2640` at `nsamples=20` (exact numerical convergence)
  - `cadence_bug_tess2min` (`exptime = 0.00139` d misconfiguration): erroneously inflates `FPP` to `0.3304 ± 0.0477` (`STP = 0.324`)
- **Apertures, proper motion & `NFPP` on TIC 175264881:**
  - K2 optimal apertures (`[6, 7, 6]` pix, J2000 & Epoch 2017.5 PM) and circular $r = 2.5$ pix (~20 pix, EVEREST `k2sff_15` scale): `active = 0`, **`NFPP = 0.00000`**
  - Circular $r = 3.0$ pix (~28 pix, Epoch 2017.5 PM): TIC 175264881 activates (`fr = 2.44e-3`, `tdepth = 0.409`), **`NFPP = 0.00155`** (`> 0.001`)
  - Full K2 TPF postage stamp (`[42, 55, 49]` pix, Epoch 2017.5 PM): TIC 175264881 PSF wing gives `fr = 5.21e-3`, `tdepth = 0.198`, **`NFPP = 0.00394`**
  - Extreme circular $r = 4.0$ pix (~50 pix, Epoch 2017.5 PM): `fr = 1.46e-2`, `tdepth = 0.068`, **`NFPP = 0.00674`**

---

## 5. Objective Constraints from Actual K2 Data & Static Catalogs (`objective_constraints_and_audit.json`)

Seeking objective data-driven constraints without dropping scenarios or inventing contrast curves:

1. **Nearest Neighbor TIC 175264881 Objectively Ruled Out by Cached K2 Data:**
   - Although TIC 175264881 ($T = 17.20$, $G = 17.82$, $\Delta T = 3.71$ mag, separation $17.86''$ at J2000 decreasing to $\sim 16.2''$ at epoch 2017.5 along the target's $104\text{ mas yr}^{-1}$ proper motion vector $\text{PA} = 152.4^\circ$) activates TRICERATOPS `NFPP > 0.001` in wide apertures ($r \ge 3.0$ pix), **it lies completely outside the entire K2 TPF postage stamp in all three campaigns** (`local = (4.85, -1.66)` in C5 $6\times 7$; `(8.03, +4.75)` in C16 $7\times 8$; `(4.71, -1.21)` in C18 $7\times 7$).
   - Inside the actual 6–7 pixel K2 optimal aperture (`CROWDSAP = 0.9998–1.0000`), TIC 175264881 contributes only $2.5\times 10^{-6}$–$5.3\times 10^{-6}$ of the flux (maximum possible eclipse $\approx 4$ ppm, **250× too small** to cause the observed dip), yet **PDCSAP extracted strictly from those 6–7 pixels recovers the same $\sim 1000$ ppm transit depth** as EVEREST FCOR (`k2sff_15`) and K2SFF.
   - **In-transit centroid localization (`MOM_CENTR1/2`)** shows no significant sky-fixed shift across C5, C16, and C18: weighted sky-frame shift is $\Delta\alpha\cos\delta = +4.2 \pm 2.4$ mas ($1.7\sigma$), $\Delta\delta = +2.6 \pm 2.2$ mas ($1.2\sigma$); the tiny $+2.3$ mpix detector-column residual does not rotate on the sky between C5/C18 and C16. The $3\sigma$ centroid limit ($\lesssim 11$ mas) rules out a 100%-deep blend beyond $\sim 11''$, corroborating the optimal-aperture exclusion of TIC 175264881 while leaving all separations $\lesssim 2.2''$ unconstrained.
2. **Full-Orbit Secondary-Eclipse Constraints (Stronger than TRICERATOPS's Internal Check):**
   - At circular phase $\phi = 0.50$ across 8 covered cycles: **FCOR = `-6.6 ± 60.1 ppm` ($3\sigma$ upper limit `180 ppm`, 2.3× tighter than TRICERATOPS's internal `1.5*sigma = 413 ppm` check)**; K2SFF = `+66.8 ± 68.8 ppm` ($3\sigma < 273$ ppm); PDC = `-261.4 ± 79.9 ppm` ($3\sigma < 240$ ppm).
   - Across 362 trial eccentric phases $\phi \in [0.05, 0.95]$: median $3\sigma$ limit is `180 ppm` (FCOR) / `211 ppm` (K2SFF), with no coherent multi-pipeline secondary eclipse above 300 ppm (peak noise excursions occur at different phases: $\phi = 0.565$ in FCOR vs $\phi = 0.6325$ in K2SFF). This strongly suppresses non-twin EBs (already $< 10^{-5}$ in TRICERATOPS), **but does not constrain `STP` or equal-depth twin EBs (`EBx2P`)**.
3. **Odd-Even Transit Depth Test (5 Even vs. 3 Odd Transits):**
   - FCOR: Even `840 ± 74 ppm`, Odd `669 ± 92 ppm`, difference `+171 ± 118 ppm` (`+1.45σ`; drops to `+0.87σ` without C16 cyc 38).
   - PDC: Even `803 ± 99 ppm`, Odd `511 ± 119 ppm`, difference `+292 ± 155 ppm` (`+1.89σ`).
   - **Caveat in K2SFF:** Even `985 ± 84 ppm`, Odd `560 ± 105 ppm`, difference `+425 ± 135 ppm` (`+3.16σ`, dropping to `+2.27σ` without C16 cyc 38 or `+2.44σ` without C18 cyc 42). While likely single-event noise in K2SFF (C16 cyc 38 = `1403 ppm`, C18 cyc 42 = `1253 ppm`), this mild odd-even tension across all three pipelines (same sign: even slightly deeper than odd) is an honest caveat worth checking in future higher-SNR photometry.
4. **Static Gaia DR4 Astrometry & CMD Context (Diagnostic Only — NOT a Contrast Curve):**
   - Gaia DR4 `RUWE = 0.981` (DR3 `1.034`), `IPDfmp = 0`, `NSS = 0` show no astrometric binary perturbation, but RUWE leaves both close ($a \lesssim 0.5$ AU) and wide ($a \gtrsim 15$–$174$ AU) bound companions unconstrained.
   - On the solar-metallicity Pecaut & Mamajek (2013) dwarf sequence at `BP - RP = 2.404`, EPIC 211904757 ($M_G = 10.172$, $M_{Ks} = 6.761$ at bias-corrected $d = 79.00$ pc) sits **`+0.454 mag` fainter in $M_G$ and `+0.534 mag` fainter in $M_{Ks}$** — consistent with its moderately metal-poor Gaia DR4 metallicity (`[Fe/H] = -0.34`). Because low metallicity shifts M dwarfs below the solar-metallicity main sequence, **photometric CMD position cannot exclude an unresolved M+M binary companion** (e.g., a metal-poor binary can still lie below the solar track).

---

## 6. Audit of Upstream TRICERATOPS v1.1.0 Bugs & Calibration Re-Weighting

Direct source inspection of installed `triceratops` v1.1.0 identified **10 distinct upstream bugs/limitations**, quantified directly for EPIC 211904757 (`objective_constraints_and_audit.json`):

1. **`query_TRILEGAL` RA-units bug (`funcs.py:632`):** Submits `eq_alpha` in degrees instead of hours. For EPIC 211904757 (`RA = 130.1467°`), `130.1467 % 24 = 10.1467 h` maps to $(l, b) = (216.71^\circ, +51.82^\circ)$ instead of true $(206.90^\circ, +32.22^\circ)$, causing a **44% undercount** (328 vs 586 stars $T \ge 13.484$) — the opposite sign of low-latitude targets! Worked around cleanly without editing the package by calling unmodified `query_TRILEGAL(ra_deg / 15.0, dec_deg)` with TLS verification active (`cache/ca_bundle.pem`).
2. **`sample_q` / `sample_q_companion` mass-boundary bug for $0.30 \le M_s < 1/3$ (`priors.py:210-244, 319-353`):** EPIC 211904757 ($M_s = 0.3233\,M_\odot$) sits squarely inside $[0.30, 0.3333)$ where `q_min = 0.1 / M_s = 0.3093 > 0.3`, making the first-segment integral `I1 < 0`! Because `mask1 = (x <= Norm*I1)` is empty, no NaNs occur, but the twin fraction is slightly distorted (`34.37%` vs `33.99%` for EBs; `9.39%` vs `9.27%` for companions). Verified negligible on FPP (`star_above_qbug_0p335`: `0.2595`).
3. **`lnprior_bound_TP` / `lnprior_bound_EB` Kepler-mass bug for $M_s < 1\,M_\odot$ (`priors.py:694-700, 895-901`):** Overwrites `M_s = 1.0` before computing `max_Porbs`, underestimating $\log_{10} P_{\max}$ at $2.2''$ ($174.8$ AU) from `6.172` to `5.926` and underestimating bound-companion prior by `7.9%` (`f_bound_TP = 0.1559` vs true `0.1683`). **Fixing this bug INCREASES pooled baseline FPP from `0.1958` to `0.2061`.**
4. **Missing $\pi$ in `lnprior_background` (`priors.py:1001`, `marginal_likelihoods.py:1523,1740,2002,2243`):** Uses `seps**2` instead of `pi * seps**2`, underestimating background-star priors by $3.1416\times$. Fixing it triples `BEB+BEBx2P` from `0.00034` to `0.00107` and `DTP` from `0.00150` to `0.00471` (`FPP = 0.1959`).
5. **Nearby-star `-lnsigma` Jacobian bug (`triceratops.py:970`, `marginal_likelihoods.py:75,131,146,...`):** Rescaling `flux_err = flux_err_0 * fr0 / fr1` for nearby stars subtracts `lnsigma` once per scenario, imposing a spurious penalty of $-\ln(\text{fr}_0 / \text{fr}_1)$ (`-6.01` = $408\times$ at $r = 3.0$ pix; `-5.25` = $191\times$ in full TPF; `-4.21` = $67.5\times$ at $r = 4.0$ pix) on `NTP/NEB/NEBx2P`. Without this bug, wide-aperture `NFPP` on TIC 175264881 jumps from `0.00155–0.00674` to `0.314–0.430` — underscoring why proving on-target localization in the 6–7 pixel optimal aperture (Section 5.1) is essential!
6. **Omitted period and occurrence-rate priors in TRICERATOPS v1.1.0:** Neither `lnprior_Porb_planet`/`lnprior_Porb_binary` nor `lnprior_Mstar_planet`/`lnprior_Mstar_binary` is invoked in `marginal_likelihoods.py` in v1.1.0 (and `lnprior_Porb_binary` clamps $2P = 53.34$ d to $49.9$ d). Post-hoc re-weighting of our $N_{\rm eff} = 3{,}000{,}000$ pooled baseline proves that **even fixing every package bug AND restoring both v1.0 period priors and full M-dwarf binary-vs-planet occurrence rates (`f_bin(<50 d) = 0.0271` vs `f_planet = 1.0`) leaves `FPP = 0.2039` (`STP = 0.2035`)** — and even arbitrarily halving the bound-binary rate leaves **`FPP = 0.1170` (`> 11×` above 0.01)!**
7. **Other verified upstream artifacts:** `parallel=True` bug (`likelihoods.py:416,428`: missing `np.abs`, avoided via `parallel=False`); `ldc_kepler.csv` `3500 K` lower floor (clamps cool secondary companions $M_2 < 0.32\,M_\odot$ to `3500 K`); TESS-band flux relations used under `mission="K2"` (`Tmag = 13.484` vs `Kp = 14.058`); `lnZ_BEB` target-mass `sample_q` bug (`marginal_likelihoods.py:2163`); and single-cadence `secdepth < 1.5*sigma` check (`likelihoods.py:260`).

| Post-Hoc Calibration / Prior Re-Weighting on 3M Baseline | `FPP` | `TP` | `PTP` | `DTP` | `STP` | `EBx2P+P+S` | `BEB+2` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Unmodified TRICERATOPS v1.1.0 (3M pooled) | `0.1958` | `0.6822` | `0.1205` | `0.0015` | `0.1935` | `0.00183` | `0.00034` |
| Fix missing $\pi$ in `lnprior_background` | `0.1959` | `0.6794` | `0.1200` | `0.0047` | `0.1927` | `0.00182` | `0.00107` |
| Fix Kepler-mass bug in `lnprior_bound_TP/EB` | `0.2061` | `0.6656` | `0.1269` | `0.0015` | `0.2038` | `0.00184` | `0.00033` |
| Fix both $\pi$ and Kepler-mass bugs | `0.2061` | `0.6629` | `0.1264` | `0.0046` | `0.2030` | `0.00183` | `0.00105` |
| Add v1.0 `lnprior_Porb` priors | `0.1963` | `0.6818` | `0.1204` | `0.0015` | `0.1934` | `0.00241` | `0.00039` |
| Add `f_bin(<50d)=0.0271` vs `f_planet=1.0` | `0.1941` | `0.6837` | `0.1207` | `0.0015` | `0.1939` | `0.00005` | `0.00001` |
| All bug fixes + v1.0 `Porb` + `f_bin` priors | `0.2039` | `0.6648` | `0.1267` | `0.0046` | `0.2035` | `0.00007` | `0.00003` |
| Stress: half bound-binary multiplicity (`0.5×`) | `0.1170` | `0.8098` | `0.0715` | `0.0018` | `0.1148` | `0.00159` | `0.00041` |

---

## 7. What Is Required to Validate EPIC 211904757 in the Future?

Because all eclipsing-binary and background scenarios are already well below 1% (`~0.22%` combined, and `NFPP = 0.0000` in the optimal K2 aperture), **EPIC 211904757 is an exceptionally clean validation prospect once high-resolution imaging and/or RV multiplicity limits are obtained:**

1. **High-resolution speckle / AO imaging contrast curve (highest priority):** Ruling out bound M-dwarf companions ($\Delta m \lesssim 4$–$5$ mag) down to $\sim 0.05''$–$0.10''$ ($\sim 4$–$8$ AU at $79$ pc) collapses the allowed bound-companion period space ($\log_{10} P_{\max} \approx 3.4$–$4.2$) and directly crushes `STP` (currently `19.35%`) below the 1% threshold.
2. **Multi-epoch high-resolution spectroscopy / RV (complementary):** Rules out tight spectroscopic binary companions ($a \lesssim 1$–$5$ AU) that sit inside the speckle inner working angle and also refines host `[Fe/H]`, $T_{\rm eff}$, $M_\star$, and $R_\star$.
3. **Higher-cadence ($\le 2$-min) transit photometry (optional/secondary):** Resolves ingress/egress shape (currently smeared across 3 K2 long cadences), measures $b$ vs. $e$ directly, and resolves the mild K2SFF odd-even depth scatter (`3.16σ` vs. `1.45σ` in FCOR).

---

## 8. Hash-Verified Portable Products in `./fpp211`

All code, cached static catalog/background tables, baseline folded light curve, run logs, audit JSON, and SHA-256 digests are cataloged in `manifest_sha256.json`:
- Code: `k2_inputs.py`, `triceratops_harness.py`, `pilot.py`, `suite_a_mc.py`, `suite_b_sensitivity.py`, `objective_constraints_and_audit.py`, `make_manifest.py`
- Portable inputs: `baseline_folded_lc_fcor.csv`, `tic_60arcsec.csv`, `pilot_stars_60arcsec.csv`, `211904757_TRILEGAL.csv` (true pointing), `211904757_gaia_background.csv` (empirical Gaia DR3), `211904757_TRILEGAL_unmodified_deg_bug.csv` (upstream RA-deg bug diagnostic)
- Results: `pilot_aperture_sweep.csv`, `pilot_summary.csv`, `suite_a_mc_runs.csv`, `suite_a_mc_summary.json`, `suite_b1_runs.csv`, `suite_b1_summary.csv`, `suite_b2_runs.csv`, `suite_b2_summary.csv`, `all_sensitivity_summary.csv`, `objective_constraints_and_audit.json`, `ASSESSMENT_REPORT.md`, `manifest_sha256.json`
