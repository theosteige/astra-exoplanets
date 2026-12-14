# Independent Empirically Calibrated Contrast, Spectral Information, and Low-$q$ Likelihood Analysis for Ultracool Companions to EPIC 211904757

**Target:** EPIC 211904757 / TIC 175264879 / Gaia DR4 `660995883467817472` ($d = 79.00\ \mathrm{pc}$, $\mu = 4.4882\ \mathrm{mag}$, $M_1 = 0.323 \pm 0.012\,M_\odot$, $T_{\rm eff} = 3480 \pm 75\ \mathrm{K}$, $[\mathrm{Fe/H}] = -0.21 \pm 0.10\ \mathrm{dex}$, inactive M2.5V–M3V dwarf).  
**Scope & Policy Compliance:** Independent static methodological study strictly inside `./ultra211/` (`24.2 MiB` total, disk free `> 14.0 GiB`, peak RSS `< 200 MiB`, single numerical thread, `PYTHONDONTWRITEBYTECODE=1`). **Zero** Git operations, **zero** time-series/epoch products, **zero** target astrometric multiplicity diagnostics used as exclusion evidence, and **zero** discovery or statistical validation claims.

---

## 1. Executive Summary

Hypothetical bound ultracool secondaries ($M_2 = 0.075\text{–}0.100\,M_\odot$, $q = 0.23\text{–}0.31$, plus substellar/transition companions at $0.060\text{–}0.075\,M_\odot$, $q = 0.19\text{–}0.23$, ages $1\text{–}8\ \mathrm{Gyr}$) represent the primary unresolved-companion vulnerability for EPIC 211904757. Four core conclusions emerge from our independent empirical calibration, triple blind validation, spectroscopic injection-recovery, and unified non-double-counted low-$q$ likelihood continuation:

1. **`validation/faint/stellar.csv` systematically underestimates optical contrasts by `+0.23 to +0.99 mag` in true Kepler $K_p$ (`+0.25 to +0.83 mag` in Gaia $G$) across `0.075–0.100 Msun` (5 Gyr):**
   - Three compounding effects drive this bias: (i) EPIC 211904757's mild metal-poorness ($[\mathrm{Fe/H}] = -0.21$) makes the primary $-0.17\ \mathrm{mag}$ brighter in $G$ than solar BHAC15 while shifting the hydrogen-burning limit (HBL) slightly upward (making $0.075\,M_\odot$ $+0.16\ \mathrm{mag}$ fainter in $G$ at 5 Gyr); (ii) Blind Test 2 proves raw synthetic BT-Settl / BHAC15 predicts optical $G, RP, i_{\rm P1}$ too bright by $+0.23\text{ to }+0.59\ \mathrm{mag}$ relative to real nearby ultracool dwarfs; and (iii) `stellar.csv` froze `dcolor = ΔKp - ΔG = +0.066 mag` below $0.10\,M_\odot$, whereas exact SVO photon-weighted integration over real flux-calibrated PyHammer (Kesseli+17) templates and BT-Settl spectra shows $\Delta K_p - \Delta G$ rises to **`+0.22 to +0.27 mag`** at $0.075\text{–}0.080\,M_\odot$ (`+0.47 to +0.56 mag` at $0.060\text{–}0.070\,M_\odot$ at 5–8 Gyr).
   - **Data hygiene finding on static target $i$-band:** SDSS DR16 `i = 14.491` is saturated by `+0.55 mag` (three SDSS visits span `14.49–17.25`); true static $i$-band magnitudes for EPIC 211904757 are **`i_P1 = 13.961` AB** (Pan-STARRS DR2 mean, 54 detections), **`i_SDSS = 13.944` AB** (Gaia DR3 GSPC flag=1), and **`Ic = 13.303` Vega** (Gaia DR3 GSPC flag=1).

2. **Age-dependent contrast and static flux-ratio ceiling across `0.060–0.075 Msun` (`1–8 Gyr`):**
   - Above $0.080\,M_\odot$, companions reach the main sequence by $\lesssim 1\ \mathrm{Gyr}$ (contrasts change by $< 0.05\ \mathrm{mag}$ from $2\text{–}8\ \mathrm{Gyr}$).
   - Across `0.060–0.075 Msun`, cooling is dramatic: at **5 Gyr**, `0.060–0.070 Msun` cools to $1064\text{–}1329\ \mathrm{K}$ with $\Delta K_p = 10.05\text{–}11.18\ \mathrm{mag}$ (adversarial bright envelope `8.66–10.20`), yielding a pure static Kepler flux-ratio ceiling $F_2/(F_1+F_2)$ of only **`34–96 ppm`** (adversarial bright **`83–343 ppm`**; at **8 Gyr**, `21–46 ppm`, bright `60–335 ppm`). At **1 Gyr**, `0.060–0.070 Msun` remains much warmer ($1715\text{–}2090\ \mathrm{K}$, $\Delta K_p = 7.60\text{–}8.61\ \mathrm{mag}$, ceiling **`359–909 ppm`**, bright **`638–1484 ppm`**), while `0.075 Msun` spans $\Delta K_p = 6.96\ \mathrm{mag}$ (1 Gyr, `1646 ppm`) to `8.19–8.30 mag` (5–8 Gyr, `479–531 ppm`, bright `900–957 ppm`).

3. **Existing static optical spectra (LAMOST DR12, co-added S/N $\approx 230$) CANNOT directly detect `0.060–0.100 Msun` secondaries, and add only modest indirect leverage:**
   - Direct secondary-light continuum-removed pixel residuals in LAMOST red optical (`7500–8850 Å`) are **`0.0004%–0.08%`** for `0.060–0.075 Msun`, **`0.12%–0.47%`** for `0.080–0.090 Msun`, and **`0.70%`** at `0.100 Msun` — all **below** EPIC 211904757's empirically measured top-30 real single-star twin cosmic scatter floor (**`0.76%` red / `0.94%` full 6050–8850 Å**; photon floor `0.43%`).
   - Existing LAMOST spectra add **indirect** primary-anchor value in three ways: (a) $\mathrm{H}\alpha$ absorption (`EW = -0.33 to -0.50 Å`) and strong dwarf $\mathrm{Na\ I}$ 8189 rule out youth $\lesssim 0.2\text{–}0.5\ \mathrm{Gyr}$ (where `0.060–0.075 Msun` companions would be `2.5–3.9 mag` brighter in $K_p$); (b) TiO/CaH spectral twins reject Gaia GSP-Phot $A_V = 0.64$ by $>6\sigma$; and (c) tightening primary $[\mathrm{Fe/H}]$ contributes only `Δln LR = -0.315` (`1.37×`) at $q = 0.31$, vanishing toward $0$ as $q \to 0.19$.
   - Hypothetical single-epoch medium-res NIR spectroscopy ($R=2000$, 0.95–2.4 $\mu$m) still produces continuum-removed band residuals $\le 0.54\%$ (below `1–2%` NIR template scatter). Only high-resolution NIR CCF ($R \sim 45{,}000$, $\mathrm{S/N} \sim 100$) can reach $F_2/F_1 \sim 1\text{–}3\%$ (`0.075–0.100 Msun`, $\mathrm{SNR}_{\rm CCF} \approx 5\text{–}40\sigma$), **strictly conditional on $|\Delta v| \gtrsim 15\ \mathrm{km/s}$** (blind to wide/face-on orbits).

4. **Weakest supportable, non-double-counted extension of `sed211` $LR(q)$ to `q = 0.19–0.31`:**
   - Naive evaluation of `sed211` below $q = 0.27$ yields a **spurious `LR = 0.000` cliff** caused solely by its hard `valid = (q*M1) >= 0.080` cut.
   - Replacing `sed211`'s hard cutoff and M5V linear extrapolation with our calibrated UCD model aligned smoothly at $M_2 = 0.100\,M_\odot$ reproduces `sed211` identically at $q \ge 0.35$ (`0.2685` vs `0.2686` at $q=0.35$; `0.2274` vs `0.2274` at $q=0.40$) with **zero double-counting** (same unified 12-observable + $M_{K_s}$ joint likelihood; static $i$-band adds $|\Delta(i_{\rm P1}-G)| \le 0.0022\ \mathrm{mag}$, negligible vs `0.04 mag` scatter).
   - **Critical empirical calibration result:** On 60 real held-out singles vs 60 real co-added M3V+UCD binaries at 5 Gyr, empirical KDE $LR$ is **`1.016`** at $q=0.19$ (`48.3%` of real binaries $\le$ target) and **`0.967`** at $q=0.23$ (`18.3%` $\le$ target), dropping to **`0.296`** at $q=0.27$ (`3.3%`) and **`0.349`** at $q=0.31$ (`0.0%`). Consequently:
     - For **`q = 0.19–0.23` (`0.060–0.075 Msun`)**, the weakest supportable static $LR(q)$ is **`1.00`** empirically (`0.76–0.96` parametrically, mean `0.90`) — **static SED + optical spectra provide essentially zero defensible suppression**.
     - For **`q = 0.24–0.31` (`0.075–0.100 Msun`)**, the weakest supportable physical envelope runs **`0.65` ($q=0.24$) $\to$ `0.56` ($q=0.25$) $\to$ `0.45` ($q=0.27$) $\to$ `0.41` ($q=0.30$) $\to$ `0.39` ($q=0.31$)** (window mean **`0.51`**; ablation ceiling `0.48–0.59`), representing at most a weak `1.7×–2.6×` preference and **never ruling out** these companions.

---

## 2. Methodology & Catalog Selection-Bias Audit

### 2.1 Multi-Suite Evolutionary Interior & Metallicity Physics Across the HBL
We unify five independent public evolutionary suites spanning $M_2 \in [0.055, 0.120]\,M_\odot$ and ages $0.5\text{–}10\ \mathrm{Gyr}$:
- **BHAC15** (Baraffe et al. 2015, solar, $0.070\text{–}0.40\,M_\odot$ at $2\text{–}10\ \mathrm{Gyr}$; $0.050+$ at $1\ \mathrm{Gyr}$).
- **CBPD2022 / Chabrier et al. (2023)** (Chabrier & Debras 2021 new H/He EOS + Phillips et al. 2020 ATMO 2020 CEQ, NEQ-weak, NEQ-strong, $0.045\text{–}0.075\,M_\odot$ at $0.001\,M_\odot$ spacing). Smoothly blended into BHAC15 over $0.070\text{–}0.078\,M_\odot$ via cubic Hermite weights.
- **Sonora Bobcat** (Marley et al. 2021, $[\mathrm{M/H}] = -0.5, 0.0, +0.5$, $0.050\text{–}0.083\,M_\odot$) and **BCAH98** (Baraffe et al. 1998, $[\mathrm{M/H}] = -0.5$ vs $0.0$, $0.079\text{–}0.35\,M_\odot$) for the continuous differential interior metallicity shift $(\Delta\log L, \Delta T_{\rm eff}, \Delta R)$ from solar to $[\mathrm{Fe/H}] = -0.21 \pm 0.10\ \mathrm{dex}$.
- **DUSTY00 & COND03** (Chabrier et al. 2000; Baraffe et al. 2003) as explicit dusty-cloud vs clear-condensation evolutionary brackets across the M/L transition.

**Metallicity sign-flip across the HBL:** At $5\ \mathrm{Gyr}$ and $[\mathrm{Fe/H}] = -0.21$, companions *above* the HBL ($0.085\text{–}0.100\,M_\odot$) are hotter ($\Delta T_{\rm eff} \approx +32\text{ to }+49\ \mathrm{K}$) and **brighter in Gaia $G$ by $-0.02\text{ to }-0.07\ \mathrm{mag}$** (and bluer in $G - K_s$ by $\sim -0.10\ \mathrm{mag}$, corroborated by $N = 69$ real UltracoolSheet `sdM/sdL` subdwarfs showing median $\Delta(G-K_s) = -1.11\ \mathrm{mag}$ at $[\mathrm{Fe/H}] \sim -1.5$). Right *at/below* the HBL ($0.070\text{–}0.078\,M_\odot$), reduced opacity shifts the HBL slightly upward, pushing fixed-mass objects deeper into brown-dwarf cooling and making them **fainter** in both $G$ (`+0.06 to +0.21 mag`) and $K_s$ (`+0.13 to +0.46 mag`).

### 2.2 Discovery & Elimination of UltracoolSheet's M6 Boundary Selection Bias
Comparing UltracoolSheet v2 (`SpT >= M6`) directly against the **volume-complete $d \le 30\ \mathrm{pc}$ Gaia Catalogue of Nearby Stars** (GCNS, Smart et al. 2021, `N = 1,151` clean VLM dwarfs with `RUWE < 1.20` and **zero spectral-type cut**) reveals a severe **`+0.20 to +0.90 mag` faint/red optical bias** in UltracoolSheet across $M_{K_s} = 8.8\text{–}10.0$ ($M \approx 0.085\text{–}0.12\,M_\odot$): restricting to `SpT >= M6` preferentially admits unresolved M6+M6/M7+M7 binaries and red/metal-rich outliers (`G - Ks ≈ 5.16` flat across $M_{K_s} = 8.8\text{–}9.4$ vs unbiased GCNS `4.34–4.84`). For $M_{K_s} \ge 10.4$ ($M \le 0.081\,M_\odot$), GCNS and UltracoolSheet converge to **`0.03–0.06 mag`** across $M_G, M_{RP}, M_i$.

Accordingly, our zero-bias empirical calibration anchors $M_{K_s}(\log L_{\rm bol})$ via Sanghi et al. (2023) `BC_Ks` (MAD `0.087 mag`) and maps $M_{K_s} \to (b - K_s)$ for $b \in \{G, RP, i_{\rm P1}, J, H, W1, W2\}$ using pure 30 pc GCNS for $M_{K_s} \le 10.5$, stitched seamlessly into UltracoolSheet v2 field singles (`N = 560`) across $M_{K_s} = 10.5\text{–}13.8$, plus BT-Settl AGSS differential atmospheric metallicity color shifts.

### 2.3 Exact SVO Photon-Counting Passband Transformations ($K_p, i_{\rm SDSS}, I_c$)
Integrating official SVO filter transmission curves over **24 real flux-calibrated PyHammer (Kesseli+17) templates** (M2–L6, 3650–10200 Å, `[Fe/H] = -0.5, 0.0, +0.5`) and **39 SVO BT-Settl spectra** (`CIFIST` 1300–3600 K + `AGSS` `[M/H] = 0.0, -0.5`) establishes two critical facts:
1. $G - RP$ is **non-monotonic** across M9–L5 due to K I 7665/7699 Å pressure-broadened wings and dust, and SDSS L2–L3 templates suffer unphysical blue-continuum noise (`med(4500–6000)/med(8000–9000) = 0.25` in PyHammer L3 vs `0.03` in M9). We therefore index passband transforms monotonically by $T_{\rm eff}$, using high-S/N PyHammer M2–M9 templates down to $2250\ \mathrm{K}$ anchored smoothly to BT-Settl CIFIST below $2250\ \mathrm{K}$, and folding `|PyHammer - BT-Settl|` directly into our uncertainty budget.
2. True $\Delta K_p - \Delta G$ rises from `+0.050 mag` at $0.100\,M_\odot$ (`2860 K`) to `+0.089` ($0.090\,M_\odot$), **`+0.233`** ($0.080\,M_\odot$), **`+0.217`** ($0.075\,M_\odot$, 5 Gyr; `+0.254` at 1 Gyr), and **`+0.473 to +0.556 mag`** at $0.060\text{–}0.070\,M_\odot$ (5–8 Gyr). Across M6–L3, $i_{\rm SDSS} - i_{\rm P1} = +0.05\text{ to }+0.08\ \mathrm{mag}$ (small), whereas Cousins $I_c$ (Vega) is $-0.22\text{ to }-0.75\ \mathrm{mag}$ smaller in contrast than Pan-STARRS $i_{\rm P1}$ (AB) because $I_c$ sits redward of $i_{\rm P1}$.

---

## 3. Empirically Calibrated Physical Contrast Tables & Audit vs `faint/stellar.csv`

![Calibrated Multi-Band Physical Contrasts and Kepler-Gaia Passband Offset](figures/fig1_ucd_contrasts_mass_age.png)

Full grid (`22 masses × 7 ages [0.5–10 Gyr] × 11 bands`) is saved in [`results/ucd_contrasts_mass_age.csv`](results/ucd_contrasts_mass_age.csv). Key cuts for EPIC 211904757 ($[\mathrm{Fe/H}] = -0.21$, adversarial `[bright .. faint]` $\approx 90\%$ physical envelope):

### Table 1: Calibrated Contrasts at Age = 1 Gyr, 5 Gyr, and 8 Gyr

| Age | $M_2$ ($M_\odot$) | $T_{\rm eff,2}$ (K) | $R_2$ ($R_\odot$) | $\Delta K_p$ `[bright..faint]` | $\Delta G$ `[bright..faint]` | $\Delta RP$ | $\Delta i_{\rm P1}$ | $\Delta i_{\rm SDSS}$ | $\Delta I_c$ | $\Delta J$ | $\Delta H$ | $\Delta K_s$ | $\Delta K_p - \Delta G$ | Max $K_p$ Depth (ppm, nom / bright) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1 Gyr** | **0.060** | 1715 | 0.087 | **8.61** `[7.99..9.17]` | **8.54** `[7.93..9.03]` | 8.08 | 9.06 | 9.12 | 8.52 | 6.06 | 5.65 | 5.25 | +0.072 | 359 / 638 |
| 1 Gyr | **0.065** | 1893 | 0.087 | **8.26** `[7.56..8.82]` | **8.04** `[7.39..8.56]` | 7.61 | 8.48 | 8.55 | 7.84 | 5.64 | 5.25 | 4.83 | +0.212 | 498 / 949 |
| 1 Gyr | **0.070** | 2090 | 0.088 | **7.60** `[7.07..8.14]` | **7.33** `[6.86..7.80]` | 6.89 | 7.52 | 7.60 | 6.78 | 5.08 | 4.82 | 4.45 | +0.271 | 909 / 1484 |
| 1 Gyr | **0.075** | 2264 | 0.094 | **6.96** `[6.43..7.52]` | **6.70** `[6.23..7.21]` | 6.24 | 6.85 | 6.94 | 6.26 | 4.53 | 4.34 | 4.05 | +0.254 | 1646 / 2669 |
| 1 Gyr | **0.080** | 2423 | 0.100 | **6.11** `[5.58..6.69]` | **5.93** `[5.46..6.44]` | 5.48 | 6.06 | 6.15 | 5.65 | 3.97 | 3.89 | 3.64 | +0.179 | 3588 / 5832 |
| 1 Gyr | **0.090** | 2684 | 0.110 | **4.96** `[4.47..5.45]` | **4.87** `[4.41..5.34]` | 4.49 | 4.94 | 5.02 | 4.66 | 3.29 | 3.27 | 3.08 | +0.088 | 10250 / 15984 |
| 1 Gyr | **0.100** | 2859 | 0.120 | **4.03** `[3.55..4.51]` | **3.98** `[3.51..4.45]` | 3.66 | 3.90 | 3.97 | 3.68 | 2.79 | 2.82 | 2.68 | +0.050 | 23906 / 36723 |
| **5 Gyr** | **0.060** | 1064 | 0.079 | **11.18** `[10.20..12.16]` | **10.63** `[9.68..11.57]` | 10.03 | 12.24 | 12.29 | 10.20 | 7.09 | 7.03 | 7.24 | +0.556 | 34 / 83 |
| 5 Gyr | **0.065** | 1156 | 0.078 | **10.83** `[9.73..11.76]` | **10.28** `[9.21..11.17]` | 9.69 | 11.90 | 11.94 | 9.85 | 6.74 | 6.68 | 6.89 | +0.556 | 46 / 128 |
| 5 Gyr | **0.070** | 1329 | 0.078 | **10.05** `[8.66..11.09]` | **9.58** `[8.57..10.42]` | 9.06 | 10.49 | 10.54 | 8.66 | 7.06 | 6.58 | 6.17 | +0.473 | 96 / 343 |
| 5 Gyr | **0.075** | 1923 | 0.086 | **8.19** `[7.55..8.78]` | **7.97** `[7.38..8.52]` | 7.54 | 8.38 | 8.45 | 7.74 | 5.58 | 5.20 | 4.78 | +0.217 | 531 / 957 |
| 5 Gyr | **0.080** | 2350 | 0.097 | **6.57** `[6.05..7.11]` | **6.33** `[5.86..6.83]` | 5.87 | 6.47 | 6.57 | 5.99 | 4.24 | 4.10 | 3.84 | +0.233 | 2359 / 3772 |
| 5 Gyr | **0.085** | 2551 | 0.104 | **5.48** `[4.95..6.01]` | **5.36** `[4.88..5.85]` | 4.94 | 5.47 | 5.55 | 5.14 | 3.60 | 3.56 | 3.34 | +0.120 | 6396 / 10323 |
| 5 Gyr | **0.090** | 2681 | 0.110 | **4.94** `[4.44..5.46]` | **4.85** `[4.38..5.35]` | 4.47 | 4.92 | 5.00 | 4.64 | 3.28 | 3.26 | 3.07 | +0.089 | 10446 / 16404 |
| 5 Gyr | **0.095** | 2781 | 0.116 | **4.40** `[3.92..4.88]` | **4.33** `[3.87..4.80]` | 3.98 | 4.30 | 4.38 | 4.06 | 3.00 | 3.01 | 2.85 | +0.067 | 17060 / 26311 |
| 5 Gyr | **0.100** | 2860 | 0.121 | **4.01** `[3.53..4.49]` | **3.96** `[3.49..4.43]` | 3.64 | 3.88 | 3.95 | 3.66 | 2.78 | 2.80 | 2.67 | +0.050 | 24304 / 37425 |
| **8 Gyr** | **0.060** | 953 | 0.077 | **11.71** `[10.55..12.84]` | **11.15** `[10.02..12.26]` | 10.56 | 12.77 | 12.81 | 10.72 | 7.61 | 7.55 | 7.77 | +0.556 | 21 / 60 |
| 8 Gyr | **0.070** | 1161 | 0.076 | **10.83** `[8.69..12.21]` | **10.28** `[8.42..11.46]` | 9.69 | 11.90 | 11.94 | 9.85 | 6.74 | 6.68 | 6.89 | +0.556 | 46 / 335 |
| 8 Gyr | **0.075** | 1897 | 0.086 | **8.30** `[7.61..8.90]` | **8.08** `[7.45..8.65]` | 7.65 | 8.54 | 8.61 | 7.89 | 5.67 | 5.27 | 4.85 | +0.216 | 479 / 900 |
| 8 Gyr | **0.080** | 2350 | 0.097 | **6.57** `[6.05..7.11]` | **6.33** `[5.86..6.83]` | 5.87 | 6.48 | 6.57 | 6.00 | 4.24 | 4.10 | 3.84 | +0.233 | 2358 / 3770 |
| 8 Gyr | **0.100** | 2861 | 0.121 | **4.01** `[3.53..4.49]` | **3.96** `[3.49..4.43]` | 3.64 | 3.88 | 3.95 | 3.66 | 2.78 | 2.80 | 2.67 | +0.050 | 24297 / 37410 |

### Table 2: Direct Audit Against `validation/faint/stellar.csv` (Age = 5 Gyr)
Full 1/5/10 Gyr audit in [`results/audit_vs_stellar_csv.csv`](results/audit_vs_stellar_csv.csv):

| $M_2$ ($M_\odot$) | `stellar.csv` `bh5` ($\Delta G$) | `stellar.csv` `mam` ($\Delta G$) | Calibrated $\Delta G$ | $\Delta G - \mathrm{bh5}$ | `stellar.csv` `dcolor` | True $\Delta K_p - \Delta G$ | Calibrated $\Delta K_p$ | $\Delta K_p - (\mathrm{bh5}+0.066)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **0.075** | 7.136 | 7.136 | **7.970** | **+0.834** | 0.066 | **+0.217** | **8.188** | **+0.986** |
| **0.078** | 6.280 | 5.945 | **6.838** | **+0.558** | 0.066 | **+0.267** | **7.105** | **+0.759** |
| **0.080** | 5.803 | 5.445 | **6.332** | **+0.529** | 0.066 | **+0.233** | **6.566** | **+0.697** |
| **0.085** | 5.049 | 4.745 | **5.359** | **+0.309** | 0.066 | **+0.120** | **5.478** | **+0.363** |
| **0.090** | 4.506 | 4.265 | **4.853** | **+0.347** | 0.066 | **+0.089** | **4.941** | **+0.370** |
| **0.095** | 4.062 | 3.897 | **4.335** | **+0.273** | 0.066 | **+0.067** | **4.401** | **+0.274** |
| **0.100** | 3.714 | 3.838 | **3.959** | **+0.245** | 0.066 | **+0.050** | **4.009** | **+0.229** |

---

## 4. Triple Blind Validation Results

![Blind Validation and Direct Spectral Information Budget](figures/fig2_blind_validation_and_spectral_info.png)

1. **Blind Test 1 — Dynamical-Mass Ultracool Binaries ([`results/blind_test1_dynamical_masses.csv`](results/blind_test1_dynamical_masses.csv)):**
   - Evaluated blindly on $N = 17$ resolved Dupuy & Liu (2017) components spanning $0.057\text{–}0.109\,M_\odot$ with independent dynamical masses (zero fitting to these objects).
   - Across `0.060–0.075 Msun` ($N = 8$): **100.0%** fall inside our `[1–8 Gyr ± 0.35 mag]` band (`MAD = 0.363 mag`; e.g., `2MASS J1728+3948B` $0.064\,M_\odot$ resid `-0.016 mag`, `2MASS J1404-3159A` $0.062\,M_\odot$ `+0.115 mag`, `LHS 2397aB` $0.063\,M_\odot$ `+0.276 mag`).
   - Across all $N = 17$ (including young $\sim 0.19\ \mathrm{Gyr}$ `LP 349-25AB`, which sits $\sim 1.0\ \mathrm{mag}$ brighter than 3 Gyr as expected): **88.2%** lie inside `[1–8 Gyr ± 0.35 mag]` (`median resid = +0.251 mag`, `MAD = 0.514 mag`).
2. **Blind Test 2 — 30% Held-Out Volume-Complete Singles ([`results/blind_test2_photometry_holdout.csv`](results/blind_test2_photometry_holdout.csv)):**
   - Evaluated blindly on 30% held-out GCNS 30 pc + UltracoolSheet field singles ($N = 130\text{–}413$ per band).
   - Raw synthetic BT-Settl exhibits large optical biases/RMSEs: `G` (`+0.258 / 0.476 mag`), `RP` (`+0.233 / 0.489 mag`), **`i_P1` (`+0.593 / 0.827 mag`)**, `J` (`-0.086 / 0.536 mag`), `H` (`-0.158 / 0.410 mag`).
   - Our zero-bias empirical calibration reduces holdout bias to **`≤ 0.024 mag` in every band** and slashes scatter: `Ks` MAD `0.087`, `H` `0.047`, `J` `0.094`, `W1/W2` `0.065`, `RP` `0.214`, `G` `0.240`, `i_P1` `0.284 mag`.
3. **Blind Test 3 — Resolved Wide-Companion UCDs ([`results/blind_test3_wide_companions.csv`](results/blind_test3_wide_companions.csv)):**
   - Evaluated blindly on $N = 93\text{–}148$ resolved wide ultracool companions in UltracoolSheet: `M_iP1` bias `-0.007 mag`, `M_H` `-0.019 mag`, `M_J` `-0.044 mag`, `M_G` `-0.076 mag`, `M_RP` `-0.076 mag`.

---

## 5. Quantitative Assessment of What Stellar Spectra Add

Full table in [`results/spectral_information_vs_mass_age.csv`](results/spectral_information_vs_mass_age.csv) and [`results/step3_spectral_information_summary.json`](results/step3_spectral_information_summary.json).

- **Empirical Noise Floor on EPIC 211904757's Co-Added LAMOST Spectrum (6050–8850 Å, $R \approx 1800$):** Co-added photon noise is `0.43%` per pixel, while the **real single-star twin cosmic scatter** across EPIC 211904757's top 30 LAMOST spectral twins is **`MAD = 0.94%` (`RMS = 1.13%`)** full-band and **`MAD = 0.76%`** in the UCD-sensitive red window `7500–8850 Å` (`1σ` index scatter: `TiO5 = 0.0080`, `CaH2 = 0.0086`, `VO-a = 0.0053`, `K I 7699 = 0.0036`).
- **Direct Secondary Light Is Completely Buried Below Single-Star Cosmic Scatter:**
  - `0.060–0.075 Msun` (5–8 Gyr): $F_2/F_1(RP) = 0.006\%\text{–}0.097\%$, LAMOST red-end `dMAD = 0.0004%–0.013%` (`60×–1900×` below twin scatter; `0.004%–0.083%` at 1 Gyr, still `9×–190×` below).
  - `0.080–0.090 Msun` (1–8 Gyr): $F_2/F_1(RP) = 0.45\%\text{–}1.64\%$, LAMOST red-end `dMAD = 0.12%–0.47%` (`1.6×–6×` below twin scatter, before even allowing primary $M_1, [\mathrm{Fe/H}]$ to re-fit!).
  - `0.100 Msun` ($q = 0.31$): $F_2/F_1(RP) = 3.50\%$, red-end `dMAD = 0.70%`, `dTiO5 = -0.0105` — still comparable to or below single-star twin scatter (`0.76%`) and largely absorbed by a `-0.04 dex` metallicity shift.
  - Gaia XP red tail (`900–1020 nm`): $F_2/F_1(950\ \mathrm{nm}) = 0.03\%\text{–}0.33\%$ (`0.060–0.075 Msun`, 5–8 Gyr) and `1.35%–5.79%` (`0.080–0.100 Msun`), still below Gaia XP's `2–4%` red-edge systematic/cosmic floor.
- **Indirect Primary-Anchor Information of Existing Optical Spectra:**
  - *Age floor:* $\mathrm{H}\alpha$ absorption (`EW = -0.33 to -0.50 Å`) + dwarf $\mathrm{Na\ I}$ 8189 (`0.91–0.93`) exclude PMS ages $\lesssim 0.2\text{–}0.5\ \mathrm{Gyr}$, preventing `2.5–3.9 mag` brighter contrasts for `0.060–0.075 Msun`.
  - *Extinction & $[\mathrm{Fe/H}]$:* Rejects $A_V = 0.64$ by $>6\sigma$ and tightens $\sigma_{[\mathrm{Fe/H}]}$ from `0.054 -> 0.049 dex`, contributing only **`Δln LR = -0.315` (`1.37×`)** at $q = 0.31$ (`photometry_only` `0.390` vs `nominal` `0.285`) and vanishing toward `0` below $q = 0.23$.
- **Hypothetical Future Static NIR Spectroscopy:**
  - Medium-res NIR ($R = 2000$, 0.95–2.4 $\mu$m): despite $F_2/F_1(K_s) = 1.2\%\text{–}8.6\%$ (`0.075–0.100 Msun`), continuum-removed molecular band residuals are only **`0.20%–0.54%`** (and `0.01%–0.04%` at `0.060–0.070 Msun`, 5–8 Gyr), still below `1–2%` NIR template cosmic scatter.
  - High-res NIR CCF ($R \sim 45{,}000$, $H+K$, $\mathrm{S/N}=100$): reaches theoretical $\mathrm{SNR}_{\rm CCF} \approx 5\text{–}40\sigma$ across `0.075–0.100 Msun` (dropping to `0.4–1.4σ` for `0.060–0.070 Msun` at 5–8 Gyr), **only when orbital $|\Delta v| \gtrsim 15\ \mathrm{km/s}$** (completely blind to face-on or wide $>1\text{–}5\ \mathrm{AU}$ orbits).

---

## 6. Weakest Supportable Extension of `sed211` $LR(q)$ to $q = 0.19\text{–}0.31$ (Zero Double-Counting)

![Non-Double-Counted Extension of sed211 LR(q) to q = 0.19-0.31](figures/fig3_low_q_lr_extension.png)

Full 17-variant table in [`results/lr_low_q_all_variants.csv`](results/lr_low_q_all_variants.csv), recommended extension table in [`results/lr_low_q_weakest_extension.csv`](results/lr_low_q_weakest_extension.csv), and empirical co-added binary calibration in [`results/low_q_empirical_coadd_validation.csv`](results/low_q_empirical_coadd_validation.csv).

**How double-counting is strictly avoided:** Rather than multiplying a second likelihood onto `sed211`, we run a single unified evaluation of `sed211`'s exact 12-observable + $M_{K_s}$ joint likelihood (`sed211/results/empirical_model.npz`), replacing ONLY the secondary star below $M_2 = 0.100\,M_\odot$ with our calibrated UCD model aligned continuously to `sed211` at $M_2 = 0.100\,M_\odot$ (exact match at $q = 0.35, 0.40$ to $\le 0.0001$), and removing `sed211`'s hard `min_m2 = 0.080` truncation cliff. Static Pan-STARRS/SDSS $i$-band is verified to add $|\Delta(i_{\rm P1}-G)| \le 0.0022\ \mathrm{mag}$ (20×–800× below cosmic scatter) and is `98%+` collinear with $G - K_s$, so omitting it prevents double-counting without losing information.

### Table 3: Extended $LR(q)$ and Empirical Co-Added Binary Calibration (`q = 0.19–0.40`)

| $q$ | $M_2$ ($M_\odot$) | `sed211` Orig Con (Cliff!) | Nom UCD (5 Gyr) | Con Age-Marg (1–8 Gyr) | Con Faint (8 Gyr) | **Weakest Physical $LR(q)$** | Ablation Ceiling | Emp. Co-Add Bin $\le$ Tgt | **Emp. KDE $LR(q)$** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **0.19** | 0.061 | `0.000` *(artifact)* | 0.943 | 0.852 | 0.956 | **0.959** | 0.959 | 48.3% (29/60) | **1.016** *(→ 1.00)* |
| **0.20** | 0.064 | `0.000` *(artifact)* | 0.925 | 0.823 | 0.949 | **0.953** | 0.953 | — | — |
| **0.21** | 0.068 | `0.000` *(artifact)* | 0.907 | 0.798 | 0.933 | **0.938** | 0.938 | — | — |
| **0.22** | 0.071 | `0.000` *(artifact)* | 0.869 | 0.746 | 0.864 | **0.868** | 0.868 | — | — |
| **0.23** | 0.074 | `0.001` *(artifact)* | 0.715 | 0.645 | 0.750 | **0.758** | 0.758 | 18.3% (11/60) | **0.967** *(→ 1.00)* |
| **0.24** | 0.077 | `0.025` *(artifact)* | 0.577 | 0.542 | 0.630 | **0.647** | 0.647 | — | — |
| **0.25** | 0.079 | `0.171` *(artifact)* | 0.469 | 0.461 | 0.537 | **0.564** | 0.591 | — | — |
| **0.26** | 0.082 | `0.382` | 0.384 | 0.395 | 0.462 | **0.494** | 0.550 | — | — |
| **0.27** | 0.085 | `0.449` | 0.334 | 0.358 | 0.416 | **0.452** | 0.530 | 3.3% (2/60) | **0.296** |
| **0.28** | 0.088 | `0.422` | 0.307 | 0.341 | 0.393 | **0.432** | 0.524 | — | — |
| **0.29** | 0.091 | `0.392` | 0.280 | 0.330 | 0.380 | **0.421** | 0.513 | — | — |
| **0.30** | 0.094 | `0.365` | 0.270 | 0.322 | 0.370 | **0.411** | 0.499 | — | — |
| **0.31** | 0.097 | `0.341` | 0.263 | 0.317 | 0.350 | **0.390** | 0.483 | 0.0% (0/60) | **0.349** |
| **0.35** | 0.108 | `0.269` | 0.218 | 0.269 | 0.268 | **0.316** | 0.408 | — | — |
| **0.40** | 0.122 | `0.227` | 0.198 | 0.227 | 0.227 | **0.285** | 0.382 | — | — |

- **Window-averaged weakest supportable $LR$:** **`0.895`** over $q \in [0.19, 0.23]$ (empirically **`~1.00`** via KDE calibration!), **`0.508`** over $q \in [0.23, 0.31]$ (ablation ceiling `0.57`), and **`0.637`** across the full $[0.19, 0.31]$ band.
- **Recommended usage rule:** Do **not** apply any static SED/optical-spectrum suppression below $q \le 0.23$ (set $LR = 1.00$). Across $q \in [0.24, 0.31]$, use at most `lr_weakest_supportable` (`0.65 -> 0.39`), or conservatively `min(1.0, max(lr_weakest_supportable, KDE_interp))` (`0.85` at $q=0.24 \to 0.39$ at $q=0.31$), and join smoothly into `sed211`'s `lr_conservative` (`0.34 -> 0.021`) for $q > 0.31$.

---

## 7. Explicit Inventory of All Gaps & Limitations

1. **System Age Uncertainty (`1–8 Gyr`) Dominates `0.060–0.075 Msun`:** Static $\mathrm{H}\alpha$ absorption + dwarf $\mathrm{Na\ I}$ exclude $\lesssim 0.2\text{–}0.5\ \mathrm{Gyr}$, but cannot distinguish $1\ \mathrm{Gyr}$ from $5\text{–}8\ \mathrm{Gyr}$. Across $1 \to 8\ \mathrm{Gyr}$, a $0.065\text{–}0.070\,M_\odot$ companion fades by **`3.1–3.2 mag`** in $K_p$ (`~18×` flux drop) and `2.4–2.6 mag` in $K_s$, leaving a wide age-driven contrast band unless independent gyrochronology/kinematics (outside static scope) tighten age.
2. **Sparse Empirical Metallicity Calibration at $[\mathrm{Fe/H}] \in [-0.4, -0.1]$ Below $0.085\,M_\odot$:** UltracoolSheet contains halo/thick-disk subdwarfs (`sdM/sdL`, $[\mathrm{Fe/H}] \lesssim -1.0$, $N = 69$) and solar-like field dwarfs, with very few dynamical-mass ultracool benchmarks having precise mildly subsolar $[\mathrm{Fe/H}] \approx -0.21$. Our $[\mathrm{Fe/H}] = -0.21$ HBL shift relies on interpolating Sonora Bobcat (`-0.5 vs 0.0`) + BCAH98 + BT-Settl AGSS (`-0.5 vs 0.0`), contributing `±0.15–0.45 mag` near `0.070–0.076 Msun`.
3. **Cloud / Dust / L–T Transition Physics Below `1400 K` (`0.060–0.070 Msun` at 5–8 Gyr):** Real L5–T2 dwarfs show $\sim 0.4\text{–}0.8\ \mathrm{mag}$ intrinsic dispersion in optical/$J$-band colors due to patchy silicate/iron clouds, disequilibrium $\mathrm{CO/CH_4}$ chemistry, and viewing angle. Furthermore, optical `G, RP, i` detections in UltracoolSheet become sparse below $M_{K_s} > 13.2$ ($T_{\rm eff} < 1400\ \mathrm{K}$), requiring BT-Settl slope extrapolation for `0.060–0.065 Msun` at `5–8 Gyr` (explicitly penalized in our `±0.9–1.2 mag` adversarial bounds).
4. **No Direct Target Gaia XP Mean Spectrum Download & Saturated SDSS `i`:** ESA DataLink aborted the individual `XP_SAMPLED` fetch for EPIC 211904757; however, ESA Gaia TAP returned official `gaiadr3.synthetic_photometry_gspc` (`flag=1`) and MAST returned Pan-STARRS DR2 (`54` detections), which agree to `0.002 mag` in $y_{\rm P1}$ and exposed SDSS DR16 `i = 14.491` as `+0.55 mag` saturated.
5. **PyHammer L2–L6 Blue-Continuum Noise:** Empirical SDSS L2–L3 templates have low-S/N blue sky-floor noise below `6000 Å`, preventing direct model-free empirical `Kp - G` below `2100 K`; high-S/N flux-calibrated optical+NIR slit spectra (e.g., X-Shooter/JWST) of M9–T2 dwarfs would tighten `ΔKp - ΔG` at $T_{\rm eff} < 2100\ \mathrm{K}$ by $\sim 0.1\ \mathrm{mag}$.
6. **Residual Unresolved-Binary Contamination in GCNS 30 pc Core:** Even with `RUWE < 1.20`, close low-separation binaries ($\lesssim 1\text{–}2\ \mathrm{AU}$) shift the median GCNS `G - Ks` redward by `~0.04–0.08 mag` at fixed $M_{K_s}$ (captured within our `±0.24 mag` optical cosmic scatter and adversarial bright envelope).
7. **Complete Blindness of Static Archival Data Below $q \lesssim 0.25$:** Static photometry and optical spectroscopy **cannot rule out** bound $0.060\text{–}0.100\,M_\odot$ companions (nor can any single-epoch medium-res NIR spectrum); constraining this corner requires deep near-IR AO imaging ($K_s$/$H$, where contrasts are `2.7–4.8 mag` vs `4.0–8.3 mag` in $K_p$ for `0.075–0.100 Msun`!) combined with multi-epoch RV/astrometric orbital coverage outside this static-only study.

---

## 8. Portable Scripts, Outputs & Provenance (all inside `./ultra211/`)

- **Scripts:** `01_acquire_ultracool_data.py`, `02_calibrate_ucd_contrasts_and_validate.py`, `03_spectral_information_analysis.py`, `04_extend_lr_low_q.py`, `05_make_figures_and_provenance.py`
- **Primary Result Tables:** `results/ucd_contrasts_mass_age.csv`, `results/audit_vs_stellar_csv.csv`, `results/blind_test1_dynamical_masses.csv`, `results/blind_test2_photometry_holdout.csv`, `results/blind_test3_wide_companions.csv`, `results/spectral_information_vs_mass_age.csv`, `results/lr_low_q_weakest_extension.csv`, `results/lr_low_q_all_variants.csv`, `results/low_q_empirical_coadd_validation.csv`, `results/pyhammer_synth_colors.csv`, `results/btsettl_synth_bc_colors.csv`
- **Figures:** `figures/fig1_ucd_contrasts_mass_age.png`, `figures/fig2_blind_validation_and_spectral_info.png`, `figures/fig3_low_q_lr_extension.png`
- **Cryptographic Provenance:** `provenance.json` (SHA-256 of all read-only inputs, archival downloads, scripts, tables, figures, and resource compliance).
