# Independent Adversarial Analysis of Unresolved Companion Constraints for EPIC 211904757 from Static Spectroscopy and Colors

**Target:** EPIC 211904757 / TIC 175264879 / Gaia DR4 `660995883467817472` ($\alpha = 130.14671082^\circ, \delta = +18.7964923^\circ$, $d = 79.00\ \mathrm{pc}$, $\mu = 4.4882\ \mathrm{mag}$)  
**Frozen Clock Reference:** `prediction.json` SHA-256 `977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3`  
**Scope:** Strictly static archival photometry and mean spectroscopy (Gaia DR3/DR4 mean bands + XP, 2MASS, AllWISE, APASS/SDSS, 4 LAMOST DR12 LRS visits). **Zero** time-series, epoch photometry, RV, imaging, or Gaia multiplicity/astrometry (`RUWE`, `IPD`, `NSS`) selectors are used as evidence on EPIC 211904757.

---

## 1. Executive Summary & Recommended Likelihood Ratios

An independent, purely empirical analysis—anchored to **11,185 volume-complete nearby ($d \le 100\ \mathrm{pc}$, $|b| \ge 20^\circ$) Gaia DR3 + 2MASS + AllWISE + LAMOST DR12 M dwarfs**, externally calibrated against **Birky et al. (2020) APOGEE/Mann+15** ($N = 1{,}183$ total / $324$ nearby) and **Terrien et al. (2015)** ($N = 86$), and cross-checked with **145 downloaded LAMOST DR12 FITS spectra**—shows that EPIC 211904757 is an inactive, mature, mildly metal-poor single-like M2V dwarf sitting squarely on the empirical single-star main sequence:

- **Single-star ($q = 0$) solution:** $M_1 = 0.323 \pm 0.008\,M_\odot$, $T_{\rm eff} = 3480 \pm 75\ \mathrm{K}$ (Mann+15 scale), calibrated $[\mathrm{Fe/H}] = -0.21 \pm 0.05\ \mathrm{dex}$ (internal) $\pm 0.10\ \mathrm{dex}$ (scale systematic), $A_V \approx 0.01\text{–}0.05\ \mathrm{mag}$. All 12 correlated static observables fit simultaneously with $\chi^2 = 4.48$ (median for held-out single stars is $4.93$).
- **What static spectroscopy + colors strongly constrain:** Unresolved bound stellar companions with **$q \gtrsim 0.55\text{–}1.00$** are robustly disfavored even after allowing primary mass $M_1$, common metallicity $[\mathrm{Fe/H}]$, extinction $A_V$, age/radius scatter, calibration offsets, and training-set binary contamination to vary freely. Hiding a $q = 0.70\text{–}1.00$ companion requires pushing the primary mass down to $0.23\text{–}0.26\,M_\odot$ and metallicity down to $[\mathrm{Fe/H}] \approx -0.38$ to $-0.41$, creating simultaneous multi-observable tensions in $G - K_s$, $J - K_s$, $W1 - W2$, $\mathrm{TiO5}$, $\mathrm{CaH2}$, and LAMOST $[\mathrm{M/H}]$, as well as worsening pixel-level 6050–8820 Å composite-spectrum residuals.
- **What static spectroscopy + colors DO NOT strongly constrain:** Low-mass-ratio companions in **$q = 0.31\text{–}0.45$** add only $\Delta M_{K_s} \approx -0.08$ to $-0.17\ \mathrm{mag}$ and $\sim 3\text{–}12\%$ red-optical flux, which directly competes with $\sim 0.05\text{–}0.10\ \mathrm{dex}$ metallicity freedom and empirical single-star scatter (confirmed directly by real pixel-level spectral twins existing down to $M_{K_s} = 7.04$, $0.28\ \mathrm{mag}$ fainter than EPIC 211904757). In this regime, static data provide only a modest $\sim 2.5\text{–}5\times$ preference for a single star.
- **Recommendation for combination with independent constraints (imaging, astrometry, RVs):** Use the **Conservative Sensitivity Variant** (`lr_conservative` in `results/lr_vs_q.csv`). It replaces the Gaussian tail with a heavy-tailed Multivariate Student-$t$ ($\nu = 8$), uses the zero-astrometry-cut EM single-star ridge (Model A), inflates empirical covariance by $1.20\times$ with explicit age/radius ($\sigma_{M_K}=0.08\ \mathrm{mag}$) and photometric/metallicity floors, uses DR3/DR4 midpoint photometry, allows $A_V \in [0, 0.15]\ \mathrm{mag}$, broadens the metallicity prior to $\mathcal{N}(-0.05, 0.30^2)$, and adopts a Chabrier IMF prior. Crucially, its high-$q$ floor ($LR \approx 0.021\text{–}0.025$) matches what finite empirical control samples ($0/120$ real co-added binaries at $q \ge 0.50$) can certify without Gaussian tail extrapolation.

| Mass Ratio $q$ | Nominal $LR(q)$ | Nominal $\ln LR$ | **Conservative $LR(q)$ (Rec.)** | Conservative $\ln LR$ | $M_1(q)$ ($M_\odot$, nom) | Required $[\mathrm{Fe/H}]$ (nom) | Real Co-Added Binaries $\le$ Target (nom / con) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| **0.00** | **1.0000** | $+0.000$ | **1.0000** | $+0.000$ | 0.323 | $-0.214 \pm 0.049$ | — |
| **0.31** | 0.2847 | $-1.256$ | **0.3413** | $-1.075$ | 0.311 | $-0.265 \pm 0.049$ | 8.8% (7/80) / 1.2% (1/80) |
| **0.40** | 0.1984 | $-1.618$ | **0.2274** | $-1.481$ | 0.301 | $-0.312 \pm 0.049$ | 1.2% (1/80) / 1.2% (1/80) |
| **0.50** | 0.0599 | $-2.814$ | **0.0827** | $-2.493$ | 0.289 | $-0.350 \pm 0.049$ | 0.0% (0/80) / 0.0% (0/80) |
| **0.60** | 0.0154 | $-4.175$ | **0.0409** | $-3.196$ | 0.277 | $-0.382 \pm 0.049$ | 0.0% (0/80) / 0.0% (0/80) |
| **0.70** | 0.0047 | $-5.364$ | **0.0303** | $-3.495$ | 0.264 | $-0.394 \pm 0.049$ | 0.0% (0/80) / 0.0% (0/80) |
| **0.80** | 0.0012 | $-6.732$ | **0.0245** | $-3.707$ | 0.252 | $-0.397 \pm 0.049$ | 0.0% (0/80) / 0.0% (0/80) |
| **0.90** | 0.0004 | $-7.912$ | **0.0215** | $-3.841$ | 0.239 | $-0.403 \pm 0.049$ | 0.0% (0/80) / 0.0% (0/80) |
| **1.00** | 0.0003 | $-8.180$ | **0.0215** | $-3.840$ | 0.227 | $-0.405 \pm 0.049$ | 0.0% (0/80) / 0.0% (0/80) |

*Flat-$q$-averaged mean likelihood ratio across the TRICERATOPS STP hazard window $q \in [0.31, 1.00]$ (for reference only; full integration should weight by the TRICERATOPS $q$-distribution):* **Nominal $\overline{LR} = 0.054$ ($18.6\times$ suppression)**; **Conservative $\overline{LR} = 0.081$ ($12.4\times$ suppression)**, breaking down into $4.9\times$ over $[0.31, 0.50]$, $23.3\times$ over $[0.50, 0.75]$, and $43.8\times$ over $[0.75, 1.00]$.

---

## 2. Independent Calibration of LAMOST $T_{\rm eff}$, Metallicity, Age/Activity, and Extinction

1. **LAMOST $T_{\rm eff}$ and $[\mathrm{M/H}]$ vs High-Resolution NIR Standards (`02_calibrate_teff_feh_ext.py`):**
   - Crossmatching LAMOST DR12 `mstellar` against **Birky et al. (2020)** (APOGEE M dwarfs anchored to Mann+15; $N = 616$ in $3300\text{–}3700\ \mathrm{K}$, $174$ within $100\ \mathrm{pc}$) gives $\mathrm{median}(T_{\rm eff,LAM} - T_{\rm eff,B20}) = +10\text{ to }+23\ \mathrm{K}$ with $\mathrm{MAD} = 62\text{–}70\ \mathrm{K}$. Thus EPIC 211904757's 4-visit weighted LAMOST $T_{\rm eff} = 3495\ \mathrm{K}$ corresponds to $3475\text{–}3485 \pm 75\ \mathrm{K}$ on the Mann+15 bolometric scale.
   - Across both Birky+20 ($N = 616$) and **Terrien et al. (2015)** IRTF/SpeX $K$-band standards ($N = 86$), raw LAMOST `m_h` has a systematic offset of $-0.07\ \mathrm{dex}$ and substantial empirical noise ($\mathrm{RMS} \approx 0.13\text{–}0.17\ \mathrm{dex}$). Forward regression of LAMOST `m_h` on true Birky+20 $[\mathrm{Fe/H}]$ at fixed $M_{K_s}$ ($N = 112$ clean singles) yields a unit slope ($0.94 \pm 0.09$, intercept $+0.024$, $\mathrm{RMS} = 0.130\ \mathrm{dex}$), showing that raw LAMOST `m_h` is an unbiased-slope but noisy observable—which our forward model explicitly treats as a noisy observable of latent $[\mathrm{Fe/H}]$ rather than a fixed input.
   - The apparent tension between LAMOST `m_h = -0.24` and catalog `zeta = 1.046` resolves completely: in LAMOST DR12's dM2 pipeline, the median `zeta` is $1.074$ (so $1.046$ is at the 34th percentile, mildly subsolar), and direct measurement on our co-added rest-frame FITS spectrum using Lépine et al. (2013) gives $\zeta = 0.987$.
   - Crucially, at $M_{K_s} = 6.761$ ($q = 0$), **all seven independent observables** ($BP - RP$, $G - K_s$, $J - K_s$, $\mathrm{TiO5}$, $\mathrm{CaH2}$, $T_{\rm eff}$, and `m_h`) deviate from the solar-metallicity single-star ridge in exact proportion to their Birky+20 metallicity slopes, each independently yielding $[\mathrm{Fe/H}] \in [-0.26, -0.17]\ \mathrm{dex}$ (consensus $-0.22 \pm 0.04\ \mathrm{dex}$).

2. **Age / Pre-Main-Sequence Activity Check:**
   - Direct measurement on all four LAMOST DR12 FITS visits (`627806052`, `714406052`, `980002189`, `995602189`) shows **$\mathrm{H}\alpha$ consistently in absorption** ($\mathrm{EW}_{\rm em} = -0.33$ to $-0.50\ \text{\AA}$; Gaia DR4 ESP-ELS confirms inactive $\mathrm{H}\alpha$ probability $0.034$) and a strong dwarf $\mathrm{Na\ I}$ 8183/8195 doublet ($\mathrm{Na} = 0.908\text{–}0.926$). This rules out a young pre-main-sequence inflated radius ($\lesssim 200\ \mathrm{Myr}$).

3. **Extinction Evaluation (Ruling Out Gaia DR4 GSP-Phot $A_V = 0.64$):**
   - Comparing EPIC 211904757 against $N = 81$ Local-Bubble ($d \le 55\ \mathrm{pc}$) LAMOST spectral twins matched purely on $\mathrm{TiO2/4/5}$ and $\mathrm{CaH2/3}$ gives $\Delta(BP - RP) = +0.0024 \pm 0.038\ \mathrm{mag}$ ($A_{V,\mathrm{emp}} = +0.006 \pm 0.09\ \mathrm{mag}$) and $\Delta(G - K_s) = -0.031 \pm 0.073\ \mathrm{mag}$.
   - This agrees completely with IRSA integrated Galactic reddening $E(B-V)_{\mathrm{S\&F}} = 0.0204$ ($A_V \le 0.063\ \mathrm{mag}$ total along the $b = +32.2^\circ$ sightline) and rejects Gaia DR4 GSP-Phot's degenerate $A_V = 0.638\ \mathrm{mag}$ ($A_G = 0.452\ \mathrm{mag}$) by $>6\sigma$. Even in our adversarial sensitivity test allowing $A_V \in [0, 0.65]\ \mathrm{mag}$, the data self-constrain $A_V \approx 0.03\ \mathrm{mag}$ and $LR(q)$ barely changes.

---

## 3. Model-Free Empirical Spectral-Twin Evidence & Composite Spectrum Check

![Empirical CMD and Top 35 Pixel-Level LAMOST Spectral Twins](figures/fig1_cmd_and_twins.png)

1. **Direct Pixel-Level LAMOST Spectral Twins (`03_spectral_twins.py`):**
   - We selected 70 unbiased nearby ($d \le 75\ \mathrm{pc}$) candidate twins purely on LAMOST spectral indices (zero cuts on $M_G$, $M_{K_s}$, $BP - RP$, `RUWE`, or `NSS`), downloaded their DR12 FITS spectra, removed smooth 3rd-order continuum ratios (eliminating LAMOST's $\pm 8\%$ broad dichroic flux-calibration drift), and ranked them by continuum-normalized 6050–8820 Å MAD against EPIC 211904757's co-added S/N $\approx 230$ spectrum.
   - Among the **top 30 pixel-level twins** ($\mathrm{MAD} \le 1.14\%$), EPIC 211904757 ($M_{K_s} = 6.759$) lies at the **83.3rd faint percentile** ($+0.18\ \mathrm{mag}$ fainter than the full-twin median $6.579$, $+0.16\ \mathrm{mag}$ fainter than the low-RUWE/NSS=0 twin median $6.602$, and $+0.56\ \mathrm{mag}$ fainter than the high-RUWE/NSS binary twin median $6.200$).
   - **Honest empirical limit check:** Two genuine low-RUWE spectral twins (`obsid=962404085` and `769511088`, $\mathrm{MAD} = 0.91\text{–}0.92\%$, `m_h = -0.30` to `-0.31`) sit at $M_{K_s} = 7.035\text{–}7.036$ ($0.28\ \mathrm{mag}$ fainter than EPIC 211904757). A primary like these stars plus a $q \approx 0.45\text{–}0.55$ companion ($\Delta M_{K_s} \approx -0.20$ to $-0.28\ \mathrm{mag}$) lands near $M_{K_s} = 6.76$. Conversely, an equal-mass twin ($q = 1$) requires $M_{K,1} = 7.51$, $0.48\ \mathrm{mag}$ fainter than the faintest star in the entire 50-twin pool.

2. **Independent Pixel-Level Composite Spectrum Synthesis (`05_likelihood_and_sensitivity.py`):**
   - Using 76 downloaded empirical single-star LAMOST FITS templates spanning $M_{K_s} = 5.20\text{–}9.30$, we physically co-added all same-metallicity ($|\Delta m_h| \le 0.15$) template pairs whose combined $M_{K_s}$ matches EPIC 211904757 within $\pm 0.12\ \mathrm{mag}$, weighting by $10^{-0.4 M_{RP}}$:
     - Single templates ($q = 0$): best 6050–8820 Å $\mathrm{MAD} = 0.91\%$ ($\Delta(BP-RP) = +0.003$).
     - Composite pairs $q \in [0.30, 0.55]$ ($N=23$): best $\mathrm{MAD} = 1.33\%$ ($\Delta(BP-RP) = +0.060$, median $+0.176$).
     - Composite pairs $q \in [0.55, 0.80]$ ($N=20$): best $\mathrm{MAD} = 1.45\%$ ($\Delta(BP-RP) = +0.085$, median $+0.329$).
     - Composite pairs $q \in [0.80, 1.00]$ ($N=28$): best $\mathrm{MAD} = 1.84\%$ ($\Delta(BP-RP) = +0.135$, median $+0.353$).

---

## 4. Empirical Forward Model, Mass–Luminosity–Metallicity Competition & Sensitivity Suite

![Likelihood Ratio Sensitivity Suite and Mass-Metallicity Competition](figures/fig2_lr_vs_q_sensitivity.png)

1. **Unbiased Single-Star Manifold (`04_binary_forward_model.py`):**
   - To eliminate Malmquist bias (which we detected at $d = 70\text{–}100\ \mathrm{pc}$ as a $0.10\ \mathrm{mag}$ brightening near the apparent $G_{\lim}$ cut), we restricted ridge fitting to the $0.5\ \mathrm{mag}$ volume-complete subsample ($N = 11{,}185$).
   - We extracted the single-star ridge $f_0(M_{K_s})$ across $M_{K_s} \in [5.17, 9.09]$ via 2-component EM mixture modeling (separating the tight single core from the one-sided redder/cooler unresolved-binary tail at fixed $M_{K_s}$) using shape-preserving `PchipInterpolator` splines. **Model A** (zero Gaia astrometry cuts) and **Model B** (`RUWE<1.18`, `NSS=0`, `IPD=0` + EM) agree to $+0.021\ \mathrm{mag}$ in $BP-RP$, $+0.034\ \mathrm{mag}$ in $G-K_s$, $-0.0055$ in $\mathrm{TiO5}$, and $-9\ \mathrm{K}$ in $T_{\rm eff}$ at $M_{K_s}=6.76$.
   - Unattenuated metallicity slopes $\partial \mathbf{y}/\partial [\mathrm{Fe/H}]$ (corrected for APOGEE's $0.06\ \mathrm{dex}$ measurement variance) and the **full $12 \times 12$ empirical residual covariance matrix $\Sigma_{\rm emp}$** across $(BP-RP, G-K_s, J-K_s, H-K_s, W1-W2, \mathrm{TiO2}, \mathrm{TiO4}, \mathrm{TiO5}, \mathrm{CaH2}, \mathrm{CaH3}, \mathrm{Na}, m_h)$ were measured on $N = 107$ Birky+20 clean singles. Accounting for off-diagonal correlations (e.g., $r(BP-RP, G-K) = +0.90$, $r(\mathrm{TiO5}, \mathrm{TiO4}) = +0.84$, $r(BP-RP, m_h) = +0.60$) prevents double-counting correlated photometric, spectroscopic, and calibration scatter.
   - Component masses map to $M_{K,1}, M_{K,2}$ via Mann et al. (2019) Table 6 (with $[\mathrm{Fe/H}]$ dependence); photometric fluxes sum linearly in all 8 bands with Wang & Chen (2019) extinction; spectroscopic indices weight by $10^{-0.4 M_{RP}}$ (verified to agree with pixel-level FITS template co-addition to $0.001\text{–}0.003$).

2. **Adversarial Sensitivity & Ablation Table (`05_likelihood_and_sensitivity.py`):**

| Variant | $q=0.31$ | $q=0.40$ | $q=0.50$ | $q=0.60$ | $q=0.70$ | $q=0.80$ | $q=0.90$ | $q=1.00$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `nominal` (Model B, DR3, Disk $Z$, $A_V\le0.08$) | 0.285 | 0.198 | 0.060 | 0.015 | 0.005 | 0.001 | 0.0004 | 0.0003 |
| `no_astrom_ridge_A` (Zero-astrometry EM ridge) | 0.261 | 0.167 | 0.047 | 0.014 | 0.007 | 0.005 | 0.003 | 0.003 |
| `flat_feh_prior` ($[\mathrm{Fe/H}] \sim U[-0.75, +0.40]$) | 0.351 | 0.312 | 0.119 | 0.038 | 0.013 | 0.003 | 0.001 | 0.001 |
| `wide_extinction_Av025` ($A_V \in [0, 0.25]$) | 0.254 | 0.179 | 0.054 | 0.014 | 0.004 | 0.001 | 0.0004 | 0.0003 |
| `dr4_photometry` (Gaia DR4 $+0.014$ redder $BP-RP$) | 0.436 | 0.292 | 0.089 | 0.025 | 0.006 | 0.001 | 0.0004 | 0.0003 |
| `no_lamost_mh` (Drop LAMOST `m_h` entirely) | 0.303 | 0.229 | 0.075 | 0.022 | 0.008 | 0.003 | 0.001 | 0.001 |
| `photometry_only` (Drop ALL LAMOST spectroscopy) | 0.390 | 0.307 | 0.160 | 0.082 | 0.034 | 0.013 | 0.007 | 0.007 |
| `spec_plus_NIR_only` (Drop optical $BP-RP, G-K$) | 0.492 | 0.321 | 0.141 | 0.079 | 0.068 | 0.061 | 0.036 | 0.028 |
| `mh_offset_minus015` ($-0.15\ \mathrm{dex}$ sys shift on `m_h`) | 0.417 | 0.365 | 0.130 | 0.044 | 0.016 | 0.006 | 0.002 | 0.002 |
| `age_inflation_010mag` ($\sigma_{M_K,\mathrm{age}}=0.10\ \mathrm{mag}$) | 0.313 | 0.225 | 0.083 | 0.034 | 0.015 | 0.005 | 0.002 | 0.001 |
| `chabrier_imf` (Chabrier IMF prior on $M_1$) | 0.298 | 0.216 | 0.068 | 0.018 | 0.006 | 0.002 | 0.001 | 0.0004 |
| **`conservative` (Recommended combined variant)** | **0.341** | **0.227** | **0.083** | **0.041** | **0.030** | **0.025** | **0.021** | **0.021** |

Notice how **both** broadband photometry alone (`photometry_only`: $LR(0.8\text{–}1.0) = 0.007\text{–}0.013$) and LAMOST spectroscopy + NIR alone (`spec_plus_NIR_only`: $LR(0.8\text{–}1.0) = 0.028\text{–}0.061$) independently disfavor high-$q$ companions—the constraint does not hinge on a single fragile observable or prior.

---

## 5. Empirical Calibration with Held-Out Singles, Real Co-Added Doubles & Gaia NSS Binaries

![Empirical Validation and Calibration on Control Cohorts](figures/fig3_validation_calibration.png)

Running the exact same inference pipeline (`06_validate_and_calibrate.py`) on four independent empirical control cohorts in EPIC 211904757's mass/color regime validates calibration:

1. **Held-out single stars ($N = 150$ general, $N = 80$ metal-poor `m_h < -0.15`):**
   - Median single-star $\chi^2(q=0) = 4.93$ (metal-poor: $4.74$), matching EPIC 211904757 ($4.48$).
   - The Bayes-factor calibration check $\mathbb{E}_{H_0}[LR(q)]$ sits near $0.5\text{–}1.08$, and EPIC 211904757 falls squarely at the **41st–69th percentile** of real single stars across $q = 0.40\text{–}1.00$ (both nominal and conservative).
2. **Real empirical co-added synthetic binaries ($N = 80$ per $q$, plus $N = 40$ per $q$ strictly metal-poor `m_h <= -0.18`):**
   - Built by physically flux-adding real same-metallicity pairs of nearby single-core Gaia+2MASS+WISE+LAMOST stars summing to $M_{K_s} \approx 6.76$.
   - At $q = 0.31$: $7/80$ ($8.8\%$) nominal and $1/80$ ($1.2\%$) conservative score $\le$ EPIC 211904757 (empirical KDE $LR = 0.33\text{–}0.41$, matching model $0.28\text{–}0.34$).
   - At $q = 0.40$: $1/80$ ($1.2\%$) score $\le$ EPIC 211904757.
   - Across **$q \in \{0.50, 0.60, 0.70, 0.80, 0.90, 1.00\}$**, **0/80 general** and **0/40 strictly metal-poor** co-added empirical binaries score as low as EPIC 211904757 (medians $LR_{\rm nom} = 9.4 \to 358$, $LR_{\rm con} = 7.4 \to 57$).
3. **Real independently confirmed Gaia DR3 `non_single_star > 0` binaries ($N = 142$ in $M_{K_s} \in [5.8, 7.3]$, $BP-RP \in [2.1, 2.8]$):**
   - $73.2\%$ (nominal) / $66.2\%$ (conservative) are positively identified as binaries ($\max_q LR(q) > 1$) from static colors + LAMOST alone, with median $\chi^2(q=0) = 13.18$ (vs $4.48$ for EPIC 211904757). The $\sim 12\text{–}21\%$ of Gaia NSS binaries scoring $\le$ EPIC 211904757 are consistent with the expected low-$q$ ($q \lesssim 0.3$) astrometric/SB1 or faint white-dwarf companion tail of Gaia NSS.

---

## 6. Limitations & Caveats

1. **Weak sensitivity at $q = 0.31\text{–}0.45$:** Static SED + low-resolution optical spectroscopy cannot strongly rule out $M_2 \approx 0.10\text{–}0.14\,M_\odot$ companions ($LR_{\rm con} = 0.34\text{–}0.14$); independent high-resolution imaging, RVs, or transit-shape constraints are required in this corner.
2. **Non-Gaussian tail floor & finite calibration sample:** Our empirical covariance $\Sigma_{\rm emp}$ is estimated from $N = 107$ Birky+20 clean singles, and our co-added binary tests sample $N = 80\text{–}120$ pairs per $q$. Consequently, Gaussian nominal $LR < 10^{-3}$ at $q \ge 0.85$ relies on parametric tail extrapolation and should **not** be multiplied blindly into an FPP budget; the conservative Student-$t$ variant ($LR \ge 0.021$) is explicitly designed to cap tail claims at what finite empirical controls support.
3. **Linear $[\mathrm{Fe/H}]$ extrapolation below $-0.5\ \mathrm{dex}$ and $[\alpha/\mathrm{Fe}]$:** Our Birky+20 calibrators span $[\mathrm{Fe/H}] \in [-0.7, +0.4]$ (primarily thin/thick disk). Extreme halo subdwarfs ($[\mathrm{Fe/H}] < -0.6$) have nonlinear $\mathrm{TiO/CaH}$ behavior, though EPIC 211904757's $\zeta = 0.99\text{–}1.04$, $J-K_s = 0.789$, and disk kinematics/spectrum firmly rule out a halo subdwarf.
4. **White-dwarf or brown-dwarf companions ($q < 0.25$):** Not modeled here (and below the TRICERATOPS stellar STP hazard window $q = 0.31\text{–}1.0$); note a hot/warm WD would add blue flux (ruled out by SDSS $u = 19.22$ and LAMOST blue spectrum), while a cool old WD or brown dwarf is undetectable in static optical/NIR colors.
5. **Unusual starspot / magnetic inflation:** While H$\alpha$ absorption rules out youth, a hypothetical heavily spotted mature binary could slightly redden optical colors; this actually shifts a binary *redder* (away from EPIC 211904757, making binaries easier to rule out), whereas an anomalously *unspotted/hot* metal-poor binary would mimic slightly lower metallicity and is already captured by our inflated covariance and `age_inflation_010mag` / `conservative` sensitivity variants.

---

## 7. Artifact & Script Inventory (all inside `./sed211/`)

- **Scripts:** `01_acquire_data.py`, `02_calibrate_teff_feh_ext.py`, `03_spectral_twins.py`, `04_binary_forward_model.py`, `05_likelihood_and_sensitivity.py`, `06_validate_and_calibrate.py`, `07_make_figures_and_provenance.py`
- **Primary Outputs:** `results/lr_vs_q.csv` (nominal & conservative $LR(q)$), `results/lr_vs_q_all_variants.csv` (all 15 variants), `results/validation_calibration.csv`, `results/step2_calibration.json`, `results/step3_spectral_twins.json`, `results/step4_model_diagnostics.json`, `results/step5_summary.json`, `results/step6_validation.json`
- **Figures:** `figures/fig1_cmd_and_twins.png`, `figures/fig2_lr_vs_q_sensitivity.png`, `figures/fig3_validation_calibration.png`
- **Provenance:** `provenance.json` (SHA-256 hashes of read-only inputs, frozen clock verification, all archival TAP/VizieR/FITS query logs, and all outputs; total footprint $\approx 29.3\ \mathrm{MiB}$, disk free $>14\ \mathrm{GiB}$).
