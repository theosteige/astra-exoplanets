# Independent Physically Calibrated K2 Pixel Photometry and Transit Shape Characterization for EPIC 211904757

- **Target:** EPIC 211904757 (TIC 175264879, Gaia DR4 660995883467817472; $K_p = 14.058$, $G = 14.660$, $T_{\mathrm{eff}} = 3522\text{ K}$, $d = 79.1\text{ pc}$)
- **Signal characterized:** $T_0 = 2308.504583\text{ BKJD}$, $P = 26.67152436\text{ d}$ across K2 Campaigns 5, 16, and 18 (8 cycles: $j \in \{0, 1, 2, 36, 37, 38, 42, 43\}$).
- **Masked contaminating signal:** Separate `FORMER` 3-event dip at BKJD $2318.311$, $3301.962$, and $3453.293$ ($\pm 0.50\text{ d}$ masked from all training and control windows).
- **Epistemic scope:** Strictly retrospective characterization on previously archived K2 long-cadence target pixel files (`C5`, `C16`, `C18`). This work makes **no** independent re-detection claim, **no** planet validation claim, uses **no** new observations, and does **not** rerun FPP or tune any choice on target depth, shape, or FPP.

---

## 1. Pre-Registered Blinding & Integrity Chain

Before inspecting a single pixel or flux value inside any of the 8 target event windows, the full methodology was frozen in `PLAN.md` and hashed:

- `PLAN.md` SHA-256: `5263ac3df03ebbfa1f668380f0e09f963e1945d40a446fafaa047ebc04a0f453` (locked `2026-12-14T02:58:29Z`).
- All pipeline development, hyperparameter tuning, control evaluation, pixel-level $\pm 1000\text{ ppm}$ injection tests, and error/covariance calibrations ran under a hard programmatic guard (`allow_unblind=False`) that immediately replaced all pixels within $\pm 0.50\text{ d}$ of the 8 target events with `NaN` in memory.
- Each campaign was split into alternating contiguous 4.0-day **Calibration (`Cal`, even blocks)** and **Verification (`Ver`, odd blocks)** partitions (`144` guarded `Cal` control windows, `134` strictly disjoint guarded `Ver` control windows; centers $\ge 0.80\text{ d}$ from all 8 target and 3 `FORMER` events). All models were evaluated strictly **leave-block-out** (with $\pm 0.35\text{ d}$ buffers around each held-out block).
- The winning pipeline and `Cal`-derived noise/covariance model were frozen in `PIPELINE_LOCK.json` (SHA-256 `4b0c143b29ffee8b...`, verified at runtime before unblinding).

---

## 2. Physical Calibration, Noise Budget, and Where Precision Fails

From the C5/C16/C18 TPF headers (`NUM_FRM=270`, `INT_TIME=6.01980 s`, `FRAMETIM=6.53875 s`, `TIMEDEL=0.02043360 d`, `GAIN=113.99/112.82/113.99 e-/ADU`, `READNOIS=85.47/86.70/85.47 e-/frame`):

1. **First-principles per-pixel variance:** Target+sky shot noise ($t_{\mathrm{int}} = 1625.35\text{ s}$, collecting $\sim 2.9\times 10^7\text{ e}^-$ across the stamp; pure target shot floor $\sim 185\text{ ppm}$), read noise ($270\,\sigma_{\mathrm{read}}^2/t_{\mathrm{int}}^2$), ADC quantization noise, and background uncertainty yield a physical floor of `241–245 ppm` (optimal pixel-weighted) and `245–253 ppm` (mission SAP). MAST `FLUX_ERR` is $\sim 6\%$ higher (`253–266 ppm`) due to collateral/smear calibration terms; we conservatively adopt $\sigma_{\mathrm{cal},p}^2 = \max(\sigma_{\mathrm{phys},p}^2, \mathrm{FLUX\_ERR}_p^2)$ per pixel.
2. **Independent local sky offset:** Outer low-PRF stamp pixels (`PRF < 1e-3`, 22–36 pixels per campaign) reveal a real smooth residual background offset above MAST `FLUX_BKG` of `+7.76 / +3.18 / +1.93 e-/s/pix` (C5/C16/C18). Subtracting a **per-cadence** outer-pixel median adds `235–620 ppm` of pure sky read noise, whereas a **smooth** 2-day rolling median (`sky_smooth`) removes the offset with $<0.06\text{ e}^-/\text{s}/\text{pix}$ ($\sim 25\text{ ppm}$) uncertainty.
3. **Exposure integration smear:** Exact 270-frame comb integration (`270` active `6.02 s` frames spaced by `6.54 s`) agrees with uniform `TIMEDEL = 0.02043360 d` Gauss-Legendre integration (`gl15`, matching TRICERATOPS `nsamples=20`) to `<0.59 ppm` at $\tau=0.05$ and `<0.15 ppm` at $\tau=0.20$ for a `1000 ppm` transit.
4. **Gaia DR4 neighbor dilution:** Nearest resolved star `660995879171405952` ($16.1''$ SE, $\Delta G = 3.16\text{ mag}$) contributes at most `0.00008` (`<80 ppm` of total flux) in our winning `HORNE-8` weights (`fluxratio_target > 0.99992`) and `<0.00018` in SAP apertures.
5. **Documented precision failures (from blinded `Cal`/`Ver` diagnostics):**
   - **Static 2011 Kepler PRF fitting (`PRF-uPLD`, `wMAD=587 ppm`, `dMAD=635 ppm`):** Although the archived Kepler 2011265 PRF correlates at `r = 0.998` with the median stamp, $1\text{--}2\%$ focus/intra-pixel QE mismatch at $3\times 10^7\text{ e}^-$ produces $\chi^2_{\mathrm{red}} \approx 1500\text{--}3300$ and $\sim 0.01\text{--}0.02\text{ pix}$ roll-coupled centroid jitter, degrading photometry by $>2\times$.
   - **Fixed-`POS_CORR` pixel profile likelihood (`PIX-PL` without flux conservation):** Because unequal pixel weights break first-order flux conservation across adjacent pixels, a `0.01 pix` `POS_CORR` error creates `1900–4400 ppm` scatter unless paired with sub-millipixel flux-invariant pixel ratios.
   - **Standardized-variance PLD (`P1/std(P1)`):** Dividing faint outer pixel fractions by their standard deviation amplifies outer-pixel read noise by $\sim 20\times$, inflating `wMAD` by `~80–120 ppm`. Switching to **unstandardized** flux-invariant normalized pixel fractions $p_{i,k} = (Y_{i,k} - B_{\mathrm{sm},i}) / \sum_q (Y_{i,q} - B_{\mathrm{sm},i})$ on the top-8 bright core pixels (`HORNE_uPLD_8_k8`) with physically scaled ridge penalties ($\sigma_1=0.20, \sigma_2=1.0, \sigma_3=3.0$, time interaction $\sigma_{t1}=0.05$) marginalized over a `celerite2` Matérn-3/2 GP ($\rho = 3.0\text{ d}$) immediately eliminated the noise amplification.
   - **Zero-PLD pure pointing calibration (`SAP_POS_mission_noPLD`):** Cleanly recovers C5 and C18 (`dMAD ~ 280–340 ppm`), but struggles on C16's 1.16-pixel roll excursions (`Q95 = 925 ppm`, C16 red noise `500 ppm`).

---

## 3. Blinded Verification Results & Transit-Leakage Audit

On the strictly disjoint `Ver` split (134 guarded windows; pixel-level $\pm 1000\text{ ppm}$ injections scaled to the smooth empirical stellar image at real pointing and real stellar variability):

| Candidate (`Ver` split) | Family | Wing MAD (ppm) | Depth MAD (ppm) | Q95 (ppm) | $\eta_-$ (dim) | $\eta_+$ (bright) | $\sigma_{8\text{ev,eff}}$ (ppm) | Gate |
|---|---|---:|---:|---:|---:|---:|---:|:---:|
| **`HORNE_uPLD_8_k8` (Primary)** | Optimal Horne + uPLD + GP | **293.6** | **246.1** | **525.8** | **0.995** | **0.996** | **77.5** | **PASS** |
| `HORNE_uPLD_10_k8` | Optimal Horne + uPLD + GP | 300.7 | 241.7 | 514.9 | 0.997 | 0.996 | 80.8 | PASS |
| **`SAP_uPLD_top8_k8` (SAP Companion)** | 8-pix SAP + uPLD + GP | **295.9** | **249.2** | **503.8** | **1.002** | **1.002** | **82.7** | **PASS** |
| `SOFT_uPLD_12_k8` | Soft-tapered + uPLD + GP | 308.0 | 248.3 | 538.9 | 0.999 | 1.001 | 83.6 | PASS |
| `SAP_uPLD_m_k8` | Mission SAP + uPLD + GP | 296.0 | 253.8 | 517.5 | 1.001 | 1.002 | 87.1 | PASS |
| **`SAP_POS_mission_noPLD` (Zero-PLD)** | Mission SAP + POS_CORR + GP | **347.7** | **314.1** | **924.5** | **0.999** | **1.001** | **92.7** | **PASS** |
| `PRF_uPLD_k10` | Static 2011 PRF + uPLD + GP | 586.7 | 634.9 | 3894.8 | 0.997 | 1.006 | 248.8 | PASS |
| *`EVEREST_FCOR_ref` (external ref)* | *Archive EVEREST v2* | *265.7* | *200.6* | *467.8* | *—* | *—* | *70.1* | *ref* |

- **Zero transit leakage confirmed:** For `HORNE_uPLD_8_k8`, pixel-level dimming and brightening transfer factors are $\eta_- = 0.995$ and $\eta_+ = 0.996$ ($0.4\text{--}0.5\%$ attenuation, $0.1\%$ sign asymmetry). End-to-end 8-event shape-fidelity injections on `Ver` recovered `+1023 ± 117 ppm` (U-box $\tau=0.08$), `+1040 ± 92 ppm` (Mid $\tau=0.20$), `+893 ± 187 ppm` (V-shape $\tau=0.48$, $\hat{\tau}=0.46$), `-1019 ± 50 ppm` (brightening), and `-47 ± 195 ppm` (null).
- **Noise & covariance calibration audit (`Cal` -> `Ver`):** For `HORNE_uPLD_8_k8`, formal per-exposure errors are `248 / 252 / 250 ppm` (including `~23 ppm` within-window systematics parameter uncertainty); `Cal` MLE adds excess white/red noise (`C5: w_ex=233 ppm, inf=1.091`; `C16: w_ex=241 ppm, inf=1.000`; `C18: w_ex=53 ppm, red=284 ppm, ell=0.022 d, inf=1.000`). Audited frozen on `Ver`, standardized depth dispersion is `MAD = 0.59 / 1.11 / 0.86` and `Q68 = 0.65 / 1.04 / 0.71` — empirically conservative with zero underdispersion. The residual $\sim 28\text{ ppm}$ wing-MAD gap to EVEREST FCOR (`294` vs `266 ppm`) reflects our strictly single-star extraction (no channel-wide CBVs from other stars).

![Blinded benchmark and leakage audit](figures/fig1_blind_benchmark.png)

---

## 4. Unblinded 8-Event Photometry & Native TRICERATOPS Deliverables

All 8 target events were extracted strictly with $\pm 0.40\text{ d}$ target and $\pm 0.50\text{ d}$ `FORMER` training exclusions, preserving all viable cadences including adverse Cycle 0 (near spacecraft reset; 1 fatal cadence `quality=1081376` missing near center) and Cycle 1 (flagged `bit2048` impulsive flare in right wing):

| Reduction | All 8 events (ppm) | Drop C5-0 (ppm) | Drop C5-0&1 (ppm) | Inter-event $\chi^2_{\mathrm{red}}$ | Even $-$ Odd ($\sigma$) | TRICERATOPS `flux_err_0` |
|---|---:|---:|---:|---:|---:|---:|
| **`HORNE_uPLD_8_k8` (Primary)** | **1026.6 ± 102.5** (SNR 10.0) | **1044.1 ± 106.5** | **1029.1 ± 115.2** | 0.54 | +0.91 | **400.0 ppm** |
| **`SAP_uPLD_top8_k8` (SAP Companion)** | **1013.3 ± 104.8** (SNR 9.7) | **1029.0 ± 108.8** | **1010.0 ± 117.7** | 0.60 | +1.00 | **408.9 ppm** |
| **`SAP_POS_mission_noPLD` (Zero-PLD)** | **985.1 ± 133.0** (SNR 7.4) | **1032.0 ± 141.8** | **1007.0 ± 163.9** | 0.48 | +0.48 | **583.7 ppm** |

Individual `HORNE_uPLD_8_k8` event depths (all positive): C5 cyc 0 `+804 ± 380` ($z=+2.12$, near reset), cyc 1 `+1132 ± 279` ($z=+4.06$, near impulse), cyc 2 `+914 ± 277` ($z=+3.30$); C16 cyc 36 `+1123 ± 271` ($z=+4.14$), cyc 37 `+860 ± 269` ($z=+3.20$), cyc 38 `+1265 ± 259` ($z=+4.89$); C18 cyc 42 `+1271 ± 315` ($z=+4.04$), cyc 43 `+684 ± 318` ($z=+2.15$). Full-window free-baseline GLS (`M1`) and protected-core baseline-propagated covariance (`M2`) agree within `0.1–3.8 ppm` across all 8 events.

**Native TRICERATOPS compatibility (`exports/`):**
- `triceratops_primary_horne_folded.csv` and `triceratops_companion_sap_folded.csv`: sorted `time_d` (days from mid-transit), `flux` (normalized around `1.0`), `flux_err` (per-exposure propagated), `flux_err_common` (conservative common scalar `400.0 ppm` / `408.9 ppm`), and explicit `near_reset`, `near_impulse`, `wing` flags.
- Pass `exptime=0.0204335982`, `nsamples=20`, `flux_err_0=4.00e-4` (matching full-covariance 8-event uncertainty), and `dilution_corrected=True` (known Gaia neighbor dilution `<8e-5`).
- Full covariance matrices (`triceratops_primary_horne_cov_full.csv`, `..._cov_core.csv`) and complete unclipped audit tables (`target_cadence_audit.csv`, `full_lc_primary_horne.csv.gz`) are provided for covariance-aware modeling.

---

## 5. Explicit Ingress/Egress Shape & Physical Distinguishability Evaluation

### 5.1 Model-Independent Trapezoid Shape Inference (Exact Block Covariance + K2 Smear)

| Dataset / Subset | $T_{14}$ (hours) | $\tau = T_{12}/T_{14}$ | $T_{12}$ (h) | $T_{23}$ (h) | Intrinsic Depth (ppm) | $\Delta\chi^2(\text{V}_{0.50} - \text{U}_{0.06})$ |
|---|---:|---:|---:|---:|---:|---:|
| **Primary HORNE All-8** | $1.484^{+0.285}_{-0.227}$ | $0.218^{+0.152}_{-0.134}$ | $0.325$ | $0.834$ | $1059 \pm 143$ | **+3.32** ($\Delta\chi^2_{\text{V}-\text{best}}=+3.45$) |
| Primary HORNE Drop C5-0 | $1.431^{+0.267}_{-0.201}$ | $0.220^{+0.155}_{-0.135}$ | $0.317$ | $0.796$ | $1068 \pm 151$ | **+3.62** |
| Primary HORNE Drop C5-0&1 | $1.390^{+0.273}_{-0.210}$ | $0.203^{+0.177}_{-0.125}$ | $0.281$ | $0.807$ | $1076 \pm 160$ | **+3.75** |
| Companion SAP All-8 | $1.471^{+0.285}_{-0.228}$ | $0.217^{+0.169}_{-0.137}$ | — | — | $1066 \pm 152$ | **+3.21** |
| TRICERATOPS scalar (`400 ppm`) | $1.496^{+0.310}_{-0.239}$ | $0.223^{+0.165}_{-0.137}$ | — | — | $1040 \pm 154$ | **+2.42** |

The posterior for $\tau$ spans nearly the full interval `[0.04, 0.45]` (95% CI), with only a mild `<1.9σ` preference ($\Delta\chi^2 = +2.4\text{ to }+3.8$) for a flat-bottomed trapezoid over a pure V-shape.

![Folded light curve and physical model comparison](figures/fig2_folded_transit_models.png)

### 5.2 Physical Limb-Darkened Hypotheses: Grazing Twins & Diluted Ultracool Hosts

All three astrophysical families naturally produce $T_{14} \approx 1.48\text{ h}$ and $\delta \approx 1000\text{ ppm}$ for an M2.5V primary ($\rho_\star \approx 5.5\text{--}11\text{ g cm}^{-3}$):

| Physical Hypothesis (All-8, exact limb darkening + K2 smear, $\chi^2_{\mathrm{null}}=212.73$, dof=165) | $\chi^2$ | $\Delta\chi^2$ vs H1a | Key Best-Fit Parameters |
|---|---:|---:|---|
| **H1a:** Central eccentric target planet ($b \le 0.5$) | **110.30** | **0.00** | $k=0.0296, b=0.19, v/v_{\mathrm{circ}}=2.29$ |
| **H1b:** Circular target planet ($e=0, \rho_\star \le 11$) | **110.44** | **+0.15** | $k=0.0357, b=0.884, \rho_\star=11.0\text{ g cm}^{-3}$ |
| **H3:** Deep diluted ultracool-host ($k_{\mathrm{UCD}}=0.25\text{--}0.95$) | **110.75** | **+0.45** (`+0.15` to `+3.04`) | $k=0.25$ (6.3% true, $f=1.4\%$), $\rho=94\text{ g cm}^{-3}$; $k=0.55$ (30%): $+1.93$; $k=0.75$ (56%): $+3.04$ |
| **H2b:** High-impact grazing twin (free dilution/$v_{\mathrm{scale}}$) | **112.11** | **+1.81** | $k=1.0, b=1.953, v_{\mathrm{scale}}=0.70$, dil $=0.50$ |
| **H2a:** Circular undiluted equal-mass grazing twin ($2P$) | **114.78** | **+4.48** (`+3.30` drop-0&1) | $k=1.0, b=1.949, \rho_\star=5.5\text{ g cm}^{-3}$, dil $=0.50$ |

### 5.3 Quantitative Distinguishability Power Verdict

Our exact noiseless Fisher/KL audit and 60-trial Monte Carlo power study on the exact 8-event K2 cadence grid and calibrated covariance establish the fundamental physical limit:

- **Unresolved deep diluted ultracool-hosts (H3) are NOT distinguishable by K2 shape alone:** After 29.4-min exposure smear, H3 differs from a target planet by at most `21–41 ppm`, yielding a noiseless expected $\Delta\chi^2 = \mathbf{0.036\text{--}0.079}$ (`0%` of MC trials exceed $\Delta\chi^2 > 4$). Even extreme $56\text{--}90\%$ true-depth UCD eclipses diluted $370\text{--}520\times$ incur only $\Delta\chi^2 \approx +3.0$.
- **Unresolved high-impact grazing twins (H2a/H2b) are NOT reliably distinguishable by K2 shape alone:** K2's 29.4-min integration across a `1.48 h` event (3.0 cadences) reduces the maximum H2a$-$H1a template difference from `~380 ppm` (instantaneous) to `~162–191 ppm` (smeared), yielding a noiseless expected $\Delta\chi^2 = \mathbf{0.78\text{--}0.93}$ ($<1\sigma$). In Monte Carlo realizations, a true central planet rejects a grazing twin at $\Delta\chi^2 > 4$ in only **8%** of trials (and a true grazing twin is misclassified as a planet in **22–30%** of trials). Moreover, allowing moderate eccentricity/dilution in a grazing twin (`H2b`) reduces the observed penalty on EPIC 211904757 to $\Delta\chi^2 = \mathbf{+1.81}$.
- **2-minute short-cadence counterfactual (same total photons):** Removing the 29.4-min smear increases noiseless H1a vs H2a $\Delta\chi^2$ by **$5.1\times$** (`0.93 -> 4.77`) and H1a vs H3 by **$19\times$** (`0.079 -> 1.47`), confirming that long-cadence integration smear combined with photon noise fundamentally limits shape-only discrimination here. Resolving these scenarios requires non-shape evidence (high-resolution imaging/AO contrast curves, multi-color transit spectrophotometry, short-cadence photometry, or radial velocities).

![Ingress/egress profile likelihood and distinguishability power](figures/fig3_shape_distinguishability.png)
