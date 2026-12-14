# Eccentric SB2 Twin Gaia DR4 RVS Spectral-Likelihood Diagnostic: EPIC 211904757 (TIC 175264879 / Gaia DR4 660995883467817472)

**Scope & Status:** Strictly a **diagnostic** spectroscopic follow-up within `./twin211/`. **Not a validation claim** and **not a new blind test**. No external downloads, no git operations, no subagents, and no unpermitted archives were accessed. Only previously opened workspace products (`./rvs211`, `./sed211/results/lr_vs_q.csv` for mass ranges only, `./shape211/exports`, `./astra-exoplanets/habitable-zone/reports/epic211904757/{physical,validation/twins}`, `./src/epic211_eclipse.py`, `env.sh`) were read.

**Ephemeris Anchor (8-Event K2 Sequence; Not the Unrelated 75 d Clock):**  
$T_0 = 2308.50458325\text{ BKJD}$ ($2457141.50458325\text{ BJD}_{\rm TDB}$), single-event spacing $P_1 = 26.67152436\text{ d}$, alternating-eclipse binary period $P_{\rm bin} = 2P_1 = 53.34304872\text{ d}$ (even K2 cycles $n \in \{0,2,36,38,42\}$; odd cycles $n \in \{1,37,43\}$). Physical posterior uncertainties (`physical/circular_draws.csv`, `speed_draws.csv`): $\sigma_{T_0} = 0.0036\text{ d}$, $\sigma_{P_1} = 1.05\times 10^{-4}\text{ d}$.

---

## 1. Original Raw TRICERATOPS Probabilities (Unmodified Reference)

Per diagnostic protocol, the **original raw TRICERATOPS marginal likelihoods** from `astra-exoplanets/habitable-zone/reports/epic211904757/validation/twins/*_eclipse.csv` (32 seeds $\times$ $N = 200{,}000$ draws each) remain explicitly visible and are **never** multiplied by spectral, geometric timing, or SED likelihood ratios:

| Variant | $\ln Z_{\rm TP}$ (raw) | $\ln Z_{\rm EB}$ (raw) | $\ln Z_{\rm EBx2P}$ (raw) | Raw $Z_{\rm EBx2P}/Z_{\rm TP}$ | Raw Rel. $P(\text{EBx2P})$ | `offset_model` $\le 60$ min frac | `offset_prior` $\le 60$ min frac |
|---|---:|---:|---:|---:|---:|---:|---:|
| `primary` | $-75.3292$ | $-107.4235$ | $-81.4390$ | $0.00222$ | $0.00222$ | $2.99 \times 10^{-5}$ | $3.21 \times 10^{-5}$ |
| `quad` | $-79.5964$ | $-112.8620$ | $-85.8000$ | $0.00202$ | $0.00202$ | $1.44 \times 10^{-5}$ | $1.74 \times 10^{-5}$ |
| `sff` | $-83.9230$ | $-109.9255$ | $-89.4470$ | $0.00399$ | $0.00397$ | $2.19 \times 10^{-4}$ | $3.24 \times 10^{-4}$ |
| `noise` | $-34.7085$ | $-51.8610$ | $-39.7565$ | $0.00642$ | $0.00638$ | $4.57 \times 10^{-3}$ | $4.37 \times 10^{-3}$ |
| `flat` | $-77.3559$ | $-107.4235$ | $-81.4390$ | $0.01686$ | $0.01658$ | $2.99 \times 10^{-5}$ | $3.21 \times 10^{-5}$ |
| `pdc` | $-153.2984$ | $-166.8806$ | $-157.2370$ | $0.01948$ | $0.01910$ | $1.69 \times 10^{-2}$ | $1.31 \times 10^{-2}$ |

**Diagnostic audit of TRICERATOPS `primary_draws.csv.gz` (top 1,600 `EBx2P` draws):**  
TRICERATOPS `lnZ_TEB` folds the light curve at $2P$ without enforcing that the secondary eclipse occurs near phase $0.5$. Consequently, its highest-likelihood `EBx2P` draws are strongly eccentric ($e \approx 0.32\text{–}0.81$) with $\omega$ near $0^\circ$ or $180^\circ$ and a **median alternate-eclipse timing offset of $18.3\text{ days}$** (`offset_model`, or $15.5\text{ days}$ under `offset_prior`). Evaluating the Gaia DR4 RVS spectral-only likelihood directly on those 1,600 raw TRICERATOPS draws (`R=11500`, free $\alpha$) yields:
- **All 1,600 raw draws (unfiltered, dominated by multi-day off-timing eccentric draws):** `model` convention weighted conditional $\overline{\ln\text{LR}}_{\rm spec} = -1.99$ ($\text{LR} = 0.136$), median $-2.16$, **max $+2.77$** ($38.2\%$ have $\ln\text{LR}_{\rm spec} > -1$); `prior` convention weighted $\overline{\ln\text{LR}}_{\rm spec} = -4.59$, max $+0.72$.
- **Subset with $|\Delta t_{\rm sec}| \le 60\text{ min}$ (31 `model` / 29 `prior` draws):** every timing-consistent draw is strongly disfavored by Gaia RVS, with $\ln\text{LR}_{\rm spec} \in [-5.91\text{ (median)}, -5.69\text{ (max)}]$ (`model`) and $[-5.90, -5.74]$ (`prior`).

---

## 2. Exact Eccentric Geometry: Timing Offsets & Dual-Grazing Constraints (Pure Geometry, Not Spectral Evidence)

For an eccentric binary with period $P_{\rm bin} = 53.34304872\text{ d}$, eccentricity $e$, and argument of periastron $\omega$, the exact geometric secondary-eclipse timing offset relative to $P_{\rm bin}/2$ (matching `src/epic211_eclipse.py:deltat`) is:
$$\Delta t_{\rm sec}(e, \omega) = P_{\rm bin}\left[\frac{(M(\tfrac{3\pi}{2} - \omega) - M(\tfrac{\pi}{2} - \omega)) \bmod 2\pi}{2\pi} - \frac{1}{2}\right]$$
where $M(f) = E(f) - e\sin E(f)$. Exact half-period spacing ($\Delta t_{\rm sec} = 0$) occurs strictly at $\omega = 90^\circ$ or $\omega = 270^\circ$ (apsidal line along the line of sight).

### 2.1 Empirical K2 8-Event Odd-Minus-Even Timing Constraint
Fitting the 181 retained K2 cadences across all 8 events (`shape211/exports/triceratops_primary_horne.csv` with its full $181\times 181$ error covariance `triceratops_primary_horne_cov_full.csv`, allowing free even/odd depths):
- **Planet trapezoid ($\tau = 0.20$, equal duration):** $\Delta t_{\rm odd-even} = -5.0\text{ min}$, $1\sigma = [-10.0, 0.0]$, $2\sigma = [-17.5, +5.0]$, $3\sigma = [-22.5, +12.5]\text{ min}$.
- **Grazing V-shape ($\tau = 0.50$, equal duration):** $\Delta t_{\rm odd-even} = -7.5\text{ min}$, $1\sigma = [-12.5, 0.0]$, $2\sigma = [-17.5, +5.0]$, $3\sigma = [-25.0, +12.5]\text{ min}$.
- **Grazing V-shape ($\tau = 0.50$, free even/odd durations):** $\Delta t_{\rm odd-even} = -10.0\text{ min}$, $1\sigma = [-12.5, 0.0]$, $2\sigma = [-20.0, +7.5]$, $3\sigma = [-37.5, +15.0]\text{ min}$ (`sap_companion` check: $-7.5\text{ min}$, $3\sigma = [-30.0, +17.5]\text{ min}$).

Thus the K2 8-event sequence constrains $|\Delta t_{\rm sec}| \lesssim 30\text{ min}$ ($3\sigma$, conservatively testing up to $60, 120, 240\text{ min}$).

### 2.2 Geometric Corridor Width and Dual-Grazing Impact-Parameter Vise
Along the timing-consistent corridor ($\omega \approx 90^\circ, 270^\circ$), the allowed angular half-width $\Delta\omega$ shrinks rapidly with $e$, while the **apastron-to-periastron impact-parameter ratio** $b_{\rm apa}/b_{\rm peri} = (1 + e|\sin\omega|)/(1 - e|\sin\omega|)$ diverges:

| Eccentricity $e$ | Half-width $\Delta\omega$ ($|\Delta t| \le 30$ m) | Half-width $\Delta\omega$ ($|\Delta t| \le 60$ m) | $b_{\rm apa}/b_{\rm peri}$ at $\omega=90^\circ$ | Min. Periastron Depth if Apastron $= 982$ ppm | Dual-Grazing Feasible? | $r_p/R_1$ ($0.227\,M_\odot$) |
|---:|---:|---:|---:|---:|---|---:|
| $0.000$ | $90.0^\circ$ | $90.0^\circ$ | $1.000$ | $982$ ppm | Yes | $175.5$ |
| $0.010$ | $3.51^\circ$ | $7.04^\circ$ | $1.020$ | $2{,}771$ ppm (ratio $2.8\times$) | Marginal | $173.7$ |
| $0.015$ | $2.34^\circ$ | $4.69^\circ$ | $1.030$ | $3{,}932$ ppm (ratio $4.0\times$) | No | $172.9$ |
| $0.030$ | $1.17^\circ$ | $2.34^\circ$ | $1.062$ | $8{,}455$ ppm (ratio $8.6\times$) | No | $170.2$ |
| $0.100$ | $0.34^\circ$ | $0.69^\circ$ | $1.222$ | $43{,}088$ ppm ($4.3\%$) | No | $158.0$ |
| $0.300$ | $0.11^\circ$ | $0.22^\circ$ | $1.857$ | $184{,}461$ ppm ($18.4\%$) | No | $122.8$ |
| $0.700$ | $0.030^\circ$ | $0.070^\circ$ | $5.667$ | $417{,}209$ ppm ($41.7\%$) | No | $52.7$ |
| $0.900$ | $0.010^\circ$ | $0.030^\circ$ | $19.00$ | $\sim 500{,}000$ ppm (total) | No | $17.5$ |
| $0.950$ | $0.010^\circ$ | $0.020^\circ$ | $39.00$ | $\sim 500{,}000$ ppm (total) | No | $8.8$ |

Because the observed even ($1101 \pm 131\text{ ppm}$) and odd ($908 \pm 165\text{ ppm}$) eclipses are both shallow ($\sim 1000\text{ ppm}$, requiring extreme grazing $b \approx 1.94\text{–}1.96$ for $q_L \approx 1$), requiring **both** near-equal timing ($|e\cos\omega| \lesssim 6\times 10^{-4}$) **and** dual-grazing near-equal depths ($|e\sin\omega| \lesssim 0.012$) geometrically restricts $e \lesssim 0.015$. **Crucially, we do NOT count either timing or dual-grazing geometry as spectral evidence**: below we report conditional spectral-only likelihood ratios separately for (i) circular $e=0$, (ii) timing + dual-grazing ($e \lesssim 0.015$), (iii) timing-only ($|\Delta t_{\rm sec}| \le 30, 60, 240\text{ min}$, all $e \le 0.90$ and $e \le 0.95$), and (iv) unrestricted $(e, \omega)$.

---

## 3. Spectral Forward Model, Covariance, & Mass Parameterization

1. **Exact Keplerian Velocities & Both Eclipse Signs:** Exact Halley Kepler solver (`<1e-13 rad`), conservative grazing $\sin i(e,\omega,M_1,M_2)$ from $b_{\rm ref}=1.95$, evaluated for **both eclipse signs** (`sign=+1`: even cycles at $f=\frac{\pi}{2}-\omega$; `sign=-1`: even cycles at $f=\frac{3\pi}{2}-\omega$) and both corridor branches ($\omega \approx 90^\circ, 270^\circ$) via exact root-finding `omega(e, dt_sec)`.
2. **Proper Line Shape & Luminosity-Specific Component Templates:** Local PHOENIX-ACES HiRes templates (`phoenix_rvs_templates.npz`: `T3500_g50_m05` and `T3500_g50_m00`) linearly interpolated to luminosity-specific metallicities from `sed211/results/lr_vs_q.csv` (`[Fe/H]=-0.41` for the luminosity-split twin; `[Fe/H]=-0.21` for the single star, plus matched-metallicity control to ensure zero metallicity bias in the primary surface). Convolved with a physical Gray (2005) limb-darkened rotational broadening kernel ($\epsilon=0.6$), Gaussian Gaia RVS LSF ($R_{\rm eff} \in \{8500, 10000, 11500, 12500\}$), and exact $0.025\text{ nm}$ Gaia RVS pixel-bin boxcar integration. Per-epoch linear continuum $(c_{0,i}, c_{1,i})$ is projected out analytically (Frisch-Waugh-Lovell QR) and global line-depth contrast $\alpha \in [0.65, 1.35]$ is profiled so $3310\text{ K}$ vs $3500\text{ K}$ Ca II EW mismatch never artificially penalizes the binary.
3. **Approximate Pixel Error Covariance:** Empirical residuals across the 24 epochs exhibit both lag-1 resampling correlation ($\text{med }\rho_1 = +0.224$) and a smooth medium-range pedestal ($\rho_{3\text{–}12} \approx +0.05$, decaying to $0$ by $2\text{ nm}$). We construct a strictly positive-definite two-component per-epoch covariance matrix $\Sigma_i = \sigma_i^2[(1-a_s-a_m)I + a_s e^{-(\Delta\lambda/\ell_s)^2} + a_m e^{-|\Delta\lambda|/\ell_m}]$ with nominal $(a_s=0.64, \ell_s=0.022\text{ nm}, a_m=0.055, \ell_m=0.90\text{ nm})$, yielding $\chi^2_{\rm red} = 0.9965$ across $20{,}623$ pixels and empirical circular-shift null calibration **$g_{\rm emp} = 0.965 \approx 1.00$** (verified in 100 correlated-residual null controls).
4. **Physically Stated Mass Intervals ($q \ge 0.95$, $q_L \in [0.85, 1.00]$):**
   - **Luminosity-split twin (`sed211` $q=1.0$ & `physical/comparison.csv`):** $0.227+0.227\,M_\odot$ ($K_{\rm circ}=21.74\text{ km/s}$, $T_{\rm eff,comp} \approx 3311 \pm 56\text{ K}$), plus $q=0.95, q_L=0.90$ ($0.233+0.221\,M_\odot$) and conservative `sed211` $0.234+0.234\,M_\odot$.
   - **Canonical single-star mass twin (`physical/circular_summary.csv` & TRICERATOPS):** $0.323+0.323\,M_\odot$ ($K_{\rm circ}=24.45\text{ km/s}$) and $0.323+0.307\,M_\odot$ ($q=0.95, q_L=0.90$).
   - **Broad physical mass interval ($M_1 \in [0.18, 0.38]\,M_\odot$, $q \in [0.95, 1.00]$, $q_L \in [0.85, 1.00]$):** Lower bound $0.18\,M_\odot$ lies $>3\sigma$ below the Mann et al. luminosity-split mass for $M_{K_s} = 7.51$ per star (accommodating $\pm 20\%$ M-dwarf mass-luminosity systematics, metallicity shifts, or up to $30\%$ third-light dilution); upper bound $0.38\,M_\odot$ brackets Gaia DR4 FLAME ($0.382\,M_\odot$). A sub-physical stress test at $0.15+0.15\,M_\odot$ ($K_{\rm circ}=18.9\text{ km/s}$) is also tabulated separately.
5. **Nuisance Regimes:** Systemic velocity $\gamma \in [-67, -54]\text{ km/s}$ (0.5 km/s step), $R_{\rm eff} \in [8500, 12500]$, and rotation $v\sin i$:
   - **Nominal physical broadening (`nom_prof` / `nom_marg`):** $R_{\rm eff} \in [8500, 12500]$, $v\sin i \in [0, 10]\text{ km/s}$ (covering Gaia's $P_{\rm rot}=8.05\text{ d} \Rightarrow v_{\rm eq} \approx 1.6\text{–}2.1\text{ km/s}$, typical field M dwarfs, LSF uncertainty, and Hut 1981 tidal pseudo-synchronization up to $e \approx 0.90$).
   - **Conservative unknown rapid rotation (`cons_rot25_prof`):** $R_{\rm eff} \in [8500, 12500]$, $v\sin i \in [0, 25]\text{ km/s}$ (plus $30\text{ km/s}$ in the sensitivity audit).

---

## 4. Conditional Spectral-Only Likelihood Ratio Envelopes & Normalized Weighted Results

All conditional averages below use weights normalized to $\sum w = 1$ **strictly inside each conditioning region** (so an uninformative spectrum gives $\text{LR}=1.00$ identically; zero timing, geometric, or SED prior is ever multiplied in).

| Mass Set | Geometric Conditioning Set $\Omega$ | Metric | Conservative Max $\ln\text{LR}_{\rm spec}$ ($\text{LR}$) | Worst-case $(e, \omega^\circ)$ | Weighted Unif-$e$ $\ln\text{LR}$ ($\text{LR}$) | Weighted 2D $(e,\omega)$ $\ln\text{LR}$ ($\text{LR}$) | Median $\ln\text{LR}$ |
|---|---|---|---:|---|---:|---:|---:|
| **$0.227+0.227\,M_\odot$** (lum.-split) | Circular $e=0$ | `nom_prof` | **$-3.22$ ($0.040$)** | $(0.00, 90)$ | $-3.22$ ($0.040$) | $-3.22$ ($0.040$) | $-3.22$ |
| $0.227+0.227\,M_\odot$ | Circular $e=0$ | `nom_marg` | $-3.27$ ($0.038$) | $(0.00, 90)$ | $-3.27$ ($0.038$) | $-3.27$ ($0.038$) | $-3.27$ |
| $0.227+0.227\,M_\odot$ | Circular $e=0$ | `cons_rot25` | $-2.91$ ($0.055$) | $(0.00, 90)$ | $-2.91$ ($0.055$) | $-2.91$ ($0.055$) | $-2.91$ |
| $0.227+0.227\,M_\odot$ | Circular $e=0$ | `fix11500_fixA` | $-4.77$ ($0.0085$) | $(0.00, 90)$ | $-4.77$ ($0.0085$) | $-4.77$ ($0.0085$) | $-4.77$ |
| **$0.227+0.227\,M_\odot$** | Timing $\le 30$m **& dual-grazing** | `nom_prof` | **$-3.18$ ($0.041$)** | $(0.01, 86.5)$ | $-3.22$ ($0.040$) | $-3.22$ ($0.040$) | $-3.22$ |
| $0.227+0.227\,M_\odot$ | Timing $\le 30$m **& dual-grazing** | `cons_rot25` | $-2.86$ ($0.057$) | $(0.01, 86.5)$ | $-2.91$ ($0.055$) | $-2.91$ ($0.055$) | $-2.91$ |
| **$0.227+0.227\,M_\odot$** | Timing-only $\le 30$m ($e \le 0.90$) | `nom_prof` | **$-2.22$ ($0.109$)** | $(0.90, 90.0)$ | $-3.22$ ($0.040$) | $-3.19$ ($0.041$) | $-3.29$ |
| **$0.227+0.227\,M_\odot$** | Timing-only $\le 30$m ($e \le 0.95$) | `nom_prof` | **$-1.35$ ($0.259$)** | $(0.95, 90.0)$ | $-3.03$ ($0.048$) | $-3.18$ ($0.042$) | $-3.27$ |
| $0.227+0.227\,M_\odot$ | Timing-only $\le 30$m ($e \le 0.95$) | `nom_marg` | $-1.09$ ($0.337$) | $(0.95, 90.0)$ | $-3.06$ ($0.047$) | $-3.26$ ($0.038$) | $-3.34$ |
| $0.227+0.227\,M_\odot$ | Timing-only $\le 30$m ($e \le 0.95$) | `cons_rot25` | $-1.55$ ($0.212$) | $(0.95, 90.0)$ | $-2.54$ ($0.079$) | $-2.75$ ($0.064$) | $-2.84$ |
| $0.227+0.227\,M_\odot$ | Timing-only $\le 60$m ($e \le 0.95$) | `nom_prof` | $-1.33$ ($0.265$) | $(0.95, 270.0)$ | $-3.03$ ($0.048$) | $-3.18$ ($0.042$) | $-3.27$ |
| $0.233+0.221$ ($q=0.95, q_L=0.90$) | Timing $\le 30$m & dual-grazing | `nom_prof` | $-3.01$ ($0.049$) | $(0.01, 86.5)$ | $-3.21$ ($0.040$) | $-3.21$ ($0.040$) | $-3.23$ |
| $0.233+0.221$ ($q=0.95, q_L=0.90$) | Timing-only $\le 30$m ($e \le 0.95$) | `nom_prof` | $-1.24$ ($0.289$) | $(0.95, 90.0)$ | $-3.03$ ($0.048$) | $-3.17$ ($0.042$) | $-3.34$ |
| **$0.323+0.323\,M_\odot$** (canonical) | Circular $e=0$ | `nom_prof` | **$-4.60$ ($0.010$)** | $(0.00, 90)$ | $-4.60$ ($0.010$) | $-4.60$ ($0.010$) | $-4.60$ |
| $0.323+0.323\,M_\odot$ | Timing $\le 30$m & dual-grazing | `nom_prof` | $-4.54$ ($0.011$) | $(0.01, 86.5)$ | $-4.60$ ($0.010$) | $-4.60$ ($0.010$) | $-4.60$ |
| $0.323+0.323\,M_\odot$ | Timing-only $\le 30$m ($e \le 0.95$) | `nom_prof` | $-3.00$ ($0.050$) | $(0.95, 90.0)$ | $-4.43$ ($0.012$) | $-4.48$ ($0.011$) | $-4.63$ |
| $0.323+0.323\,M_\odot$ | Timing-only $\le 30$m ($e \le 0.95$) | `cons_rot25` | $-2.34$ ($0.096$) | $(0.95, 90.0)$ | $-3.60$ ($0.027$) | $-3.84$ ($0.022$) | $-4.06$ |
| **Broad $[0.18, 0.38]\,M_\odot$** | Circular $e=0$ | `nom_prof` | **$-2.20$ ($0.111$)** | $(0.00, 90)$ | $-3.33$ ($0.036$) | $-3.33$ ($0.036$) | $-3.39$ |
| Broad $[0.18, 0.38]\,M_\odot$ | Timing $\le 30$m & dual-grazing | `nom_prof` | $-2.17$ ($0.114$) | $(0.01, 86.5)$ | $-3.33$ ($0.036$) | $-3.33$ ($0.036$) | $-3.38$ |
| Broad $[0.18, 0.38]\,M_\odot$ | Timing-only $\le 30$m ($e \le 0.95$) | `nom_prof` | **$-0.43$ ($0.649$)** | $(0.95, 90.0)$ | $-3.11$ ($0.045$) | $-3.27$ ($0.038$) | $-3.56$ |
| Broad $[0.18, 0.38]\,M_\odot$ | Timing-only $\le 30$m ($e \le 0.95$) | `nom_marg` | **$-0.01$ ($0.992$)** | $(0.95, 90.0)$ | $-3.10$ ($0.045$) | $-3.35$ ($0.035$) | $-3.73$ |
| Sub-physical floor $0.15+0.15\,M_\odot$ | Circular / Timing $\le 30$m ($e \le 0.95$) | `nom_prof` | $-2.11$ / $-0.02$ | $(0.95, 90.0)$ | $-2.11$ / $-1.74$ | $-2.11$ / $-2.04$ | $-2.11$ |
| $0.227+0.227\,M_\odot$ | **Unrestricted $(e, \omega)$** (violates timing!) | `nom_prof` | **$+1.17$ ($3.22$)** | $(0.90, 265^\circ, -6.0\text{ d})$ | $-1.20$ ($0.302$) | $-2.66$ ($0.070$) | $-2.69$ |

*(Note: At $q=1, q_L=1$, `sign=-1` at $\omega \approx 90^\circ$ is velocity-identical to `sign=+1` at $\omega \approx 270^\circ$. Using luminosity-specific single-star $[\text{Fe/H}]=-0.21$ vs twin $[\text{Fe/H}]=-0.41$ shifts $\ln\text{LR}_{\rm nom,prof}$ upward by $+0.87$ because the 24-epoch stack slightly prefers $[\text{Fe/H}]=-0.41$ over $-0.21$ by $\Delta\chi^2 = -1.73$; see Section 6.)*

![Unrestricted 2D eccentric map and timing offset comparison](figures/fig1_eccentric_2d_map.png)
![Timing-consistent corridor envelopes vs eccentricity](figures/fig2_timing_corridor_envelopes.png)

---

## 5. Can Viable High-$e$ Configurations Mimic Single Spectra?

The answer divides cleanly into **three regimes**:

1. **Unrestricted high-$e$ ($\omega \approx 0^\circ, 180^\circ$ or $265^\circ$; $e \ge 0.60$) — YES, they mimic/beat single spectra, ONLY by violating timing by 5–20 days:**  
   Across the unrestricted 2D $(e, \omega)$ plane, configurations with $e = 0.60\text{–}0.95$ and $\omega$ near $0^\circ/180^\circ$ (where $e\cos\omega$ shifts the mean velocity absorbed into $\gamma$ and the long apastron dwell keeps velocity separation small across most Gaia visits) achieve $\ln\text{LR}_{\rm spec}$ up to **$+1.17$** (`nom_prof`, $+1.78$ at `fix11500`). Correlated-residual injections at `e=0.60, w=350` ($\Delta t_{\rm sec} = +18.9\text{ d}$) confirm complete mimicry: observed $\ln\text{LR} = +2.01$ sits only $0.24\sigma$ below the injected binary distribution ($+2.61 \pm 2.51$; $44\%$ of injected binaries fall below observed). Crucially, these off-corridor configurations — which dominate raw TRICERATOPS `EBx2P` draws — violate the 8-event K2 timing by **6 to 20 days**.
2. **Timing-only corridor ($|\Delta t_{\rm sec}| \le 30\text{–}60\text{ min}$, $\omega \approx 90^\circ, 270^\circ$) — Moderate-$e$ ($e \le 0.85$) does NOT mimic single spectra, but extreme $e \approx 0.90\text{–}0.95$ approaches single-star spectra when dual-grazing depth geometry is ignored:**  
   For $0.227+0.227\,M_\odot$, $\ln\text{LR}_{\rm nom,prof}$ stays between $-4.21$ and $-2.22$ for $e \le 0.90$, weakening to **$-1.35$** ($\text{LR}=0.26$, or $-1.09$ marginalized) at $e = 0.95, \omega \approx 270^\circ$ (where apastron velocity compression reduces median $|\Delta v|$ from $29.7$ to $14.3\text{ km/s}$ and the narrow periastron spike is caught by only 1–2 epochs). At the broad physical mass floor ($0.18\,M_\odot, q=0.95, q_L=0.85$), $e = 0.95$ reaches $\ln\text{LR}_{\rm nom,marg} = -0.01$ ($\text{LR} = 0.99$, indistinguishable from a single star). **However**, every timing-corridor orbit with $e \gtrsim 0.015$ fails dual-grazing geometry ($b_{\rm apa}/b_{\rm peri} = 39$ at $e=0.95$, producing either a $\sim 50\%$ total eclipse on alternate cycles or eliminating half the eclipses).
3. **$1P = 26.67\text{ d}$ single-eclipse eccentric twin caveat (concrete residual hole):**  
   If an eccentric $0.227+0.227\,M_\odot$ binary orbited at $P_{\rm bin} = 1P = 26.6715\text{ d}$ and eclipsed **only once per orbit** (no secondary eclipse, removing the $\omega$ timing constraint), then while circular $1P$ is strongly disfavored ($\ln\text{LR} = -8.16$), eccentric $1P$ configurations at $e \in [0.30, 0.90], \omega \approx 10^\circ\text{–}30^\circ$ achieve $\ln\text{LR}_{\rm spec} = +0.04$ to $+2.65$ in Gaia RVS alone (though photometrically disfavored by $\Delta\ln Z = -32$ in raw TRICERATOPS `EB` due to duration/shape constraints).

---

## 6. Sensitivity, Calibration Uncertainties, Epoch-Group Leave-Out, & Correlated-Residual Controls

Full results are tabulated in `results/sensitivity_and_leaveout.csv` and `results/injections_and_nulls.csv` (benchmark `R=11500, vsini=0, free alpha`):

| Sensitivity / Control Variant | `0.227+0.227` circ $\ln\text{LR}$ | `0.323+0.323` circ $\ln\text{LR}$ | `0.227` $e=0.30, \omega=90^\circ$ | `0.227` $e=0.70, \omega=90^\circ$ | `0.227` $e=0.90, \omega=270^\circ$ | `0.227` $e=0.95, \omega=270^\circ$ | Mimic $e=0.60, \omega=350^\circ$ ($+18.9$ d) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Nominal cov, $R=11500$, free $\alpha$ | $-4.45$ | $-6.01$ | $-4.00$ | $-7.27$ | $-2.67$ | $-1.39$ | $+2.01$ |
| Nominal cov, $R=11500$, fixed $\alpha=1$ | $-4.77$ | $-6.40$ | $-4.22$ | $-7.32$ | $-3.29$ | $-2.02$ | $+1.78$ |
| Upper-quartile cov (`cov_hi_corr`) | $-4.40$ | $-5.81$ | $-4.03$ | $-7.16$ | $-2.68$ | $-1.50$ | $+1.68$ |
| Diagonal + `rvs211` $g_{\rm cal}=1.455$ | $-3.02$ | $-4.39$ | $-2.58$ | $-5.15$ | $-1.88$ | $-0.79$ | $+2.14$ |
| Wavelength jitter $\sigma_{v,\rm cal}=2.5\text{ km/s}$ | $-4.98$ | $-6.56$ | $-4.68$ | $-7.44$ | $-3.36$ | $-2.08$ | $+1.69$ |
| Quadratic continuum (`poly_deg=2`) | $-4.31$ | $-5.85$ | $-3.88$ | $-7.16$ | $-2.41$ | $-1.13$ | $+2.09$ |
| Metallicity $[\text{Fe/H}] = -0.50 / -0.21 / 0.00$ | $-4.81 / -3.47 / -2.21$ | $-6.40 / -4.97 / -3.62$ | $-4.36 / -3.03 / -1.77$ | $-7.40 / -6.82 / -6.15$ | $-2.73 / -2.39 / -1.90$ | $-1.47 / -1.08 / -0.54$ | $+1.86 / +2.48 / +3.11$ |
| Cooler $3310\text{ K}$ (`caii=0.85, cool=1.15`, fix/free $\alpha$) | $-4.34 / -3.28$ | $-5.92 / -4.77$ | $-4.25 / -3.44$ | $-7.60 / -7.24$ | $-2.85 / -1.28$ | $-1.64 / -0.06$ | $+1.96 / +2.88$ |
| Distinct cooler $q=0.95$ components (`caii=0.90/0.80`) | $-5.44$ | $-6.94$ | $-5.73$ | $-9.80$ | $-3.47$ | $-2.25$ | $+0.56$ |
| Out-of-sample smooth empirical Ca II Voigt (`n=17`) | $-2.00$ | $-2.66$ | $-1.39$ | $-0.78$ | $-1.77$ | $-1.52$ | $-0.54$ |
| Resolution $R=8500, v\sin i=0$ | $-3.32$ | $-4.74$ | $-2.58$ | $-4.31$ | $-2.20$ | $-1.29$ | $+1.12$ |
| Rotation $R=11500, v\sin i=10 / 20 / 25 / 30\text{ km/s}$ | $-4.05 / -3.06 / -2.62 / -2.36$ | $-5.58 / -4.50 / -3.97 / -3.60$ | $-3.54 / -2.34 / -1.73 / -1.28$ | $-6.36 / -4.17 / -3.01 / -2.00$ | $-2.36 / -1.90 / -1.91 / -2.12$ | $-1.21 / -1.02 / -1.12 / -1.41$ | $+1.81 / +1.30 / +0.98 / +0.61$ |
| 19 Visit-Group Leave-Out Range | $[-5.86, -1.78]$ | $[-7.57, -3.07]$ | $[-4.94, -1.01]$ | $[-7.62, -2.88]$ | $[-4.89, +0.07]$ | $[-3.74, +0.97]$ | $[+0.90, +2.64]$ |
| 6 Yearly-Group Leave-Out Range | $[-4.90, -2.02]$ | $[-6.61, -3.11]$ | $[-4.26, -2.40]$ | $[-7.55, -2.86]$ | $[-4.81, +1.58]$ | $[-3.61, +2.36]$ | $[+1.05, +2.23]$ |

Key takeaways from the sensitivity, leave-out, and Monte Carlo audits:
- **Covariance, calibration jitter, & ephemeris propagation:** Inflated pixel correlation (`cov_hi_corr`) and quadratic continuum (`poly_deg=2`) shift $\ln\text{LR}$ by $\le 0.15$. Per-epoch RV zero-point jitter ($\sigma_{v,\rm cal}=1.0, 2.5\text{ km/s}$) cannot erase SB2 line splitting (moving both components together). Across 64 posterior $(T_0, P)$ draws (`circular_draws.csv` & `speed_draws.csv`), the SD of $\ln\text{LR}$ is $0.0002$ ($e=0$), $0.0015$ ($e=0.70$), and $0.006$ ($e=0.90$) — negligible.
- **Line shape, template, & rotation sensitivity:** Higher metallicity (`[Fe/H] -> 0`) or rapid unknown rotation ($v\sin i \ge 20\text{–}30\text{ km/s}$) weakens the circular $0.227+0.227$ disfavoring from $-4.45$ to $-2.21$ / $-2.36$. Cooler $3310\text{ K}$ component templates with physically weaker Ca II (`caii=0.90/0.80`) strengthen the disfavoring to $-5.44$ (matched) and $-7.37$ vs a single $3500\text{ K}, [\text{Fe/H}]=-0.21$ star, confirming that our matched-template free-$\alpha$ primary surface is conservative. The out-of-sample smooth empirical Ca II Pseudo-Voigt template (`n=17` held-out epochs, zero PHOENIX assumption, fitted $\sigma = 0.087\text{ nm}$, $\alpha = 1.02$) independently disfavors the twin across all timing-corridor benchmarks ($\ln\text{LR} = -2.00$ circular `0.227`, $-2.66$ circular `0.323`, $-1.77$ at `e=0.90, w=270`), though more weakly due to the reduced 17-epoch sample and Ca II-only line set.
- **Epoch-group leave-out stability:** Circular $0.227+0.227$ remains negative across all 19/19 visit-group drops and all 6/6 yearly drops, **but** two positive-quadrature visits carry disproportionate weight: dropping Visit 4 (`epochs [6,7]`) weakens $\ln\text{LR}$ to $-1.78$, and dropping Visit 14 (`epoch [19]`) weakens it to $-1.97$. Extreme eccentric `e=0.90, w=270` is **single-epoch fragile**: dropping Visit 9 (`epoch [13]`, near periastron) collapses $\ln\text{LR}$ from $-2.67$ to **$+0.07$** (and dropping Year 2016 yields **$+1.58$**). Independently, the 17 Gaia-invalidated epochs alone disfavor circular `0.227` ($\ln\text{LR}=-2.19$) and `e=0.90, w=270` ($-2.92$), whereas the 6 Gaia-clean epochs alone have negligible SB2 power ($+0.13$).
- **Correlated-residual circular-shift controls (`n_null=100`, `n_inj=50/case`):** Null SB1 $2P$ calibration confirms $g_{\rm emp} = 0.965$. Circular `0.227+0.227` observed $-4.45$ sits **$+3.38\sigma$ below** injected twins ($+7.60 \pm 3.56$; $0/50 \le$ observed) and cleanly within nulls ($-8.81 \pm 4.49$). Timing-corridor `e=0.70, w=90` ($-7.26$) is $+3.93\sigma$ below injected twins ($0/50$). Extreme `e=0.90, w=270` ($-2.66$) and `e=0.95, w=270` ($-1.39$) remain $+3.13\sigma$ and $+2.80\sigma$ below injected twins ($0/50$), while off-corridor `e=0.60, w=350` ($+2.01$) is indistinguishable from injected mimics ($+2.61 \pm 2.51$, $0.24\sigma$, $44\% \le$ observed).

![Sensitivity, visit-group leave-out, and correlated-residual controls](figures/fig3_sensitivity_leaveout_mc.png)

---

## 7. Critical Audit: LAMOST/SED Overlap, Optimistic Exclusions, and Residual Holes

1. **Overlap Between LAMOST Static SED (`sed211`) and Spectroscopic Assumptions:**  
   The Gaia RVS analysis is **NOT fully independent** of the static SED and LAMOST optical spectroscopy (`dM2`, $T_{\rm eff} \approx 3472\text{–}3526\text{ K}$, $[\text{Fe/H}] \approx -0.08\text{ to }-0.31$):
   - Our primary PHOENIX templates are anchored at $T_{\rm eff} = 3500\text{ K}$ (informed by LAMOST + GSP-Phot/Spec) and metallicities $[\text{Fe/H}] = -0.21/-0.41$ taken from `sed211` mass-metallicity posteriors.
   - More fundamentally, the luminosity-split mass $0.227+0.227\,M_\odot$ and cooler component $T_{\rm eff} \approx 3311\text{ K}$ come from the same parallax + $M_{K_s}$ + bolometric SED constraints that drive `sed211`. While the *orbital RV splitting* across 24 Gaia epochs is a genuinely new dynamical observable orthogonal to static broadband flux, any shared error in distance, extinction, or M-dwarf mass-luminosity/atmosphere models shifts both `sed211` and the assumed binary mass $M_1, M_2$ in the same direction. Therefore, spectral-only $\ln\text{LR}_{\rm spec}$ must **not** be naively multiplied by `sed211` static SED LRs or TRICERATOPS probabilities.
2. **Where Naive Circular Analyses Produce Optimistic Exclusions:**  
   The previous `rvs211` study reported $\Delta\chi^2_{\rm cal} = 11.32$ ($3.4\sigma$) for $0.323+0.323\,M_\odot$ and $9.07$ ($3.0\sigma$) for $0.25+0.25\,M_\odot$ at fixed $R=11{,}500, v\sin i=0$, fixed contrast $\alpha=1$, and circular orbits. Three realistic relaxations substantially reduce this significance for the actual luminosity-split $0.227+0.227\,M_\odot$ twin:
   - Moving from $0.25+0.25$ to $0.227+0.227\,M_\odot$ lowers $K_{\rm circ}$ ($22.3 \to 21.74\text{ km/s}$).
   - Profiling resolution $R_{\rm eff} \in [8500, 12500]$, modest rotation $v\sin i \le 10\text{ km/s}$, and free line-depth contrast $\alpha$ reduces circular $0.227+0.227\,M_\odot$ from $\ln\text{LR} = -4.77$ ($\Delta\chi^2 = 9.54$, $3.1\sigma$) to **$-3.22$** ($\Delta\chi^2 = 6.44$, **$2.5\sigma$**, $\text{LR} = 0.040$).
   - Allowing rapid unknown rotation ($v\sin i \le 25\text{ km/s}$) or dropping high-leverage Visit 4 (`[6,7]`) or Visit 14 (`[19]`) further lowers the circular evidence to $\ln\text{LR} \approx -2.91$ to $-1.78$ ($1.9\text{–}2.4\sigma$).
   - Thus Gaia DR4 RVS provides **moderate-to-strong diagnostic disfavoring** ($\text{LR} \approx 0.04\text{–}0.06$ circular; $\sim 2.5\sigma$), **NOT** an airtight $>3\sigma$ spectroscopic exclusion of luminosity-split $0.227+0.227\,M_\odot$ twins!
3. **Explicit Residual Holes & Unclosed Degeneracies:**
   - **No cached $3200\text{–}3350\text{ K}$ PHOENIX template:** Downloads are forbidden, so cooler $3310\text{ K}$ M4V twin atmospheres were bracketed via metallicity interpolation, Ca II/cool-line contrast scaling, and an out-of-sample empirical conjunction stack rather than native $3300\text{ K}$ synthetic spectra.
   - **Rapid unknown rotation ($v\sin i \ge 20\text{–}30\text{ km/s}$):** Broadens intrinsic lines past the twin splitting; although in tension with Gaia's reported $P_{\rm rot} = 8.05\text{ d}$ ($v_{\rm eq} \approx 1.6\text{–}2.1\text{ km/s}$) and deep un-filled Ca II cores, $v\sin i$ is not independently measured from high-resolution spectra.
   - **Extreme timing-only eccentricity ($e \ge 0.90, \omega \approx 270^\circ$) & single-epoch fragility:** Without the dual-grazing depth constraint, $e \approx 0.95$ weakens to $\ln\text{LR} = -1.35$ (or $-0.01$ at $0.18\,M_\odot$), and $e = 0.90$ hinges heavily on Epoch 13.
   - **$1P$ ($26.67\text{ d}$) single-eclipse eccentric twins ($\omega \approx 10^\circ\text{–}30^\circ, e \ge 0.30$):** Mimic single RVS spectra ($\ln\text{LR} > 0$) because no secondary eclipse constrains $\omega$; excluded only photometrically (light-curve shape/duration), not by RVS.
   - **No official per-epoch `flux_error` in Bhumi JSON:** Per-epoch $\sigma_i$ and correlation kernels are estimated empirically from residuals (mitigated by `cov_hi_corr` and circular-shift MC giving $g_{\rm emp}=0.965$).
   - **Sub-stellar / low-mass companions ($M_2 \lesssim 0.10\,M_\odot$) and faint blended third stars ($\lesssim 10\%$ flux at $855\text{ nm}$):** Remain completely below Gaia RVS spectroscopic sensitivity.

---

## 8. Portable Reproduction & Deliverables (`./twin211/`)

```bash
source env.sh
python -B twin211/run_twin_analysis.py
python -B twin211/verify_twin211.py
```

- **Code:** `kepler_rvs.py`, `run_twin_analysis.py`, `verify_twin211.py` (deterministic `seed=211904757`, single numerical worker, runtime `182.1 s`, peak RSS `691.6 MB` `< 1.1 GiB`).
- **Machine-Readable Surfaces & Tables:** `results/eccentric_spectral_surface.csv.gz`, `results/full_2d_ew_surface.csv.gz`, `results/conditional_envelopes.csv`, `results/sensitivity_and_leaveout.csv`, `results/injections_and_nulls.csv`, `results/triceratops_twins_audit.csv`, `results/twin211_summary.json`, `results/run_twin_analysis.log`.
- **Figures:** `figures/fig1_eccentric_2d_map.png`, `figures/fig2_timing_corridor_envelopes.png`, `figures/fig3_sensitivity_leaveout_mc.png`.
- **Checksums:** `SHA256SUMS.txt`.
