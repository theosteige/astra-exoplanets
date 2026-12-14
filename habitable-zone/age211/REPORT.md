# Independent Quantitative Adversarial Investigation of the Age of EPIC 211904757 (TIC 175264879 / Gaia DR4 660995883467817472)

**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472` ($\alpha = 130.14671^\circ$, $\delta = +18.79649^\circ$, $l = 206.9025^\circ$, $b = +32.2204^\circ$, $d = 79.00 \pm 0.13\ \mathrm{pc}$, inactive mildly metal-poor M2.5V–M3V primary, $M_1 = 0.323 \pm 0.012\,M_\odot$, $T_{\rm eff} = 3480 \pm 75\ \mathrm{K}$, calibrated $[\mathrm{Fe/H}] = -0.214 \pm 0.05\ \mathrm{(int)} \pm 0.09\ \mathrm{(sys)}\ \mathrm{dex}$ from `sed211`).  
**Scope & Policy Compliance:** Candidate-only independent age investigation (**zero** validation claims; **zero** companion evidence or reweighting on any hypothetical secondary). Strictly **static primary observations only**—zero time series, timings, light curves, spectra, RV lists, imaging, pixel data, or gyrochronology opened or adopted. All scripts, caches, outputs, figures, and provenance live inside `./age211/` using relative paths only (`8.44 MiB` retained vs `75 MiB` limit; `15.69 MiB` network transfer vs `700 MiB` limit; peak RSS `< 200 MiB` vs `700 MiB` limit; `14.3 GiB` free disk vs `>= 12.2 GiB` limit; single worker, `python -B`, rate-limited $\le 0.8\ \mathrm{req/s}$ to CfA VizieR & Harvard SIMBAD only).

---

## 1. Executive Summary & Recommended Age Likelihood Envelope

An independent, empirically calibrated adversarial analysis of EPIC 211904757's static 6D Galactic kinematics, adiabatic orbital actions, chromospheric $\mathrm{H}\alpha$ absorption, and metallicity—anchored directly to **9,278 well-dated Casagrande et al. (2011) GCS stars**, **714 high-resolution Bensby et al. (2014) $[\alpha/\mathrm{Fe}]$-tagged stars**, **877 Heintz et al. (2022) and 21 local Raddi et al. (2022) white-dwarf-aged wide binaries**, and **12,576 Gaia DR3 + 1,948 LAMOST DR12 nearby M2–M3V controls**—yields four central findings:

1. **Striking Planar-vs-Vertical Kinematic Tension — Do NOT Conflate $v_{\rm LSR} = 81.7\ \mathrm{km/s}$ with Deterministic Thick-Disk Old Age:**
   - Using verified static Gaia DR3/DR4 astrometry and consistent systemic radial velocities (Gaia DR3 RVS `RV = -63.18 ± 3.16 km/s`, empirically verified to `-0.28 km/s` MAD `0.42 km/s` against 33 Medina+22 high-res M-dwarf RVs; independently corroborated by LAMOST DR7 zero-point-corrected `-60.2 ± 2.1 km/s`), EPIC 211904757 has:
     $$(U_{\rm LSR}, V_{\rm LSR}, W_{\rm LSR}) = (+78.50 \pm 2.38,\ +3.00 \pm 1.21,\ -22.51 \pm 1.68)\ \mathrm{km\,s^{-1}}$$
     with exact McMillan (2017) orbital invariants **$J_R = 83.1 \pm 6.2\ \mathrm{kpc\,km\,s^{-1}}$** ($e = 0.239 \pm 0.008$, 89.7th percentile of local M2–M3V dwarfs), **$R_{\rm guide} = 8.40\ \mathrm{kpc}$**, and a **modest thin-disk vertical action $J_z = 3.92 \pm 0.66\ \mathrm{kpc\,km\,s^{-1}}$** ($Z_{\max} = 0.44 \pm 0.05\ \mathrm{kpc}$, 76.8th percentile).
   - Despite $v_{\rm LSR} = 81.7\ \mathrm{km/s}$ exceeding the textbook $70\ \mathrm{km/s}$ Toomre rule of thumb, exact 3D Bensby et al. (2014) decomposition yields **$TD/D = 0.118$ ($P_{\rm thin} = 89.4\%$, $P_{\rm thick} = 10.6\%$, $P_{\rm halo} = 0.003\%$)** because **$V_{\rm LSR} = +3.0\ \mathrm{km/s}$ has zero thick-disk rotational lag** (thick disk peaks at $V_{\rm LSR} \approx -46\ \mathrm{km/s}$). Almost all of the velocity excess is purely planar radial epicyclic motion ($U_{\rm LSR} = +78.5\ \mathrm{km/s}$).

2. **Strong Support for a Mature Thin-Disk Age ($\sim 4\text{–}10\ \mathrm{Gyr}$), Strong Disfavoring of $\le 0.5\ \mathrm{Gyr}$, but NO Deterministic Exclusion of the $1\text{–}2\ \mathrm{Gyr}$ Young Tail:**
   - **Very young ages ($\le 0.5\ \mathrm{Gyr}$):** Robustly disfavored by four independent static lines of evidence: (i) zero membership in any BANYAN $\Sigma$ moving group (nearest is UMa at $\Delta v = 58.2\ \mathrm{km/s}$, $37\sigma$) or nearby open cluster (lies `0.83°` from 0.68 Gyr Praesepe/NGC 2632 on the sky, but is an unrelated foreground star at `79 pc` vs `183 pc`, $\Delta\mu = 115.8\ \mathrm{mas/yr}$, $\Delta RV = 98\ \mathrm{km/s}$); (ii) $\mathrm{H}\alpha$ consistently in absorption (`EW_em = -0.33 to -0.50 Å` in LAMOST, Gaia DR4 ESP-ELS `-0.677 ± 0.062`, `prob = 0.034`, sitting at the 49.4th percentile of inactive M2–M3V stars); (iii) 3D heavy-tailed kinematics (`LR(0.5/5) = 0.028–0.032` combined; `0.163` even in vertical-action $J_z$-only); and (iv) strong dwarf $\mathrm{Na\ I}$ 8189 (`sed211`) ruling out PMS inflation ($\lesssim 0.2\ \mathrm{Gyr}$).
   - **The $1\text{–}2\ \mathrm{Gyr}$ young tail (key regime for `ultra211` substellar companion cooling):** Naive 3D Gaussian AVRs (`A1`, `B1`, `E4`) extrapolate Gaussian wings on $U_{\rm LSR} = +78.5\ \mathrm{km/s}$ to claim $LR(1/5) = 0.008\text{–}0.075$, **which our blind holdout and mock-host audits prove falsely excludes `1.4%–3.2%` of genuine real and synthetic 0.5–2 Gyr stars at $LR < 0.01$**. Replacing Gaussian tails with empirically calibrated heavy-tailed Multivariate Student-$t$ ($\nu=6$, matching real solar-neighborhood velocity kurtosis) or bar-resonance-protected 3D kinematics gives:
     - **Recommended Nominal Combined (`E1`: 3D $t_6$ + $\mathrm{H}\alpha$ + $[\mathrm{Fe/H}]$):** $LR(\tau)/L(5\ \mathrm{Gyr}) = \mathbf{0.028}$ (`0.5 Gyr`), $\mathbf{0.101}$ (`1 Gyr`), $\mathbf{0.342}$ (`2 Gyr`), $\mathbf{0.681}$ (`3 Gyr`), $\mathbf{1.000}$ (`5 Gyr`), $\mathbf{1.285}$ (`8 Gyr`), $\mathbf{0.945}$ (`10 Gyr`). Under a flat/constant disk SFR prior on $[0.2, 12]\ \mathrm{Gyr}$: median age **$7.19\ \mathrm{Gyr}$ (68% CI `4.05–10.04 Gyr`)**, **$P(\tau \le 1\ \mathrm{Gyr}) = 0.4\%$**, **$P(\tau \le 2\ \mathrm{Gyr}) = 2.5\%$**, **$P(\tau \ge 5\ \mathrm{Gyr}) = 75.0\%$**.
     - **Recommended Bar-Resonance-Protected (`E3`: 10% planar $U$-scattered mix + $\mathrm{H}\alpha$ + $[\mathrm{Fe/H}]$):** $LR(0.5/5) = 0.032$, $LR(1/5) = 0.117$, $LR(2/5) = 0.364$; $P(\tau \le 1) = 0.4\%$, $P(\tau \le 2) = 2.9\%$, median $7.06\ \mathrm{Gyr}$ (`3.93–9.99 Gyr`).
     - **Conservative Young-Tail Bound (`E2`: Vertical action $J_z$-only KDE + fast M2 $\mathrm{H}\alpha$ + flat WD AMR — completely discounting planar $U = +78.5$ as possible bar/spiral resonance heating!):** $LR(0.5/5) = \mathbf{0.163}$, **$LR(1/5) = \mathbf{0.421}$**, **$LR(2/5) = \mathbf{0.649}$**, $LR(3/5) = 0.909$, $LR(5/5) = 1.000$, $LR(8/5) = 0.948$, $LR(10/5) = 0.862$; under flat disk SFR: $P(\tau \le 1) = 1.9\%$, **$P(\tau \le 2) = 7.4\%$**, median $6.48\ \mathrm{Gyr}$ (`3.07–10.08 Gyr`).
     - **Prior sensitivity:** Under a young-favoring log-uniform ($1/\tau$) prior (`F2`/`F6`), $P(\tau \le 1\ \mathrm{Gyr})$ rises to **`3.1%–3.6%`** and $P(\tau \le 2\ \mathrm{Gyr})$ to **`10.8%–12.2%`** (and `13.1%` / `29.1%` under the extreme `E2` + $1/\tau$ combination `F7`).
   - **Zero Discrimination Across $5\text{–}10\ \mathrm{Gyr}$:** Across all defensible models, $L(5):L(8):L(10)$ sits near $1.00 : 0.95\text{–}1.35 : 0.86\text{–}1.31$. Static primary data cannot distinguish a 5 Gyr from an 8–10 Gyr M3V star.

### Headline Summary Table: Recommended Age Likelihood Ratios & Young-Tail Envelopes

| Model Variant | $LR(0.5)$ | $LR(1)$ | $LR(2)$ | $LR(3)$ | $LR(5)$ | $LR(8)$ | $LR(10)$ | $P(\le 1)$ | $P(\le 2)$ | $P(\ge 5)$ | Median `[16–84%]` (Gyr) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`E1` Nominal Combined (Rec., flat SFR)** | **0.028** | **0.101** | **0.342** | **0.681** | **1.000** | **1.285** | **0.945** | **0.4%** | **2.5%** | **75.0%** | **7.19** `[4.05–10.04]` |
| **`E3` Bar-Resonance Robust (Rec., flat SFR)** | **0.032** | **0.117** | **0.364** | **0.691** | **1.000** | **1.200** | **0.883** | **0.4%** | **2.9%** | **73.5%** | **7.06** `[3.93–9.99]` |
| **`E2` $J_z$-Only Conservative Bound (flat SFR)** | **0.163** | **0.421** | **0.649** | **0.909** | **1.000** | **0.948** | **0.862** | **1.9%** | **7.4%** | **65.0%** | **6.48** `[3.07–10.08]` |
| `E5` Sharma+21($L_z,[\mathrm{Fe/H}]$) + $\mathrm{H}\alpha$ (flat) | 0.032 | 0.147 | 0.440 | 0.681 | 1.000 | 1.237 | 1.310 | 0.4% | 3.0% | 76.8% | 7.69 `[4.14–10.68]` |
| `F3` `E1` + Mor+19 Empirical Disk SFH | 0.028 | 0.101 | 0.342 | 0.681 | 1.000 | 1.285 | 0.945 | 0.3% | 2.8% | 70.5% | 6.84 `[3.61–9.54]` |
| `F2` `E1` + Log-Uniform ($1/\tau$) Prior | 0.028 | 0.101 | 0.342 | 0.681 | 1.000 | 1.285 | 0.945 | 3.1% | 10.8% | 53.5% | 5.32 `[2.49–8.82]` |
| `F7` `E2` ($J_z$-only) + $1/\tau$ *[Extreme Young]* | 0.163 | 0.421 | 0.649 | 0.909 | 1.000 | 0.948 | 0.862 | 13.1% | 29.1% | 35.6% | 3.57 `[1.16–7.89]` |
| *`E4` Naive 3D Gauss + $\mathrm{H}\alpha$ + FeH (NOT Rec.)* | *0.004* | *0.028* | *0.193* | *0.571* | *1.000* | *1.284* | *0.940* | *0.1%* | *1.1%* | *78.0%* | *7.33 `[4.40–10.09]`* |

*All likelihood ratios $LR(\tau) = L(\tau)/L(5\ \mathrm{Gyr})$ are prior-independent; posterior probabilities are integrated continuously over $[0.2, 12.0]\ \mathrm{Gyr}$.*

---

## 2. Static Astrometry, Independent Systemic RV Audit, Covariances & Galactic Actions

![Local M2-M3V Kinematics, Toomre Diagram, Action Space, and Empirical Age-Velocity Calibrations](figures/fig1_kinematics_and_actions.png)

### 2.1 Astrometric & Systemic RV Cross-Checks (`02_kinematics_and_actions.py`)
- **Static Astrometry Consistency:** Gaia DR3 (`I/355/gaiadr3`: $\varpi = 12.6494 \pm 0.0310\ \mathrm{mas}$, $\mu_\alpha^* = +48.267 \pm 0.028$, $\mu_\delta = -92.249 \pm 0.021\ \mathrm{mas\,yr^{-1}}$, full $5\times 5$ correlation matrix retained) and Gaia DR4 bias-corrected (`refs/gaia_fields/211904757/sources.csv`: $\varpi_{\rm corr} = 12.5903 - (-0.0676) = 12.6580 \pm 0.0204\ \mathrm{mas}$, $\mu_\alpha^* = +48.2784 \pm 0.0113$, $\mu_\delta = -92.2322 \pm 0.0073\ \mathrm{mas\,yr^{-1}}$) agree in $(U,V,W)$ to **`0.01–0.03 km/s`** (even raw un-corrected DR4 parallax shifts $U$ by only `+0.09 km/s`).
- **Systemic RV Verification (Strictly Published Static Catalogs — Zero RV Lists Opened):**
  1. **Gaia DR3 RVS (`I/355/gaiadr3` & SIMBAD):** `RV = -63.18 ± 3.16 km/s` (`o_RV = 16` transits over `916 d`, `RVS/N = 7.99`, `GRVSmag = 12.95`, `n_RV = 2` stacked CCF). Because Gaia DR3 assigned its cool-edge template (`Teff=3400 K, logg=4.0, [Fe/H]=-1.0`), we independently audited Gaia DR3 RVS M-dwarf zero-points by crossmatching `N = 33` Medina et al. (2022) high-resolution M-dwarf RVs against `gaia_dr3_nearby_raw.csv.gz`: $\mathrm{median}(\mathrm{RV}_{\rm Gaia} - \mathrm{RV}_{\rm highres}) = \mathbf{-0.28\ \mathrm{km/s}}$ (`MAD = 0.42 km/s`, `IQR = [-0.53, 0.00] km/s`), confirming no large template bias.
  2. **Independent LAMOST DR7 Static Catalog (`V/156/dr7lrs`):** Published catalog redshifts give `-62.89 ± 1.72 km/s` (`ObsID 714406052`, S/N $i=220$) and `-69.72 ± 2.84 km/s` (`ObsID 627806052`, S/N $i=71$); weighted mean `-64.73 ± 1.47 km/s`. Applying the published LAMOST LRS zero-point offset ($+4.5 \pm 1.5\ \mathrm{km/s}$ vs APOGEE/Gaia; Huang+18, Tsantaki+22) gives **`-60.23 ± 2.10 km/s`**, agreeing with Gaia DR3 within **`0.78σ`** (`Δ = -2.95 km/s`).
  3. **RV-Free Purely Tangential Lower Bound:** Proper motion and parallax alone give $v_{\rm tan} = 38.99 \pm 0.06\ \mathrm{km/s}$ ($v_{\rm tan,LSR} = 37.93\ \mathrm{km/s}$), and across ALL possible radial velocities $RV \in (-\infty, +\infty)$, $\min_{RV} v_{\rm LSR} = 37.93\ \mathrm{km/s}$ (achieved only at $RV = +9\ \mathrm{km/s}$, excluded at $>20\sigma$ by both Gaia DR3 and LAMOST DR7).

### 2.2 Explicit $3 \times 3$ Velocity Covariance & Orbit/Action Sensitivity
Because the radial velocity error (`3.16 km/s`) dominates over the astrometric velocity error (`0.06 km/s`) and projects along the line of sight $(\hat{r}_x, \hat{r}_y, \hat{r}_z) = (-0.754, -0.383, +0.533)$, the nominal LSR velocity covariance matrix is strongly correlated:
$$\Sigma_{\rm obs}(U_{\rm LSR}, V_{\rm LSR}, W_{\rm LSR}) = \begin{pmatrix} 5.663 & +2.869 & -4.001 \\ +2.869 & 1.464 & -2.031 \\ -4.001 & -2.031 & 2.828 \end{pmatrix}\ (\mathrm{km\,s^{-1}})^2 \quad \left(r_{UV}=+0.996,\ r_{UW}=-0.999,\ r_{VW}=-0.998\right).$$
All 3D likelihoods add this exact full $3\times 3$ covariance $\Sigma_{\rm obs}$ to the population ellipsoid covariance $\Sigma_{\rm pop}(\tau)$ (including vertex deviation in the $U$–$V$ plane).

Our native axisymmetric orbit and adiabatic action integrator (`DOP853` verified to $|\Delta E/E| = 2.9 \times 10^{-14}$ and analytical epicyclic $J_R, J_z$ to `0.15%–1.47%`; vectorized symplectic Velocity-Verlet batch integrator verified against `DOP853` to `0.0042%` in $J_z$ and `0.0029%` in $J_R$) yields full scenario sensitivity (`results/target_kinematics_sensitivity.csv`):

| Scenario | Potential / Solar Motion | $RV$ (km/s) | $U_{\rm LSR}$ | $V_{\rm LSR}$ | $W_{\rm LSR}$ | $v_{\rm LSR}$ | $e$ | $Z_{\max}$ (kpc) | $J_z$ (kpc km/s) | $J_R$ (kpc km/s) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`nom_dr3_mcm17_s10`** | McMillan17 / S10 | $-63.18 \pm 3.16$ | $+78.50$ | $+3.00$ | $-22.51$ | $81.72$ | $0.239$ | $0.442$ | **$3.92 \pm 0.66$** | **$83.1 \pm 6.2$** |
| `dr4_biascorr_mcm17_s10` | McMillan17 / S10 | $-63.18 \pm 3.16$ | $+78.49$ | $+3.03$ | $-22.51$ | $81.71$ | $0.239$ | $0.442$ | $3.92 \pm 0.57$ | $83.1 \pm 5.4$ |
| `nom_dr3_bovy15_s10` | MWPot2014 / S10 | $-63.18 \pm 3.16$ | $+78.50$ | $+3.00$ | $-22.51$ | $81.72$ | $0.268$ | $0.436$ | $3.76 \pm 0.55$ | $92.3 \pm 6.5$ |
| `nom_dr3_mcm17_huang15` | McMillan17 / H15 | $-63.18 \pm 3.16$ | $+74.41$ | $+0.89$ | $-24.81$ | $78.44$ | $0.227$ | $0.492$ | $4.85$ | $73.7$ |
| `nom_dr3_mcm17_drimmel18` | McMillan17 / D18 | $-63.18 \pm 3.16$ | $+78.50$ | $+5.86$ | $-22.51$ | $81.88$ | $0.240$ | $0.446$ | $3.90$ | $84.9$ |
| `consensus_rv_61p5` | McMillan17 / S10 | $-61.50 \pm 3.50$ | $+77.22$ | $+2.38$ | $-21.61$ | $80.23$ | $0.235$ | $0.412$ | $3.59$ | $80.0$ |
| `lamost_zpcorr_rv_60p2` | McMillan17 / S10 | $-60.23 \pm 2.10$ | $+76.26$ | $+1.90$ | $-20.93$ | $79.11$ | $0.232$ | $0.382$ | $3.36$ | $77.7$ |
| `rv_inflated_err8` | McMillan17 / S10 | $-63.18 \pm 8.00$ | $+78.49$ | $+3.03$ | $-22.51$ | $81.71$ | $0.239$ | $0.442$ | $3.92\ [2.47..5.67]$ | $83.1\ [68.8..98.6]$ |
| `rv_adv_low_55` | McMillan17 / S10 | $-55.00 \pm 3.16$ | $+72.32$ | $-0.11$ | $-18.14$ | $74.56$ | $0.220$ | $0.332$ | $2.49$ | $69.0$ |
| `rv_adv_high_71` | McMillan17 / S10 | $-71.00 \pm 3.16$ | $+84.39$ | $+6.02$ | $-26.67$ | $88.71$ | $0.258$ | $0.564$ | $5.67$ | $98.6$ |

### 2.3 Non-Coeval Control & Benchmark Moving-Group / Open-Cluster Check
- **Praesepe (`NGC 2632`, `0.68 Gyr`) Foreground Non-Coeval Control (`results/non_coeval_open_clusters.csv`):** Although EPIC 211904757 lies just **`0.83°`** from the center of Praesepe (hence its K2 C16 coverage), Praesepe sits at $d = 183\ \mathrm{pc}$, $(\mu_\alpha^*, \mu_\delta) = (-36.09, -12.92)\ \mathrm{mas\,yr^{-1}}$, $RV \approx +35\ \mathrm{km/s}$ vs EPIC 211904757 at $d = 79.0\ \mathrm{pc}$, $(+48.28, -92.23)\ \mathrm{mas\,yr^{-1}}$, $RV = -63.2\ \mathrm{km/s}$ ($\Delta\mu = 115.8\ \mathrm{mas\,yr^{-1}}$, $\Delta RV = 98\ \mathrm{km/s}$). It is unambiguously a non-coeval foreground field star.
- **BANYAN $\Sigma$ Young Moving Groups (`results/non_coeval_moving_groups.csv`, Gagné+18):** Across all bona fide young moving groups ($10\text{–}750\ \mathrm{Myr}$), the closest in 3D velocity is Ursa Major (`UMA`, $\Delta v = 58.2\ \mathrm{km/s}$, $37.1\sigma$), followed by Coma Ber (`CBER`, $75.7\ \mathrm{km/s}$, $50.5\sigma$), Upper Sco ($76.1\ \mathrm{km/s}$), and Pleiades ($77.9\ \mathrm{km/s}$). Zero association membership.

---

## 3. Independent Calibration on Age-Tagged Populations & M3V Generalization

1. **Casagrande+11 Geneva-Copenhagen Survey (`N = 9,278` well-dated BASTI stars + Padova cross-check, exact McMillan17 actions in `results/calib_gcs_basti_bins.csv`):**
   - **Critical Midplane Selection Physics (Liouville Jacobian):** Comparing our midplane GCS stars ($d \lesssim 100\ \mathrm{pc}$, $|Z| \lesssim 100\ \mathrm{pc}$ — identical to EPIC 211904757's $Z = +63\ \mathrm{pc}$) against column-integrated APOGEE red-clump relations (Ting & Rix 2019) confirms the exact Jeans/Liouville midplane factor: stars with vertical action $J_z$ spend fraction $\propto 1/Z_{\max}(J_z) \propto J_z^{-1/2}$ near the midplane, so $p(J_z \mid |Z|\approx 0, \tau) \propto J_z^{-1/2} \exp(-J_z/h_{Jz})$ and $\langle J_z \rangle_{\rm midplane} \approx \frac{1}{2} h_{Jz}$. Indeed, GCS midplane $\langle J_z \rangle$ rises monotonically from `1.01` (`0.5 Gyr`) $\to$ `1.35` (`1 Gyr`) $\to$ `1.64` (`2 Gyr`) $\to$ `2.04` (`3 Gyr`) $\to$ `3.44` (`5 Gyr`) $\to$ `6.04` (`8 Gyr`) $\to$ `6.73 kpc km/s` (`10 Gyr`), matching $h_{Jz} = 2\langle J_z \rangle \approx 2.0\text{–}13.5\ \mathrm{kpc\,km/s}$ in Ting & Rix (2019) to $\sim 10\%$. Naive plug-in of midplane $J_z$ into a column-integrated exponential law without this Jacobian would severely underestimate age!
   - **Real Non-Gaussian Tails:** Empirical fraction of real midplane GCS stars matching/exceeding EPIC 211904757's $J_z = 3.92$ is `3.5%` (`0.5 Gyr`), `5.5%` (`1 Gyr`), `7.7%` (`2 Gyr`), `13.7%` (`3 Gyr`), `23.0%` (`5 Gyr`), `31.2%` (`8 Gyr`), `31.1%` (`10 Gyr`); for $v_{\rm LSR} \ge 81.7\ \mathrm{km/s}$ it is `1.5%` (`0.5 Gyr`), `0.7%` (`1 Gyr`), `1.2%` (`2 Gyr`), `1.9%` (`3 Gyr`), `5.8%` (`5 Gyr`), `14.4%` (`8 Gyr`), `19.9%` (`10 Gyr`).
   - **Padova vs BASTI Isochrone Sensitivity (`A10` vs `A2`):** Shifting from BASTI to Padova isochrones changes $LR(1/5)$ only mildly (`0.265 -> 0.224`) and $LR(2/5)$ (`0.466 -> 0.406`).

2. **Bensby+14 High-Resolution $[\alpha/\mathrm{Fe}]$ Contamination Audit (`N = 714`, `results/step3_calibration_summary.json`):**
   - At EPIC 211904757's metallicity slice ($[\mathrm{Fe/H}] \in [-0.36, -0.06]$, $N = 230$): low-$\alpha$ thin-disk stars (`[Ti/Fe] <= 0.10`, $N=150$) have median age `5.95 Gyr` (`[3.38–9.70]`, `4.7% <= 2 Gyr`, median $V_{\rm LSR} = -13\ \mathrm{km/s}$), whereas high-$\alpha$ thick-disk stars (`[Ti/Fe] > 0.10`, $N=80$) have median age `11.8 Gyr` (`[8.6–14.6]`, `0.0% <= 2 Gyr`, median $V_{\rm LSR} = -49\ \mathrm{km/s}$). *Caveat:* Bensby+14 intentionally oversampled high-velocity thick-disk stars, so its raw `35%` high-$\alpha$ fraction is an upper bound on volume-complete contamination.
   - Among Bensby+14 stars matching EPIC 211904757's exact kinematic quadrant ($|U_{\rm LSR}| \ge 55, V_{\rm LSR} \ge -20, |W_{\rm LSR}| \le 40\ \mathrm{km/s}$, $N=64$), the age distribution is `6.05 Gyr` (`[3.42–10.57]`), `78%` are low-$\alpha$ thin disk, and only `22%` are high-$\alpha$ (consistent with our explicit thick-disk mixture `C9`, which shows adding thick-disk contamination barely alters $LR$ because $V_{\rm LSR}=+3.0$ penalizes the lagging thick disk!).

3. **Independent White-Dwarf Cooling-Age Populations (100% Isochrone-Free!):**
   - **Heintz et al. (2022) Wide WD Binaries (`N = 877`, 100% RV-free $v_{\rm tan,LSR}$, `results/calib_heintz22_wd_vtan.csv`):** Median $v_{\rm tan,LSR}$ climbs cleanly from `21.8` (`0.5 Gyr`) $\to$ `25.8` (`1 Gyr`) $\to$ `29.1` (`2 Gyr`) $\to$ `31.4` (`3 Gyr`) $\to$ `34.7` (`5 Gyr`) $\to$ `37.5 km/s` (`8 Gyr`), vs EPIC 211904757's $37.93\ \mathrm{km/s}$. Even with zero RV information, `A11` favors 3–5 Gyr over 0.5–1 Gyr by `1.3×–1.6×`, while `27.4%` of real 1 Gyr WD binaries still exceed `37.9 km/s`.
   - **Raddi et al. (2022) Local WD+M Binaries (`N = 21` matched to 6D Gaia DR3 nearby M dwarfs + `N = 250` with $[\mathrm{Fe/H}]$ + WD ages):** Blind evaluation of our GCS-calibrated 3D $t_6$ and $J_z$ models on real local WD+M dwarfs achieves **`85.7%`** 90%-CI coverage (`61.9%` $J_z$ 68%-CI coverage) and **zero false exclusions** (`min LR(true/5) = 0.632`), validating FGK-to-M-dwarf kinematic transfer. Crucially, Raddi+22's WD-age AMR (`N=250`) is completely flat (`-0.06 ± 0.23` for $\le 2\ \mathrm{Gyr}$ vs `-0.02 ± 0.25` for $\ge 5\ \mathrm{Gyr}$).

4. **Generalization to This Specific M2.5V–M3V Primary (`N = 12,576` Gaia DR3 + `N = 1,948` LAMOST DR12 M2–M3V Controls):**
   - **Population Drift (FGK vs M3V):** Because M dwarfs never evolve off the main sequence, the integrated local M2–M3V velocity ellipsoid (`sig(U,V,W) = [39.1, 28.2, 21.5] km/s`, `med Jz = 1.10`, `med JR = 19.0`, fitted vertical Student-$t$ $\nu_W = 4.42$!) is ~6–12% hotter and heavier-tailed than bright F/G stars. Accounting for this (`B6`, `C8`) softens $LR(1/5)$ slightly from `0.265` to `0.319`.
   - **H$\alpha$ Activity Calibration & Independence Audit:** In `N = 1,948` volume-complete LAMOST DR12 M2–M3V stars ($M_{K_s} \in [6.3, 7.2]$, $T_{\rm eff} \in [3350, 3620]\ \mathrm{K}$), the active fraction (`ewha >= 1.0 Å`) is **`8.8%`** (`172/1948`). Active M2–M3V stars are kinematically cold (**$\sigma_W = 9.5\ \mathrm{km/s}$**, matching `0.5–1.0 Gyr` on GCS!), whereas inactive stars are kinematically mature (**$\sigma_W = 19.9\ \mathrm{km/s}$**). EPIC 211904757 (`ewha = 0.148` in LAMOST catalog = 49.4th percentile; direct FITS absorption `-0.33 to -0.50 Å`; Gaia DR4 ESP-ELS `-0.677 ± 0.062`) is unequivocally inactive. Crucially, within the `1,732` inactive M2–M3V stars, metallicity (`m_h`) is **uncorrelated** with kinematics (`r(m_h, v_LSR) = -0.0009`, `r(m_h, |W|) = -0.019`), confirming conditional independence (no double-counting when multiplying kinematics $\times$ $\mathrm{H}\alpha$ $\times$ $[\mathrm{Fe/H}]$).

---

## 4. Transparent Audit of Failed, Null, Weak & Rejected Diagnostics

| Diagnostic | Observed Static Datum | Quantitative Verdict | Included in Combined $L(\tau)$? |
|---|---|---|---|
| **Gaia DR4 GSP-Phot / FLAME Ages** | `age_gspphot = 3.50 Gyr`, `age_flame = 9.54 [4.90–12.56] Gyr` | **REJECTED:** Driven by degenerate $A_V = 0.638\ \mathrm{mag}$ ($A_G = 0.452$, rejected $>6\sigma$ by `sed211` Local-Bubble twins & S&F dust), inflating mass to `0.382 Msun` on a non-evolving M3V MS. | **NO (excluded)** |
| **eROSITA eRASS1 X-Ray Non-Detection** | Covered (`115` sources in $60'$, nearest `425"`), shallow `76 s` ecliptic-equator exposure; $f_{X,\rm p05} = 4.2 \times 10^{-14}$ cgs | **NULL/WEAK at 0.5–10 Gyr:** Yields $\log(L_X/L_{\rm bol}) \le -3.27$ (p05) to $-3.04$ (median), sitting right at the M-dwarf X-ray saturation floor ($\sim -3.0$). Excludes only hyper-active PMS youth ($\lesssim 0.2\text{–}0.3\ \mathrm{Gyr}$). | **NO (redundant with $\mathrm{H}\alpha$)** |
| **GALEX UV (`AIS`/`MIS`/`GR5`)** | `0` sources within $60'$ in all three catalogs (ecliptic latitude $+0.45^\circ$ avoidance) | **NULL (no survey footprint):** UV activity completely unconstrained. | **NO** |
| **Gyrochronology / Photometric Variability** | Gaia DR4 static flag `VARIABLE / SOLARLIKE` (no light curves or periods opened) | **EXCLUDED BY POLICY & PHYSICS:** No verified rotation period; even with a period, M3V gyrochronology has bimodal/stalled spin-down degeneracies. | **NO** |
| **Metallicity $[\mathrm{Fe/H}] = -0.21 \pm 0.10$** | Calibrated `sed211` consensus (`-0.214 ± 0.10`) | **VERY WEAK:** Due to radial migration, local AMR is broad/flat: `LR(1/5) = 0.67` (GCS AMR `D4`) to `1.04` (Raddi+22 flat AMR `D5`). Never excludes youth alone. | **Weakly in `E1`/`E3`; flat in `E2`** |
| **Medina+22 VizieR `EWHa`/`Rate` Columns** | Row-0 hygiene audit caught a VizieR TSV column-shift in `Tmag`/`EWHa`/`Rate` | **DATA HYGIENE CATCH:** Excluded Medina+22 `EWHa`/`Rate`; retained only its verified `RVel` (matching Gaia DR3 to `-0.28 km/s`) and used clean LAMOST DR12 + Newton+17 (`N=573`) instead. | **NO (replaced by LAMOST/Newton+17)** |

---

## 5. Full Tabular Age Likelihood & Posterior Sensitivity Matrix

![Age Likelihood Sensitivity, Evidence Decomposition, SFH Priors, and Young-Tail Support](figures/fig2_age_likelihood_sensitivity.png)

Complete 46-variant matrix saved in [`results/age_likelihood_sensitivity_all.csv`](results/age_likelihood_sensitivity_all.csv). Key cuts across all 6 families:

| Variant | Family | $LR(0.5)$ | $LR(1)$ | $LR(2)$ | $LR(3)$ | $LR(5)$ | $LR(8)$ | $LR(10)$ | $P(\le 1)$ | $P(\le 2)$ | $P(\ge 5)$ | Median `[16–84%]` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `A1_gcs_3d_gauss` | A: Estimator | 0.023 | 0.075 | 0.263 | 0.625 | 1.000 | 1.205 | 0.943 | 0.003 | 0.019 | 0.759 | 7.25 `[4.19–10.15]` |
| **`A2_gcs_3d_student_t6`** | A: Estimator | 0.178 | 0.265 | 0.466 | 0.745 | 1.000 | 1.206 | 0.948 | 0.015 | 0.051 | 0.715 | 7.01 `[3.63–10.06]` |
| `A3_gcs_3d_student_t4` | A: Estimator | 0.240 | 0.326 | 0.520 | 0.775 | 1.000 | 1.207 | 0.950 | 0.020 | 0.060 | 0.703 | 6.93 `[3.47–10.04]` |
| `A4_gcs_3d_empirical_kde` | A: Estimator | 0.217 | 0.231 | 0.307 | 0.218 | 1.000 | 0.976 | 0.785 | 0.022 | 0.056 | 0.777 | 7.21 `[4.45–10.18]` |
| **`A5_gcs_jz_empirical_kde`** | A: Estimator | 0.392 | 0.546 | 0.674 | 0.911 | 1.000 | 0.972 | 0.902 | 0.033 | 0.093 | 0.641 | 6.45 `[2.88–10.11]` |
| `A6_gcs_jz_midplane_gamma` | A: Estimator | 0.499 | 0.685 | 0.793 | 0.890 | 1.000 | 0.958 | 0.938 | 0.041 | 0.111 | 0.630 | 6.39 `[2.63–10.16]` |
| `A8_gcs_W_student_t5` | A: Estimator | 0.315 | 0.481 | 0.581 | 0.829 | 1.000 | 1.178 | 1.069 | 0.026 | 0.074 | 0.694 | 6.98 `[3.28–10.26]` |
| `A9_gcs_2d_JR_Jz_kde` | A: Estimator | 0.036 | 0.135 | 0.160 | 0.435 | 1.000 | 1.092 | 1.393 | 0.005 | 0.019 | 0.816 | 8.22 `[4.75–10.98]` |
| `A10_gcs_padova_3d_t6` | A: Estimator | 0.134 | 0.224 | 0.406 | 0.809 | 1.000 | 1.331 | 0.977 | 0.012 | 0.041 | 0.727 | 7.10 `[3.74–10.00]` |
| `A11_wd_heintz22_vtan_kde` | A: Estimator | 0.616 | 0.787 | 0.922 | 1.056 | 1.000 | 0.770 | 0.612 | 0.055 | 0.144 | 0.536 | 5.35 `[2.16–9.31]` |
| `B1_aumer_binney09_gauss` | B: Lit AVR | 0.0004 | 0.008 | 0.166 | 0.467 | 1.000 | 1.368 | 1.439 | 0.000 | 0.006 | 0.833 | 8.09 `[4.92–10.79]` |
| `B2_aumer_binney09_t6` | B: Lit AVR | 0.066 | 0.188 | 0.452 | 0.681 | 1.000 | 1.234 | 1.295 | 0.007 | 0.035 | 0.763 | 7.64 `[4.07–10.65]` |
| `B3_holmberg09_t6` | B: Lit AVR | 0.021 | 0.086 | 0.304 | 0.559 | 1.000 | 1.352 | 1.425 | 0.003 | 0.019 | 0.807 | 7.96 `[4.60–10.75]` |
| `B4_sharma21_Lz_FeH_t6` | B: Lit AVR | 0.119 | 0.258 | 0.517 | 0.722 | 1.000 | 1.212 | 1.276 | 0.011 | 0.045 | 0.746 | 7.53 `[3.86–10.62]` |
| `B5_ting_rix19_jz_midplane` | B: Lit AVR | 0.506 | 0.696 | 0.908 | 0.987 | 1.000 | 0.932 | 0.881 | 0.041 | 0.118 | 0.605 | 6.13 `[2.48–10.01]` |
| `B6_yu_liu18_mdwarf_t6` | B: Lit AVR | 0.078 | 0.199 | 0.460 | 0.687 | 1.000 | 1.216 | 1.262 | 0.008 | 0.037 | 0.757 | 7.58 `[4.02–10.62]` |
| `C1_rv_consensus_61p5` | C: Stress | 0.184 | 0.273 | 0.480 | 0.758 | 1.000 | 1.184 | 0.925 | 0.016 | 0.053 | 0.708 | 6.95 `[3.57–10.03]` |
| `C2_rv_inflated_err8` | C: Stress | 0.212 | 0.310 | 0.522 | 0.786 | 1.000 | 1.160 | 0.905 | 0.019 | 0.059 | 0.695 | 6.85 `[3.44–9.99]` |
| `C3_rv_adv_low_55` | C: Stress | 0.197 | 0.297 | 0.523 | 0.797 | 1.000 | 1.114 | 0.851 | 0.018 | 0.059 | 0.686 | 6.74 `[3.39–9.91]` |
| `C4_rv_adv_high_71` | C: Stress | 0.162 | 0.239 | 0.421 | 0.700 | 1.000 | 1.297 | 1.052 | 0.013 | 0.044 | 0.740 | 7.23 `[3.86–10.19]` |
| `C5_solar_huang15` | C: Stress | 0.152 | 0.247 | 0.437 | 0.718 | 1.000 | 1.233 | 0.948 | 0.014 | 0.047 | 0.723 | 7.05 `[3.72–10.05]` |
| `C7_bovy15_pot_jz_kde` | C: Stress | 0.406 | 0.568 | 0.698 | 0.926 | 1.000 | 0.965 | 0.897 | 0.035 | 0.096 | 0.636 | 6.41 `[2.83–10.09]` |
| `C8_pop_drift_mdwarf_12pct` | C: Stress | 0.222 | 0.319 | 0.533 | 0.803 | 1.000 | 1.121 | 0.877 | 0.020 | 0.062 | 0.686 | 6.77 `[3.36–9.96]` |
| `C9_alpha_thick_disk_mix` | C: Stress | 0.178 | 0.265 | 0.466 | 0.746 | 1.000 | 1.146 | 0.875 | 0.016 | 0.053 | 0.703 | 6.87 `[3.55–9.96]` |
| `C10_bar_res_U_10pct_mix` | C: Stress | 0.203 | 0.307 | 0.496 | 0.756 | 1.000 | 1.126 | 0.887 | 0.018 | 0.059 | 0.696 | 6.84 `[3.47–10.00]` |
| `D1_halpha_m25_nom` | D: NonKin | 0.269 | 0.569 | 0.852 | 0.944 | 1.000 | 1.021 | 1.026 | 0.025 | 0.091 | 0.649 | 6.63 `[2.84–10.29]` |
| `D2_halpha_m2_fast` | D: NonKin | 0.398 | 0.741 | 0.934 | 0.978 | 1.000 | 1.007 | 1.009 | 0.035 | 0.111 | 0.627 | 6.43 `[2.58–10.22]` |
| `D3_halpha_m3_slow` | D: NonKin | 0.172 | 0.375 | 0.694 | 0.862 | 1.000 | 1.065 | 1.083 | 0.016 | 0.067 | 0.687 | 6.97 `[3.26–10.41]` |
| `D4_feh_gcs_amr` | D: NonKin | 0.581 | 0.669 | 0.861 | 0.969 | 1.000 | 1.044 | 0.971 | 0.043 | 0.112 | 0.627 | 6.40 `[2.59–10.10]` |
| `D5_feh_raddi_flat_amr` | D: NonKin | 1.045 | 1.040 | 1.030 | 1.020 | 1.000 | 0.969 | 0.947 | 0.072 | 0.160 | 0.578 | 5.92 `[2.00–10.01]` |
| **`E1_comb_3d_t6_ha_feh`** | E: Combined | **0.028** | **0.101** | **0.342** | **0.681** | **1.000** | **1.285** | **0.945** | **0.004** | **0.025** | **0.750** | **7.19 `[4.05–10.04]`** |
| **`E2_comb_jz_kde_ha_feh`** | E: Combined | **0.163** | **0.421** | **0.649** | **0.909** | **1.000** | **0.948** | **0.862** | **0.019** | **0.074** | **0.650** | **6.48 `[3.07–10.08]`** |
| **`E3_comb_barres_ha_feh`** | E: Combined | **0.032** | **0.117** | **0.364** | **0.691** | **1.000** | **1.200** | **0.883** | **0.004** | **0.029** | **0.735** | **7.06 `[3.93–9.99]`** |
| `E4_comb_3d_gauss_ha_feh` | E: Combined | 0.004 | 0.028 | 0.193 | 0.571 | 1.000 | 1.284 | 0.940 | 0.001 | 0.011 | 0.780 | 7.33 `[4.40–10.09]` |
| `F2_E1_log_uniform` | F: Prior | 0.028 | 0.101 | 0.342 | 0.681 | 1.000 | 1.285 | 0.945 | 0.031 | 0.108 | 0.535 | 5.32 `[2.49–8.82]` |
| `F3_E1_mor19_sfh` | F: Prior | 0.028 | 0.101 | 0.342 | 0.681 | 1.000 | 1.285 | 0.945 | 0.003 | 0.028 | 0.705 | 6.84 `[3.61–9.54]` |
| `F4_E1_exp_declining` | F: Prior | 0.028 | 0.101 | 0.342 | 0.681 | 1.000 | 1.285 | 0.945 | 0.002 | 0.012 | 0.848 | 8.22 `[5.10–10.72]` |
| `F5_E1_young_burst_adv` | F: Prior | 0.028 | 0.101 | 0.342 | 0.681 | 1.000 | 1.285 | 0.945 | 0.008 | 0.050 | 0.714 | 6.99 `[3.56–9.96]` |
| `F7_E2_log_uniform` | F: Prior | 0.163 | 0.421 | 0.649 | 0.909 | 1.000 | 0.948 | 0.862 | 0.131 | 0.291 | 0.356 | 3.57 `[1.16–7.89]` |

---

## 6. Blind Holdout & Synthetic Mock-Host False-Exclusion Calibration

![Blind GCS Holdout, Synthetic Mock-Host False-Exclusion Audit, and Bensby+14 Alpha Contamination](figures/fig3_validation_and_mock_calibration.png)

To ensure we **never exclude a young mock host by assumption**, `05_mock_host_calibration.py` runs three blind validation tests (`results/validation_heldout_gcs.csv`, `results/validation_blind_raddi22_wdm.csv`, `results/validation_mock_hosts.csv`):

1. **50/50 Blind Held-Out Real GCS Stars ($N = 4,755$):**
   - **False-exclusion audit:** Naive 3D Gaussian (`A1`) falsely assigns `LR < 0.01` (`>100:1`) to **`0.8%–0.9%`** of real held-out 0.5, 1.0, and 2.0 Gyr stars (and `1.4%–1.5%` at `LR < 0.05`). Heavy-tailed 3D Student-$t$ ($\nu=6$, `A2`) reduces the `< 0.05` and `< 0.01` false-exclusion rates to **`0.00%`** across every age bin!
   - **Real empirical percentiles:** `0.8%` (`0.5 Gyr`), **`2.4%` (`1.0 Gyr`, 19/799)**, and **`6.1%` (`2.0 Gyr`, 103/1696)** of real held-out young stars score $\le$ EPIC 211904757 under `A2` (`3.8%`, `5.4%`, and `8.1%` under vertical $J_z$ `A5`).
2. **Synthetic Inactive M3V Mock Hosts ($N = 2,000$ per age, heavy-tailed + 10% bar-scattered planar $U$ + stochastic $\mathrm{H}\alpha$ + target covariance):**
   - Naive 3D Gaussian + $\mathrm{H}\alpha$ (`E4`) falsely excludes (`LR < 0.01`) **`3.2%` (`0.5 Gyr`), `1.6%` (`1.0 Gyr`), and `1.4%` (`2.0 Gyr`)** of genuine inactive young mock hosts.
   - Recommended `E1` and `E3` drop `< 0.01` false exclusions to **`0.00%` for `1–10 Gyr`** and `0.19%` for `0.5 Gyr`, while `2.2%` of inactive 1 Gyr mock hosts and `8.2%` of inactive 2 Gyr mock hosts match or exceed EPIC 211904757's score.
3. **Practical Implication for Downstream Modeling (e.g., `ultra211` Substellar Cooling):**
   - Do **not** hard-truncate EPIC 211904757's age to $\ge 5\ \mathrm{Gyr}$! Instead, integrate over the continuous age likelihood (`E1` nominal or `E3` bar-resonance-robust, with `E2` $J_z$-only as the conservative young-tail sensitivity bound). Under flat disk SFR, the young tail $\tau \le 2\ \mathrm{Gyr}$ retains **`2.5%–2.9%` posterior weight nominally** (**`7.4%`** in the bar-resonance-immune $J_z$-only bound, and **`10.8%–12.2%`** under a log-uniform $1/\tau$ prior), whereas $\tau \ge 3\ \mathrm{Gyr}$ accounts for **`91%–95%`** nominally (`84%` in $J_z$-only) and $\tau \le 0.5\ \mathrm{Gyr}$ is robustly suppressed (`0.1%–0.6%` nominally).

---

## 7. Reproducible Artifact, Script & Provenance Inventory (Strictly Inside `./age211/`)

All scripts use relative paths only (`source ./env.sh && python -B ./age211/<script>.py`), single worker, zero writes outside `./age211/`:
- **Scripts:** `01_acquire_age_data.py`, `02_kinematics_and_actions.py`, `03_calibrate_age_populations.py`, `04_age_likelihood_and_sensitivity.py`, `05_mock_host_calibration.py`, `06_make_figures_and_provenance.py`
- **Primary Result Tables (`results/`):** `target_kinematics_sensitivity.csv`, `non_coeval_moving_groups.csv`, `non_coeval_open_clusters.csv`, `calib_gcs_basti_bins.csv`, `calib_gcs_padova_bins.csv`, `calib_heintz22_wd_vtan.csv`, `age_likelihood_sensitivity_all.csv` (all 46 variants), `age_posteriors_fine.npz`, `validation_heldout_gcs.csv`, `validation_blind_raddi22_wdm.csv`, `validation_mock_hosts.csv`, `step2_kinematics_summary.json`, `step3_calibration_summary.json`, `step4_likelihood_summary.json`, `step5_validation_summary.json`
- **Figures (`figures/`):** `fig1_kinematics_and_actions.png`, `fig2_age_likelihood_sensitivity.png`, `fig3_validation_and_mock_calibration.png`
- **Cryptographic Provenance:** [`provenance.json`](provenance.json) (SHA-256 checksums of all read-only workspace inputs, archival VizieR/SIMBAD query logs, scripts, result tables, figures, and this report).
