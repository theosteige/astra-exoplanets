# Pre-Data Analysis Protocol: Gaia DR4 Epoch Astrometry for EPIC 211904757

- **Status**: LOCKED PRIOR TO TARGET DATA ACCESS
- **Target**: EPIC 211904757 / TIC 175264879 / Gaia DR4 `source_id = 660995883467817472`
- **Forecast Reference**: `./astra-exoplanets/habitable-zone/reports/epic211904757/external/prediction.json`
  - Remote commit: `c07a55ff425eaf1d01502851706729853cefa5ad`
  - SHA-256 verified: `977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3`
- **K2 Transit Context (for period reference only; zero light curves accessed)**:
  - $P_{\rm K2} = 26.6715243604\,\mathrm{d}$, duration $\sim 1.5\,\mathrm{hr}$, depth $\sim 1000\,\mathrm{ppm}$
  - TRICERATOPS FPP $19.58\%$ dominated by STP (planet on unseen bound secondary)
- **Science Goal**: Rigorous, RV-independent, empirical Gaia DR4 `EPOCH_ASTROMETRY` test and exclusion profile for bound luminous companions over $M_2 \in [0.10, 0.323]\,M_\odot$ and $a \in [0.015, 300]\,\mathrm{au}$.

---

## 1. Scope & Data Hygiene Rules

1. **Allowed Data Products**:
   - Gaia DR4 `EPOCH_ASTROMETRY` (`Golden_sample/EpochAstrometryGoldenSample` via anonymous CDN HTTP Range queries if $G < 16$ mag; fallback ESA/mirror DataLink `EPOCH_ASTROMETRY` if $G \ge 16$ mag).
   - Gaia DR4 static astrometric/photometric summary tables (`GaiaSource`, `Non-single_stars/*`, `SpuriousSignal`, `Astrophysical_parameters` static fields only) and official VOParquet/ESA documentation.
   - Local sky control stars from the same Gaia DR4 `EPOCH_ASTROMETRY` and `GaiaSource` partitions.
2. **Strictly Forbidden Data**:
   - Zero Gaia `EPOCH_IMAGE` or any other imaging cutouts.
   - Zero Gaia XP/RVS spectra or RV time series.
   - Zero Gaia epoch photometry, K2, TESS, or any other light curves / flux time series.
   - Zero reading of other sub-agent directories or threads.
3. **Archive Politeness & Resource Caps**:
   - Prefer anonymous CDN bulk VOParquet mirror (`https://cdn.gea.esac.esa.int/Gaia/gdr4/`) using targeted HTTP Range reads (`duckdb httpfs`), throttled with no burst queries.
   - Single-threaded CPU (`OMP/OPENBLAS/MKL/BLIS/NUMEXPR/VECLIB=1`), `< 1 GB` RSS, `< 220 MiB` disk inside `./astrom211`, maintaining `> 13 GiB` free disk space.
   - Full provenance recorded in `./astrom211/provenance.json` (URLs, byte sizes, MD5 entries from upstream `_MD5SUM.txt`, UTC timestamps, SHA-256 hashes of all local files).

---

## 2. Pre-Committed Blinded Control Design

Before unblinding target residuals, we construct two control cohorts from the same Gaia DR4 HEALPix `region` (ensuring identical Gaia scanning law cadence and scan-angle distribution):

1. **Local Matched Field Control Sample ($N = 20$)**:
   - Selected strictly from static `GaiaSource` cuts around the target's sky region (`region` match, angular separation $\Delta\theta < 5^\circ$, excluding the target itself):
     - $|G - G_{\rm target}| \le 0.5\,\mathrm{mag}$ (if fewer than 20 stars match, widen symmetrically to $\pm 0.75$ mag)
     - $|(G_{\rm BP}-G_{\rm RP}) - (G_{\rm BP}-G_{\rm RP})_{\rm target}| \le 0.4\,\mathrm{mag}$ (if fewer than 20, widen to $\pm 0.6$ mag)
     - `astrometric_n_good_obs_al >= 0.7 * target_n_good_obs_al`
     - Present in `EpochAstrometryGoldenSample` (i.e. $G < 16$ mag)
   - Deterministic selection: sort candidates by angular distance to target and take the nearest 20 (deterministic, zero cherry-picking).
   - **Clean Single-Star Calibration Subset**: From the 20 local matched controls (plus up to 15 additional nearest clean single stars if fewer than 12 of the 20 are clean), define clean controls strictly by static criteria:
     - $0.85 \le \mathrm{RUWE} \le 1.15$
     - `astrometric_excess_noise == 0.0`
     - `ipd_frac_multi_peak == 0`
     - Absent from `NssTwoBodyOrbit` and `NssAccelerationAstro`
   - **Blinding**: Assign anonymized labels (`STAR_00`..`STAR_N`) to the target and all controls, run the complete residual, acceleration, and blind periodogram pipeline identically on every star, and archive the blinded diagnostic table before mapping labels back to `source_id`.
2. **Positive Control Cohort ($N \ge 3$)**:
   - Select 3 stars in the same sky region with $G \in [13.0, 15.9]$ mag that have published solutions in Gaia DR4 `NssTwoBodyOrbit` (spanning short, intermediate, and long periods where available) and/or `NssAccelerationAstro`, to verify end-to-end recovery of true orbital period, astrometric amplitude, acceleration vector, and sign conventions.

---

## 3. Astrometric Observation Model & Noise Calibration

Verified prior to target access on unrelated region-000 star `38655544960` (reproducing catalog `GaiaSource` parameters to $< 0.01\,\mu\mathrm{as}$ and `astrometric_chi2_al` to $0.01$ out of $779.7$):

1. **Barycentric Time**:
   $$t_{k,j} = \frac{(\texttt{obs\_time\_tcb}_{k,j} + \texttt{obs\_time\_bary\_corr}_k)\times 10^{-9}}{365.25 \times 86400} + 2010.0 - t_{\rm ref}, \qquad t_{\rm ref} = 2017.5\,\mathrm{yr}$$
2. **Baseline Along-Scan Model** (relative to `ra0`, `dec0`):
   - **5-parameter model**:
     $$w_{5p}(t, \psi) = \Delta\alpha^*\sin\psi + \Delta\delta\cos\psi + \varpi\,\Pi_{\rm AL} + \mu_{\alpha^*} t\sin\psi + \mu_\delta t\cos\psi$$
   - **6-parameter model** (if `astrometric_params == 95`, and always run as sensitivity variant):
     $$w_{6p}(t, \psi) = w_{5p}(t, \psi) - c_{\rm AL}\,\Delta\nu_{\rm eff}$$
   - Primary baseline matches the catalog solution type (`astrometric_params == 31` $\to$ 5p; `astrometric_params == 95` $\to$ 6p), with the alternative always reported as a sensitivity check.
3. **CCD Selection & FoV-Transit Reduction**:
   - Primary CCD cut: `used_by_agis_al == True`, finite `centroid_pos_al`, `centroid_pos_error_al > 0`.
   - Sensitivity cuts: (a) all AF CCDs (indices 1..9, including AGIS-rejected outliers), (b) excluding transits with `multipeak == True` or `blended == True`, (c) CCD-level vs FoV-transit-averaged inference.
   - Because each Gaia FoV transit spans $\sim 44\,\mathrm{s} \ll P_{\min} \approx 1\,\mathrm{d}$, primary orbital inference operates on **FoV-transit-averaged** AL coordinates:
     $$\bar{w}_k = \frac{\sum_j w_{k,j} \sigma_{k,j}^{-2}}{\sum_j \sigma_{k,j}^{-2}}, \qquad \sigma_{{\rm tr},k} = \left(\sum_j \sigma_{k,j}^{-2}\right)^{-1/2}$$
     with inverse-variance weighted transit mean time $\bar{t}_k$, $\overline{\sin\psi}_k$, $\overline{\cos\psi}_k$, $\Pi_{{\rm AL},k}$, $\bar{c}_{{\rm AL},k}$.
4. **Empirical Transit-Level Systematic Noise Calibration**:
   - Intra-transit correlated attitude/calibration noise causes clean single stars to exhibit $\chi^2_{\rm red,tr} \gtrsim 1.0$.
   - From the clean single-star local controls, fit a quadrature transit-level systematic noise floor $\sigma_{\rm floor} \ge 0$ (and multiplicative inflation $s_{\rm tr} \ge 1$) such that $\sigma_{{\rm eff},k}^2 = \sigma_{{\rm tr},k}^2 + \sigma_{\rm floor}^2$ gives median $\chi^2_{\rm red,tr} = 1.00$ across clean controls.
   - **Conservative Inflation Safeguard**: For target exclusion limits, adopt $\sigma_{{\rm use},k} = \sqrt{\sigma_{{\rm tr},k}^2 + \sigma_{\rm floor,cal}^2}$ inflated if necessary so that the target's own null reduced chi-squared satisfies $\chi^2_{\rm red,null} \le 1.0$ (if target has excess scatter, we inflate errors for conservative exclusion AND explicitly flag/investigate the excess scatter as a potential companion signal rather than hiding it!). Report results under:
     - `calibrated` (primary: control-calibrated $\sigma_{\rm floor}$),
     - `raw_formal` (uninflated $\sigma_{{\rm tr},k}$),
     - `conservative_jitter` (control-calibrated $\sigma_{\rm floor}$ plus 90th-percentile control jitter floor).

---

## 4. Pre-Committed Detection & Diagnostic Tests

1. **Null Residual Diagnostics**:
   - CCD-level and transit-level $\chi^2$, reduced $\chi^2$, $p$-value, within-transit vs between-transit ANOVA ratio.
   - Outlier robustness (leave-one-transit-out max $\Delta\chi^2$, Huber/MAD scatter vs RMS).
   - Systematics correlations: Spearman $r$ and $p$-value of transit residuals against $\bar{t}_k$, $\sin\psi_k$, $\cos\psi_k$, $\sin 2\psi_k$, $\cos 2\psi_k$, `g_mag`, `ac_rate`, `sub_pixel_coord`, `source_dist_to_last_ci`, and `colour_factor_al`.
   - Scan-angle coverage isotropy (eigenvalue ratio of $\sum (\sin\psi, \cos\psi)^T (\sin\psi, \cos\psi)$).
2. **Acceleration (7p) & Jerk (9p) Tests**:
   - Exact WLS fits for 7p ($+ \frac{1}{2}a_{\alpha^*} t^2\sin\psi + \frac{1}{2}a_\delta t^2\cos\psi$) and 9p ($+ \frac{1}{6}j_{\alpha^*} t^3\sin\psi + \frac{1}{6}j_\delta t^3\cos\psi$).
   - Detection criterion (pre-committed): significant acceleration if $\Delta\chi^2_{7p-5p}$ exceeds BOTH the formal $p < 10^{-3}$ threshold ($\Delta\chi^2 > 13.82$) AND the 95th percentile of clean local controls.
3. **Blind Keplerian Periodogram & Targeted K2-Period Test**:
   - Dense frequency grid $P \in [1.0, 3000]\,\mathrm{d}$ ($\Delta f = 1/(5 T_{\rm span})$), exact linear Thiele-Innes fit jointly with 5p/6p baseline for $e=0$ (and coarse eccentric check $e \in \{0.3, 0.6\}$).
   - Pre-committed blind detection criterion: $\max_P \Delta\chi^2(P)$ exceeds the 99th percentile of clean local controls (and formal FAP $< 10^{-3}$).
   - Targeted test at $P_{\rm K2} = 26.6715243604\,\mathrm{d}$ (fixed period, 4 linear Thiele-Innes parameters): detection if $\Delta\chi^2(P_{\rm K2}) > 18.47$ ($p < 10^{-3}$, 4 dof), plus upper limit on photocenter semimajor axis $\alpha_{\rm phot}(P_{\rm K2})$.

---

## 5. Physical Along-Scan Forward Model & Companion Exclusion Grid

1. **Stellar Mass & Gaia $G$-Band Flux Ratio Model (Photocenter Blindness)**:
   - Nominal primary mass: $M_1 = 0.323\,M_\odot$ (bracketing sensitivity runs at $M_1 = 0.29\,M_\odot$ and $0.36\,M_\odot$ from `prediction.json`).
   - Empirical M-dwarf Gaia $G$-band Mass-Luminosity Relation (MLR): calibrated from Pecaut & Mamajek (2013; updated Mamajek 2022 table) / Mann et al. (2019) $M_G(M)$ for $M \in [0.08, 0.45]\,M_\odot$, cross-checked against the target's observed Gaia DR4 $M_G = G + 5\log_{10}(\varpi/100)$.
   - Flux ratio $\ell_G(M_1, M_2) = 10^{-0.4 [M_G(M_2) - M_G(M_1)]}$.
   - Unresolved photocenter factor:
     $$f_{\rm phot}(q, \ell_G) = \left|\frac{q}{1+q} - \frac{\ell_G}{1+\ell_G}\right|, \qquad \alpha_{\rm phot} = f_{\rm phot} \cdot a \cdot \varpi$$
   - Explicitly model and report sensitivity to:
     - **Nominal unresolved MLR** ($\ell_G = \ell_G^{\rm MLR}(M_1, M_2)$, capturing exact photocenter blindness as $q \to 1$),
     - **PSF-resolved transition model** (accounting for Gaia AL PSF resolution $\rho_{\rm PSF} \approx 0.15''$ to window edge $\sim 0.7''$, where resolved companions no longer cancel the primary's reflex motion so $f_{\rm phot} \to \frac{q}{1+q}$ at $\rho > 0.7''$),
     - **MLR uncertainty brackets** ($\Delta M_G \pm 0.30\,\mathrm{mag}$ on companion luminosity, shifting the flux ratio by $10^{\mp 0.12}$),
     - **Photometry-conserving blended binary** ($L_G(M_1') + L_G(M_2') = L_{G,\rm obs}$ for given $q$, verifying how $M_1$ shifts downward when $q \to 1$),
     - **Dark companion limit** ($\ell_G = 0$, upper bound on pure gravitational sensitivity).
2. **Exact Projected Orbital Likelihood**:
   - For each orbital draw $\theta = (a, q, e, \cos i, \omega, \Omega, M_0)$:
     - Solve Kepler's equation $E - e\sin E = M_0 + \frac{2\pi}{P}\bar{t}_k$ to $< 10^{-11}\,\mathrm{rad}$.
     - Compute exact photocenter sky-plane displacement $(\Delta\alpha^*_{\rm orb}, \Delta\delta_{\rm orb})$ via Thiele-Innes constants $(A, B, F, G)$ and project onto the real Gaia scan angles:
       $$m_k(\theta) = \Delta\alpha^*_{\rm orb}(\bar{t}_k)\,\overline{\sin\psi}_k + \Delta\delta_{\rm orb}(\bar{t}_k)\,\overline{\cos\psi}_k$$
     - Analytically profile out the full 5p/6p astrometric baseline $\mathbf{X}$:
       $$\mathbf{m}_\perp(\theta) = \mathbf{m}(\theta) - \mathbf{X}(\mathbf{X}^T\mathbf{W}\mathbf{X})^{-1}\mathbf{X}^T\mathbf{W}\mathbf{m}(\theta)$$
       $$\Delta\chi^2(\theta) = \mathbf{m}_\perp^T \mathbf{W} \mathbf{m}_\perp - 2\,\mathbf{r}_0^T \mathbf{W} \mathbf{m}_\perp$$
       $$\Delta\ln\mathcal{L}(\theta) = -\frac{1}{2}\Delta\chi^2(\theta)$$
     - Exact per-draw exclusion metrics: $\Delta\chi^2 > 4.0$ ($2\sigma$), $\Delta\chi^2 > 9.0$ ($3\sigma$, primary per-draw criterion), $\Delta\chi^2 > 16.0$ ($4\sigma$), AND marginalized likelihood ratio (Bayes factor) $\mathrm{BF} = \langle \exp(\Delta\ln\mathcal{L}) \rangle$ across random isotropic orientations ($\cos i \sim U[-1,1]$, $\omega, \Omega, M_0 \sim U[0, 2\pi)$).
3. **Compact Reproducible Per-Draw Exclusion Deliverable**:
   - Grid over $(a, q, e)$ spanning $a \in [0.015, 300]\,\mathrm{au}$ (45 log-spaced grid points covering short-period, resonance/1-yr, intermediate, acceleration, and wide regimes), $q \in [0.10/0.323, 1.0]$ (18 grid points with extra density near $q \in [0.85, 1.00]$ to resolve photocenter blindness), $e \in \{0.0, 0.2, 0.4, 0.6, 0.8\}$ (plus thermal/Beta eccentricity prior integration), and deterministic seeded orientation draws ($N_{\rm orient} = 200$ per $(a, q, e)$ cell for grid summaries + a standalone compact Monte Carlo draw table of $N_{\rm draw} = 100{,}000$ draws over $(a, q, e, \cos i, \omega, \Omega, M_0)$ saved as Parquet/NPZ with exact $\Delta\chi^2$ and $\Delta\ln\mathcal{L}$ for direct joint integration with RV, imaging, and FPP pipelines).

---

## 6. Fallback Plan

If `EPOCH_ASTROMETRY` for `660995883467817472` is absent from the Golden Sample CDN (e.g., if $G \ge 16$ mag) AND unavailable via throttled ESA/mirror DataLink:
- Document the exact HTTP/archive failure and status codes.
- Fall back to Gaia DR4 static `GaiaSource` 5p/6p solution, full covariance matrix, `ruwe`, `astrometric_chi2_al`, `astrometric_excess_noise`, `ipd_gof_harmonic_amplitude`, `Non-single_stars` tables, and `Auxiliary/CommandedScanLaw` + local control empirical sensitivity calibration, clearly labeled as **Summary-Level Fallback (No Epoch Astrometry)**.
