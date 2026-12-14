# Independent Calibrated K2 Sky Localization of the 26.6715-Day Signal on EPIC 211904757

- **Target:** EPIC 211904757 (TIC 175264879, Gaia DR4 `660995883467817472`, $K_p = 14.058$, $G = 14.660$, $d = 79.4\text{ pc}$, $\mu_{\alpha*} = +48.278\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.232\,\mathrm{mas\,yr^{-1}}$, $\varpi = 12.590\,\mathrm{mas}$ at `J2017.5`).
- **Signal characterized:** $T_0 = 2308.504583\text{ BKJD}$, $P = 26.67152436\text{ d}$, $T_{14} = 1.50\text{ h}$ ($0.06236\text{ d}$), depth $\sim 1000\text{ ppm}$ across 8 K2 long-cadence events: C5 ($j \in \{0,1,2\}$), C16 ($j \in \{36,37,38\}$), C18 ($j \in \{42,43\}$).
- **Masked old-dip hypothesis (`FORMER`):** Hard $\pm 0.50\text{ d}$ exclusion around BKJD `2318.311`, `3301.962`, and `3453.293` across all calibration, detrending, covariance, and injection windows.
- **Epistemic scope:** Strictly retrospective sky-localization characterization using only already spent local raw K2 C5/C16/C18 target pixel files, archived Kepler PRFs, local static metadata, and spent 211904757 analyses. No independent detection/recovery claim, no planet validation claim, no new observations, and zero target-based method selection.

---

## 1. Pre-Registered Blinding, Integrity Chain & Analytic Lower Bounds

1. **Cryptographic lock chain:**
   - Pre-unblinding protocol locked in [`PLAN.md`](PLAN.md) (`PLAN.sha256`: `3946352eeb8bcafbb8b2317e59cd2095e4acd41eb056821ffaaab4148354ccec`, UTC `2026-12-14T07:38:56Z`).
   - All inspection, hyperparameter tuning, blind raw-pixel injection benchmarking, and coverage calibration ran under a hard blinding guard (`allow_unblind=False` in [`src/k2_data.py`](src/k2_data.py)) that replaced all pixels within $\pm 0.50\text{ d}$ of the 8 target events with `NaN` in memory.
   - Winning pipeline and frozen Student-$t$ / Gaussian calibration parameters were locked in [`PIPELINE_LOCK.json`](PIPELINE_LOCK.json) (`PIPELINE_LOCK.sha256`: `bde62b861f5418a00fcd76bcbcd7857f1a985226c1d40c58dedc6bc2a9ab7209`, UTC `2026-12-14T08:07:32Z`) and verified at runtime before unblinding.
2. **Instrumental roll geometry & OOT PSF calibration (from masked data only):**
   - **Nearly orthogonal roll axes across campaigns:** C5 (Ch 46) roll PA $= 86.2^\circ$ (`E=-0.998, N=-0.066`), C18 (Ch 46) roll PA $= 87.5^\circ$ (`E=-0.999, N=-0.044`), whereas C16 (Ch 24) roll PA $= 12.6^\circ$ (`E=+0.219, N=+0.976`) — rotated by $\sim 75^\circ$. C5/C18 roll contaminates East while preserving North; C16 roll contaminates North while preserving East.
   - **PSF focus mismatch & independent roll-gradient verification:** The archived 2011 Kepler PRFs are `5–9%` sharper than the 2015–2018 K2 stellar images (`4.9%–11.8%` relative $L_2$ mismatch) and systematically overestimate spatial derivatives by `13–23%` relative to independent within-segment high-pass empirical OOT roll gradients (`amp ratio = 0.777 / 0.877 / 0.844` in C5/C16/C18). Fitting a smooth 2-parameter focus scale $(s_x, s_y)$ on the $50\times$-oversampled PRF strictly to masked `Train` OOT images (`C5: 0.907, 0.920`; `C16: 0.931, 0.948`; `C18: 0.951, 0.964`) cuts image mismatch to `2.1% / 6.0% / 4.0%` and brings the independent roll-gradient match to `cos = 0.989–0.994` and amplitude ratio `0.989 / 1.047 / 1.004`.
   - **Temporal roll autocorrelation & thruster resets:** Even after local 5.5-day pointing+time detrending, residual roll-dipole pointing errors exhibit strong lag-1..2 autocorrelation **within** continuous thruster segments (`ac1 = +0.60 / +0.72 / +0.61`, `ac2 = +0.24 / +0.39 / +0.35` in C5/C16/C18), dropping sharply **across** thruster resets (`dcad > 1` or `|ΔPOS_CORR| > 0.04 pix`, `ac2 = -0.05 / +0.09`). Treating cadences as temporally white (`C*(w@w)` in `METHODS.md`) both underestimates correlated dipole variance and forfeits optimal spatio-temporal Kriging of smooth pointing drift from adjacent OOT cadences.
3. **Analytic Cramér-Rao Lower Bounds (zero target flux used, 8 events at 1000 ppm):**

| Analytic Bound / Regime | $\sigma_\delta$ (ppm) | $\sigma_E$ (`"`) | $\sigma_N$ (`"`) | $r_{68}$ (`"`) | $r_{95}$ (`"`) | Physical Interpretation |
|---|---:|---:|---:|---:|---:|---|
| **CRLB-0:** Pure photon + read + sky (known pointing) | `75.2` | `0.162` | `0.165` | `0.247` | **`0.400`** | Absolute photon-noise floor for these K2 pixels |
| **CRLB-1:** Photon + read + sky + free 1D per-cadence roll | `75.5` | `0.335` | `0.201` | `0.404` | **`0.701`** | Orthogonal C5/C18 vs C16 roll protection floor |
| **CRLB-2:** Empirical masked OOT spatial cov (white) | `218.8` | `0.568` | `0.351` | `0.695` | `1.190` | Collapsed-time single-cadence spatial noise |
| **CRLB-3:** Empirical spatial + lag-1..4 roll correlation | `259.6` | `0.664` | `0.404` | `0.808` | `1.387` | Explains earlier `METHODS.md` empirical `1.31"` |
| **PM Differential CRLB:** Fixed-BG vs comoving (`0.313"` 3-yr drift) | — | — | — | — | — | Max noiseless $E[\Delta\chi^2] = \mathbf{0.742}$ (`0.86σ`): K2 alone cannot separate aligned fixed-BG via PM |
| **CFHT-2007.86 Fixed-BG CRLB:** Fixed-BG at 2007.86 target pos | — | — | — | — | — | Noiseless $E[\Delta\chi^2] = \mathbf{37.34}$ (`6.1σ`): K2 strongly probes the 2007.86 CFHT blind spot |

> **Photon-reuse discipline:** All K2 estimators (`M0`–`M6`, aperture centroids, PRF fits) share the exact same $\sim 2.9\times 10^7\,\mathrm{e}^-$/cadence photons and must **never** be multiplied as independent evidence.

---

## 2. Blinded Disjoint `Train` / `Audit` Benchmark, Preserved Failures & Coverage Calibration

Masked timelines were partitioned into alternating `4.0 d` blocks (`Train` = even: `72/74/48` non-overlapping windows in C5/C16/C18; `Audit` = odd: `65/73/44` strictly disjoint windows, $\ge 0.80\text{ d}$ from all 8 target and 3 `FORMER` events; `24` completely non-overlapping 8-event realizations in `Train` and `21` in `Audit`). All campaign calibrations `(sx, sy, g_emp_roll, ell_roll, alpha_brk)` and hyperparameters (`win_half_d=0.18 d`, `cov_shrink=0.10`, `seg_const_frac=0.50`, `drop_bit2048=True`) were tuned strictly on `Train` only and evaluated frozen on `Audit` with raw-pixel injections (both $\pm 1000\text{ ppm}$, signed offsets `0.25"–2.00"`, complete fixed-ICRS background paths, and unbroadened pure-PRF stress tests).

| Method | 45-Disjoint `r68 / r95` (`+1000` ppm) | `Audit` `sdE / sdN` | `Audit` Offset Slope (`0.25"–1.50"`) | `Audit` 95% Rej(0,0) Power (`1.0" / 1.5" / 2.0"`) | `Audit` Raw 95% Cov | **2-Fold OOS Student-$t$ Cov (`68% / 95%`)** | Calibration $(\kappa_t, \nu_t)$ / $\kappa_g$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`M5_JOINT_ST_HYBRID` (Primary Winner)** | **`0.738 / 1.268"`** | **`0.545 / 0.534"`** | **`0.911`** | **`50.0 / 77.1 / 93.8%`** | `68.1%` | **`69.8 / 95.6%`** | `(1.94, 10.0)` / `2.37` |
| `M4_JOINT_ST_PRF` (Joint ST + raw PRF) | `0.760 / 1.395"` | `0.583 / 0.554"` | `0.879` | `43.8 / 70.8 / 91.7%` | `64.4%` | `70.4 / 95.6%` | `(2.20, 10.0)` / `2.47` |
| `M3_HYBRID_WHITE` (White cov + cal PRF) | `0.824 / 1.462"` | `0.675 / 0.569"` | `0.898` | `37.5 / 68.8 / 87.5%` | `62.5%` | `67.8 / 96.2%` | `(2.18, 10.0)` / `2.69` |
| `M0_PRF_WHITE_BASE` (Nonlinear baseline) | `0.801 / 1.599"` | `0.733 / 0.551"` | `0.872` | `41.7 / 66.7 / 87.5%` | `58.1%` | `68.4 / 97.5%` | `(2.45, 10.0)` / `2.81` |
| `M6_JOINT_ST_ROLLGUARD` (`3×` roll var) | `0.853 / 1.564"` | `0.658 / 0.596"` | `0.915` | `39.6 / 77.1 / 91.7%` | `70.6%` | `73.5 / 96.2%` | `(1.61, 10.0)` / `2.05` |
| `M2_EMP2D_GRAD_FAIL` *(Preserved Fail)* | `1.135"` (`r=0` lin) | `0.493 / 0.436"` | **`0.801`** | `29.2 / 62.5 / 75.0%` | `66.2%` | *FAIL (C16 x-roll)* | `(2.02, 200)` / `2.03` |
| `M1_DIAG_COV_FAIL` *(Preserved Fail)* | `2.547"` (dim) | `0.822 / 1.042"` | `0.852` | **`14.6 / 14.6 / 18.8%`** | **`7.5%`** | *FAIL ($\kappa=45.9$)* | `(35.4, 12.0)` / `45.9` |

### Preserved Failures & Honest Assessment of Improvement
- **Preserved Failure #1 (`M1_DIAG_COV_FAIL`, ignoring pixel pointing coupling):** Raw 95% coverage collapses to **`7.5%`** (requiring `45.9×` $\chi^2$ inflation) and `1.5"` offset discrimination power collapses to **`14.6%`**.
- **Preserved Failure #2 (`M2_EMP2D_GRAD_FAIL`, unregularized 2D empirical OOT gradient):** Cross-roll high-pass motion is only `0.0018–0.0025 pix`, causing secular thermal/focus collinearity in C16 (`cos = -0.23` vs PRF), severely biasing offset scale (`slope = 0.801`, pure-PRF `1.0" E` recovered at `0.756"`) and collapsing `1.0"` rejection power to `29.2%`.
- **Preserved Failure #3 (Unconstrained signed flux & active M-dwarf flares):** Allowing arbitrary sign (`signed_flux=True`) on `Train` let unflagged positive M-dwarf stellar flares hijack dimming fits (`r95` exploded to `6.09"`). Likewise, injecting `-1000 ppm` brightenings onto `Audit` hit an unflagged `+2450 ppm` C18 flare (`tc=3457.676`), giving `r95_bri = 4.62"` across all nonlinear methods (`M0`–`M6`) while `+1000 ppm` dimmings remained immune (`r95_dim = 1.45"`). Similarly, leaving MAST `bit 2048` impulsive anomalies unmasked inside the core (`C5 tc=2341.261`, `C16 tc=3279.198`) injected `18–71` $\Delta\chi^2$ cosmic-ray dipoles; uniform `bit 2048` masking removed these cleanly.
- **Preserved Failure #4 (Artificially inflating roll variance `M6` & shifting coarse 1-pix residuals):** Over-inflating roll variance (`3×`, `M6`) degraded disjoint `r95` (`1.268"` $\to$ `1.564"`). Early prototyping of bilinear/spline shifting of the coarse 1-pixel target-PRF residual introduced Nyquist-aliasing Hessian kinks and was replaced with the $C^2$-smooth $50\times$-oversampled focus-calibrated PRF before freezing the benchmark.
- **Honest verdict on improvement:** On strictly disjoint non-overlapping 8-event cohorts, **`M5_JOINT_ST_HYBRID` genuinely improves upon the exact nonlinear baseline `M0_PRF_WHITE_BASE`**: cutting disjoint `r95` by **`20.7%`** (`1.599"` $\to$ `1.268"`), cutting `Audit` East roll scatter by **`25.6%`** (`0.733"` $\to$ `0.545"`), raising `1.0"–1.5"` offset rejection power by **`+8–10 pp`** (`41.7/66.7%` $\to$ `50.0/77.1%`), and reducing offset-scale bias (`0.872` $\to$ `0.911`; pure-PRF `1.0" E` stress test: `0.995"` vs `0.885"`). Relative to `METHODS.md`'s published fixed-depth linearized overlapping-shift `r95 = 1.31"`, our fully nonlinear, unknown-flux, heavy-tailed calibrated precision (`1.27"` disjoint / `1.31"` target contour) is **modestly comparable** and remains `~1.8×` above the roll-free photon floor (`0.701"`), confirming that residual non-Gaussian roll glitches ($\nu_t = 10, \kappa_t = 1.94$) fundamentally bound K2 single-target localization here.

![Blinded Audit Benchmark, Offset Discrimination, and Coverage Calibration](figures/fig1_blind_audit_benchmark.png)

---

## 3. Post-Lock Unblinded Target Characterization & Sensitivity Checks

With [`PIPELINE_LOCK.json`](PIPELINE_LOCK.json) verified, we unblinded the 8 events once. Geometry-only log-likelihood ratios $\ln \mathcal{L}_{\rm geom}^{(t)}(\theta; \theta_0)$ are strictly normalized to `0.00` at the comoving target `(0, 0)`, completely separated from monopole transit depth and SNR (`1078.6 ± 112.1 ppm`, formal `z = 9.63` in `M5`; consistent with `shape211`'s `1026.6 ± 102.5 ppm`).

| Subset / Hypothesis (`M5_JOINT_ST_HYBRID` Primary) | $\Delta E$ (`"`) | $\Delta N$ (`"`) | $r$ (`"`) | Calibrated `r68 / r95` (`"`) | $\Delta\chi^2_{\rm cal}(0)$ vs Target | $\ln\mathcal{L}_{\rm geom}^{(t)}(0)$ vs Target | Monopole Depth (ppm, separated) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **All-8 Comoving (common unknown flux)** | **`+0.122`** | **`+0.076`** | **`0.144`** | **`0.76 / 1.31`** | `0.00` | `0.00` | `1078.6 ± 112.1` (`z=9.63`) |
| All-8 Comoving (campaign-free unknown flux) | `+0.107` | `+0.159` | `0.192` | `0.87 / 1.60` | `0.00` | `0.00` | `1078.6 ± 112.1` (`z=9.81`) |
| All-8 Comoving (keep `bit 2048`) | `+0.122` | `+0.076` | `0.144` | `0.76 / 1.31` | `0.00` | `0.00` | `1078.6 ± 112.1` (`z=9.63`) |
| Drop C5-0 (thruster reset in transit) | `+0.103` | `+0.118` | `0.156` | `0.85 / 1.57` | `0.00` | `0.00` | `1070.6 ± 117.1` (`z=9.14`) |
| Drop C5-0&1 (reset + wing flare) | `+0.254` | `+0.088` | `0.269` | `1.04 / 2.04` | `0.00` | `0.00` | `1066.8 ± 129.1` (`z=8.26`) |
| Campaign 5 only (3 ev, roll $\approx$ E) | `-0.036` | `-0.588` | `0.590` | `1.96 / 2.91` | `0.00` | `0.00` | `1062.7 ± 183.2` (`z=5.80`) |
| Campaign 16 only (3 ev, roll $\approx$ N) | `+0.419` | `+1.211` | `1.282` | `2.31 / 3.30` | `0.00` | `0.00` | `1354.6 ± 200.9` (`z=6.74`) |
| Campaign 18 only (2 ev, roll $\approx$ E) | `+0.114` | `-0.012` | `0.114` | `3.11 / 4.95` | `0.00` | `0.00` | `824.9 ± 199.7` (`z=4.13`) |
| **Fixed-BG @ Gaia DR4 `2017.5`** | **`+0.099`** | **`+0.096`** | **`0.138`** | **`0.76 / 1.37`** | **`-0.19`** | **`+0.14`** | `1080.7 ± 112.0` (`z=9.65`) |
| Fixed-BG @ Gaia `2017.5` + annual parallax | `+0.100` | `+0.098` | `0.140` | `0.78 / 1.37` | `-0.20` | `+0.15` | `1080.9 ± 112.0` (`z=9.65`) |
| Fixed-BG @ UKIRT WFCAM `2016.06` | `+0.169` | `-0.036` | `0.172` | `0.78 / 1.33` | `-0.13` | `+0.09` | `1078.2 ± 111.8` (`z=9.64`) |
| **Fixed-BG @ CFHT MegaPrime `2007.86`** | **`+0.565`** | **`-0.793`** | **`0.974`** | `1.60 / 2.16` | **`+4.29`** | **`-2.46`** | `981.6 ± 108.1` (`z=9.08`) |
| *Companion `M0_PRF_WHITE_BASE` (All-8)* | *`+0.159`* | *`+0.167`* | *`0.230`* | *`0.92 / 1.67`* | *`0.00`* | *`0.00`* | *`1031.2 ± 90.5` (`z=11.40`)* |

- **Stability & C16 roll mitigation:** All 8 leave-one-event-out jackknife draws in `M5` lie within `r <= 0.33"` (`E in [-0.10", +0.25"]`, `N in [-0.04", +0.26"]`; full table in [`outputs/target_events_jackknife.csv`](outputs/target_events_jackknife.csv)). Compared to `M0`, joint spatio-temporal roll covariance cut the C16 `j=38` North excursion from `+4.22"` ($\Delta\chi^2=20.4$) to `+3.17"` ($\Delta\chi^2=10.7$), reduced C16 overall from `(+0.60", +1.51")` to `(+0.42", +1.21")` (well inside its calibrated 68% contour `2.31"`), pulled C18 from `(+0.71", +0.13")` to `(+0.11", -0.01")`, and tightened the calibrated 95% contour radius from `1.67"` (`M0`) to **`1.31"` (`M5`)**.
- **Nearest Gaia DR4 neighbor (`660995879171405952`, `16.09"` SE at `2017.5`):** Disfavored by $\Delta\chi^2_{\rm raw} = 92.66$ ($\Delta\chi^2_{\rm cal} = 39.06$, heavy-tailed Student-$t$ $\ln\mathcal{L}_{\rm geom}^{(t)} = \mathbf{-10.53}$, LR $= 2.7\times 10^{-5}$; campaign-free unknown flux gives $\ln\mathcal{L}_{\rm geom}^{(t)} = \mathbf{-10.70}$).

![Calibrated 2D Geometry-Only Likelihood Maps: Comoving and Fixed-BG at CFHT 2007.86](figures/fig2_sky_likelihood_maps.png)

---

## 4. Reusable Geometry-Only Likelihood for Integration with CFHT, WFCAM & Gaia

To integrate K2 spatial localization directly with earlier static imaging (`image211/REPORT.md`: CFHT MegaPrime $i$ `2007.86`, UKIRT WFCAM $K$ `2016.06`, Gaia DR4 `2017.5`) **without double-counting K2 transit SNR**, we export calibrated geometry-only log-likelihood ratios normalized to `0.0` at the comoving target `(0, 0)`:

| Separation $r$ (`"`) | **Comoving** $\min\Delta\chi^2_{\rm cal}$ | **Comoving** Cons. $\ln\mathcal{L}_t$ | **Comoving** Az-Mean $\mathrm{LR}_t$ | **Fixed-BG (`2017.5`)** Az-Mean $\mathrm{LR}_t$ | **Fixed-BG (`2007.86`)** Cons. $\ln\mathcal{L}_t$ | **Fixed-BG (`2007.86`)** Az-Mean $\mathrm{LR}_t$ | Archival Imaging Context (`image211`) |
|---:|---:|---:|---:|---:|---:|---:|---|
| `0.00"` | `+0.00` | `0.00` | `1.0000` | `1.1456` | **`-2.46`** | **`0.0853`** | CFHT `2007.86` clears `2017.5` pos ($\Delta i=5.3\text{--}7.6$); K2 disfavors `2007.86` pos `12:1` |
| `0.25"` | `-0.05` | `+0.04` | `0.8022` | `0.9356` | `-1.45` | `0.1051` | Bound companions untested by imaging & unconstrained by K2 |
| `0.50"` | `+0.57` | `-0.40` | `0.4407` | `0.5255` | `-0.59` | `0.1624` | Bound companions untested by imaging; mild K2 preference (`2.3:1`) |
| `0.60"` | `+1.03` | `-0.70` | `0.3174` | `0.3818` | `-0.31` | `0.1898` | CFHT $i$ inner limit ($\Delta i = 3.53$, $48\text{ AU}$) |
| `0.75"` | `+1.90` | `-1.24` | `0.1812` | `0.2208` | `+0.02` | `0.2212` | CFHT $i$ $\Delta i \approx 4.1$ |
| `1.00"` | `+3.74` | `-2.24` | **`0.0657`** | `0.0817` | `+0.21` | `0.2145` | UKIRT inner anchor (`0.00`); CFHT $\Delta i = 6.15$; K2 disfavors comoving `15:1` |
| `1.20"` | `+5.51` | `-3.06` | **`0.0298`** | `0.0373` | `+0.01` | `0.1574` | UKIRT $\Delta K = 1.82$; CFHT Mawet $5\sigma$ $\Delta i = 6.15$ |
| `1.50"` | `+8.34` | `-4.18` | **`0.0101`** | `0.0127` | `-0.78` | `0.0660` | UKIRT $\Delta K = 3.22$; CFHT $\Delta i = 6.65$; K2 disfavors comoving `99:1` |
| `2.00"` | `+12.84` | `-5.62` | **`0.00229`** | `0.00279` | `-2.70` | `0.00991` | CFHT $\Delta i = 7.70 > 7.50$ BEB floor; K2 disfavors comoving `437:1` |
| `2.50"` | `+16.73` | `-6.63` | `0.00074` | `0.00087` | `-4.57` | `0.00196` | UKIRT $\Delta K = 4.95$; CFHT $\Delta i > 7.9$ |
| `3.00"` | `+20.25` | `-7.42` | `0.00032` | `0.00036` | `-6.05` | `0.00061` | UKIRT $\Delta K = 6.06$; CFHT $\Delta i > 8.1$ |

### Key Physical Takeaways for Joint Integration
1. **Stationary background stars (fixed-ICRS):** Because K2's 3-year proper-motion baseline is only `0.313"`, K2 pixels alone cannot distinguish a background star aligned with EPIC 211904757 in `2017.5` from the comoving target (`LR_t = 1.15`, parallax shifts position by `0.002"`). However, EPIC 211904757 moved `0.79"–1.08"` SE since the `2007.86` CFHT $i$-band imaging (`image211`): K2 directly disfavors a stationary star hiding inside the `2007.86` CFHT blind spot (`(0,0)` at `2007.86`, **`LR_t = 0.085`**, `12:1` against), while CFHT directly clears the `2015–2018` K2 blind spot down to $\Delta i = 5.3\text{--}7.6\text{ mag}$!
2. **Comoving bound companions:** K2 calibrated geometry-only likelihood strongly suppresses offsets beyond `r >= 1.00"` (`LR_t <= 0.066`) and `r >= 1.50"` (`LR_t <= 0.010`), reinforcing CFHT/UKIRT outer limits. **Inside `r < 0.60"` (`< 48 AU`), neither archival direct imaging nor K2 pixels (`LR_t = 0.32–0.80`) can exclude bound companions**; closing that regime requires AO/speckle imaging or multi-color/RV follow-up.
3. **Direct reusable files (all strictly inside `./loc211/outputs/`):**
   - `outputs/k2_geom_likelihood_comoving_grid.csv.gz` — `61×61` (`0.10"` step, `[-3", +3"]^2`) calibrated Student-$t$, Gaussian, and campaign-free geometry-only log-likelihood ratios relative to `(0, 0)`.
   - `outputs/k2_geom_likelihood_fixed_bg_2017p5_grid.csv.gz` — identical schema for stationary background stars anchored at Gaia DR4 `J2017.5`.
   - `outputs/k2_geom_likelihood_fixed_bg_2007p86_grid.csv.gz` — identical schema for stationary background stars anchored at CFHT `J2007.8576`.
   - `outputs/k2_geom_likelihood_radial_summary.csv` — radial integration table (`0.00"–3.00"`).
   - **Usage:** Interpolate `logL_geom_student_t_vs_target(dE, dN)` and add directly to external CFHT/WFCAM/Gaia log-prior/log-likelihood grids (recommended heavy-tailed Student-$t$ column for conservative tail behavior; do not multiply with any other K2 centroid/PRF likelihood).

![Reusable Radial Likelihood Ratio and Per-Campaign/LOO Jackknife Stability](figures/fig3_radial_lr_and_jackknife.png)

---

## 5. Reproduction & Receipts

Run strictly from workspace root (single worker, `python -B`, peak RAM `< 350 MB`, retained disk `< 2 MB`):
```sh
source env.sh
PYTHONPATH=loc211/src:$PYTHONPATH python -B loc211/src/inspect_masked.py
PYTHONPATH=loc211/src:$PYTHONPATH python -B loc211/src/run_blind_benchmark.py
PYTHONPATH=loc211/src:$PYTHONPATH python -B loc211/src/diagnose_audit_tails.py
PYTHONPATH=loc211/src:$PYTHONPATH python -B loc211/src/lock_pipeline.py
PYTHONPATH=loc211/src:$PYTHONPATH python -B loc211/src/run_target_unblind.py
PYTHONPATH=loc211/src:$PYTHONPATH python -B loc211/src/make_figures.py
```
All read-only input digests are recorded in [`INPUT_SHA256.txt`](INPUT_SHA256.txt), and relative-path SHA-256 receipts for every code, lock, output, log, and figure file inside `./loc211` are verified in [`SHA256SUMS.txt`](SHA256SUMS.txt).
