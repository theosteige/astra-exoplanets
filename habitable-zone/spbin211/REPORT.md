# Independent Calibration and Sensitivity Audit of `spbin` (Li et al. 2026) for Unresolved Bound Companions to EPIC 211904757

**Target:** EPIC 211904757 / TIC 175264879 / Gaia DR3/DR4 `660995883467817472` ($\alpha = 130.14669^\circ, \delta = +18.79653^\circ$, $\varpi = 12.6494 \pm 0.0310\ \mathrm{mas}$, $d = 79.06\ \mathrm{pc}$, $M_1 \approx 0.323\,M_\odot$, $[\mathrm{Fe/H}] \approx -0.21$, $M_{K_s} = 6.761$).  
**Upstream Code Audited:** `https://github.com/jiadonglee/spbin` pinned commit `ce08f605d1de841789b3d954049132b3f380cf87` (`v0.2.0`, bundled J-CAPS `v2.1-warm-IRFM` + PARSEC v1.2S tracks; license: **MIT AND BSD-2-Clause**; pure NumPy/SciPy submodule execution with zero installers). Restricted Zenodo record `24319325` (`refs/records/spbin_meta.json`) was **not** accessed.  
**Pre-Unblinding Cryptographic Freeze:** `FROZEN_PROTOCOL.json` SHA-256 `f66f6bab1b55aa7398078a00612cce1a954c8ee36c7d57520393fff5dc5d8a9e` (`FROZEN_PROTOCOL.sha256`, verifying 12 calibration scripts and tables before EPIC 211904757's XP spectrum was fetched or fitted).  
**Scope & Compliance:** Strictly static public mean Gaia DR3 `I/355/xpsample` spectra (VizieR CfA; **zero** ESA DataLink), local read-only static photometry (`./sed211`, `./ultra211`), and already-coadded static Level 2 SPHEREx spectra (`./spxl2`, **zero** raw exposures or timing). **Zero** git commands, subagents, arXiv requests, time series, light curves, individual visit spectra, transit calendars, RVs, image cutouts, or Gaia epoch/astrometry residuals on EPIC 211904757. All outputs stay inside `./spbin211/` (`8.62 MiB < 120 MiB`, `14.87 GiB >= 12.3 GiB` free, peak RSS `177.4 MiB <= 1024 MiB`, `1` numerical worker, `PYTHONDONTWRITEBYTECODE=1`, total network `~6.8 MB <= 1.25 GB`, average request rate `0.346 req/s <= 1.5 req/s`). **No claim about discovery or validation is made.**

---

## 1. Executive Summary & Core Scientific Findings

We independently audited the public `spbin` package and bundled J-CAPS v2.1 XPS emulator, determined its exact supported mass/photometry/metallicity boundaries for a $\sim 0.32\,M_\odot$ early–mid M dwarf, calibrated it on **178 independent field stars** (`50` calibration + `50` held-out test matched single-like M2–M3 dwarfs, `35` Gaia DR3 `non_single_star > 0` M2–M3 binaries, `29` cool M4–M8 secondary donors, and `14` local `spxl2` coadded-SPHEREx controls) plus **439 disjoint real empirical co-added binaries** and **280 synthetic companion injections**, froze all protocol choices with SHA-256 checksums, and then evaluated EPIC 211904757:

1. **Supported Range & Hard Failures in `q = 0.20–0.50` (Do Not Extrapolate):**
   - **`q <= 0.25` ($M_2 < 0.090\,M_\odot$): UNSUPPORTED (`UNSUPPORTED_BELOW_PARSEC`).** `spbin`'s bundled PARSEC v1.2S tables terminate at $M_{\min} = 0.090\,M_\odot$ ($0.093\,M_\odot$ at $[\mathrm{M/H}]=+0.2$). Rather than returning `NO_SUPPORT`, fixed-$q$ fitting at $q = 0.20\text{–}0.25$ silently pushes $M_1$ upward to $0.36\text{–}0.50\,M_\odot$ to force $M_2 \ge 0.090\,M_\odot$, producing catastrophic spurious penalties ($\Delta_{\rm prof} = -127$ to $-32{,}274$, $\mathrm{raw\ LR} = 0.000$) on 100% of real single stars and binaries alike.
   - **`q = 0.28–0.38` ($M_2 \approx 0.090\text{–}0.125\,M_\odot$): UNVALIDATED & GAP-DISTORTED (`UNVALIDATED_BOX1_OR_GAP`).** `spbin`'s validated main network (`box0`, $T_{\rm eff} \ge 2800\ \mathrm{K}$) terminates around $M_2 \approx 0.126\,M_\odot$ at $[\mathrm{M/H}] = -0.2$ ($0.144\,M_\odot$ at solar). Below it sits a narrow sparse ultracool island (`box1`, $G - K_s \ge 4.60$, explicitly flagged in `spbin` docs as *"Numerical support with unvalidated accuracy"*) separated from `box0` by a **literal unsupported domain hole** ($M_2 \in [0.112, 0.124]\,M_\odot$ at $[\mathrm{M/H}] = -0.2$; $M_2 \in [0.090, 0.112]\,M_\odot$ at $[\mathrm{M/H}] \le -0.4$, where `box1` vanishes completely). Nelder–Mead hits this `1e30` cliff on `18%–38%` of held-out singles (`34%` at $q=0.31$, `38%` at $q=0.35$) and on EPIC 211904757 itself at $q = 0.31$ ($\Delta_{\rm prof} = -39.8$, jumping to $-93.3$ at $E=0.015$). Moreover, injecting realistic 5 Gyr empirically calibrated `ultra211` ultracool companions at $q = 0.20\text{–}0.31$ onto 20 held-out singles yields $\mathrm{free\ }\Delta = -4.6$ to $-5.3$ (indistinguishable from singles; zero sensitivity), whereas injecting `spbin`'s own unvalidated `box1` model artificially predicts `100%` TPR — proving severe `box1` model mismatch.
   - **`q = 0.40–1.00` ($M_2 \ge 0.128\,M_\odot$): VALIDATED `box0` DOMAIN (`VALIDATED_BOX0`), MODEST EMPIRICAL POWER.** Across $q = 0.40\text{–}0.50$, `94%–100%` of held-out single fits stay in `box0`, yet out-of-sample real empirical co-added binary power is only **$\mathrm{TPR@FPR=5\%} = 45.5\%\text{–}59.1\%$** (ROC AUC `0.816–0.904`), and across $q = 0.60\text{–}1.00$ reaches only **`36.4%–71.4%`** (AUC `0.826–0.911`) — **no $q$ passes the 80% exclusion power gate in `spbin` alone.**

2. **Four Systematic Risks Uncovered on Real Field M2–M3 Stars:**
   - **Catastrophic Raw Likelihood Miscalibration (`14×–128×` over-exclusion in `q = 0.40–0.50`):** Because J-CAPS assigns **zero model variance to $K_s$** (`v2.1_cold/diag[63] = 0.0`, `tot[63] = 0.0`), omits GaiaXPy inter-channel measurement covariance, and has cool-edge shape mismatch, `spbin` penalizes $q = 0.40\text{–}0.50$ *more harshly* on real single stars ($\mathrm{median\ }\Delta_{\rm prof} = -14.6$ to $-9.6$, $\mathbb{E}_{H_0}[\exp(\tfrac{1}{2}\Delta_{\rm prof})] = 0.014\text{–}0.088$) than $q = 1.00$ ($\mathrm{median\ }\Delta_{\rm prof} = -3.9$, $\mathbb{E}_{H_0} = 1.17$). Treating raw $\exp(\tfrac{1}{2}\Delta_{\rm prof})$ as a Bayes factor is invalid.
   - **Systematic PARSEC M-Dwarf Mass Offset (`+0.0256 ± 0.0039 M_sun`):** Across 100 real M2–M3 singles, `spbin` systematically assigns PARSEC primary masses `+0.025 M_sun` (`~8%`) heavier than Mann et al. (2019) empirical $M(M_{K_s}, [\mathrm{Fe/H}])$, with a sharp `0.004 M_sun` MAD. Imposing external LAMOST $[\mathrm{Fe/H}]$ onto PARSEC tracks causes severe zero-point mismatch (`chi2/N` rises `0.71 -> 1.15`, `free_delta` plunges to `-49`, `dprof(q=0.40)` to `-233`).
   - **Mass–Metallicity Degeneracy at High $q$ (`0.60–1.00`):** Without LAMOST molecular/metallicity anchors, `spbin` with free $[\mathrm{M/H}]$ hides equal-mass binaries by lowering $M_1$ and shifting $[\mathrm{M/H}]$ by $-0.18\text{ to }-0.21\ \mathrm{dex}$ (confirmed on 35 Gaia NSS binaries whose single-star fits shift `+0.206 dex` too metal-rich).
   - **AllWISE vs unWISE & BP Ringing:** Holding W1/W2 out (default) is validated (`W1/W2` sit `+4.5%/+7.6%` above J-CAPS due to unWISE training vs AllWISE evaluation). Faint-star Gaia BP Hermite ringing at `422–442 nm` inflates diagonal $\chi^2$ (`83.1` for 64 channels on EPIC 211904757 despite `1.47%` median $|\mathrm{resid}|$ at $\lambda \ge 500\ \mathrm{nm}$).

3. **Unblinded EPIC 211904757 Verdict & Non-Overlapping Policy:**
   - EPIC 211904757 fits cleanly as a normal mildly metal-poor single M2–M3 dwarf: **$M_1 = 0.3456\,M_\odot$** (`+0.023 M_sun` above `sed211`'s `0.323 M_sun`, matching the `+0.026 M_sun` PARSEC offset), **$[\mathrm{M/H}] = -0.268$** (matching LAMOST `-0.24` after the `-0.030 dex` calibration offset), `J/H/Ks` residuals `+1.18%, +1.30%, -0.34%`, `XP >= 500 nm` median `|resid| = 1.47%`, free-binary **$\Delta = -2.475$** (single preferred; 64th percentile of held-out singles).
   - Attaching local coadded `spxl2` SPHEREx (`D1–D4` exact grid: `48` active ch, median bias **`-0.17%`**, MAD **`1.81%`**; all `81` active ch: bias `+1.17%`, MAD `2.88%` — identical to the two matched `spxl2` M2–M3 twins) leaves $M_1 = 0.3457\,M_\odot$ and $[\mathrm{M/H}] = -0.268$ virtually unchanged and preserves single preference ($\Delta = -2.97$ to $-3.74$), adding negligible leverage under `spbin`'s `8.3%` SPHEREx model error.
   - **In the validated `box0` focus window `q = 0.40–0.50`**, empirically calibrated out-of-sample `spbin` gives modest single preference **`LR_emp = 0.319` ($q=0.40$), `0.182` ($q=0.45$), `0.339` ($q=0.50$)** (`1/22` to `3/22` held-out real co-added binaries $\le$ target), qualitatively consistent with `sed211` conservative (`0.227, 0.136, 0.083`), while remaining **unvalidated/unsupported for `q = 0.20–0.38`** and **weaker than `sed211` for `q = 0.60–1.00`** (`LR_emp = 0.44–1.13`).
   - **STRICT OVERLAP POLICY (NEVER MULTIPLY):** `spbin` uses Gaia DR3 XP (`392–992 nm`, overlapping Gaia `G/BP/RP` and LAMOST `380–900 nm`), identical 2MASS `J/H/Ks` (and optionally AllWISE `W1/W2`), and identical coadded `spxl2` SPHEREx spectra. **Never multiply `spbin` `LR` with `sed211`, `ultra211`, or `spxl2`.** Retain `sed211` conservative + `ultra211` weakest low-$q$ extension (with `spxl2` `LR_inc = 1.00`) as the primary static spectrophotometric constraint; use this `spbin` audit strictly as an independent methodological cross-check and systematic-risk benchmark.

---

## 2. Methods, Code Audit & Independent Field-Star Calibration

![Model Domain, PARSEC Mass Offset, and Residual Calibration](figures/fig1_model_domain_and_field_calibration.png)

1. **Isolated Public Release Review (`spbin_loader.py`, `01_audit_model_and_select_samples.py`):**
   - Audited `LICENSE` (MIT + BSD-2-Clause), `pyproject.toml`, `docs/`, and core pure-NumPy/SciPy modules (`model.py`, `data.py`, `extinction.py`, `fit.py`, `likelihood.py`, `spherex.py`) from pinned commit `ce08f605d1de841789b3d954049132b3f380cf87` (`3.6 MiB` vendored in `vendor/spbin/`). Loaded exclusively via `spbin_loader.py` without executing `__init__.py` or unreviewed routes.
   - Verified public static VizieR CfA `I/355/xpsample` spatial-index ingestion (exact `Source` verification) and `fetch._photometry` zero-point/training-scale conversion against `spbin`'s official `gaiaxpy` test fixture (`1916454200349735680`): all `61/61` XP channels match to **median `-2.8e-9` (max `3.0e-5`)** in flux and **max `2.4e-5`** in error; 2MASS `J/H/Ks` match to **`7.8e-8`**.
   - **SPHEREx DR1 vs QR2 Wavelength Audit:** Local `spxl2` (DR1 `v7.0.5`) matches `spbin`'s bundled QR2 wavelength grid to `< 1e-5 um` across all 68 D1–D4 channels (`0.753–3.799 um`), while D5–D6 (`34` channels, `3.833–4.988 um`) shifted by exactly `+0.0060 um` (`~1/6` of a channel bandwidth) in DR1. We therefore tested both exact-grid `D1–D4` (`48` active channels) and channel-index-mapped `active81`.

2. **Independent Field-Star Calibration & Disjoint Test Design (`02_fetch_field_xp_spectra.py`, `03_calibrate_field_stars.py`, `04_injection_recovery_and_freeze.py`):**
   - Selected **178 non-target stars** from local `./sed211/data/gaia_lamost_2mass_wise.csv.gz`, `./ultra211/data/catalogs/gcns_30pc_vlm.tsv`, and `./spxl2/data/permitted_controls_static.csv`, verified via static Gaia DR3 TAP (`has_xp_sampled = True`, unique `AAA` 2MASS), and fetched `178/178` static `I/355/xpsample` spectra (`0` failures, `2.90 MB`, `0.35 req/s`):
     - **Calibration Singles (`N=50`):** `25` metal-poor (`m_h in [-0.38, -0.10]`) + `25` solar (`[-0.10, +0.20]`) clean single-like M2–M3 dwarfs (`M_Ks in [6.35, 7.20]`, `BP-RP in [2.15, 2.65]`, `RUWE < 1.15`, `NSS=0`, `IPD=0`, `ewha < 0.75`).
     - **Independent Held-Out Test Singles (`N=50`):** Disjoint 25 metal-poor + 25 solar matched M2–M3 singles.
     - **Confirmed Gaia DR3 `non_single_star > 0` M2–M3 Binaries (`N=35`):** `free_delta` median `+0.99` (`p95 = +15.29`, `37.1%` with `delta > 4` vs `4.0%` of singles).
     - **Cool Secondary Donors (`N=29`):** Clean M4–M8 single-like dwarfs (`M_Ks = 7.3–10.8`), split strictly into disjoint even/odd calibration vs held-out donor pools to construct **439 physically flux-added real empirical co-added binaries** (`22` cal + `21–22` held-out test per $q \in [0.28, 1.00]$) placed at common distance giving apparent $K_s = 11.249$ ($G \approx 14.6$) with target-matched fractional noise floors.
     - **Synthetic Companion Injections (`N=280`):** Evaluated on 20 held-out singles using both `spbin`'s internal J-CAPS companions (`q = 0.20–0.80`) and empirically calibrated 5 Gyr `ultra211` UCD contrasts (`q = 0.20, 0.25, 0.28, 0.31`).
     - **Local `spxl2` Coadded-SPHEREx Controls (`N=14`):** Including 2 matched M2–M3 twins (`659131386625404160`, `635215909208448256`), confirming `-0.06%/-0.41%` D1–D4 bias and `1.76–2.03%` MAD vs `spbin` J-CAPS.
   - **Bright vs Target-Like Faint Stability:** Across all 100 singles, bright (`G < 14`, `N=41`: `chi2/N = 0.694`, `free_delta med = -4.43`) and target-like faint (`G >= 14`, `N=59`: `chi2/N = 0.795`, `free_delta med = -3.60`) agree closely.
   - **Pre-Unblinding Freeze:** Out-of-sample regularized 1D KDE likelihood ratios (robust MAD bandwidth `1.35×` Silverman, finite-sample Laplace floor `1/(N_cal + 2) = 0.0417`) were trained solely on the `calibration` split, validated strictly out-of-sample on `heldout_test`, and locked into `FROZEN_PROTOCOL.json` (`SHA-256 = f66f6bab1b55aa7398078a00612cce1a954c8ee36c7d57520393fff5dc5d8a9e`) before fetching EPIC 211904757's XP spectrum.

---

## 3. Out-of-Sample Calibration & Unblinded EPIC 211904757 Results

![Injection-Recovery Power and Raw Likelihood Miscalibration](figures/fig2_injection_recovery_and_miscalibration.png)

![EPIC 211904757 Static SED and Cross-Method Non-Multiplied Comparison](figures/fig3_target_sed_and_cross_method_comparison.png)

### Table 1: Frozen Out-of-Sample Calibration & Unblinded EPIC 211904757 Profile (`XP61 + J/H/Ks`, `age = 5 Gyr`, `[M/H]` free, `E = 0`)

| $q$ | $M_2$ ($M_\odot$, @0.323) | Domain Gate (Pre-Frozen) | Held-Out Singles $\Delta_{\rm prof}$ (med / wall$<-30$) | Held-Out Co-Add $\Delta_{\rm prof}$ (med) | OOS Co-Add ROC AUC / TPR@5% | Raw $\mathbb{E}_{H_0}[\mathrm{LR}]$ vs KDE $\mathbb{E}_{H_0}[\mathrm{LR}]$ | **Target $\Delta_{\rm prof}$** | Target Raw $\exp(\tfrac{1}{2}\Delta)$ *(MISCAL)* | **Target Cal. $\mathrm{LR}_{\rm emp}$** | Co-Add $\le$ Target | `sed211` Con. / `ultra211` Wk *(overlap)* | Verdict |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **0.20** | 0.065 | `UNSUPPORTED_BELOW_PARSEC` | `-25132` (`100%`) | — | — | `0.000` / — | **`-32274`** | `0.0000` | — | — | — / `0.953` | **UNSUPPORTED** |
| **0.25** | 0.081 | `UNSUPPORTED_BELOW_PARSEC` | `-10.1` (`30%`) | — | — | `0.076` / — | **`-127.3`** | `0.0000` | — | — | — / `0.564` | **UNSUPPORTED** |
| **0.28** | 0.090 | `UNVALIDATED_BOX1_OR_GAP` | `-9.4` (`18%`) | `-0.6` | `0.936 / 86%*` | `0.038 / 0.24` | **`-6.13`** | `0.0467` | `0.042*` | `2/22` | `0.422 / 0.432` | **UNVALIDATED (`box1`)** |
| **0.31** | 0.100 | `UNVALIDATED_BOX1_OR_GAP` | `-16.4` (`34%`) | `-1.7` | `0.906 / 86%*` | `0.006 / 0.44` | **`-39.77`** | `0.0000` | `0.042*` | `1/22` | `0.341 / 0.390` | **UNVALIDATED (gap wall)** |
| **0.35** | 0.113 | `UNVALIDATED_BOX1_OR_GAP` | `-24.2` (`38%`) | `-5.7` | `0.738 / 50%*` | `0.010 / 0.75` | **`-22.10`** | `0.00002` | `0.042*` | `7/22` | `0.269 / 0.316` | **UNVALIDATED (gap wall)** |
| **0.40** | 0.129 | **`VALIDATED_BOX0`** | `-14.6` (`14%`) | `-5.8` | `0.816 / 45.5%` | `0.014 / 0.58` | **`-11.99`** | `0.0025` | **`0.319`** | `3/22` | `0.227 / 0.285` | **LOW POWER (`box0`)** |
| **0.45** | 0.145 | **`VALIDATED_BOX0`** | `-11.7` (`8%`) | `-1.8` | `0.904 / 59.1%` | `0.035 / 0.24` | **`-9.78`** | `0.0075` | **`0.182`** | `1/22` | `0.136` / — | **LOW POWER (`box0`)** |
| **0.50** | 0.162 | **`VALIDATED_BOX0`** | `-9.6` (`2%`) | `-2.0` | `0.862 / 45.5%` | `0.088 / 0.43` | **`-7.45`** | `0.0241` | **`0.339`** | `3/22` | `0.083` / — | **LOW POWER (`box0`)** |
| **0.60** | 0.194 | **`VALIDATED_BOX0`** | `-6.1` (`0%`) | `-0.1` | `0.828 / 40.9%` | `0.372 / 1.21` | **`-4.72`** | `0.0942` | **`0.590`** | `3/22` | `0.041` / — | **LOW POWER (`box0`)** |
| **0.70** | 0.226 | **`VALIDATED_BOX0`** | `-4.5` (`0%`) | `+2.6` | `0.894 / 59.1%` | `0.727 / 1.35` | **`-3.22`** | `0.1996` | **`1.130`** | `2/22` | `0.030` / — | **LOW POWER (`box0`)** |
| **0.85** | 0.275 | **`VALIDATED_BOX0`** | `-3.9` (`0%`) | `+1.9` | `0.826 / 36.4%` | `1.064 / 1.20` | **`-2.64`** | `0.2672` | **`0.438`** | `4/22` | `0.023` / — | **LOW POWER (`box0`)** |
| **1.00** | 0.323 | **`VALIDATED_BOX0`** | `-3.9` (`0%`) | `+6.8` | `0.911 / 71.4%` | `1.175 / 1.10` | **`-2.48`** | `0.2900` | **`0.690`** | `1/21` | `0.022` / — | **LOW POWER (`box0`)** |

*\*Note on `q = 0.28–0.35`: Apparent co-added TPR in `UNVALIDATED_BOX1_OR_GAP` is confounded by `18%–38%` of held-out singles slamming into the `<-30` PARSEC/domain-gap wall and by solar-metallicity 30 pc GCNS donors; realistic 5 Gyr `ultra211` UCD injections on the exact same 20 held-out singles yield `free_delta = -5.1` to `-5.3` (zero sensitivity).*

### Table 2: EPIC 211904757 Sensitivity Ablations (Including Coadded `spxl2` SPHEREx)

| Variant | $N_{\rm fit}$ | $M_1$ ($M_\odot$) | $[\mathrm{M/H}]$ | $\chi^2/N$ | Free $\Delta$ | $\Delta_{\rm prof}(0.31)$ | $\Delta_{\rm prof}(0.40)$ | $\Delta_{\rm prof}(0.50)$ | $\Delta_{\rm prof}(0.70)$ | $\Delta_{\rm prof}(1.00)$ | SPHEREx Bias / MAD |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `primary_xp_jhks_age5_E0` | 64 | 0.3456 | $-0.268$ | 1.299 | $-2.48$ | $-39.78$ | $-11.99$ | $-7.45$ | $-3.22$ | $-2.48$ | — |
| `with_wise_w1w2` | 66 | 0.3468 | $-0.258$ | 1.354 | $-0.30$ | $-34.21$ | $-7.94$ | $-3.39$ | $-0.31$ | $-0.76$ | — |
| `fit_parallax_true` | 64 | 0.3456 | $-0.269$ | 1.299 | $-2.48$ | $-35.82$ | $-11.99$ | $-7.45$ | $-3.22$ | $-2.48$ | — |
| `free_ext_SF_prior` ($E=0.010$) | 64 | 0.3457 | $-0.285$ | 1.299 | $-2.23$ | $-40.57$ | $-12.70$ | $-7.80$ | $-3.18$ | $-2.23$ | — |
| `age_1gyr` / `age_8gyr` / `free_age` | 64 | `0.344–0.352` | `-0.271..-0.249` | `1.298–1.300` | `-2.63..-2.22` | `-36.3..-27.1` | `-12.03..-11.97` | `-7.55..-7.33` | `-3.35..-3.00` | `-2.63..-2.22` | — |
| `fixed_feh_minus021_sed211` *(risk)* | 64 | 0.3533 | $-0.210$ | 1.556 | $-34.94$ | $-73.32$ | $-136.40$ | $-185.98$ | $-253.91$ | $-294.50$ | — |
| `with_spxl2_D1D4_exact` | 112 | 0.3459 | $-0.267$ | 0.847 | $-3.74$ | $-45.54$ | $-14.18$ | $-8.53$ | $-4.12$ | $-3.74$ | **`-0.17% / 1.81%`** |
| `with_spxl2_active81` | 145 | 0.3457 | $-0.268$ | 0.762 | $-2.97$ | $-51.55$ | $-13.41$ | $-8.18$ | $-3.41$ | $-2.97$ | **`+1.17% / 2.88%`** |
| `with_spxl2_active81_and_wise` | 147 | 0.3470 | $-0.259$ | 0.800 | $-1.16$ | $-44.76$ | $-9.72$ | $-4.67$ | $-1.16$ | $-1.79$ | `+0.61% / 2.78%` |

---

## 4. Overlap Handling, Offline Reproducibility & Portable Artifact Inventory

- **Overlap Matrix (Why `spbin` Must Never Be Multiplied with Prior Static Products):**
  - **Gaia DR3 XP (`392–992 nm`)** overlaps directly with Gaia `G, BP, RP` (passband integrals of XP) and LAMOST DR12 (`380–900 nm`, higher resolution $R \approx 1800$) used in `./sed211` and `./ultra211`.
  - **2MASS `J, H, Ks` and AllWISE `W1, W2`** are the exact same catalogue photometry used in `./sed211`, `./ultra211`, and as continuum anchors in `./spxl2`.
  - **Coadded SPHEREx** attached in our ablation is literally the static Level 2 spectrum from `./spxl2/results/target_spectrum_table.csv` (which `./spxl2` already proved non-constraining, `LR_SPHEREx_inc = 1.00`, once broadband/LAMOST continuum is projected out).
  - **Recommended Static Budget Role:** Keep `./sed211` conservative + `./ultra211` weakest low-$q$ extension (with `./spxl2` `LR_inc = 1.00`) as the primary static spectrophotometric likelihood ratio. This `./spbin211` study serves as an independent methodological cross-check confirming single-star consistency across Gaia XP + 2MASS + SPHEREx while documenting why uncalibrated `spbin` outputs cannot be used for $q = 0.20\text{–}0.50$ M-dwarf companion exclusion.
- **Bit-for-Bit Offline Replay:** Verified `source env.sh && python3 spbin211/05_unblind_and_fit_target.py --offline-replay` reproduces `target_spbin_profile_q.csv`, `target_spbin_ablations.csv`, and `comparison_vs_prior_static_studies.csv` with identical SHA-256 hashes and zero network access.
- **Portable Relative-Path Inventory (all inside `./spbin211/`, hashes in `provenance.json`):**
  - **Scripts:** `spbin_loader.py`, `01_audit_model_and_select_samples.py`, `02_fetch_field_xp_spectra.py`, `03_calibrate_field_stars.py`, `04_injection_recovery_and_freeze.py`, `05_unblind_and_fit_target.py`, `06_make_figures_and_provenance.py`
  - **Pre-Unblinding Freeze & Provenance:** `FROZEN_PROTOCOL.json`, `FROZEN_PROTOCOL.sha256`, `provenance.json`
  - **Audited Public Release:** `vendor/spbin/` (pinned commit `ce08f605d1de841789b3d954049132b3f380cf87`, MIT + BSD-2-Clause)
  - **Data Caches & Manifests:** `data/field_sample_catalog.csv`, `data/field_sample_with_status.csv`, `data/field_seds.npz`, `data/field_fetch_manifest.json`, `data/xp_cache/` (`179` static VizieR `I/355/xpsample` TSVs), `data/target_unblinded/`
  - **Derived Tables:** `results/model_domain_audit.csv`, `results/model_q_feh_support_grid.csv`, `results/model_domain_summary.json`, `results/field_single_free_fits.csv`, `results/field_profile_q_fits.csv`, `results/field_singles_profile_summary.csv`, `results/calibration_mode_ablations.csv`, `results/spxl2_control_spbin_benchmark.csv`, `results/empirical_coadd_injections.csv`, `results/synthetic_companion_injections.csv`, `results/out_of_sample_calibration_table.csv`, `results/target_spbin_profile_q.csv`, `results/target_spbin_ablations.csv`, `results/target_spbin_spectrum_residuals.csv`, `results/comparison_vs_prior_static_studies.csv`, `results/target_unblinded_summary.json`
  - **Figures:** `figures/fig1_model_domain_and_field_calibration.png`, `figures/fig2_injection_recovery_and_miscalibration.png`, `figures/fig3_target_sed_and_cross_method_comparison.png`
