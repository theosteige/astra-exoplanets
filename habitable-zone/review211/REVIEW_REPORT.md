# Independent Technical Review: Gaia G-Band-to-TRICERATOPS Mapping for EPIC 211904757

**Scope:** Physical and numerical defensibility of mapping empirical Gaia DR4 AF-window sensitivity contours (`src/epic211_{contrast,recovery,windows,binary,lsf,fpp}.py`) into unmodified TRICERATOPS v1.1.0 (`$PREV/.deps/triceratops/`) for EPIC 211904757 / TIC 175264879 / Gaia DR4 `660995883467817472`.  
**Reproducibility:** All audit scripts, static public references (`BHAC15`, SVO filter transmission curves), and output tables reside strictly under `./review211/` (`652 KB` total, single-threaded, `PYTHONDONTWRITEBYTECODE=1`, peak RSS `< 600 MB`, zero edits to upstream files/outputs).

---

## Executive Verdict: **NOT DEFENSIBLE FOR VALIDATION (`FPP < 0.01` IS AN ARTIFACT)**

The static Gaia-to-TRICERATOPS reduction of pooled FPP from **`19.58%`** (`reference`) to **`0.37% ± 0.06%`** (`primary`, 20×200k = 4M draws; provisional ~0.43% earlier in run) is **not physically or numerically robust** and **must not be used to claim statistical validation (`FPP < 0.01`)**.

Even **before** correcting upstream TRICERATOPS physics bugs, **four locked stress/prior variants already fail or sit on the `0.01` threshold**:
- Locked `envelope.csv` (4M parent run): **`FPP = 1.034% ± 0.088%`** (`P_STP = 0.829%`) — **FAILS `< 1%`**
- Locked `weak.csv` (4M parent run): **`FPP = 1.096% ± 0.090%`** (`P_STP = 0.890%`) — **FAILS `< 1%`**
- Locked `primary.csv` with `1.5×` white noise (4M parent run): **`FPP = 0.946% ± 0.156%`** (300k audit: `1.175%`) — **marginal / FAILS**
- Locked `primary.csv` with `flatpriors=True` (300k audit): **`FPP = 4.390% ± 2.452%`** (`EBx2P = 2.78%`, `BG_FP ~ 1.3%`) — **FAILS `< 1%`** (and `weak + flatpriors = 5.46%`)

More critically, independent audit identifies **six distinct physical and numerical mechanisms** capable of falsely suppressing FPP by **3× to 14×** — pushing realistic FPP to **`1.2%–5.2%`** even under the locked `primary` Gaia sensitivity:

---

## Critical Objections (Ranked by Quantitative Impact on FPP)

### 1. [CRITICAL] Unconstrained `0.60"–1.50"` Outer Annulus ("Donut Hole") Falsely Extrapolated to `2.20"` (`FPP: 0.37% → 2.9%–5.2%`)
- **Code location:** `src/epic211_contrast.py:60-67`, `validation/gaia/primary.csv`.
- **Defect:** `primary.csv` terminates at `(0.060001", 3.310344)` and appends `(2.200000", 3.310354)`. In TRICERATOPS (`funcs.py:533`), `np.interp` therefore assumes **100% exclusion of every bound M-dwarf companion (`0.10–0.323 Msun`) across `0.06"–2.20"`**.
- **Physical reality:**
  1. The Gaia AF-window detector (`epic211_binary.py:15-16`, `epic211_recovery.py:106`) **never searched beyond `0.60"` (`600 mas`)**. The 18-sample AF AL window has half-width `~0.53"` (`9 × 58.9 mas`), and 42/404 target windows have only 12 finite AL samples (`±0.35"`). As confirmed by Harrison et al. (2026, Gaia DR4 SEAPipe paper, `refs/astro_lit/seapipe.txt:635-690`) and directly tested in `review211/02_detector_and_completeness_audit.py` (`review211/outer_window_cutoff.csv`), the minimum per-PA fraction of target windows containing the companion center collapses from `0.889` (`435 mas`) → `0.411` (`600 mas`) → `0.037` (`800 mas`) → **`0.000` (`≥ 900 mas`)**. Even if searched, AF completeness at `ΔG = 3.5–4.0` drops below 90% by `1.20"`.
  2. UKIRT K-band (`image211/outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv`) is explicitly **UNTESTED inside `1.00"`** and does not reach `ΔK = 2.4–2.8 mag` (`M2 = 0.10 Msun`) until **`1.3"–1.5"`** (`1.20"` gives `ΔK = 1.82`, `1.50"` gives `ΔK = 3.22`).
  3. No Gaia DR4 `GaiaSource` or `SEAPipe` selection-function completeness proof for `ΔG = 2.5–4.0 mag` at `0.60"–1.50"` at low ecliptic latitude (`β = +0.446°`, `90.24°` scan gap) is incorporated.
- **Quantitative impact (`review211/prior_physics_sensitivity_anchored.csv`):**
  - Leaving the untested `0.60"`–UKIRT annulus unconstrained (`10_primary_outer_gap_0p6_to_ukirt`): `P_STP = 4.99%`, **`FPP = 5.18%`** (`14×` above `0.37%`).
  - Even assuming 100% Gaia DR4 catalog completeness turns on at `1.00"` (`11_primary_outer_gap_0p6_to_1p0`): `P_STP = 4.32%`, **`FPP = 4.52%`**.
  - Even assuming 100% completeness turns on at `0.80"` (`12_primary_outer_gap_0p6_to_0p8`): `P_STP = 2.72%`, **`FPP = 2.92%`**.

### 2. [CRITICAL] Static Projected Separation vs. Isotropic Orbital Foreshortening (`FPP: 0.37% → 2.08%–2.12%`)
- **Code location:** `triceratops/priors.py:602-603, 700` & `epic211_contrast.py` static curve mapping.
- **Defect:** TRICERATOPS equates the instantaneous projected separation limit `d · ρ_lim` (`2.38–4.77 AU` for `30–60 mas` at `d = 79.46 pc`) directly to an upper bound on semimajor axis `a`. In reality, wide binaries with `a = 5–25 AU` (`log10 P ≈ 3.8–4.8`, cleanly above the close-binary suppression zone) spend substantial time projected inside `ρ < 30–60 mas` (`2.4–4.8 AU`) due to inclination, orbital phase, and eccentricity.
- **Quantitative impact (even WITH flat outer extrapolation out to `2.20"`!):**
  - Exact isotropic projection integral (`review211/03_triceratops_sensitivity_and_priors.py`, tests `18–20`):
    - Circular orbits (`e = 0`): `P_STP = 1.88%`, **`FPP = 2.08%`** (`5.7×` above `0.37%`)
    - Uniform `e ~ U(0, 0.8)`: `P_STP = 1.88%`, **`FPP = 2.08%`**
    - Thermal `f(e) = 2e` (`e < 0.9`): `P_STP = 1.92%`, **`FPP = 2.12%`**
  - *(Note: The parent agent's separate joint orbital/astrometric/CCD-motion experiment directly targets this; the static TRICERATOPS contrast-curve mapping cannot substitute for it.)*

### 3. [CRITICAL] Cliff-Edge Interaction with TRICERATOPS's `M_s = 1.0` Kepler-Mass Bug and Hard `log10(P) = 3.4` Zero (`FPP: 0.37% → 0.76%–1.82%`)
- **Code location:** `triceratops/priors.py:693-700, 747-768`.
- **Defect:** For `M_s < 1.0 Msun`, `lnprior_bound_TP` overwrites `M_s = 1.0` before computing `max_Porbs` (Kepler's 3rd law), and hard-zeroes `f_comp = 0` (`lnprior = -inf`) for all `log10(P_max) < 3.4` (`P < 2512 d`).
  - Under the buggy `M_s = 1.0`, `log10(P) = 3.4` falls at `a = 3.63 AU = 45.7 mas`.
  - In `primary.csv`, **every companion with `M2 ≥ 0.12 Msun` (`90%+` of companion mass range)** has `sep_lim ≤ 40.1 mas < 45.7 mas` (`review211/cliff_edge_diagnostics.csv`), so TRICERATOPS assigns them **exact zero prior probability (`f_comp = 0`)**! Only the tiny sliver `0.10 ≤ M2 ≤ 0.115 Msun` survives (`mean f_comp = 0.00053`, a `294×` reduction from `0.1559`!).
  - Fixing ONLY the Kepler-mass bug shifts `log10(P) = 3.4` inward from `45.7 mas` (`M=1.0`) to `34.7–39.6 mas` (`M1 + M2 = 0.44–0.65 Msun`) or `31.3 mas` (`M1 = 0.323 Msun`). Whereas this bug only moved unconditioned FPP from `19.58%` to `20.61%` (`fpp211/ASSESSMENT_REPORT.md`), on the cliff edge of `primary.csv` it **multiplies `P_STP` by `3.5×–4.7×`**:
    - `primary.csv` + `M_kep = M1 + M2`: `P_STP: 0.157% → 0.550%`, **`FPP_anchored = 0.755%`** (CRN)
    - `primary.csv` + `M_kep = M1`: `P_STP: 0.157% → 0.740%` (verified directly by patched `calc_probs`: **`P_STP = 0.738%`, `FPP = 1.234% ± 0.098%`** on seeds 2001–2005; anchored 4M **`0.944%`**)
    - `high.csv` + `M1 + M2`: `P_STP = 1.027%`, **`FPP_anchored = 1.230%`** (**FAILS `< 1%`**)
    - `envelope.csv` + `M1 + M2`: `P_STP = 1.461%`, **`FPP_anchored = 1.663%`** (**FAILS `< 1%`**)
    - `weak.csv` + `M1 + M2`: `P_STP = 1.616%`, **`FPP_anchored = 1.818%`** (**FAILS `< 1%`**)
- **Physical suppression critique:** TRICERATOPS's hard `f_comp = 0` for `log10(P) < 3.4` misrepresents Moe & Kratter (2021, MNRAS 507, 3593), who measure `S_bin(a) ≈ 0.15` at `a = 10 AU` (and nonzero ~15% survival in `1–10 AU`, not zero). Under `S_bin = 0.15` flat across `1–10 AU` (`17_primary_extrap_MK21flat15_static`), `P_STP` quadruples to `0.600%` (`FPP_anchored = 0.805%`) even before foreshortening or outer-gap effects.

### 4. [MAJOR] Training-Set Red-Edge Extrapolation & Inner-Radius Positive Residual Pedestal (`+3.1` to `+6.2` Score Bias)
- **Code location:** `src/epic211_lsf.py:29-36`, `src/epic211_recovery.py:65-88, 127`.
- **Evidence (`review211/detector_audit_summary.json`, `review211/target_bias_and_contours.csv`):**
  1. **Severe color sparsity:** EPIC 211904757 has `nu_eff = 1.304` (`BP - RP = 2.404`). In `control_catalog.csv` (`N = 1,036` training stars), the training median is `nu_eff = 1.534` (`IQR = [1.491, 1.560]`). Only **`16 / 1,036` (1.54%)** training stars have `nu_eff ≤ 1.304`, only `4` have `nu_eff ≤ 1.28`, and **ZERO** exist below `1.2487` (`2` CCDs have `< 30` red windows, `min = 0`).
  2. **Systematic quadratic color residual on red stars:** In the 258-star `null_full` cohort, `z_med` is `-0.93` overall (`-3.08` in `nu ∈ (1.35, 1.42]`), then **flips sharply positive to `+2.40`** (`chi = 16.62` vs `14.25`) for the 8 reddest null stars (`nu ≤ 1.35`). On `null_simple` (no `c²`), `7/8` red null stars falsely trigger `z_cons ≥ 30` (`target_simple` triggers at `peak = 35.81`). In `null_full`, `13/258 (5.04%)` trigger `z_cons ≥ 30` and `8/258 (3.10%)` trigger `≥ 45` (`2/258 = 0.78%` on negative sign).
  3. **Positive pedestal biases positive injections on the target:** In `map_full.csv`, **every single PA at `r = 30–65 mas` has a positive unperturbed score** (`r = 30 mas`: `min = +1.95`, `med = +3.09`, `max = +6.17`; `r = 40 mas`: `med = +2.62`). Adding positive injections onto this pedestal inflates `sign = +1` completeness over `sign = -1` (`r = 30 mas, ΔG = 2.5`: `+1` gets `0.986` PASS vs `-1` gets `0.861` FAIL; debiasing `z_inj - z_null` drops `30 mas` from `2.5 → 2.0 mag`, matching `sign = -1`, and `debias_100%` drops `30/40/60/75 mas` by `0.5 mag` each, pushing `FPP_anchored` to `1.04%` under `M1 + M2`).
  4. **Nuance on `full_color` stress test (`review211/companion_color_sensitivity.csv`):** Isolating pure companion LSF color (`nu_comp = 1.25, 1.20, 1.16` — all extrapolated outside training support!) shows a broader companion PSF slightly *increases* the positive wing score against the narrower primary template; the `0.5–1.0 mag` sensitivity loss in `full_color` is driven primarily by raising `window_floor` from `0.012 → 0.020` and `ac_sigma = 190 → 260 mas` (highlighting how directly the empirical score units depend on the uncalibrated pixel floor).

### 5. [MODERATE–MAJOR] Coeval M-Dwarf Passband Calibrations, K2 (`Kp`) vs. TESS (`T`) Dilution, and Omitted `0.075–0.10 Msun` Stars
- **Independent multi-catalog bounds (`review211/01_passband_and_mdwarf_contrasts.py`, `review211/passband_comparison.csv`):**
  We compared `mamajek_mlr.txt` against (i) **Baraffe et al. (2015, BHAC15)** 1/5/10 Gyr isochrones (`BHAC15_iso.GAIA` & `.2mass`), (ii) **7,019 clean single nearby Gaia DR3 + LAMOST + 2MASS M dwarfs** (`ruwe < 1.15`, `parallax > 10 mas`, `tmass_qual = AAA`) calibrated via **Mann et al. (2019, ApJ 871, 63)** split by metallicity (`[M/H] ∈ [-0.45,-0.15]` metal-poor matching EPIC 211904757's `-0.24` to `-0.34`, solar `[-0.10,+0.10]`, metal-rich `[+0.15,+0.40]`), and (iii) **direct photon-weighted integration of official SVO `GAIA3.G`, `Kepler.K`, and `TESS.Red` passbands** over LAMOST M-dwarf spectra and Planck SEDs:

| $M_2$ ($M_\odot$) | TRICERATOPS `pkg_dVis` | Mamajek $\Delta G$ | BHAC15 5 Gyr $\Delta G$ | Empirical Metal-Poor $\Delta G$ (`[M/H]~-0.24`) | Empirical Solar $\Delta G$ | Mamajek $\Delta T$ | BHAC15 $\Delta T$ | Est. $\Delta K_p$ (SVO+LAMOST) | Mamajek $\Delta K_s$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.30 | 0.161 | 0.178 | 0.183 | 0.199 | 0.224 | 0.161 | 0.172 | 0.177 | 0.109 |
| 0.23 | 0.810 | 0.755 | 0.850 | 0.881 | 0.932 | 0.674 | 0.792 | 0.784 | 0.525 |
| 0.20 | 1.195 | 1.263 | 1.211 | 1.233 | 1.316 | 1.151 | 1.126 | 1.303 | 0.879 |
| 0.15 | 2.060 | 2.234 | 2.023 | 1.957 | 2.011 | 2.046 | 1.865 | 2.289 | 1.531 |
| 0.12 | 2.756 | 3.005 | 2.848 | — | — | 2.798 | 2.584 | 3.068 | 2.019 |
| 0.10 | 3.310 | 3.838 | 3.714 | — | — | 3.632 | 3.447 | 3.903 | 2.436 |
| **0.09** | *(omitted)* | **4.265** | **4.506** | — | — | 4.059 | 4.239 | ~4.32 | 2.865 |
| **0.08** | *(omitted)* | **5.445** | **5.803** | — | — | 5.239 | 5.536 | ~5.51 | 3.465 |

- **Key passband findings (both conservative and non-conservative effects reported honestly):**
  1. **Contrast-curve mapping (`ΔG → ΔVis_pkg`):** For `0.10 ≤ M2 ≤ 0.20 Msun`, Mamajek `ΔG` is slightly *more* conservative (`+0.12 to +0.28 mag`) than BHAC15 and metal-poor empirical M dwarfs (remapping `primary.csv` via BHAC15 slightly *lowers* FPP from `0.364% → 0.285%`). At `M2 = 0.23–0.27 Msun`, Mamajek underestimates `ΔG` by `0.10–0.18 mag` relative to BHAC15/empirical data. Increasing `M1` to Gaia FLAME (`0.382 Msun`) makes companions `+0.55 mag` fainter in `ΔG` (`4.39` vs `3.84` at `0.10 Msun`), which shifts `M2 = 0.10 Msun` out to `75 mas` — though mapping `primary` with fixed `q` at `M1=0.382` actually depends on the primary mass assumed inside TRICERATOPS too.
  2. **K2 (`Kp`) vs. TESS (`T`) light-curve dilution inside TRICERATOPS (`FPP: 0.43% → 0.55%`, `STP: 1.9×`):** Because Kepler `Kp` cuts off at `900 nm` while Gaia `G` extends to `1050 nm` and TESS `T` spans `600–1050 nm`, our SVO+LAMOST/Planck synthesis finds `ΔKp ≈ ΔG + (0.01 to 0.07) mag` — meaning true `ΔKp` at `0.10 Msun` is `3.80–3.95 mag` (`flux ratio = 2.6–2.9%`), whereas TRICERATOPS `flux_relation(M, "TESS")` assumes `3.310 mag` (`4.54%`, overestimating companion flux in K2 by `1.6×–1.8×`). Replacing TRICERATOPS's TESS dilution with consistent K2 (`Kp`) dilution + a consistently mapped `Kp` curve **increases unconditioned `STP` from `18.5% → 20.8%` and nearly doubles conditioned `STP` (`0.119% → 0.226%`, `FPP: 0.426% → 0.554%`, identical seeds)**.
  3. **Omitted `0.075–0.10 Msun` companions (M6.5V–M9V):** TRICERATOPS hard-truncates `sample_q_companion` at `M2 = 0.10 Msun`. Real stellar companions at `0.08–0.09 Msun` (`ΔG = 4.3–5.8 mag`, `R ≈ 0.10–0.12 Rsun`) still yield viable diluted planets (`Rp ≈ 3.0–4.5 R_earth`) and require `75–160 mas` for Gaia exclusion.
  4. **Background-star mismatch (`TRILEGAL`):** For bluer background F/G/K stars (`ΔT ≤ 3.31`), `ΔG_bg - ΔT_bg` has median `-0.51 mag` (easier to detect in `G` than `T`), so compressing `ΔG → ΔVis_pkg` does **not** falsely undercount background stars inside `0.60"` — the background bug is solely the unverified `0.60"–2.20"` flat extrapolation.

### 6. [MODERATE] Angular Completeness, `90.24°` Scan-Angle Gap, and 90%-Threshold Step Function
- **Geometry:** Target has `404` accepted windows across `47` visits, with all scan angles `ψ mod 180° ∈ [1.1°, 59.8°] ∪ [150.1°, 175.8°]` — a **`90.24°` blind gap** centered on `PA = 105°/285°` (consistent with `ecl_lat = +0.446°` and Harrison et al. 2026). Virtually all injection misses in `r = 30–110 mas` cluster inside `PA ≈ 75°–125°` and `265°–290°`.
- **Nuance from continuous 2D completeness (`review211/prior_physics_sensitivity_anchored.csv`, tests `13–15`):** Replacing the 90% step function with the continuous 2D empirical `C(r, ΔG)` alone does *not* drastically increase FPP when outer extrapolation is held fixed (`0.372%` for `cont_base`, `0.404%` for `cont_debias`, `0.610%` for `cont_color`), because partial recovery (`69%–79%`) just below the 90% contour offsets the `1%–10%` misses above it. However, **treating a 90% threshold as 100% exclusion contradicts `detector.md` and `image_protocol.md`** ("no zero-width or perfectly complete step function") and leaves a real `~1%–10%` unexcluded PA wedge aligned with the scan gap.

---

## Master Quantitative Sensitivity Table (`review211/prior_physics_sensitivity_anchored.csv` & `triceratops_direct_curves.csv`)

*(CRN tests use `N_eff = 1,000,000` common random draws anchored to the 20-seed `4M`-draw non-STP baseline `P_other_FP = 0.002066`, verified within `≤ 0.0003` against all four 4M parent runs.)*

| Test / Perturbation | Mean `f_comp` | `P_STP` | `FPP` | Verdict vs. `0.01` |
|---|---:|---:|---:|---|
| Unconditioned baseline (4M parent `reference`) | `0.15588` | `0.19351` | **`0.19578 ± 0.01278`** | FAIL (20×) |
| Locked `primary.csv` (4M parent) | `0.00053` | `0.00159` | `0.00365 ± 0.00057` | Provisional only |
| Locked `high.csv` (4M parent) | `0.00156` | `0.00436` | `0.00642 ± 0.00062` | Provisional only |
| Locked `envelope.csv` (4M parent) | `0.00310` | `0.00829` | **`0.01034 ± 0.00088`** | **FAIL** |
| Locked `weak.csv` (4M parent) | `0.00339` | `0.00890` | **`0.01096 ± 0.00090`** | **FAIL** |
| Locked `primary.csv` + `1.5×` noise (4M parent) | `0.00053` | `0.00145` | `0.00946 ± 0.00156` | Marginal (300k: `1.18%`) |
| Locked `primary.csv` + `flatpriors=True` (300k direct) | `0.00053` | `0.00313` | **`0.04390 ± 0.02452`** | **FAIL (4.4×)** |
| Locked `weak.csv` + `flatpriors=True` (300k direct) | `0.00339` | `0.01404` | **`0.05462 ± 0.01633`** | **FAIL (5.5×)** |
| Fix Kepler-mass bug (`M_s=1 → M1+M2`) on `primary` | `0.00201` | `0.00550` | `0.00755` | 2.1× jump (`STP` 3.5×) |
| Fix Kepler-mass bug (`M_s=1 → M1`) on `primary` (direct 1M) | `0.00280` | `0.00738` | **`0.01234 ± 0.00098`** | **FAIL** (anchored `0.944%`) |
| Fix Kepler-mass bug (`M1+M2`) on `high` / `envelope` / `weak` | `0.0041–0.0070` | `0.0103–0.0162` | **`0.0123–0.0182`** | **FAIL** |
| Fix Kepler-mass (`M1+M2`) + debiased 100% contour | `0.00329` | `0.00835` | **`0.01039`** | **FAIL** |
| Untested outer gap `0.60"`–UKIRT (`1.0"–1.5"`) | `0.02941` | `0.04990` | **`0.05179`** | **FAIL (5.2×)** |
| Untested outer gap `0.60"–1.00"` (100% cat `≥ 1.0"`) | `0.02554` | `0.04323` | **`0.04515`** | **FAIL (4.5×)** |
| Untested outer gap `0.60"–0.80"` (100% cat `≥ 0.8"`) | `0.01514` | `0.02721` | **`0.02918`** | **FAIL (2.9×)** |
| Orbital foreshortening alone (`circ / unif / therm`, extrap) | `0.0095–0.0101` | `0.0188–0.0192` | **`0.0208–0.0212`** | **FAIL (2.1×)** |
| Consistent K2 (`Kp`) dilution + `Kp` curve (300k direct vs `0.426%`) | — | `0.00226` (vs `0.00119`) | `0.00554` | `STP` `1.9×` higher |
| **COMBO: Cont. 2D + MK21 + Proj(Unif) + Gaia cat `≥ 0.8"`** | `0.00979` | `0.01682` | **`0.01883`** | **FAIL (1.9×)** |
| **COMBO: Cont. 2D + MK21 + Proj(Unif) + UKIRT gap** | `0.02130` | `0.03589` | **`0.03783`** | **FAIL (3.8×)** |
| **COMBO: Cont. Color + Winters+19(20 AU) + MK21 + Proj(Therm) + UKIRT gap** | `0.01828` | `0.03121` | **`0.03317`** | **FAIL (3.3×)** |

---

## Actionable Requirements Before Any Validation Claim

1. **Close the `0.60"–1.50"` completeness gap** with an empirical, target-specific completeness model (e.g., Gaia DR4 SM/AF/SEAPipe or archival high-res AO/speckle imaging bridging `0.60"–1.50"`), rather than extrapolating the `0.60"` AF curve flat to `2.20"`.
2. **Do not use static TRICERATOPS contrast-curve projection at `30–60 mas`:** The parent's joint orbital + astrometric + CCD-motion experiment is mandatory to replace TRICERATOPS's broken `M_s=1.0` Kepler-mass cliff at `45.7 mas`, its unphysical hard `log10(P)=3.4` zero, and its neglect of orbital foreshortening.
3. **Propagate continuous 2D `(r, PA)` completeness, residual-pedestal uncertainty (`+3.1` at `30 mas`), and K2 (`Kp`) dilution (including `0.075–0.10 Msun` late-M companions)** rather than a single 90%-threshold TESS-band step function.
4. **Address non-STP failure modes** (`flatpriors=True` gives `4.4%` FPP driven by `EBx2P = 2.8%`; `1.5×` noise gives `0.95%–1.18%`) — high-resolution imaging alone cannot suppress `EBx2P` (`P = 53.34 d` grazing twin EB).

## Reproducible Artifacts Created Under `./review211/`
- `review211/01_passband_and_mdwarf_contrasts.py` → `passband_comparison.csv`, `primary_mass_contrast_sensitivity.csv`, `passband_summary.json`
- `review211/02_detector_and_completeness_audit.py` → `target_bias_and_contours.csv`, `target_inner_completeness.csv`, `outer_window_cutoff.csv`, `extrapolated_lsf_diagnostics.csv`, `companion_color_sensitivity.csv`, `detector_audit_summary.json`
- `review211/03_triceratops_sensitivity_and_priors.py` → `triceratops_direct_curves.csv`, `prior_physics_sensitivity.csv`, `cliff_edge_diagnostics.csv`, `curves/*.csv`
- `review211/04_verify_clean_checks.py` → `prior_physics_sensitivity_anchored.csv`, `curves/primary_consistent_Kp.csv`
- `review211/refs/` → static public `BHAC15_iso.{GAIA,2mass}` (Baraffe et al. 2015) and SVO filter profiles (`GAIA3.G`, `Kepler.K`, `TESS.Red`).
