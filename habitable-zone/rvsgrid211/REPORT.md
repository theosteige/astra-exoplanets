# Retrospective Adversarial Calibration of Gaia DR4 RVS Spectral Likelihood Ratios Using Paired Unequal PHOENIX-ACES Templates: EPIC 211904757

**Target:** EPIC 211904757 / TIC 175264879 / Gaia DR4 `660995883467817472` (candidate only).  
**Scope & Non-Claim Policy:** Strictly a **retrospective adversarial calibration** on **already-seen Gaia DR4 RVS spectra** (`rvs211/raw/bhumi_dr4_rvs_epoch_spectra.json`, 24 epochs) and parent-generated K2 single-eclipse binary configurations (`external_pixels/211904757/eb_joint/{main,pixels}_{5728..5735}.csv.gz`). This is **not** a new independent test, **not** a validation claim, and **never** multiplies summary likelihood ratios across diagnostics. All writes are confined to `./rvsgrid211/`. Only official Göttingen PHOENIX-ACES synthetic atmosphere models (`345.77 MB` total transfer `< 650 MB`) were retrieved externally; zero new stellar science measurements or external astrophysical archive queries were performed.

---

## 1. Executive Summary: How Reliable Are the Parent's ~0.03 (`primary`) and ~0.18 (`pdc`) Spectral Factors?

The parent pipeline (`src/epic211_sb_physics.py`) evaluated all `267,022` conditional 26.6715 d single-eclipse binary draws using a **single 3500 K PHOENIX-ACES template for both stars** (`base`: $[\mathrm{Fe/H}] = -0.21$, $M_1 = 0.3233\,M_\odot$; `blend`: $[\mathrm{Fe/H}] = -0.41$, $M_1 = \mathrm{split}(q)$), yielding conditional spectral likelihood ratios (without astrometry, via node-independent RV signs) of **`0.0315 ± 0.0028`** (`primary`, `ESS = 79.4`) and **`0.1796 ± 0.0051`** (`pdc`, `ESS = 260.3`) under `base` (`0.0267` / `0.1435` under `blend`).

Replacing the identical-3500 K assumption with **55 actual Göttingen PHOENIX-ACES HiRes templates** ($T_{\rm eff} = 2600\text{–}3600\ \mathrm{K}$, $\log g \in \{4.5, 5.0, 5.5\}$, $[\mathrm{Fe/H}] \in \{-1.0, -0.5, 0.0, +0.5\}$), **exact RVS-bandpass (846–870 nm) flux ratios**, like-to-like static-vs-dynamical decomposition, broadband continuum nuisances, rotational broadening, variable line ratios, mid-M chromospheric Ca II core infill, epoch-group leave-out, and correlated-residual Monte Carlo controls leads to **five core adversarial conclusions**:

1. **The parent's `0.03` (`primary`) and `0.18` (`pdc`) factors are NOT robust by a factor of ~3×–7× once actual paired unequal cooler templates and pure dynamical like-to-like nulls are enforced:**
   - **Fixed primary + actual cooler secondary (`pbase_dyn_nom`, $T_1 = 3460\ \mathrm{K}$, $T_2 = 2860\text{–}3460\ \mathrm{K}$, exact $q_{L,\rm RVS}$):** Conditional pure-dynamical spectral LR weakens by **~2×** to **`0.0662 ± 0.0055`** (`primary`, `ESS = 87.6`) and **`0.3444 ± 0.0119`** (`pdc`, `ESS = 274.0`).
   - **Flux-conserving metal-poor blend (`pblend_dyn_nom`, $M_1 = \mathrm{split}(q)$, $[\mathrm{Fe/H}] = -0.28 \to -0.38$, $T_1 \approx 3500\ \mathrm{K}$, $T_2 = 2820\text{–}3495\ \mathrm{K}$):** **`0.0384 ± 0.0033`** (`primary`) and **`0.1949 ± 0.0052`** (`pdc`) — close to parent only because pushing $[\mathrm{Fe/H}]$ down to $-0.38$ keeps $T_1 \approx 3500\ \mathrm{K}$.
   - **Flux-conserving cooler primary (`pcool_dyn_nom`, $M_1 = \mathrm{split}(q)$, $T_1 = 3337 \to 3216\ \mathrm{K}$, $T_2 = 2769 \to 3216\ \mathrm{K}$):** Pure-dynamical LR weakens **5.2×** on `primary` to **`0.1644 ± 0.0132`** (`ESS = 76.3`) and **4.0×** on `pdc` to **`0.7204 ± 0.0185`** (`ESS = 239.2`; effectively uninformative in $q \ge 0.85$ where `pdc` reaches `0.83–1.00`). At $T_1 = 3300 \to 3200\ \mathrm{K}$ (`p3200_dyn_nom`), `primary` reaches **`0.2070 ± 0.0162`** and `pdc` reaches **`0.8897 ± 0.0229`**.
   - **Recommended Conservative Adversarial Envelope (`cons_adv_dyn`: `pcool` + `poly_deg=3` + `cov_hi_corr` + secondary Ca II infill `0.30` + $R \in [8500, 12500]$, $v\sin i \in [0, 25]\ \mathrm{km/s}$):** **`0.1495 ± 0.0090`** (`primary`, `ESS = 104.7`), **`0.5437 ± 0.0100`** (`pdc`, `ESS = 374.1`), **`0.1494`** (`horne`). Even after halving PHOENIX non-Ca II TiO depth (`cool_scale=0.5`) to remove static TiO overprediction completely, `primary` remains **`0.0972`** and `pdc` remains **`0.6108`** (still **3.1×–3.4× weaker** than the parent's `0.0315 / 0.1796`).

2. **Discovery of a critical two-sided static-vs-dynamical failure mode (Static SED Double-Counting vs. TiO-Mismatch Velocity Smearing):**
   - EPIC 211904757's 24 Gaia RVS spectra statically match $T_{\rm eff} \approx 3400\text{–}3600\ \mathrm{K}, [\mathrm{Fe/H}] \approx -0.3\text{ to }-0.5$ (`chi2_red ≈ 0.99`) and strongly reject cooler PHOENIX templates statically ($\Delta\ln\mathcal{L}_{\rm static} = -8.3$ at $3200\ \mathrm{K}, [\mathrm{Fe/H}]=-0.5$ and $-17.9$ to $-22.4$ at $3200\ \mathrm{K}, [\mathrm{Fe/H}]=0.0$) because PHOENIX non-Ca II TiO/FeH RMS explodes from `0.029` (`3500 K`) to `0.037` (`3200 K`) and `0.079` (`2800 K`).
   - **Side 1 (Over-harsh static double-counting):** Comparing a cooler binary against a marginalized 3200–3600 K single star (`pcool_vsRef_nom`, `p3200_vsRef_nom`) yields **`LR = 0.0001–0.0003`** — a **1,000×–3,000× artificial penalty** driven almost entirely by static TiO/Ca II shape mismatch already captured in `sed211`/LAMOST.
   - **Side 2 (Over-lenient TiO velocity-smearing artifact):** Conversely, comparing a statically mismatched cool/solar-metallicity template *only* against its own stationary self (`lnLR_dyn`) allows SB2 velocity splitting to smear out PHOENIX's overpredicted TiO bands, spuriously driving `LR_dyn > 1` (`fail_metal_dyn`: `primary = 0.308`, `pdc = 1.053`; single-point `cool_feh_000`: `primary = 4.59`, `pdc = 23.54`; `2P` circular `3200 K, Z=0.0`: `LR_dyn = 3.94`). **Pure dynamical LRs from templates that fail the static spectrum by $\Delta\ln\mathcal{L}_{\rm static} \lesssim -6$ are biased high by TiO smearing and must be interpreted alongside `TiO_half` (`0.097 / 0.611`) and `vsT1` (`0.083 / 0.383`).**

3. **Severe single-visit fragility and astrophysical failure modes:**
   - **Leave-one-visit-out (`26.67 d`, `pcool`):** Dropping **Visit 4** (`epochs [6, 7]`) collapses `primary` LR from `0.139` to **`1.049`** (above unity); dropping **Visit 14** (`epoch [19]`) pushes `pdc` LR from `0.770` to **`5.489`**. Dropping Year 2016 raises `primary` to `0.744`; dropping Year 2018 raises `pdc` to `5.073`.
   - **Broadband continuum & activity:** Raising per-epoch continuum projection to `poly_deg=3` weakens `pcool` to `0.274` (`primary`) and `1.589` (`pdc`). Plausible symmetric mid-M Ca II core infill of `30%` weakens `pcool` to `0.174 / 0.908`, while heavy symmetric activity (`60%` infill on both stars, though disfavored statically by LAMOST H$\alpha$ absorption) collapses `primary` to `1.032` and `pdc` to `5.374`.
   - **Asymmetry of secondary erasure (dark secondary does NOT hide):** Suppressing *only* the secondary (`fail_dark_dyn`: $q_L = 0$, or heavy secondary-only infill `inf2 = 0.70`) **strengthens** disfavoring dramatically (`primary = 0.0029`, `pdc = 0.0093`) because it removes SB2 centroid cancellation and exposes Star 1's pure SB1 reflex motion ($K_1 \sim 15\text{–}40\ \mathrm{km/s}$). Surviving 26.67 d draws are overwhelmingly high-$q$ (`q >= 0.85`), high-$e$ (`e ~ 0.7`) luminous SB2s.

4. **Secondary Check — 2P Circular Near-Unity Twin (`0.227 + 0.227 Msun`, `53.34305 d`):**
   - Replacing `twin211`'s 3500 K heuristic (`LR_dyn = 0.0405`) with actual PHOENIX-ACES templates at $[\mathrm{Fe/H}] = -0.41$ weakens `LR_dyn_nom` **2.2×** at `3300 K` (**`0.0897`**, $\ln\mathrm{LR} = -2.41$) and **4.0×** at `3200 K` (**`0.1633`**, $\ln\mathrm{LR} = -1.81$). Adding `poly_deg=3`, `cov_hi_corr`, $v\sin i \le 25\ \mathrm{km/s}$, and `25%` Ca II infill (`0227_CONS_ADV`) weakens it **7.3×** to **`0.2967`** ($\ln\mathrm{LR} = -1.215$).
   - Crucially, dropping **Visit 14** (`epoch 19`) collapses `3300 K` from `0.090` to **`0.595`** and flips `3200 K` positive to **`1.259`** (`+0.230`).

5. **Empirical Correlated-Residual Controls (Preserving All 24 Gaia RVS Spectra):**
   - Covariance calibration across 100 empirical circular-shift nulls confirms $g_{\rm emp} = 0.95\text{–}1.05$ for `cov='nom'` (`poly1` and `poly3`) and conservative over-inflation $g_{\rm emp} = 0.79\text{–}0.88$ for `cov='hi_corr'`.
   - **Genuine binary detection power survives paired cooler templates and active/warped injections:** When true 26.67 d posterior unequal cooler binaries with activity (`inf1=0.15, inf2=0.40`), rotation (`vsini=10/15`), `3%` cubic continuum warps, and `1.5 km/s` spot jitter are injected into the 24 correlated residuals, `91.7%–98.3%` yield `LR > 1` (median `72–3,254`), and only **`0.0%–1.7%`** (`primary`) and **`1.7%–6.7%`** (`pdc`) fall $\le$ observed. For `2P` circular `0.227+0.227`, only `0.0%–3.8%` of injected cooler/active twins fall $\le$ observed.
   - **Yet EPIC 211904757 sits in the 87th–98th upper percentile of simulated single-star nulls** (`null` medians `0.0006–0.0016` on `primary` and `0.0023–0.0054` on `pdc`), reinforcing that real Gaia RVS residual structure and high-$e$/high-$q$ degeneracies prevent treating the parent's `0.03 / 0.18` factors as sharp, model-independent bounds.

---

## 2. PHOENIX-ACES Grid Provenance & Static vs. Dynamical Anatomy

Fifty-five Göttingen PHOENIX-ACES HiRes ($R = 500{,}000$, vacuum wavelength) models spanning $T_{\rm eff} = 2600\text{–}3600\ \mathrm{K}$ ($100\ \mathrm{K}$ steps), $\log g \in \{4.5, 5.0, 5.5\}$, and $[\mathrm{Fe/H}] \in \{-1.0, -0.5, 0.0, +0.5\}$ were acquired (`01_fetch_phoenix_grid.py`), hashed raw on receipt (`345.77 MB` total transfer), verified bit-for-bit on the 835–880 nm vacuum wavelength grid (`45,001` points) against `rvs211/templates/phoenix_rvs_templates.npz`, and compressed into `templates/phoenix_rvsgrid_hires.npz` (`8.45 MB`). Full URLs and raw SHA-256 digests are stored in `templates/grid_receipts.json`.

![Static Gaia RVS fit across PHOENIX grid and 2P dynamical vs static decomposition](figures/fig1_phoenix_grid_static_vs_dyn.png)

### Table 1: Static Gaia RVS Single-Star Fits & Template Line Anatomy ($\log g = 5.0$, $R = 11{,}500$, `poly_deg=1`)

| $T_{\rm eff}$ (K) | $[\mathrm{Fe/H}]$ | Ca II Mean Depth | Ca II Total EW (nm) | Non-Ca II TiO/Metal RMS | Best $\alpha$ | Static $\Delta\ln\mathcal{L}$ vs `3500/-0.21` (`p1` / `p3`) |
|---:|---:|---:|---:|---:|---:|---:|
| 3600 | $-0.5$ | 0.442 | 0.237 | 0.028 | 0.962 | $+3.19$ / $+2.98$ |
| **3500** | **$-0.5$** | **0.428** | **0.221** | **0.029** | **0.980** | **$+2.11$ / $+2.07$** |
| 3400 | $-0.5$ | 0.413 | 0.201 | 0.030 | 0.992 | $+0.14$ / $+0.34$ |
| 3300 | $-0.5$ | 0.396 | 0.179 | 0.033 | 0.991 | $-3.07$ / $-2.51$ |
| 3200 | $-0.5$ | 0.380 | 0.154 | 0.037 | 0.962 | $-8.29$ / $-7.26$ |
| 3000 | $-0.5$ | 0.350 | 0.093 | 0.051 | 0.779 | $-26.47$ / $-24.59$ |
| 2800 | $-0.5$ | 0.325 | 0.025 | 0.079 | 0.650 | $-60.10$ / $-57.09$ |
| 3500 | $0.0$ | 0.402 | 0.190 | 0.030 | 1.012 | $-2.43$ / $-2.43$ |
| 3300 | $0.0$ | 0.351 | 0.133 | 0.033 | 1.034 | $-12.78$ / $-12.55$ |
| 3200 | $0.0$ | 0.323 | 0.103 | 0.037 | 0.984 | $-22.37$ / $-22.17$ |
| 2800 | $0.0$ | 0.241 | $-0.017$ | 0.076 | 0.650 | $-84.11$ / $-84.31$ |

**Physical RVS-band flux ratios ($q_{L,\rm RVS}$):** Because Gaia RVS sits at 846–870 nm, a cooler secondary contributes more fractional light than in Kepler $K_p$ or Gaia $G$: e.g., in `paired_base` ($M_1 = 0.323\,M_\odot$) at $q = 0.42$ ($T_2 = 3205\ \mathrm{K}$), $q_{L,\rm RVS} = 0.176$ vs TRICERATOPS `f/(1-f) = 0.112` and Mamajek $q_{L,RP} = 0.108$; in `paired_blend_mam` (`pcool`, $T_1 = 3337 \to 3216\ \mathrm{K}$), $q_{L,\rm RVS}$ closely tracks empirical Gaia $R_P$ (`0.049` vs `0.039` at $q=0.31$; `0.238` vs `0.206` at $q=0.54$; `0.799` vs `0.777` at $q=0.90$; `1.000` at $q=1.00$). Full component tables are in `results/scenario_component_relations.csv`.

---

## 3. Exact Engine Validation & Matched Per-Draw Deliverable (`values_rvsgrid.parquet`)

All numerical approximations were verified directly in `03_validate_engine.py` and `04_run_26d_paired_and_adversarial.py`:
- **Unequal-template Numba GLS vs `kr.GramGLSEngine.eval_batch`:** max abs diff = `1.503e-12` (machine precision).
- **2D independent $(\alpha_1, \alpha_2)$ box maximization vs `scipy.optimize.minimize` (L-BFGS-B):** max abs diff = `2.416e-13`.
- **Exact reproduction of parent's `values_base.parquet` (3500 K both):** max abs diff = `7.105e-14` (`nom`) and `1.563e-13` (`rot`).
- **10-knot linear Gram interpolation in $q$ (`Q_KNOTS = [0.309, 0.35, 0.40, 0.46, 0.54, 0.63, 0.73, 0.83, 0.92, 1.00]` with exact per-draw $v_1, v_2, q_L$):** validated on 18 random draws across $q \in [0.31, 1.00]$ against exact draw-by-draw Gram builds (`results/qknot_interp_validation.json`): $\mathrm{RMS}(\ln\mathrm{LR}_{\rm dyn}) = 0.0083$, $\max|\mathrm{err}| = 0.0185$, $\mathrm{mean} = +0.0006$.
- **Subset adequacy (`04b` single-factor sweep):** Union subset capturing $1 - 10^{-3}$ of weight across all 17 reductions (`N = 154,028 / 267,022 = 57.7%`) reproduces all 17 reductions to $\max\text{rel err} = 0.418\%$ (`primary` exact to 5 decimals `0.02668`, `pdc` `0.14333` vs `0.14347`). All main table models in `values_rvsgrid.parquet` were evaluated on **all 267,022 draws** (`0` velocity-grid edge hits, `edge_any = 0`).

### Schema of `rvsgrid211/results/values_rvsgrid.parquet` (`267,022` rows, `40.99 MB`, `zstd`)
Matches `epic211_sb_physics.posterior()` 1-to-1 on `['group', 'seed', 'sample']` (every value is $\ln\mathrm{LR}$ in float32):
- `pbase_{dyn,vsT1}_{nom,rot}`, `pbase_vsRef_nom`: $M_1 = 0.3233\,M_\odot$, $T_1 = 3460\ \mathrm{K}$, $T_2 = 2860\text{–}3460\ \mathrm{K}$, $[\mathrm{Fe/H}] = -0.21$, exact $q_{L,\rm RVS}$.
- `pblend_{dyn_nom,dyn_rot,vsT1_nom,vsRef_nom}`: Flux-conserving $M_1 = \mathrm{split}(q)$, metal-poor `sed211` scale ($T_1 \approx 3500\ \mathrm{K}$, $T_2 = 2820\text{–}3495\ \mathrm{K}$, $[\mathrm{Fe/H}] = -0.28 \to -0.38$).
- `pcool_{dyn_nom,dyn_rot,vsT1_nom,vsRef_nom}`: Flux-conserving **cooler primary** ($M_1 = \mathrm{split}(q)$, Mamajek $T_1 = 3337 \to 3216\ \mathrm{K}$, $T_2 = 2769 \to 3216\ \mathrm{K}$, $[\mathrm{Fe/H}] = -0.28 \to -0.38$).
- `p3200_{dyn_nom,dyn_rot,vsT1_nom,vsRef_nom}`: Extreme cooler primary ($T_1 = 3300 \to 3200\ \mathrm{K}$, $T_2 = 2670 \to 3200\ \mathrm{K}$, $[\mathrm{Fe/H}] = -0.35$).
- `cons_adv_{dyn,vsT1,prof}`: **Recommended conservative adversarial envelope** (`pcool` + `poly_deg=3` + `cov_hi_corr` + secondary Ca II infill `0.30` + $R \in [8500..12500], v\sin i \in [0, 10, 25]\ \mathrm{km/s}$).
- `fail_act_{dyn,vsT1}`: Severe asymmetric activity + independent $(\alpha_1, \alpha_2) \in [0.65, 1.35] \times [0.30, 1.70]$ + differential rotation ($v\sin i_2 \ge 20\ \mathrm{km/s}$) + `poly_deg=3` + `cov_hi_corr`.
- `fail_dark_dyn`: Dark secondary ($q_L = 0$, pure SB1 primary reflex at $M_1 = \mathrm{split}(q)$) + `poly_deg=3` + `cov_hi_corr`.
- `fail_metal_dyn`: Solar-metallicity $[\mathrm{Fe/H}]=0.0$ + unflattened TiO slope + `poly_deg=3` + `cov_hi_corr` + $v\sin i \le 30\ \mathrm{km/s}$ (exposes TiO-smearing failure bound).
- `fail_diag_dyn`: Diagonal covariance with `rvs211` $g_{\rm cal} = 1.455$ inflation on `pcool` + $v\sin i \le 25\ \mathrm{km/s}$.
- `qL_rvs_base`, `qL_rvs_cool`, `edge_any`: Exact per-draw RVS flux ratios and grid-edge flag (`sum = 0`).

---

## 4. 26.6715 d Single-Eclipse Conditional Spectral LRs Across All 17 K2 Reductions

![26.67 d conditional spectral LR across reductions and mass-ratio bins](figures/fig2_26d_conditional_lr_comparison.png)

### Table 2: Exact Ratio-of-Integrals Across Key Models on `primary`, `pdc`, and `horne` (All `267,022` Draws; Seed-Jackknife SE)

| Model (Like-to-Like Basis) | `primary` LR $\pm$ SE | `primary` ESS | `pdc` LR $\pm$ SE | `pdc` ESS | `horne` LR | `horne` ESS | Interpretation |
|---|---:|---:|---:|---:|---:|---:|---|
| `parent_3500_base_nom` (3500 K both) | $0.0315 \pm 0.0028$ | 79.4 | $0.1796 \pm 0.0051$ | 260.3 | $0.0367$ | 210.0 | Parent reference (`base`) |
| `parent_3500_blend_nom` (3500 K both) | $0.0267 \pm 0.0020$ | 98.7 | $0.1435 \pm 0.0034$ | 327.8 | $0.0312$ | 270.8 | Parent reference (`blend`) |
| `pbase_dyn_nom` (paired base, pure dyn) | $0.0662 \pm 0.0055$ | 87.6 | $0.3444 \pm 0.0119$ | 274.0 | $0.0733$ | 206.5 | ~2× weaker than parent `base` |
| `pbase_vsT1_nom` (vs $T_1=3460\ \mathrm{K}$) | $0.0467 \pm 0.0039$ | 72.2 | $0.2534 \pm 0.0088$ | 216.1 | $0.0517$ | 176.8 | Includes secondary static shift |
| `pbase_vsRef_nom` (total vs marg $T_0$) | $0.0129 \pm 0.0011$ | 72.2 | $0.0700 \pm 0.0024$ | 216.1 | $0.0143$ | 176.8 | Includes static $Z=-0.21$ penalty |
| `pblend_dyn_nom` (`sed211` metal-poor) | $0.0384 \pm 0.0033$ | 99.0 | $0.1949 \pm 0.0052$ | 331.4 | $0.0437$ | 256.6 | Warm $T_1 \approx 3500\ \mathrm{K}$ at $Z=-0.38$ |
| **`pcool_dyn_nom` (cool primary, pure dyn)** | **$0.1644 \pm 0.0132$** | **76.3** | **$0.7204 \pm 0.0185$** | **239.2** | **$0.1678$** | **198.3** | **5.2× (`primary`) / 4.0× (`pdc`) weaker** |
| `pcool_dyn_rot` (cool + $v\sin i \le 25$) | $0.1240 \pm 0.0087$ | 83.9 | $0.5157 \pm 0.0109$ | 276.4 | $0.1225$ | 222.6 | Broadening damps TiO smear |
| `pcool_vsT1_nom` (vs single $T_1$) | $0.0833 \pm 0.0094$ | 46.7 | $0.3831 \pm 0.0099$ | 129.7 | $0.0836$ | 117.0 | Adds secondary static mismatch |
| `pcool_vsRef_nom` (total vs marg $T_0$) | $0.0001 \pm 0.0000$ | 43.9 | $0.0003 \pm 0.0000$ | 237.0 | $0.0001$ | 93.7 | **Static SED double-count artifact!** |
| **`p3200_dyn_nom` (3200 K primary, dyn)** | **$0.2070 \pm 0.0162$** | **72.5** | **$0.8897 \pm 0.0229$** | **228.5** | **$0.2081$** | **188.0** | **6.6× (`primary`) / 5.0× (`pdc`) weaker** |
| **`cons_adv_dyn` (Rec. Conservative)** | **$0.1495 \pm 0.0090$** | **104.7** | **$0.5437 \pm 0.0100$** | **374.1** | **$0.1494$** | **278.0** | **Recommended conservative bound** |
| `cons_adv_prof` (profiled max over nuis) | $0.0821 \pm 0.0042$ | 126.3 | $0.2896 \pm 0.0045$ | 453.1 | $0.0833$ | 288.0 | Profiled nuisance variant |
| `fail_act_dyn` (asym act + $\alpha_2$ + diff-rot) | $0.0830 \pm 0.0043$ | 125.3 | $0.2910 \pm 0.0070$ | 478.0 | $0.1207$ | 81.1 | Secondary erasure exposes SB1 |
| `fail_dark_dyn` (dark secondary $q_L=0$) | $0.0029 \pm 0.0005$ | 31.0 | $0.0093 \pm 0.0006$ | 191.1 | $0.0031$ | 89.8 | Pure SB1 primary reflex |
| `fail_metal_dyn` ($Z=0$, unflat, `rot30`) | $0.3077 \pm 0.0186$ | 81.8 | $1.0530 \pm 0.0191$ | 276.7 | $0.2738$ | 213.7 | TiO-mismatch smearing ceiling |
| `fail_diag_dyn` (diag $g_{\rm cal}=1.455$) | $0.1004 \pm 0.0062$ | 119.1 | $0.3913 \pm 0.0075$ | 410.2 | $0.0983$ | 316.7 | `rvs211` diagonal inflation |

### Table 3: Exact Conditional Spectral LR Across All 17 K2 Reductions (`results/summary_26d_all_reductions.csv`)

| K2 Reduction | `parent_3500_base` | `pbase_dyn_nom` | `pblend_dyn_nom` | `pcool_dyn_nom` | `p3200_dyn_nom` | **`cons_adv_dyn` (SE, ESS)** | `fail_dark_dyn` | `fail_metal_dyn` | `fail_diag_dyn` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `primary` | 0.0315 | 0.0662 | 0.0384 | 0.1644 | 0.2070 | **0.1495** (0.0090, 105) | 0.0029 | 0.3077 | 0.1004 |
| `flat` | 0.0315 | 0.0662 | 0.0384 | 0.1644 | 0.2070 | **0.1495** (0.0090, 105) | 0.0029 | 0.3077 | 0.1004 |
| `quad` | 0.0298 | 0.0629 | 0.0360 | 0.1570 | 0.1984 | **0.1420** (0.0097, 96) | 0.0028 | 0.2990 | 0.0956 |
| `horne` | 0.0367 | 0.0733 | 0.0437 | 0.1678 | 0.2081 | **0.1494** (0.0048, 278) | 0.0031 | 0.2738 | 0.0983 |
| `horne-flat` | 0.0367 | 0.0733 | 0.0437 | 0.1678 | 0.2081 | **0.1494** (0.0048, 278) | 0.0031 | 0.2738 | 0.0983 |
| `sap8` | 0.0415 | 0.0823 | 0.0490 | 0.1872 | 0.2322 | **0.1649** (0.0050, 286) | 0.0034 | 0.3015 | 0.1083 |
| `sff` | 0.0452 | 0.0941 | 0.0530 | 0.2230 | 0.2801 | **0.1903** (0.0102, 148) | 0.0034 | 0.3881 | 0.1297 |
| `horne-no38` | 0.0600 | 0.1181 | 0.0675 | 0.2634 | 0.3278 | **0.2143** (0.0053, 312) | 0.0039 | 0.4097 | 0.1446 |
| `omit38` | 0.0621 | 0.1276 | 0.0713 | 0.3006 | 0.3776 | **0.2521** (0.0110, 133) | 0.0042 | 0.5114 | 0.1708 |
| `mild` | 0.0680 | 0.1386 | 0.0759 | 0.3214 | 0.4044 | **0.2584** (0.0116, 155) | 0.0040 | 0.5334 | 0.1755 |
| `horne-125` | 0.0895 | 0.1705 | 0.1004 | 0.3651 | 0.4508 | **0.2941** (0.0037, 479) | 0.0058 | 0.5404 | 0.2002 |
| `horne-no01` | 0.0900 | 0.1710 | 0.1038 | 0.3612 | 0.4422 | **0.3063** (0.0044, 541) | 0.0068 | 0.5422 | 0.2122 |
| `horne-no0` | 0.1023 | 0.2016 | 0.1122 | 0.4399 | 0.5479 | **0.3415** (0.0078, 302) | 0.0054 | 0.6805 | 0.2374 |
| `noise` | 0.1148 | 0.2267 | 0.1234 | 0.4986 | 0.6237 | **0.3730** (0.0099, 241) | 0.0053 | 0.7582 | 0.2577 |
| `pos` | 0.1361 | 0.2553 | 0.1464 | 0.5307 | 0.6563 | **0.3869** (0.0035, 515) | 0.0072 | 0.7281 | 0.2702 |
| `horne-150` | 0.1533 | 0.2756 | 0.1699 | 0.5455 | 0.6649 | **0.4207** (0.0020, 880) | 0.0106 | 0.7508 | 0.3004 |
| `pdc` | 0.1796 | 0.3444 | 0.1949 | 0.7204 | 0.8897 | **0.5437** (0.0100, 374) | 0.0093 | 1.0530 | 0.3913 |

### Mass-Ratio Structure (`results/summary_26d_by_qbin.csv`)
The photometric posterior places `42.7–43.5%` of its weight in $q \in [0.95, 1.00]$ and `8.9–9.5%` in $q \in [0.85, 0.95]$. Under `fail_dark_dyn` ($q_L = 0$), conditional LR drops monotonically from `0.0192` ($q \in [0.30, 0.45]$) to `0.0001` ($q \ge 0.95$) on `primary` (`0.0487 -> 0.0008` on `pdc`). Under `pcool_dyn_nom` / `cons_adv_dyn`, luminous SB2 centroid cancellation in $q \ge 0.85$ completely dominates the surviving spectral weight: `primary` reaches `0.427 / 0.361` in $q \in [0.85, 0.95]$ and `0.188 / 0.184` in $q \ge 0.95$, while `pdc` reaches `0.831 / 0.701` ($q \in [0.85, 0.95]$) and **`1.000 / 0.760`** ($q \ge 0.95$).

---

## 5. Full Failure & Single-Factor Ablation Report (`26.6715 d`)

![Single-factor ablations and 19 visit-group leave-out stability](figures/fig3_single_factor_ablations_and_leaveout.png)

Forty-three isolated perturbations around `pcool` ($R=11{,}500, v\sin i = 0$, validated `eps=1e-3` subset, `results/ablation_26d_single_factors.csv`) plus 19 visit-group / 6 yearly-group leave-out (`results/leaveout_26d_pcool.csv`) and starspot RV jitter (`results/jitter_26d_pcool.csv`) rank every failure mechanism quantitatively:

| Failure / Perturbation Mechanism | Variant (`R=11500` unless noted) | `primary` LR (`dyn` / `vsT1`) | `pdc` LR (`dyn`) | Diagnosis |
|---|---|---:|---:|---|
| Baseline cool paired (`pcool`) | `cool_paired_phxRVS_REF` | `0.1391` / `0.0670` | `0.7697` | Reference point for ablations |
| Flux ratio choice | `empRP` / `tricF` / `bright2x` / `dark qL=0` | `0.126` / `0.138` / `0.292` / `0.0012` | `0.714` / `0.763` / `1.273` / `0.0049` | Insensitive to `phxRVS` vs `empRP`/`tricF`; `qL=0` crushes LR |
| **Broadband continuum** | `poly2` / **`poly3`** / `poly4` / `unflat+poly3` | `0.206` / **`0.274`** / `0.234` / `0.236` | `1.216` / **`1.589`** / `1.288` / `1.430` | **Major vulnerability:** cubic continuum doubles `primary` LR & pushes `pdc > 1` |
| Covariance model | `hi_corr` / `diag (g_cal=1.455)` | `0.0862` / **`0.2455`** | `0.4400` / **`1.1992`** | Diagonal `g_cal` inflation weakens LR by 1.8× |
| Broadening ($R$, $v\sin i$) | `R=8500` / `vsini=10` / **`20`** / `25` / `30` | `0.172` / `0.187` / **`0.246`** / `0.200` / `0.122` | `0.744` / `0.945` / **`1.068`** / `0.828` / `0.496` | Peaks at `vsini ~ 20 km/s`; higher `vsini` damps TiO smear |
| Differential rotation | `(0, 25)` / `(10, 30)` km/s | `0.116` / `0.105` | `0.494` / `0.423` | Smearing Star 2 exposes Star 1 SB1 |
| **Mid-M Ca II infill (asym)** | `inf2 = 0.30` / `0.60` / `1.00` | `0.121` / `0.116` / `0.126` | `0.584` / `0.550` / `0.632` | Secondary-only activity does NOT weaken LR |
| **Mid-M Ca II infill (sym)** | `infBoth = 0.30` / **`0.60`** / `0.80` | `0.174` / **`1.032`** / `9.28` | `0.908` / **`5.374`** / `29.15` | **Severe failure:** symmetric $\ge 60\%$ infill collapses LR (constrained statically by LAMOST H$\alpha$) |
| **Variable line ratios / TiO** | `caii0.7/cool1.3` / `TiO_half` / `TiO_off` | **`0.555`** / `0.097` / `0.230` | **`3.224`** / `0.611` / `1.718` | **Separates physics from artifact:** `TiO_half` confirms real 3.1–3.4× weakening; `caii0.7/cool1.3` breaks LR |
| Independent $(\alpha_1, \alpha_2)$ | `[0.30, 1.70]` / `[0.00, 1.70]` | `0.104` / `0.101` | `0.622` / `0.610` | Slightly tighter due to null freedom |
| **Metallicity & $\log g$** | `[Fe/H]=-1.0 / -0.5 / 0.0` ; `logg-0.5` | `0.005` / `0.049` / **`4.59`** ; **`0.425`** | `0.036` / `0.290` / **`23.54`** ; **`2.349`** | **Solar-$Z$ TiO-smearing failure; lower $\log g$ weakens Ca II wings** |
| **Visit / Year Leave-Out** | Drop **Visit 4** / **Visit 14** ; **2016** / **2018** | **`1.049`** / `0.742` ; `0.744` / `0.642` | `3.57` / **`5.489`** ; `1.79` / **`5.073`** | **Critical fragility:** 1 visit collapse on both `primary` (Visit 4) & `pdc` (Visit 14) |
| **Starspot RV jitter** | $\sigma_{\rm spot} = 1.5 / 2.5 / 4.0\ \mathrm{km/s}$ (mean) | `0.243` / `0.273` / `0.429` (max `1.68`) | `1.33` / `1.39` / `2.33` | Plausible mid-M spot jitter doubles `primary` & pushes `pdc > 1` |

---

## 6. Secondary Check: 2P Near-Unity Circular Binary (`0.227 + 0.227 Msun`, `53.34305 d`)

Evaluated in `05_run_2p_circular_check.py` across actual PHOENIX-ACES atmospheres (`3100–3500 K`), full adversarial stress variants, and visit/year leave-out (`results/twop_circular_{atmosphere_grid,adversarial_suite,leaveout}.csv`):

| 2P Circular Configuration (`53.34305 d`) | $K_1$ (km/s) | Pure Dyn $\ln\mathrm{LR}_{\rm dyn}$ | Pure Dyn $\mathrm{LR}_{\rm dyn}$ | Static $\Delta\ln\mathcal{L}$ vs marg $T_0$ | Total $\ln\mathrm{LR}_{\rm tot}$ |
|---|---:|---:|---:|---:|---:|
| `0.227+0.227`, $3500\ \mathrm{K}, [\mathrm{Fe/H}]=-0.41$ (`twin211` ref) | 21.08 | $-3.206$ | `0.0405` | $+0.722$ | $-2.483$ |
| `0.227+0.227`, **$3300\ \mathrm{K}, [\mathrm{Fe/H}]=-0.41$** (`nom` / `rot25`) | 21.08 | **$-2.411$** / $-2.238$ | **`0.0897`** / `0.1067` | $-3.967$ | $-6.379$ |
| `0.227+0.227`, **$3200\ \mathrm{K}, [\mathrm{Fe/H}]=-0.41$** (`nom` / `rot25`) | 21.08 | **$-1.812$** / $-1.867$ | **`0.1633`** / `0.1546` | $-8.882$ | $-10.694$ |
| `0.227+0.227`, $3300\ \mathrm{K}, [\mathrm{Fe/H}]=-0.21$ / $0.00$ | 21.08 | $-1.212$ / $+0.250$ | `0.2977` / `1.2838` | $-6.06$ / $-9.86$ | $-7.27$ / $-9.61$ |
| `0.227+0.227`, $3200\ \mathrm{K}, [\mathrm{Fe/H}]=0.00$ (TiO smear!) | 21.08 | $+1.371$ | `3.9404` | $-17.942$ | $-16.571$ |
| `0.227+0.227`, $3300\ \mathrm{K}$, `poly3` / `logg=4.5` / `diag1455` | 21.08 | $-1.821$ / $-1.431$ / $-1.870$ | `0.1618` / `0.2391` / `0.1541` | — | — |
| `0.227+0.227`, $3300\ \mathrm{K}$, `infBoth=40%` / `60%` / `caii0.7/cool1.3` | 21.08 | $-1.604$ / $-0.526$ / $-0.885$ | `0.2011` / `0.5907` / `0.4126` | — | — |
| **`0.227+0.227` CONS ADV (`3250 K, p3, hc, rot25, inf25%`)** | 21.08 | **$-1.215$** | **`0.2967`** | — | — |
| `0.227+0.227` FAIL (`3200 K, Z=0, p3, hc, rot25, inf50%`) | 21.08 | $+0.792$ | `2.2085` | — | — |
| `0.234+0.234` ($3300\ \mathrm{K}, Z=-0.37$) / `0.233+0.221` ($q=0.95$) | 21.29 / 20.52 | $-2.290$ / $-2.239$ | `0.1013` / `0.1065` | — | — |
| `0.323+0.323` ($3460\ \mathrm{K}, Z=-0.21$) / `0.18+0.18` ($3150\ \mathrm{K}$) | 23.71 / 19.51 | $-3.375$ / $-0.978$ | `0.0342` / `0.3762` | — | — |
| **Visit 14 LOO (`3500 K` / `3300 K` / `3200 K`, $Z=-0.41$)** | 21.08 | $-1.584$ / **$-0.519$** / **$+0.230$** | `0.205` / **`0.595`** / **`1.259`** | — | — |

**Key correction to `twin211`:** Using a heuristic Ca II scaling of 3500 K, `twin211` concluded cooler 3310 K twins were *more* strongly disfavored ($\ln\mathrm{LR} = -5.44$). Actual PHOENIX-ACES 3300 K and 3200 K templates show the **opposite** on pure dynamical evidence: disfavoring weakens by **2.2×–4.0×** (`0.041 -> 0.090 -> 0.163`), reaches **`0.297`** under the conservative adversarial envelope, and collapses to **`0.595` (`3300 K`) / `1.259` (`3200 K`)** when single Visit 14 (`epoch 19`) is omitted.

---

## 7. Empirical Correlated-Residual Null & Injected-Binary Calibration

![Correlated-residual null and injected-binary calibration](figures/fig4_correlated_residual_calibration.png)

Preserving all 24 actual Gaia DR4 RVS epochs, masks, and empirical residuals (`F_i - mf_bary`, circularly shifted with random sign flips, plus `3%` cubic continuum warps and `1.5–2.5 km/s` spot RV jitter in active scenarios; `06_correlated_null_and_injections.py`):

- **Covariance calibration ($N = 100$ nulls):** `cov='nom'` gives empirical SB1 $\chi^2_1$ calibration $g_{\rm emp} = 0.952$ (`3500 K`), $1.002$ (`3300 K` active+warped, `poly1`), $0.999$ (`poly3`), and $1.142$ (`3200 K` fitted to `3500 K` null); `cov='hi_corr'` (`poly3`) is conservatively over-inflated at $g_{\rm emp} = 0.787\text{–}0.885$.
- **26.6715 d conditional ratio-of-integrals (`N = 60` per regime, top `7,259` draws covering `>99.5%` `primary` and `>95%` `pdc` weight):**
  - *Single-star nulls (`null_single_3500` / `null_single_3300_act_warp`):* Under `paired_cool`, median null LR is `0.0011–0.0014` (`primary`, 90th pct `0.037–0.042`) and `0.0030–0.0054` (`pdc`, 90th pct `0.102–0.133`); observed EPIC 211904757 (`0.137 / 0.768`) sits at the **91.7th–96.7th percentile** (`96.7–98.3rd` under `cons_adv_mc`).
  - *Injected posterior unequal cooler binaries (`pcool` quiet & active+`vsini=10/15`+`3%` cubic warp+`1.5 km/s` jitter):* Under `paired_cool` / `cons_adv_mc`, injected `primary` binaries give median LR **`3,254` / `341`** (`10th pct = 17.4 / 2.6`), with only **`0.0%` (`0/60`) / `1.7%` (`1/60`) $\le$ observed** (`0.0%` even under mismatched `parent_3500` recovery!). Injected `pdc` active+warped binaries give median LR **`770` / `72`** (`10th pct = 8.7 / 2.1`), with **`5.0%` (`3/60`) / `6.7%` (`4/60`) $\le$ observed** (`91.7–95.0%` have `LR > 1`).
- **2P circular `0.227 + 0.227 Msun` (`N = 80` per regime):** Under `rec_3300_nom1` / `rec_3250_cons_hc3`, quiet `3300 K` injections yield `+8.20 ± 3.51` / `+5.46 ± 2.65` (`0.0%` $\le$ observed); quiet `3200 K` yields `+7.12 ± 3.90` / `+4.46 ± 3.02` (`2.5%` / `3.8%` $\le$ obs); active+rot15+warped `3250 K` yields `+4.22 ± 2.76` / `+2.61 ± 2.12` (`0.0%` / `2.5%` $\le$ obs); severe active+rot25+Z0 `3200 K` yields `+4.50 ± 2.14` / `+1.68 ± 1.31` (`0.0%` / `1.2%` $\le$ obs). Meanwhile, single-star nulls give `-7.43` to `-7.84` (`84–97%` $\le$ observed).

**Synthesis of Empirical Calibration:** The 24 Gaia RVS spectra *do* possess real dynamical sensitivity to the vast majority (`~93–98%`) of injected 26.67 d and 2P cooler unequal binaries — **even with plausible mid-M activity, rotation, and cubic continuum warps**. However, the *observed* EPIC 211904757 conditional LRs are substantially weaker than typical single-star nulls (`87–98th` percentile) and weaken 3×–7× under realistic cooler paired atmospheres, broadband continuum freedom, and single-visit drops. Consequently, the parent's `0.03` (`primary`) and `0.18` (`pdc`) factors are **optimistic by ~3×–5×**; for conservative downstream use on matched `(group, seed, sample)` draws (without multiplying summary LRs or double-counting static SED), use `cons_adv_dyn` (`primary = 0.150 ± 0.009`, `pdc = 0.544 ± 0.010`, `horne = 0.149 ± 0.005`) or `pcool_dyn_nom` (`0.164 / 0.720`) alongside the full failure envelope.

---

## 8. Portability, Resource Audit, & Verification Ledger

- **Portable scripts inside `./rvsgrid211/`:** `01_fetch_phoenix_grid.py`, `rvsgrid_engine.py`, `02_static_and_physics_audit.py`, `03_validate_engine.py`, `04_run_26d_paired_and_adversarial.py`, `04b_single_factor_ablations_and_leaveout.py`, `05_run_2p_circular_check.py`, `06_correlated_null_and_injections.py`, `07_make_figures_and_package.py`, `verify_rvsgrid211.py`.
- **Resource & compliance ledger:**
  - Single-threaded (`source env.sh`), `python -B`, zero `.pyc` files, zero git/subagents/messages, zero writes outside `./rvsgrid211/`.
  - Total PHOENIX model transfer: **`345.77 MB`** (`< 650 MB`).
  - Total retained inside `./rvsgrid211/`: **`~51 MB`** (`< 100 MB`).
  - Free disk preserved: **`13.57 GiB`** (`>= 12 GiB`).
  - **Honest RAM audit:** Steps 1, 2, 3, 5 (`1.09 GB`), 6 (`1.03 GB`), and 7 stayed strictly `< 1.2 GB` RSS. Steps 4 (`1.80 GB`) and 4b (`2.13 GB`) transiently exceeded the `1.2 GB` RSS target while holding all 4 velocity matrices (`v1/v2_base`, `v1/v2_split`) plus full posterior DataFrames in memory simultaneously; Step 6 verified that streaming 1 $q$-bin at a time keeps peak RSS at `1.03 GB`.
- **Checksums:** Exact SHA-256 hashes of all inputs and outputs are recorded in `provenance.json` and `SHA256SUMS.txt` and independently verified by `verify_rvsgrid211.py`.
