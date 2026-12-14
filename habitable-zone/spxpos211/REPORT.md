# Pre-Unblinding Feasibility & Calibration Study of SPHEREx DR1 Level 2 Static Centroid Astrometry for EPIC 211904757

**Target (Strictly Blinded — Zero Target Cutout Positions Opened):** EPIC 211904757 / TIC 175264879 / Gaia `660995883467817472` (M3V, $d = 79.43\,\mathrm{pc}$, $\beta_{\rm ecl} = +0.45^\circ$, $K_s = 11.249$, $W1 = 11.095$, $W2 = 10.946$, $\varpi = 12.59\,\mathrm{mas}$).  
**Pre-Unblinding Cryptographic Design & Feasibility Lock (UTC `2026-12-14T11:09:12Z`):** SHA-256 `9fb30e6b62b0c2d1ab809611bd9f4e8f4e3feefead585123d01ff575efba7a38` ([`DESIGN_AND_FEASIBILITY_LOCK.json`](DESIGN_AND_FEASIBILITY_LOCK.json), [`DESIGN_AND_FEASIBILITY_LOCK.sha256`](DESIGN_AND_FEASIBILITY_LOCK.sha256))  
**Feasibility Verdict:** **`STOP_INFEASIBLE_KEEP_TARGET_BLINDED`** — Target cutout file `spxl2/data/target_cutouts.npz` was **never opened** (`target_cutouts_opened = False`), preserving full blinding for any future DR2/reprocessed astrometry.  
**Scope & Guardrails:** Static wavelength-dependent centroid positions and astrometry only; zero variability, transit epochs, light curves, RVs, network, git, subagents, or writes outside `./spxpos211/`. Portable offline execution verified (`129.1 s`, peak RSS `242.5 MB <= 0.8 GiB`, retained `./spxpos211/` `1.76 MB <= 28 MB`, free disk `13.00 GiB >= 11.9 GiB`). **No planet-validation or discovery claims are made.**

---

## 1. Executive Summary & Core Quantitative Finding

1. **Question Tested:** Because SPHEREx DR1 Level 2 forced spectrophotometry was non-constraining (`spxl2`: `0.45–1.35σ`, `LR_SPHEREx_inc = 1.00`), we tested strictly on **5,584 already-opened non-target DR1 Level 2 cutouts** (20 Cohort A same-field stars + 5 Cohort B low-$|\beta|$ matched twins & `dM6`) whether static **absolute (relative to Gaia)** or **cross-channel chromatic** SPHEREx centroid astrometry can meaningfully constrain very red companions in the $\rho = 0.10''\text{--}0.60''$, $\Delta K_s = 3\text{--}5$, $\Delta G = 5\text{--}8$ window where WISE and UKIRT are weak.
2. **Definitive Control-Only Negative Result (`INFEASIBLE` — Pre-Unblinding Stop):**
   - **Massive Gap Above Cramér-Rao Floor (`3.8×–6.6×` in D1–D4):** Although target-brightness (`Ks = 11.1–11.3`) M2–M3 twins achieve single-exposure photon Cramér-Rao floors of `21.8–33.2 mas` in D1–D4 (`80.6 / 141.7 mas` in D5 / D6; `2.09 mas` combined 2-pass CRLB), real empirical DR1 Level 2 single-exposure MADs sit at **`114–148 mas` in D1–D4 (`3.8×–6.6×` above CRLB)** and **`154–273 mas` in D5–D6 (`1.9×` above CRLB)** even after exact-derivative Gauss-Newton ePSF fitting (`0.0000 mas` noiseless bias), barycentric parallax propagation, and strict out-of-sample pixel-phase + SIP detrending (`M3_phase2_sip1`).
   - **2-Pass Campaign Empirical Floor (`~210` exposures) Is `2×–4×` Worse Than NEOWISE-R L1b:**
     - **Absolute vs Gaia (`ALL D1–D6` balanced Pass-0/Pass-1 IVW, strict LOO):** **`(14.31, 15.14) mas`** across all 20 Cohort A controls; **`(20.02, 20.06) mas`** on the `N = 7` real M2–M4.5 dwarfs; **`(11.34, 14.23) mas`** on bright `Ks <= 11.5` (`N = 10`); and **`(13.33, 9.02) mas`** for the **binary-immune internal `0.5*(Pass1 − Pass0)` half-difference** (proving the ceiling is instrumental, not hidden control binaries).
     - **Red Bands (`D4–D6`, `2.4–5.0 µm`):** **`(24.01, 25.53) mas`** (vs NEOWISE-R L1b's `(4.81, 9.16) mas` at `3.4–4.6 µm` from `wise211`!).
     - **Cross-Channel Differential (`D4–D6` minus `D1–D3`):** **`(30.14, 22.11) mas`** — **worse** than absolute astrometry because per-detector `scamp` WCS and undersampled pixel-phase errors are nearly uncorrelated across simultaneous dichroic pairs (`D1↔D4 r = +0.13..+0.28`, `D2↔D5 r = -0.08..+0.01`, `D3↔D6 r = -0.01..+0.06`), so differencing adds noise in quadrature while subtracting signal.
   - **All Three Pre-Registered Feasibility Gates Fail by Wide Margins:**
     - **Gate A (Standalone Power in $\Delta K_s \ge 3.5, \rho \le 0.60''$):** Max optimal 6-band absolute $3\sigma$ power = **`2.68%`** (`0.26%` Hotelling $N=20$, `SNR = 1.27σ` at `0.080 M_sun, 0.60"`) vs `50.0%` gate → **FAIL**.
     - **Gate B (Incremental Leverage over NEOWISE-R L1b):** Adding SPHEREx D4–D6 improves WISE L1b's `(4.81, 9.16) mas` uncertainty by only **`1.95%` (RA) / `5.88%` (Dec)** (`+6.24%` optimal 6-band joint SNR at `0.080 M_sun, 0.60"`) vs `25.0%` gate → **FAIL**.
     - **Gate C (Cross-Channel Chromatic Power in $\Delta K_s \ge 3.0, \rho \le 0.60''$):** Max optimal 6-band cross-channel $3\sigma$ power = **`1.24%`** (`SNR = 0.92σ`) vs `25.0%` gate → **FAIL** (and even at the **theoretical 2-pass Cramér-Rao photon limit**, cross-channel SNR is only `1.27σ–2.55σ` for `0.074–0.080 M_sun` at `0.60"`, proving cross-channel astrometry is photon-noise limited even with zero systematics).
   - **Conservative Policy (Zero Double Counting):** Do **not** unblind `spxl2/data/target_cutouts.npz` for astrometry. Retain **`LR_SPHEREx_pos = 1.00`** (unmeasured / non-constraining) and do not stack SED or correlated astrometric likelihoods.

---

## 2. Information Floor & Complete Calibration Limitation Audit (Controls Only)

![Information Floor, Coarse Pixel-Phase Bias, Campaign Floor vs WISE, and Signed Injections](figures/fig1_info_floor_and_systematics.png)

### Table 1: Per-Detector Photon Cramér-Rao Floor vs Empirical DR1 Level 2 Systematics (`5,584` Control Stamps)

| Det | $\lambda_{\rm med}$ ($\mu$m) | Twin SNR | Twin Peak (MJy/sr) | 1-Exp CRLB (mas) | 2-Pass CRLB (mas) | Twin Raw MAD (mas) | Twin M3 OOS MAD (mas) | Excess / CRLB | DC Offset $(x,y)$ (mas) | $\sin(2\pi f_{x,y})$ (mas) | Exp ZP SD (RA,Dec) | Camp LOO SD (RA,Dec) | Bin-Imm 1D (mas) | Static Grad $p$ (RA,Dec) | LVF Color $p$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **D1** | 0.90 | 112.4 | 9.5 | 29.8 | 4.90 | 129.2 | **114.0** | **3.8×** | `+66.4, +24.6` | `-100.8, -66.9` | `74.4, 81.3` | `23.5, 15.5` | 19.4 | `0.276, 0.521` | 0.747 |
| **D2** | 1.36 | 142.3 | 14.5 | 21.8 | 3.64 | 135.6 | **132.8** | **6.1×** | `+0.3, +5.1` | `-93.6, -73.1` | `63.7, 69.0` | `29.0, 19.4` | 18.3 | `0.626, 0.072` | 0.860 |
| **D3** | 2.00 | 139.8 | 13.1 | 22.5 | 3.76 | 140.8 | **148.4** | **6.6×** | `-21.5, +3.8` | `+5.6, -58.4` | `67.8, 64.0` | `27.3, 29.0` | 26.1 | `0.936, 0.162` | 0.757 |
| **D4** | 2.99 | 114.9 | 6.0 | 33.2 | 5.46 | 141.7 | **134.3** | **4.0×** | `+81.9, -47.4` | `-67.8, -17.1` | `115.1, 97.7` | `28.8, 28.4` | 20.3 | `0.952, 0.628` | 0.456 |
| **D5** | 4.11 | 47.6 | 4.5 | 80.6 | 13.43 | 165.7 | **154.2** | **1.9×** | `+30.8, +0.1` | `-64.7, -16.6` | `80.4, 73.0` | `39.1, 34.4` | 30.0 | `0.215, 0.295` | 0.824 |
| **D6** | 4.71 | 30.3 | 3.5 | 141.7 | 23.62 | 262.8 | **273.4** | **1.9×** | `+41.0, +14.1` | `-76.1, -19.1` | `113.4, 78.1` | `56.4, 64.9` | 79.5 | `0.585, 0.557` | 0.452 |

### Diagnosed Calibration Limitations & Preserved Failure Modes
1. **Coarse Pixel-Phase Bias & ePSF DC Convention Offset:** On SPHEREx's `6.15"` pixels (`peak = 67–71%` in one pixel in D1–D3, `NEFF = 3.2–3.4`), real stars exhibit a **`-65` to `-101 mas`** sinusoidal pixel-phase bias (`246 mas` peak-to-peak in D1) plus **`+66` to `+82 mas`** detector-fixed `dx` offsets (D1, D4). Synthetic noiseless ePSF stamps recover `0.0000 mas` max error across all phases (`D1, D3, D4, D6`), proving the bias is intrinsic to DR1 pixel/ePSF/SCAMP calibration rather than our fitter. Detrending 2-harmonic pixel-phase + linear SIP (`M3_phase2_sip1`) removes the systematic bias but leaves `114–148 mas` irreducible per-exposure MAD in D1–D4 (invariant to fit radius `r_fit = 2.5–4.5` pix and ZODI subtraction within `< 1.2 mas`).
2. **Field Gradients vs Wavelength & Exposure WCS Jitter:** Because DR1 `scamp` fine astrometry anchors directly to proper-motion-propagated Gaia DR3, **zero statistically significant static sky gradients** appear across the `0.6°` Cohort A patch in any detector (`p = 0.072–0.952`). However, individual exposures carry random WCS zero-point jitter (`64–115 mas`) and random linear tilts (`200–690 mas/deg`), and even subtracting simultaneous same-exposure zero-point + linear gradients across 20 field stars leaves `92–128 mas` per-exposure MAD in D1–D4 (`ALL D1–D6` campaign SD `18.0 / 18.7 mas` vs raw `17.5 / 18.7 mas`).
3. **180° Roll-Flip Balancing & Mandatory Barycentric Parallax:** Reconstructed Cohort A WCS orientations confirm exact `180°` scan reversal between Pass 0 (`PA = 15.0°–16.2°`) and Pass 1 (`PA = 195.0°–196.1°`, `std <= 0.03°`, `det_sign = -1`). Balanced `0.5*(Pass0 + Pass1)` averaging cancels detector-fixed offsets. Critically, `spxl2`'s linear coordinate propagation omitted barycentric Earth parallax (`±12.6 mas` for EPIC 211904757 at 90° solar elongation, flipping sign between passes); exact `astropy` barycentric parallax must be subtracted before sky-frame aggregation.
4. **Saturation & Core Flags (Not Limiting):** Across all `5,584` control stamps (`Ks = 10.2–13.6`), **`0/5,584` have `NONLINEAR`** in the `3×3` core (`OVERFLOW` in `0.38%`, `SUR_ERROR` in `3.2%`, `TRANSIENT` in `4.1%`, all masked by `phot_bits`). Target-brightness M2–M3 twins peak at `3.5–14.5 MJy/sr`, well inside the linear regime.
5. **Color & LVF Dispersion Axis (Not Limiting):** Across `BP-RP = 1.07–3.30` (including Cohort B `dM6` `3816101811413834496`), detector-`y` (LVF dispersion axis) color slopes are consistent with zero (`-3.0` to `+18.6 mas/mag`, all `p >= 0.45`), and any detector-fixed chromatic shift cancels in balanced Pass-0/Pass-1 averages.
6. **15.27″ SE Neighbor (`Gaia 660995879171405952`, `2.48` pix) & Signed Shift Reliability:**
   - **Blinded 15.27″ Neighbor Stress Test (`309` stamps on M2–M3 controls, `±12%` flux, `±5%` slope, `±0.15"` pos jitter):** Unmodeled `uncorrected_1src` suffers a **`+6.90 mas`** systematic pull toward `PA = 157.3°` (`RMS = 8.23 mas`). Fixed-SED subtraction (`joint_2src_fixedsed`) suppresses bias to **`+0.17 mas` (`0.47 mas` RMS)** (`joint_2src_sedprior`: `+0.29 mas`, `1.16 mas` RMS; `joint_2src_free`: `+0.01 mas`, `8.81 mas` RMS).
   - **Signed `+1×`/`-1×` Raw-Pixel Companion Injections (`347` stamps across D1–D6):** Exact symmetric near-unity pull efficiency across `9.4–82.1 mas`: **`η+ = 0.987–0.994`**, **`η- = 0.986–0.993`**.
7. **Blind Split Including Real M Dwarfs (`campaign_blind_split_summary.csv`):**
   - `K–M1` standards (`N = 13`): Abs SD `(10.35, 12.70) mas`, Red−Blue `(25.66, 20.71) mas`.
   - Real `M2–M4.5` dwarfs (`N = 7`): Abs SD **`(20.02, 20.06) mas`**, Binary-Immune `0.5*(P1-P0)` `(14.72, 9.06) mas`, Red−Blue `(36.00, 24.52) mas`.
   - Bright `Ks <= 11.5` (`N = 10`): Abs SD `(11.34, 14.23) mas`, Binary-Immune `(8.26, 9.62) mas`, Red−Blue `(20.06, 20.20) mas`.

---

## 3. Quantitative Power Ceiling vs NEOWISE-R L1b ($\rho = 0.10''\text{--}0.60''$, $\Delta K_s = 3\text{--}5$, $\Delta G = 5\text{--}8$)

![SPHEREx DR1 L2 Quantitative Power Ceiling vs NEOWISE-R L1b](figures/fig2_power_ceiling_vs_wise.png)

### Table 2: Optimal 6-Band Matched-Filter Power Ceiling (Generous Zero Gaia Absorption, Asymptotic $3\sigma$ vs Hotelling)

| $M_2$ ($M_\odot$) | $\Delta G$ | $\Delta K_s$ | $\rho$ (`"`) | Shift D4 / D5 (mas) | Opt-6B CRLB (Abs / Chr) | **SPX Emp Abs SNR** (`All20` / `M-dw` / `BinImm`) | **SPX Emp Chr SNR** | **SPX $P_{3\sigma}$ Abs** (`Asymp` / `Hot20`) | **SPX $P_{3\sigma}$ Chr** | **WISE L1b SNR / $P_{3\sigma}$** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.090` | 4.85 | 3.07 | `0.30 / 0.60` | `18.0 / 35.9` | `6.93 / 13.86` (`1.93 / 3.87`) | **`1.23 / 2.46`** (`0.90/1.81`, `1.52/3.04`) | `0.46 / 0.92` | **`2.4% / 20.9%`** (`0.2% / 4.9%`) | `0.5% / 1.2%` | **`2.98 / 6.12`** (**`18.3% / 87.3%`**) |
| `0.085` | 5.36 | 3.34 | `0.30 / 0.60` | `14.7 / 29.4` | `5.43 / 10.86` (`1.70 / 3.41`) | **`0.98 / 1.95`** (`0.72/1.43`, `1.21/2.42`) | `0.41 / 0.82` | **`1.4% / 9.8%`** (`0.1% / 1.6%`) | `0.4% / 1.0%` | **`2.49 / 5.08`** (**`8.4% / 73.2%`**) |
| **`0.080`** | **6.33** | **3.84** | **`0.30 / 0.60`** | **`10.0 / 20.1`** | `3.43 / 6.87` (`1.27 / 2.55`) | **`0.64 / 1.27`** (`0.47/0.93`, `0.79/1.58`) | `0.31 / 0.62` | **`0.7% / 2.7%`** (`0.04% / 0.3%`) | `0.4% / 0.6%` | **`1.75 / 3.54`** (**`1.6% / 34.5%`**) |
| **`0.078`** | **6.84** | **4.13** | **`0.30 / 0.60`** | **`8.1 / 16.1`** | `2.62 / 5.24` (`1.05 / 2.10`) | **`0.50 / 0.99`** (`0.37/0.73`, `0.62/1.23`) | `0.26 / 0.51` | **`0.5% / 1.5%`** (`0.03% / 0.1%`) | `0.3% / 0.5%` | **`1.43 / 2.88`** (**`0.7% / 16.2%`**) |
| **`0.076`** | **7.34** | **4.45** | **`0.30 / 0.60`** | **`6.5 / 13.0`** | `1.99 / 3.97` (`0.89 / 1.77`) | **`0.39 / 0.78`** (`0.29/0.57`, `0.48/0.97`) | `0.22 / 0.43` | **`0.4% / 0.9%`** (`0.02% / 0.06%`) | `0.3% / 0.4%` | **`1.18 / 2.37`** (**`0.3% / 6.8%`**) |
| **`0.075`** | **7.97** | **4.78** | **`0.30 / 0.60`** | **`5.4 / 10.7`** | `1.52 / 3.05` (`0.79 / 1.59`) | **`0.32 / 0.63`** (`0.23/0.46`, `0.39/0.78`) | `0.20 / 0.39` | **`0.4% / 0.7%`** (`0.02% / 0.04%`) | `0.3% / 0.4%` | **`1.02 / 2.04`** (**`0.2% / 3.3%`**) |
| `0.074` | 8.46 | 5.16 | `0.30 / 0.60` | `4.1 / 8.3` | `1.14 / 2.28` (`0.64 / 1.27`) | **`0.24 / 0.49`** (`0.18/0.36`, `0.30/0.60`) | `0.16 / 0.32` | **`0.3% / 0.5%`** (`0.01% / 0.03%`) | `0.3% / 0.4%` | **`0.81 / 1.63`** (**`0.1% / 1.2%`**) |

*(At $\rho = 0.10''$, all SPHEREx empirical SNRs are $\le 0.41\sigma$ and $P_{3\sigma} \le 0.4\%$. Full 49-row grid in [`results/power_ceiling_vs_wise.csv`](results/power_ceiling_vs_wise.csv).)*

---

## 4. Portable Offline Executable, Source Hashes & Reproducibility

- **Portable Offline Command (Zero Network, Zero Hardcoded Paths, Zero Target Access):**
  - Fast cached-centroid replay (`~2.1 min`): `source env.sh && python3 -B spxpos211/run_spxpos211_feasibility.py`
  - Full raw-cutout recomputation (`~5.5 min`): `source env.sh && python3 -B spxpos211/run_spxpos211_feasibility.py --from-scratch`
- **Deliverables & Provenance (`./spxpos211/`, `1.76 MB` total):**
  - Executable: [`run_spxpos211_feasibility.py`](run_spxpos211_feasibility.py)
  - Cryptographic Pre-Unblinding Lock: [`DESIGN_AND_FEASIBILITY_LOCK.json`](DESIGN_AND_FEASIBILITY_LOCK.json), [`DESIGN_AND_FEASIBILITY_LOCK.sha256`](DESIGN_AND_FEASIBILITY_LOCK.sha256)
  - Source & Output Hashes: [`provenance.json`](provenance.json)
  - Tables & Bundles: [`results/detector_crlb_vs_empirical.csv`](results/detector_crlb_vs_empirical.csv), [`results/campaign_blind_split_summary.csv`](results/campaign_blind_split_summary.csv), [`results/neighbor_and_signed_injections.csv`](results/neighbor_and_signed_injections.csv), [`results/power_ceiling_vs_wise.csv`](results/power_ceiling_vs_wise.csv), [`results/control_calibration_bundle.json`](results/control_calibration_bundle.json), [`results/ctrl_a_centroids.parquet`](results/ctrl_a_centroids.parquet), [`results/ctrl_b_centroids.parquet`](results/ctrl_b_centroids.parquet)
  - Figures: [`figures/fig1_info_floor_and_systematics.png`](figures/fig1_info_floor_and_systematics.png), [`figures/fig2_power_ceiling_vs_wise.png`](figures/fig2_power_ceiling_vs_wise.png)
