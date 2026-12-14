# Static Long-Baseline Astrometry & Fixed-Background Clearance of EPIC 211904757 from 1999–2000 CFHT CFH12K Imaging

**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472` (J2000 `130.146463, +18.796941`; ICRS J2017.5 TCB `130.1467108207, +18.7964923020`, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$, $d = 79.43\,\mathrm{pc}$, $\mu_{\alpha^*} = +48.27844 \pm 0.01130\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.23222 \pm 0.00727\,\mathrm{mas\,yr^{-1}}$, $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, `ruwe = 0.9810`, $v_r^{\rm astro} = -63.181\,\mathrm{km\,s^{-1}}$)  
**Pre-Retrieval Lock:** [`protocol.lock.json`](protocol.lock.json) (`2026-12-14T12:20:25Z`, `PROTOCOL.md` SHA-256 `aefebc79d3aa3ab5a2f3f0f0b84fcecbbee83ec7bc60cf3bb2ca00931d427c3d`) — sealed prior to requesting any new CADC images.  
**Pre-Target Calibration Freeze:** [`calibration.lock.json`](calibration.lock.json) (`2026-12-14T12:43:05Z`, `control_only_calibration.json` SHA-256 `436a2b6f90a7fd27...`) — sealed strictly on non-target control stars with a `75 pix` (`15.3"`) target blind mask prior to unblinding EPIC 211904757.  
**Epistemic Scope:** Strictly static spatial characterization of public 1999–2000 CADC CFHT CFH12K imaging only. No other archive imaging, light curves, transit clocks, time-domain series, spectra, RVs, ExoFOP, MAST, ESA TAP, or `arxiv.org` were accessed. **Never treat these results as planet validation, blind confirmation, or combine them blindly with existing probabilities.**

---

## 1. Executive Summary

1. **Forensic Footprint & CADC SODA Bug Resolution (All 6 CFH12K Exposures Actually Cover EPIC 211904757):**
   - Metadata-only CAOM-2 queries confirm **exactly 6 public 1999–2000 CFH12K exposures** covering `(130.146463, +18.796941)`: three `180 s R` frames on `1999-02-11` (`476857o`, `476869o`, `476881o`, `cal=1` raw, $\Delta t = -18.388\,\mathrm{yr}$ from Gaia DR4 J2017.5) and three `R` frames on `2000-05-04` (`531859p` `5.0 s`, `531862p` & `531870p` `300 s`, `cal=2` Elixir, $\Delta t = -17.161\,\mathrm{yr}$).
   - **Why `./image211` missed `531859p`:** CADC's SODA `CIRCLE` cutout service has a systematic CFH12K mosaic chip-mapping bug (mirroring chips across the mosaic center on `476857o/69o/81o` and `531859p`, and returning HTTP 500 on `531862p/70p`). Consequently, `./image211/data/cutouts/cfht_cfh12k_R_5s_531859.fits` received **`chip05` (`36'` East of target!)** rather than `chip06`. Auditing all 12 CCD extensions directly proves EPIC 211904757 lies cleanly inside `chip06` (`(403, 2065)`, `398 pix` from edge) in `531859p`, inside `chip00` (`(188, 3944)`, `183–187 pix` from edge / `153 pix` from chip gap) in `531862p`/`531870p`, and inside `chip09` (`(1859–1895, 3066–3243)`, `153–189 pix` from edge) in `476857o`/`476869o`/`476881o`.

2. **Purported `5 s R` Exposure `531859p` (`2000-05-04`, `OBJECT = 'BS9.6'`) Is Severely Defocused — Unusable for `< 6 mas` Astrometry:**
   - Although EPIC 211904757 is unsaturated (`peak = 664 ADU`, `flux = 80,438 ADU`, `SNR = 119`), `531859p` was taken `19` focus encoder units out of focus (`TELFOCUS = 6118` vs `6099` on science frames `531862p`/`531870p`), turning every star into a **`4.00" × 3.14"` (`19.7 × 15.5 pix`) telescope-pupil donut** (showing the primary mirror annulus and secondary shadow directly in `fig1`).
   - Even with a custom `61×61` large-stamp empirical-PSF + cubic + 2D color calibration on `N = 27` non-target controls, strict LOO precision is **`(31.98, 75.84) mas` MAD** (`floor = (23.78, 62.72) mas`). Unblinding EPIC 211904757 yields `(+30.5 ± 29.9, -29.6 ± 81.5) mas` ($1.76\sigma$, $p = 0.21$) — **`5×–13×` coarser than the `< 6 mas` precision goal**, providing zero useful companion-pull power.

3. **Deep `180 s` (`1999-02-11`) & `300 s` (`2000-05-04`) Frames Have Exceptional Linear Plate Quality (`1.4–4.2 mas` Floor), but Saturate EPIC 211904757 with MIT/LL ADC/CDS Fold-Over Craters:**
   - On linear non-target controls (`N = 49–61`, `FWHM = 0.64"–0.71"`), cubic + 2D color calibration achieves **`(3.57–4.57, 2.77–5.40) mas` LOO MAD** and recovers textbook $R$-band Mauna Kea atmospheric DCR tracking $\tan(z)$ across `476857o` $\to$ `476869o` $\to$ `476881o` (`-5.25 ± 0.87` $\to$ `-1.58 ± 0.65` $\to$ `+0.38 ± 0.73 mas/mag`).
   - However, EPIC 211904757 exceeds full well by **`5.5×–6.6×`** on `476857o/69o/81o` and **`10.6×–11.2×`** on `531862p/70p`, triggering classic 1999 CFH12K MIT/LL **saturation fold-over** (core ADU wraps down from `57.5 kADU` to `25–26 kADU`, forming a volcano crater + vertical bleed trail). On `531862p/70p` (`chip00` corner, `21'` off-axis + zeroed bad-column mask adjacent to target in `531870p`), outer-halo wing fits fail (`31–192 mas` control RMS, unusable).

4. **Calibrated 1999.11 3-Frame Outer-Halo Wing Measurement (`476857o + 476869o + 476881o`, $\Delta t = -18.388\,\mathrm{yr}$) — Honest Precision & Limitations:**
   - Masking the fold-over crater (`r < 6.5 pix`) and vertical bleed strip (`|dx| <= 3 pix`) and fitting a spatially weighted `41×41` empirical halo template (`r = 6.5–16 pix`) across all 3 `1999-02-11` frames yields, on **`N = 11` common `3×–11×` saturated non-target controls**, a 3-frame combined RMS of `(7.44, 8.80) mas`, MAD `(6.37, 7.62) mas`, and calibrated empirical floor `(5.38, 6.39) mas` (conservative bootstrap-p84 floor `(6.81, 8.10) mas`), with a **notable `-5.96 ± 2.04 mas` southward (`-Dec`) blooming/readout bias** and frame-to-frame correlation `0.23–0.65`.
   - **Frozen 3-frame EPIC 211904757 offset at `1999.1125` TCB (`obs − Gaia DR4 6p`):**
     $$\Delta\alpha^* = +5.67 \pm 5.52\,\mathrm{mas}, \qquad \Delta\delta = -1.50 \pm 6.56\,\mathrm{mas}, \qquad \rho = +0.081$$
     - **$1.07\sigma$ ($p = 0.561$)**, **27.3rd percentile** of the 11 saturated controls (conservative p84 floor: $\pm(6.93, 8.23)\,\mathrm{mas}$, $0.86\sigma$, $p = 0.691$; control-bias-subtracted variant: $(+8.16 \pm 5.95, +4.47 \pm 6.87)\,\mathrm{mas}$, $1.48\sigma$, $p = 0.334$; consistent across all 7 annulus/mask variants).
   - **Honest Power Verdict vs. Goal & Gaia DR4:** Total 1D precision is **`6.06 mas` nominal / `7.61 mas` conservative** — borderline on the `< 6 mas` target (and carrying saturated-wing systematic caveats including a `~6 mas` control Dec bias and amplified wing pull for `0.8"–1.5"` blends). Standalone against static Gaia DR4 6p over `18.39 yr`, it sets a $3\sigma$ proper-motion anomaly ceiling of **`0.99 mas/yr`** (`2.3×` tighter acceleration precision than `./long211`'s CFHT 2007.86: `0.0358` vs `0.0840 mas/yr^2`), excluding `96.6%` (`3–8 au`) and `74.4%` (`8–20 au`) of simulated $\Delta G > 5$ companions ($M_2 \in [0.08, 0.14]\,M_\odot$). **Incrementally over Gaia DR4's 5-yr epoch astrometry** (`0.0161 mas/yr^2`), however, `1999.11` is **`2.2×` coarser**, adding only **`+2.47%`** incremental exclusion at `8–20 au` and **`+0.88%`** at `20–50 au`.

5. **Clean Fixed-Background Star Clearance at 2015.4–2026.0 Sky Positions (`1.70"–2.80"` SE):**
   - Because EPIC 211904757 moves at `104.1 mas/yr` along `PA = 152.4°`, its 2015.4–2026.0 sky positions lie `dx = +3.8 to +6.2 pix` **cleanly outside the `|dx| <= 3` vertical bleed strip** of `1999-02-11` (`476857o+69o+81o`, `540 s R`, `0.69"` FWHM).
   - **Zero stationary background sources detected (`SNR = -0.55 to +0.16`):** rules out stationary background stars directly behind EPIC 211904757 down to **`ΔR = 4.85–5.76 mag` ($R \approx 19.1–20.1$, Mawet $5\sigma$-eq.)** / **`ΔR = 6.16–6.82 mag` ($R \approx 20.5–21.1$, Mawet $3\sigma$-eq.)** across 2015.4–2018.2 (K2/UKIRT/Gaia), **`ΔR = 7.02 mag` ($R \approx 21.3$, Mawet $5\sigma$-eq.)** at 2026.0, and **`ΔR = 8.32 mag` ($R \approx 22.6$)** at `4.5"`. On `2000-05-04` (`531862p` `chip00`), an apparent `+3.3–4.4σ` circular-median flare is proven to be intrinsic `chip00` off-axis coma shared identically by the `52.4"` NE saturated reference star (`660995917827555584`); empirical NE-star subtraction leaves `-364.5 ADU` (blank sky).

---

## 2. Exposure Inventory, Footprint & Detector Quality Audit

| Product | Epoch (TCB) | $\Delta t$ (yr) | Exp / Cal | Target Chip & Pixel `(x, y)` | Edge Margin (pix) | Seeing FWHM | Blind Target Peak / Sat | Plate LOO MAD (Linear Controls) | Astrometric Utility Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `476857o` | `1999.1124` | `-18.388` | `180 s` cal1 | `chip09` `(1895.5, 3065.6)` | `(152.5, 1033.4)` | `0.71"` (`3.49 px`) | `359 kADU` (`5.55×`) | `(3.57, 3.93) mas` (`N=57`) | Fold-over core; **usable via 3-frame outer-halo wing** + **primary clearance** |
| `476869o` | `1999.1125` | `-18.388` | `180 s` cal1 | `chip09` `(1861.3, 3242.7)` | `(186.7, 856.3)` | `0.70"` (`3.40 px`) | `368 kADU` (`5.69×`) | `(3.91, 2.77) mas` (`N=61`) | Fold-over core; **usable via 3-frame outer-halo wing** + **primary clearance** |
| `476881o` | `1999.1126` | `-18.387` | `180 s` cal1 | `chip09` `(1859.0, 3242.7)` | `(189.0, 856.3)` | `0.64"` (`3.14 px`) | `428 kADU` (`6.62×`) | `(4.37, 3.28) mas` (`N=58`) | Fold-over core; **usable via 3-frame outer-halo wing** + **primary clearance** |
| `531859p` | `2000.3388` | `-17.161` | `5.0 s` cal2 | `chip06` `(402.6, 2065.2)` | `(397.6, 2033.8)` | **`4.00"×3.14"`** | `0.66 kADU` (`1.0%`) | `(31.98, 75.84) mas` (`N=27`) | **Unusable for `< 6 mas`** (out-of-focus pupil donut, `TELFOCUS=6118`) |
| `531862p` | `2000.3388` | `-17.161` | `300 s` cal2 | `chip00` `(188.3, 3944.3)` | `(186.8, 153.8)` | `0.67"` (`3.30 px`) | `732 kADU` (`11.2×`) | `(4.42, 5.23) mas` (`N=49`) | **Unusable for `< 6 mas`** (`11×` sat + `21'` off-axis coma); secondary clearance |
| `531870p` | `2000.3389` | `-17.161` | `300 s` cal2 | `chip00` `(188.0, 3946.1)` | `(183.0, 152.9)` | `0.70"` (`3.42 px`) | `697 kADU` (`10.6×`) | `(4.57, 5.40) mas` (`N=49`) | **Unusable for `< 6 mas`** (`11×` sat + zeroed bad column at `dx=-10..-7`) |

![CFH12K Non-Linearity, Defocused 531859p Donut, and 476869o Core Crater](figures/fig1_footprint_quality_and_linearity.png)

- **Chip Gaps:** EPIC 211904757 clears every chip boundary and inter-chip gap by `>= 152 pix` (`>= 31"`). On `531862p`/`531870p`, `chip06` misses the target by `150 pix` across the horizontal mosaic gap while `chip00` contains it cleanly at `y = 3944` (`153 pix` from the gap).
- **Detector Non-Linearity & Fold-Over (`fig1` Panel A):** Control-star photometry stays linear (`flux_obs / flux_lin ~ 1.00 ± 0.05`) up to `~50 kADU` overscan-subtracted. Above `~57.5 kADU` (`~64.6 kADU` raw including `~890 ADU` overscan), MIT/LL CDS/ADC saturation fold-over causes central pixel counts to collapse to `~25–26 kADU` with a sharp vertical bleed trail along `+Y`.

---

## 3. Control-Only Calibration, Chromatic DCR & Saturated-Wing Audit

- **Distortion & Chromatic DCR (`fig2` Panel A):** On `chip09` (`476857o/69o/81o`), linear (`deg=1`) fits leave `165–365 mas` RMS and quadratic (`deg=2`) leaves `39–59 mas` RMS; cubic (`deg=3`) + 2D linear color collapses LOO MAD to **`2.8–4.4 mas`** (floor **`1.4–3.0 mas`**), with color-matched red M-dwarf controls (`N = 27`, $G_{\rm BP}-G_{\rm RP} \in [1.9, 2.9]$) showing zero systematic bias (`mean = (-0.4 to +1.5, -1.6 to +0.1) mas`). Adding a magnitude/CTI term (`emp_deg3_col_mag`) does not improve LOO MAD. Across the 2-hour `1999-02-11` sequence, the fitted $R$-band RA chromatic slope tracks $\tan(z)$ cleanly as the field rises toward zenith: `-5.25 ± 0.87 mas/mag` (`airmass=1.229`, $\tan z = 0.71$), `-1.58 ± 0.65` (`1.074`, $\tan z = 0.39$), and `+0.38 ± 0.73` (`1.009`, $\tan z = 0.13$).
- **Outer-Halo Wing Calibration on `N = 11` Common `3×–11×` Saturated Controls (`fig2` Panel B):**
  - Single-frame RMS: `476857o` `(7.10, 12.11)`, `476869o` `(9.67, 10.20)`, `476881o` `(9.63, 10.84) mas`.
  - 3-frame combined RMS = **`(7.44, 8.80) mas`**, MAD = **`(6.37, 7.62) mas`**, calibrated 3-frame floor = **`(5.38, 6.39) mas`** (conservative bootstrap p84 floor **`(6.81, 8.10) mas`**), `median d^2 = 1.386`, `mean d^2 = 1.84`.
  - **Explicitly Documented Biases & Caveats:**
    1. *Vertical blooming / readout bias:* The 11 saturated controls exhibit a mean offset of **`(-2.49 ± 2.22, -5.96 ± 2.04) mas`** (`2.9σ` southward along the CCD readout/blooming axis) and positive frame-to-frame correlation `ρ = (0.46–0.64, 0.23–0.65)` (preventing full $1/\sqrt{3}$ averaging).
    2. *Chromatic wing check:* Running the identical `r = 6.5–16 pix` outer-halo fit on bright unsaturated red (`bp_rp >= 1.8`, `N=12–13`) vs blue (`bp_rp < 1.3`, `N=12–14`) controls shows zero coherent red-vs-blue wing-minus-core shift within single-star wing noise (`SE ~ 5–8 mas`), though all 11 saturated controls have `bp_rp in [0.71, 1.25]` vs EPIC 211904757's `2.404` — a genuine color-extrapolation caveat for the wing regime.
    3. *Parallax propagation:* At `1999.1125` TCB, target parallax shift is `(-3.07, +0.91) mas` (`f_ra = -0.244, f_dec = +0.072`); at `2000.3388` TCB (`531859p`), it is `(-12.29, +3.25) mas` (`f_ra = -0.976, f_dec = +0.258`), opposite quadrature to CFHT 2007.86 (`+11.91, -3.14 mas`). Gaia DR4 propagated uncertainty over `18.39 yr` is only `(0.212, 0.132) mas` (`< 0.15%` of total variance).

![1999-02-11 DCR Trend, Saturated Outer-Halo Controls, Target Offset, and Sensitivity Variants](figures/fig2_astrometry_dcr_controls_and_target.png)

---

## 4. Target Astrometry, Portable Covariance & Explicit Injection Checks

### 4.1 Target Measurements (`obs − Gaia DR4 6p`)

| Epoch / Measurement | $\Delta t$ (yr) | $\Delta\alpha^*$ [mas] | $\Delta\delta$ [mas] | $\sigma(\alpha^*, \delta)$ [mas] | $\rho$ | Mahalanobis | $p$ ($\chi^2_2$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`1999.1125` 3-frame wing (Primary)** | `-18.388` | **`+5.67`** | **`-1.50`** | **`(5.52, 6.56)`** | **`+0.081`** | **`1.07σ`** | **`0.561`** |
| *`1999.1125` Conservative p84 floor* | `-18.388` | *`+5.67`* | *`-1.50`* | *`(6.93, 8.23)`* | *`+0.080`* | *`0.86σ`* | *`0.691`* |
| *`1999.1125` Control-bias-corrected* | `-18.388` | *`+8.16`* | *`+4.47`* | *`(5.95, 6.87)`* | *`+0.072`* | *`1.48σ`* | *`0.334`* |
| `476857o` alone (`180 s R`, `chi2_r=3.22`) | `-18.388` | `+7.00` | `-15.44` | — | — | — | — |
| `476869o` alone (`180 s R`, `chi2_r=3.80`) | `-18.388` | `+4.27` | `+1.18` | — | — | — | — |
| `476881o` alone (`180 s R`, `chi2_r=6.77`) | `-18.387` | `+5.75` | `+9.77` | — | — | — | — |
| `531859p` (`2000.339`, defocused `5 s R`) | `-17.161` | `+30.48` | `-29.64` | `(29.91, 81.48)` | `+0.679` | `1.76σ` | `0.212` |

All 7 outer-halo mask sensitivity variants (`r_in = 5.5–7.5`, `r_out = 14–18`, `bleed_half_x = 2–4`) cluster tightly in $\Delta\alpha^* \in [+4.35, +8.08]\,\mathrm{mas}$ and $\Delta\delta \in [-4.19, -0.72]\,\mathrm{mas}$.

### 4.2 Portable Covariance Bundle (`results/portable_covariance_1999.json` & `.npz`)

For `t = 1999.1125` TCB ($\Delta t = -18.3875\,\mathrm{yr}$, parallax factors $f = (-0.2441, +0.0723)$, $\mathbf{d}_{99} = (+5.674, -1.496)\,\mathrm{mas}$):
$$\mathbf{\Sigma}_{C,99} = \begin{pmatrix} 30.399 & 2.931 \\ 2.931 & 43.058 \end{pmatrix}\mathrm{mas}^2, \qquad \mathbf{\Sigma}_{C,99}^{\rm cons} = \begin{pmatrix} 47.997 & 4.581 \\ 4.581 & 67.743 \end{pmatrix}\mathrm{mas}^2, \qquad \mathbf{\Sigma}_{G,99} = \begin{pmatrix} 0.045 & -0.004 \\ -0.004 & 0.017 \end{pmatrix}\mathrm{mas}^2,$$
yielding $\mathbf{\Sigma}_{d,99} = \mathbf{\Sigma}_{C,99} + \mathbf{\Sigma}_{G,99} = \begin{pmatrix} 30.444 & 2.927 \\ 2.927 & 43.076 \end{pmatrix}\mathrm{mas}^2$ ($\sigma = 5.52, 6.56\,\mathrm{mas}$, $\rho = +0.081$).

### 4.3 Explicit Shift & Companion Injection-Recovery Checks (`476869o`)

- **Astrometric Shift Injection (`N = 6` saturated controls):** Injected shifts `(5, 0)`, `(0, 5)`, `(10, -10)`, `(-20, 15) mas` are recovered with mean biases `(+0.24, +0.34)`, `(+0.03, +0.01)`, `(+0.41, +0.69)`, `(-0.85, -1.76) mas` (RMS `0.5–2.7 mas`), confirming unbiased shift sensitivity of the masked outer-halo estimator.
- **Bound Companion Wing-Pull Injection (`dR = 4, 5, 6 mag` at `+X`):**
  - At `0.20"` (`16 au`): measured wing pull = `+5.70, +2.32, +0.93 mas` vs theoretical center-of-light (`CoL`) `4.90, 1.98, 0.79 mas` (`1.17×` CoL).
  - At `0.40"` (`32 au`): measured wing pull = `+12.16, +4.99, +2.01 mas` vs theoretical CoL `9.80, 3.96, 1.59 mas` (`1.26×` CoL).
  - At `0.80"`–`1.50"` (`64–119 au`): the companion directly enters the `r = 6.5–16 pix` wing annulus, amplifying wing pull to `2.3×–5.4×` CoL (`+18.9 mas` for `dR=5` at `0.80"`; `+77.1 mas` for `dR=5` at `1.50"`). Thus, any orbit model applied to the `1999.11` wing datum must **never** apply unresolved CoL beyond `ρ >= 0.5"` without modeling wing intrusion (and direct imaging already clears `ρ >= 0.60"` in `./image211`).

---

## 5. Fixed-Background Clearance & Low-Mass Companion Power

![1999.11 Fixed-Background Clearance and Companion-Pull Power](figures/fig3_clearance_and_companion_power.png)

### 5.1 Fixed-Background Clearance Directly Behind EPIC 211904757 (`CFH12K_1999_3x180s_R`, `540 s`, `0.69"` FWHM)

| Future Sky Coordinate | PM Sep from `1999.11` | `(dx, dy)` [pix] | Residual SNR (Mawet) | Inj/Rec Throughput $T$ | Mawet $5\sigma$-eq. $\Delta R$ ($R_{\rm lim}$) | Mawet $3\sigma$-eq. $\Delta R$ ($R_{\rm lim}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `K2 C5` (`2015.4`) | `1.70"` | `(+3.8, -7.4)` | `+0.16` | `0.97` | **`4.85 mag`** (`R ~ 19.1`) | **`6.16 mag`** (`R ~ 20.5`) |
| `UKIRT` (`2016.06`) | `1.76"` | `(+3.9, -7.7)` | `-0.18` | `0.88` | **`5.03 mag`** (`R ~ 19.3`) | **`6.23 mag`** (`R ~ 20.5`) |
| `Gaia DR4` (`2017.5`) | `1.91"` | `(+4.3, -8.3)` | `-0.20` | `0.87` | **`5.37 mag`** (`R ~ 19.7`) | **`6.49 mag`** (`R ~ 20.8`) |
| `K2 C18` (`2018.2`) | `1.99"` | `(+4.4, -8.6)` | `-0.55` | `0.93` | **`5.76 mag`** (`R ~ 20.1`) | **`6.82 mag`** (`R ~ 21.1`) |
| `Current` (`2026.0`) | `2.80"` | `(+6.2, -12.2)` | `-0.38` | `0.89` | **`7.02 mag`** (`R ~ 21.3`) | **`7.86 mag`** (`R ~ 22.2`) |

Outer blank-sky Mawet $5\sigma$-eq. limits (outside `|dx| <= 4` bleed strip): $\Delta R = 6.88\,\mathrm{mag}$ (`R ~ 21.2`) at `2.5"`, `7.96 mag` (`R ~ 22.3`) at `3.5"`, and `8.32 mag` (`R ~ 22.6`) at `4.5"`. On `2000-05-04` (`531862p` `chip00`, `21'` off-axis), empirical subtraction of the `52.4"` NE saturated reference star (`660995917827555584`, scale `0.649`) removes the `+Y` coma wing cleanly (`diff = -364.5 ADU` at the `2017.5` coordinate, `results/chip00_coma_verification.json`).

### 5.2 Honest Companion-Pull Power Assessment ($d = 79.43\,\mathrm{pc}$, $\Delta G > 5$, $M_2 \in [0.08, 0.14]\,M_\odot$)

| Semi-Major Axis Bin | Median 18.4-yr Pull | `1999.11` Standalone (Obs $3\sigma$) | `6 mas` Goal Sensitivity | Incremental Over Gaia DR4 5-yr |
| :---: | :---: | :---: | :---: | :---: |
| `1–3 au` | `9.7 mas` | `30.1%` | `29.9%` | `+0.00%` |
| `3–8 au` | `71.6 mas` | `96.6%` | `96.8%` | `+0.16%` |
| `8–20 au` | `36.4 mas` | `74.4%` | `75.2%` | **`+2.47%`** |
| `20–50 au` | `6.0 mas` | `8.5%` | `7.4%` | **`+0.88%`** |
| `50–100 au` | `1.2 mas` | `0.1%` | `0.1%` | `+0.04%` |

- **Key Limitation:** Even with the `18.39 yr` lever arm (nearly $2\times$ longer than `./long211`'s CFHT 2007.86, improving equivalent $1\sigma$ quadratic acceleration precision by $2.3\times$ from `0.0840` to **`0.0358 mas/yr^2`** nominal / `0.0450 mas/yr^2` conservative), the `1999.11` outer-halo wing datum remains **`2.2×` noisier** than Gaia DR4's 5-yr epoch astrometry (`0.0161 mas/yr^2`), adding only `<= 2.5%` incremental dynamical exclusion (and `<= 0.9%` beyond `20 au`). Reaching decisive incremental power over Gaia DR4 at `15–50 au` would require sub-`2 mas` unsaturated long-baseline astrometry, which 1999–2000 CFH12K cannot deliver because the only unsaturated frame (`531859p`) is out of focus (`30×81 mas`) and the sharp frames (`180–300 s`) saturate the target core.

---

## 6. Governance, Resource Compliance & Deliverables (`./cfh2000`)

- **Resource Compliance:** CADC-only network (`39` requests, `<= 1 req/s`), cumulative transfer **`952.09 MB`** (`<= 1,200 MB`), peak disk **`~115 MB`** (`<= 240 MB`, via in-memory HDU streaming of raw `206 MB` mosaics), retained disk **`52.6 MiB`** (`<= 65 MB`), free disk **`12.5 GiB`** (`> 10.5 GiB`), single numerical worker, `< 1 GB` RAM.
- **Locks & Provenance:** `PROTOCOL.md`, `protocol.lock.json`, `calibration.lock.json`, `MANIFEST.json`, `SHA256SUMS.txt`, `data/net_budget.json`, `data/network_log.jsonl`.
- **Portable Outputs:** `results/control_only_calibration.json`, `results/target_measurement_bundle.json`, `results/portable_covariance_1999.json`, `results/portable_covariance_1999.npz`, `results/chip00_coma_verification.json`, `results/controls_loo_*.csv`, `results/wing_sat_controls_1999_3frame.csv`.
- **Diagnostic Figures:** `figures/fig1_footprint_quality_and_linearity.png`, `figures/fig2_astrometry_dcr_controls_and_target.png`, `figures/fig3_clearance_and_companion_power.png`.
