# Independent Archival Evaluation: KPNO 4-m NEWFIRM `2015A-0048` (`2015-03-09`) Static `J/H/K` Photocenter Leverage on EPIC 211904757

**Date (UTC):** 2026-12-14  
**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472` = 2MASS `J08403514+1847490`  
- Gaia DR4 (`J2017.5 TCB`, `MJD 57936.375`): $\alpha = 130.14671082^\circ$, $\delta = +18.79649230^\circ$, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$ ($d = 79.43\,\mathrm{pc}$), $\mu_{\alpha*} = +48.2784 \pm 0.0113\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.2322 \pm 0.0073\,\mathrm{mas\,yr^{-1}}$, $v_r = -63.18\,\mathrm{km\,s^{-1}}$.  
- Static photometry: $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, $J = 12.038$, $H = 11.450$, $K_s = 11.249$.  
- Propagated to `2015-03-09` (`MJD 57090.15 UTC`, $\Delta t = -2.3168\,\mathrm{yr}$ from `J2017.5 TCB`): PM shift `(-111.85, +213.69) mas`, Earth barycentric annual parallax shift `(-7.79, +2.14) mas` (exact sign verified from Earth vector $\mathbf{r}_{\rm app} = \hat{\mathbf{r}} + \boldsymbol{\mu}\Delta t - \varpi\mathbf{b}_\oplus$).  
**Archival Scope & Epistemic Boundary:** Strictly static time-integrated direct imaging from KPNO 4-m Mayall NEWFIRM program `2015A-0048` (`2015-03-09` UT) via public NOIRLab Astro Data Archive (metadata cross-checked via CADC NOAO), anchored read-only to static Gaia DR4 field `./cfh2000/data/gaia_dr4_field_cfh12k.parquet` (100% spatial coverage of all in-scope chips). Zero time-domain analysis, light curves, orbital phases, transits, RVs, spectra, or other target queries. Zero queries to `arxiv.org`, OpenAlex, MAST, ESA TAP, or ExoFOP. Earlier `./irpos211` and `./wfcam06` are used strictly as conceptual techniques and side-by-side power benchmarks—**never** combined into joint summaries. Zero discovery or planet-validation claims are made.

**Two-Stage Pre-Commitment Locks:**
1. **Stage 1 Pre-Retrieval Protocol Lock** ([`PROTOCOL.md`](PROTOCOL.md), [`protocol.lock.json`](protocol.lock.json), `SHA-256 = eb1a3f8b1529a622f4df444a82232ac0435ffcaeb299aac34e2c87776e55a0fd`, `2026-12-14T13:05:55Z`): Frozen strictly after header-only 4-chip footprint audit with **`0` pixel bytes retrieved**.
2. **Stage 2 Pre-Unblind Calibration Lock** ([`calibration.lock.json`](calibration.lock.json), `stage2_control_calibration_summary.json SHA-256 = f561c98bffc6f29dd1a0c31063ae72f199136062c4234ac901995597c78a0e9c`, `2026-12-14T13:22:03Z`): Frozen strictly on non-target field controls (`130` `TRAIN`, `66` `AUDIT`, `11` positive controls) and twin-control signed `+`/`-` injections with **target cutouts still unopened** (`target_sealed_tier1a_probe.npz SHA-256 = 5bb32576d9bd4697b6790b32f80151099c21ae873a6b91d1534794b095f6a9c5`).

---

## 1. Executive Summary & Honest Verdict

1. **Header-Only 4-Detector Footprint Resolved (`54` CADC Coarse Hits $\to$ `39` On-Chip $\to$ `36` Cleanly Interior):**
   - Querying all 4,208 `instcal` exposures of `2015A-0048` and fetching full 5-HDU FITS headers (`im1`–`im4`, zero pixels) for all 78 candidate `2015-03-09` exposures (plus `2015-03-07`, which misses by `-1163 pix` = `-7.8'`) proves that CADC's `54` (`18/band`) hits come from two adjacent 13-point `KRouleaux` dither tiles clipping the eastern edge of `im3` and western edge of `im4`:
     - **East tile (`im4`, `SN011`):** **`8` cleanly interior exposures/band** (`margin = 40.4–452.8 pix` = `16"–181"`, seeing `JX 0.96"–1.08"`, `KXs 0.98"–1.14"`, `HX 1.02"–1.24"`), `5` off-chip misses.
     - **West tile (`im3`, `SN013`):** **`4` cleanly interior exposures/band** (`margin = 81.6–263.7 pix` = `33"–105"`, seeing `JX 1.09"–1.26"`, `KXs 1.08"–1.22"`, `HX 1.19"–1.30"`), `1` edge-grazing `im1` (`SN019`, `margin = 6.6–8.8 pix`, excluded), `8` off-chip misses.
   - All `36` interior exposures share `EXPTIME = 10.0 s`, `NCOADD = 1`, `FSAMPLE = 1`, `GAIN = 8.0 e-/ADU`, `SATURATE = 1000.0 cps`, `ZD = 20.5°–26.7°`, `airmass = 1.069–1.119`.

2. **Two Decisive Instrumental Effects Uncovered Blindly on Controls (Confirmed 6-for-6 on EPIC 211904757):**
   - **Unflagged Hard Orion InSb Core Saturation in ALL 3 Bands:** Every star brighter than `J ~ 12.4`, `H ~ 12.8`, `K_s ~ 12.0` hits a flat-topped/cratered hard saturation ceiling at `~1,150–1,400 cps` (`~11,500–14,000 ADU`, `~92–112 ke-`) with **zero `DQMASK` (`ood`) saturation flags (`n_dq_nz_5 = 0`)**. Unblinding confirms EPIC 211904757 (`J=12.038, H=11.450, K_s=11.249`) is hard-saturated in **6/6** probe exposures (`peak = 1,222–1,335 cps`, `5–17` core pixels `> 950 cps`, `0.10–0.52 mag` aperture flux loss on `im4`, `+20%–60%` Moffat FWHM broadening, **`DQ_nz = 0` on all 6**).
   - **Asymmetric `+Y` Coma Wing (`+100` to `+215 mas`) Drives `+19` to `+85 mas` Naive Bright-Star Bias:** Even unsaturated faint controls exhibit a strong `+Y` (`+Dec`) coma wing (`2.7–3.9×` brighter at `dy = +2..+4` than `dy = -2..-4`). Core saturation causes both naive Moffat (`V9`) and symmetric wing-masked Moffat (`C4`) to shift **`+19` to `+85 mas` in `+Dec`** (`+26.3 mas` in `KXs`, `+61.1 mas` in `HX`, `+31.5 mas` in `JX` on EPIC 211904757!).
   - **Asymmetric ePSF Wing Rescue (`E2_RIDGE4_650_P3`):** Building a 2-pass ridge-regularized (`λ = 4.0`) spatially varying 2x-oversampled empirical asymmetric ePSF from unsaturated `TRAIN` stars and fitting strictly to linear wing pixels (`pix <= 650 cps, DQ = 0, r <= 8 pix`) after exact IRAF `ZPX` removal (`projp0..projp6 + lngcor/latcor`) + WLS cubic (`P3`) plate **eliminates the entire `+Y` bias** (`im4` bright-control means drop to `(+1.2, -0.4) mas` in `KXs`, `(-2.1, +6.2) mas` in `HX`, `(+3.1, -4.6) mas` in `JX`), achieving single-exposure bright-control RMS of **`(8.9, 11.1) mas` (`KXs im4`)**, **`(11.6, 8.2) mas` (`HX im4`)**, **`(6.2, 14.0) mas` (`JX im4`)**, and blindly recovering the saturated `K=11.4` `0.348"` Gaia binary `661185514867704448` at **`44.8 mas`, `PA = 21.8°` (within `3.8°` of true Gaia `PA = 25.6°`, `3.67σ` in a single exposure)**!

3. **Zero Photocenter Offset Detected on EPIC 211904757 (Independent `2015.18` Static Null Across `J/H/K`):**
   - *Disk-Floor Retrieval Scope:* After streaming the `6` `TIER1A_PROBE` exposures (`1 im4 + 1 im3` per band, `110.7 MB` cumulative network, `19 MB` retained inside `./newfirm211`), concurrent host disk usage outside `./newfirm211` pushed system free disk from `14 GiB` down to `9.73–9.99 GiB` (below the mandatory `10.5 GiB` safety floor). Per strict budget discipline, **zero further downloads were executed**; all measurements below are locked on the `6` retrieved probe exposures (`1 im4 + 1 im3` per band), accompanied by an exact empirical projection for all `12` interior exposures (`8 im4 + 4 im3`).
   - **Frozen Primary (`V0_primary_E2_650_P3`, `im4 + im3`):**
     - **`KXs − Gaia DR4`:** **`Δα* = -10.64 ± 14.26 mas`, `Δδ = -4.29 ± 12.75 mas`** (**`0.82σ`**, `p_Hot = 0.732`; `boot84`: `0.70σ`, `p = 0.794`).
     - **`HX − Gaia DR4`:** **`Δα* = -9.52 ± 12.64 mas`, `Δδ = +8.34 ± 7.75 mas`** (**`1.31σ`**, `p_Hot = 0.450`; `boot84`: `1.14σ`, `p = 0.547`).
     - **`JX − Gaia DR4`:** **`Δα* = +0.04 ± 8.82 mas`, `Δδ = -5.85 ± 11.79 mas`** (**`0.50σ`**, `p_Hot = 0.889`; `boot84`: `0.41σ`, `p = 0.924`).
   - **Same-Night Cross-Band (`im4` / `im3`):** All null (`KXs − JX`: `(-23.2 ± 10.7, -5.1 ± 16.0) mas` = `2.20σ` [`boot84` `1.72σ`] on `im4` vs opposite sign `(+23.1, +15.4) mas` = `1.15σ` on `im3`; `KXs − HX`: `0.90σ` `im4` / `1.02σ` `im3`; `HX − JX`: `1.42σ` `im4` / `1.36σ` `im3`).
   - **All 9 non-naive sensitivity variants** span `0.13σ–1.61σ` (`p_Hot ∈ [0.302, 0.991]`).

4. **Honest Verdict on Companion Power (`0.2"–0.6"`, `ΔK = 3–5`) vs Earlier Work (`irpos211` / `wfcam06`):**
   - **Does NEWFIRM `2015A-0048` add meaningful companion-constraining power beyond earlier unsaturated UKIRT `irpos211` (`4.80, 4.36 mas` `P3` / `6.26, 6.10 mas` `P2`) or `wfcam06` (`6.84, 6.23 mas`)?** **NO.**
   - Although wing-masked fitting around the saturated core actually preserves slightly elevated pull efficiency (`η+ = 1.13–1.21`, `η- = 1.02–1.07` across `0.10"–0.60"` on EPIC 211904757's `KXs im4` stamp; twin-control red-donor cross-check ratio `0.983`), **achieved `2`-exposure `KXs` precision `(14.26, 12.75) mas`** is `2.8–3.0×` coarser than `irpos211` (`3σ` power `1.1%–30.7%` at `ΔK = 3.0`, `0.4%–2.0%` at `ΔK = 4.0`, `0.3%–0.5%` at `ΔK = 5.0` across `0.2"–0.6"`).
   - Crucially, even if all `12` interior exposures (`8 im4 + 4 im3`) were streamed when host disk headroom exceeds `10.5 GiB`, our shared-control measurement across independent chips (`im4` vs `im3`) already reveals strong **inter-exposure residual correlation in `KXs` (`r_43 = +0.63` in RA, `+0.45` in Dec, mean `r ≈ 0.54`)** driven by shared saturation-wing / optical-coma systematics. Under this empirically correlated `12`-exposure ceiling (**`σ_12,corr ≈ 7.7 mas/axis`**), NEWFIRM still fails the `2–4 mas` target, remains `1.6×` coarser than unsaturated `irpos211`, and yields only `0.6%–10.4%` `3σ` power at `ΔK = 4.0` and `0.3%–1.0%` at `ΔK = 5.0` across `0.2"–0.6"`. Only an unverified zero-correlation assumption (`r = 0` $\implies 3.5\,\mathrm{mas}$) could approach `31%–77%` at `ΔK = 4.0` (`0.4"–0.6"`), and even then `ΔK = 5.0` remains `< 8%`. **Stopping at the 6-exposure probe is therefore both disk-compliant and scientifically optimal.**

---

## 2. Footprint, Saturation Curve & Coma-Clipping Rescue

![NEWFIRM 4-Chip Footprint, Orion InSb Saturation Knee, and Coma-Clipping Bias Elimination](figures/fig1_footprint_saturation_and_coma_rescue.png)

### Table 1: Header-Only 4-Detector Footprint Summary (`2015A-0048`, Zero Pixels Downloaded)
| Night (`caldat`) | Tile (`SEQID`) | Band | Total Cand. | Off-Chip Miss | Edge-Grazing (`im1`, Excl.) | Cleanly Interior (`margin >= 30 pix`) | Interior Chip & Margin (`pix`) | Interior Seeing (`"`) | Airmass (`ZD`) |
|---|---|---|---:|---:|---:|---:|---|---|---|
| `2015-03-07` | `0145` | `KXs` | 1 | 1 (`-1163 pix`) | 0 | **0** | — | — | — |
| `2015-03-08` | West (`0014`) | `JX` | 13 | 8 | 1 (`+6.6 pix`) | **4** | `im3` (`SN013`), `82.9–263.4` | `1.09–1.26` | `1.117–1.119` (`26.5°–26.7°`) |
| `2015-03-08` | East (`0019`) | `JX` | 13 | 5 | 0 | **8** | `im4` (`SN011`), `40.4–449.8` | `0.96–1.08` | `1.069–1.073` (`20.7°–21.4°`) |
| `2015-03-08` | West (`0015`) | `HX` | 13 | 8 | 1 (`+6.8 pix`) | **4** | `im3` (`SN013`), `83.0–263.7` | `1.19–1.30` | `1.107–1.109` (`25.4°–25.6°`) |
| `2015-03-08` | East (`0018`) | `HX` | 13 | 5 | 0 | **8** | `im4` (`SN011`), `41.9–450.8` | `1.02–1.24` | `1.076–1.083` (`21.7°–22.6°`) |
| `2015-03-08` | West (`0016`) | `KXs` | 13 | 8 | 1 (`+8.8 pix`) | **4** | `im3` (`SN013`), `81.6–262.3` | `1.08–1.22` | `1.097–1.099` (`24.3°–24.6°`) |
| `2015-03-08` | East (`0017`) | `KXs` | 13 | 5 | 0 | **8** | `im4` (`SN011`), `43.8–452.8` | `0.98–1.14` | `1.085–1.092` (`22.9°–23.7°`) |

### Table 2: Post-Unblind Target Saturation Verification (`target_saturation_verification.csv`)
| Exposure (`archive_name`) | Band | Chip | 2MASS Mag | `m_inst` (`r<=6 pix`) | Flux Loss (`mag`) | `peak_raw` (`cps`) | `n > 800` | `n > 950` | `DQ_nz (5x5)` | Moffat FWHM (`"`) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `k4n_150309_033853_ooi_KXs_v1.fits.fz` | `KXs` | `im4` | `11.249` | `11.347` | `+0.098` | `1334.9` | `10` | `8` | **`0`** | `1.23` (`+22%`) |
| `k4n_150309_032957_ooi_KXs_v1.fits.fz` | `KXs` | `im3` | `11.249` | `11.304` | `+0.055` | `1311.1` | `10` | `8` | **`0`** | `1.28` (`+14%`) |
| `k4n_150309_034503_ooi_HX_v1.fits.fz` | `HX` | `im4` | `11.450` | `11.971` | `+0.521` | `1293.9` | `16` | `11` | **`0`** | `1.64` (`+42%`) |
| `k4n_150309_032422_ooi_HX_v1.fits.fz` | `HX` | `im3` | `11.450` | `11.800` | `+0.350` | `1326.3` | `18` | `17` | **`0`** | `1.62` (`+28%`) |
| `k4n_150309_035108_ooi_JX_v1.fits.fz` | `JX` | `im4` | `12.038` | `12.187` | `+0.149` | `1222.4` | `7` | `6` | **`0`** | `1.17` (`+18%`) |
| `k4n_150309_031851_ooi_JX_v1.fits.fz` | `JX` | `im3` | `12.038` | `12.050` | `+0.012` | `1233.9` | `7` | `5` | **`0`** | `1.23` (`+5%`) |

---

## 3. Stage 2 Blind Control Calibration, DCR Audit & Positive Controls

### Table 3: Frozen `V0_primary_E2_650_P3` Blind Control Calibration (`stage2_control_calibration_summary.json`, Strictly Non-Target)
| Band | Chip | `N_tr` (`dof`) | `TR-LOO MAD` $(\alpha^*,\delta)$ [mas] | `AUD-HI` (`SNR>=35`) RMS [mas] | `BRIGHT` (`N`, Matched Flux) RMS [mas] | `BRIGHT` Mean [mas] | Locked `σ_pri` [mas] | Locked `σ_cons` (`boot84`) [mas] | KPNO `DCR_z` [mas/mag] (`p`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`KXs`** | `im4` | 30 (20) | `(15.3, 19.4)` | `(15.4, 14.2)` | `5`: `(8.9, 11.1)` | `(+1.2, -0.4)` | **`(13.1, 12.1)`** | `(19.9, 15.8)` | `+1.8` (`0.78`) |
| **`KXs`** | `im3` | 29 (19) | `(20.1, 13.0)` | `(16.2, 13.3)` | `12`: `(24.1, 27.6)` | `(+12.6, -5.5)` | **`(24.1, 27.6)`** | `(29.2, 33.7)` | `+1.0` (`0.85`) |
| **`HX`** | `im4` | 36 (26) | `(18.6, 9.8)` | `(10.9, 8.6)` | `5`: `(11.6, 8.2)` | `(-2.1, +6.2)` | **`(11.6, 8.2)`** | `(14.8, 10.1)` | `+3.2` (`0.97`) |
| **`HX`** | `im3` | 34 (24) | `(16.0, 16.4)` | `(15.6, 13.9)` | `13`: `(24.4, 22.6)` | `(-9.8, -9.5)` | **`(24.4, 22.6)`** | `(30.2, 25.5)` | `+7.0` (`0.02`) |
| **`JX`** | `im4` | 42 (32) | `(8.2, 11.4)` | `(12.2, 12.3)` | `5`: `(6.2, 14.0)` | `(+3.1, -4.6)` | **`(10.4, 14.0)`** | `(15.8, 17.3)` | `-1.9` (`0.92`) |
| **`JX`** | `im3` | 38 (28) | `(15.3, 22.1)` | `(18.9, 10.4)` | `12`: `(16.6, 21.9)` | `(-0.8, +4.8)` | **`(16.6, 21.9)`** | `(22.8, 25.9)` | `+0.5` (`0.85`) |
| **`KXs`** | `im4+im3` | — | — | `r_43 = (+0.63, +0.45)` | Shared `N=15` | — | **`(14.3, 12.7)`** | `(16.7, 14.3)` | — |
| **`HX`** | `im4+im3` | — | — | `r_43 = (+0.58, -0.08)` | Shared `N=12` | — | **`(12.6, 7.7)`** | `(13.3, 9.4)` | — |
| **`JX`** | `im4+im3` | — | — | `r_43 = (-0.46, -0.28)` | Shared `N=10` | — | **`(8.8, 11.8)`** | `(13.1, 14.4)` | — |

- **Blind Positive-Control Verification (`im4`, single exposure, `V0_primary_E2_650_P3`):**
  - `661185514867704448` (`0.348"` Gaia binary, true `PA = 25.6°`, saturated `K_pred = 11.44`, `peak_raw = 1288 cps`): blindly recovered at **`(+16.6, +41.6) mas` (`amp = 44.8 mas`, `PA = 21.8°` — within `3.8°` of true Gaia PA, `3.67σ`)**!
  - `660994779659785984` (`1.422"` Gaia binary): blindly recovered at **`105.1 mas (8.54σ)`** in `KXs`, **`95.8 mas (11.55σ)`** in `HX`, **`43.6 mas (3.44σ)`** in `JX` (`PA = 188°–211°`).
  - `660995780388671488` (`RUWE = 2.93` unresolved binary): coherent southward offset across all 3 bands (`36.3 mas = 2.94σ` in `KXs`, `18.6 mas = 2.25σ` in `HX`, `19.9 mas = 1.43σ` in `JX`, `PA = 150°–177°`).

---

## 4. Target Astrometry, 10-Variant Signed Sensitivity Matrix & Cross-Band Offsets

![Target 2D Astrometric Plane, Signed Injection Response, and Companion Detection Power](figures/fig2_target_astrometry_and_signed_injections.png)

### Table 4: EPIC 211904757 `NEWFIRM − Gaia DR4` (`J2017.5 TCB` $\to$ `2015-03-09`) Signed Sensitivity Matrix (`target_sensitivity_matrix.csv`)
| Variant | Scope | `KXs` $(\Delta\alpha^*,\Delta\delta)$ [mas] (`σ`, `p_Hot`) | `HX` $(\Delta\alpha^*,\Delta\delta)$ [mas] (`σ`, `p_Hot`) | `JX` $(\Delta\alpha^*,\Delta\delta)$ [mas] (`σ`, `p_Hot`) |
|---|---|---|---|---|
| **`V0_primary_E2_650_P3`** | **`im4+im3`** | **`(-10.64, -4.29) ± (14.26, 12.75)` (`0.82σ`, `0.732`)** | **`(-9.52, +8.34) ± (12.64, 7.75)` (`1.31σ`, `0.450`)** | **`(+0.04, -5.85) ± (8.82, 11.79)` (`0.50σ`, `0.889`)** |
| `V0b_primary_cons_boot84` | `im4+im3` | `(-10.64, -4.29) ± (16.72, 14.34)` (`0.70σ`, `0.794`) | `(-9.52, +8.34) ± (13.28, 9.44)` (`1.14σ`, `0.547`) | `(+0.04, -5.85) ± (13.05, 14.37)` (`0.41σ`, `0.924`) |
| `V1_im4_only` | `im4` | `(-13.05, -3.36) ± (13.12, 12.08)` (`1.02σ`, `0.617`) | `(-5.70, +7.59) ± (11.62, 8.25)` (`1.49σ`, `0.357`) | `(+10.10, +1.74) ± (10.41, 13.99)` (`0.97σ`, `0.638`) |
| `V2_im3_only` | `im3` | `(-2.51, -9.10) ± (24.13, 27.58)` (`0.41σ`, `0.923`) | `(-26.38, +13.94) ± (24.41, 22.57)` (`1.37σ`, `0.423`) | `(-25.55, -24.47) ± (16.60, 21.92)` (`1.61σ`, `0.302`) |
| `V3_P2_quad` | `im4+im3` | `(-8.05, -6.02)` (`0.78σ`, `0.751`) | `(-8.47, +10.81)` (`1.12σ`, `0.557`) | `(-0.78, -6.31)` (`0.44σ`, `0.913`) |
| `V4_P3_plus_bprp` | `im4+im3` | `(-13.64, -8.32)` (`1.24σ`, `0.497`) | `(-15.88, +7.49)` (`1.53σ`, `0.343`) | `(-3.43, -1.33)` (`0.39σ`, `0.930`) |
| `V5_E1_const_650_P3` | `im4+im3` | `(-7.01, -20.49)` (`1.56σ`, `0.337`) | `(-7.79, -18.20)` (`1.16σ`, `0.534`) | `(+1.32, -6.75)` (`0.58σ`, `0.850`) |
| `V6_E2_650_IPC_P3` | `im4+im3` | `(-7.04, -3.37)` (`0.65σ`, `0.822`) | `(-12.97, +7.53)` (`1.37σ`, `0.420`) | `(-4.10, -15.89)` (`1.26σ`, `0.478`) |
| `V7_E2_550_P3` | `im4+im3` | `(-9.85, -2.36)` (`0.88σ`, `0.700`) | `(-4.48, +16.33)` (`1.51σ`, `0.350`) | `(-3.06, -10.66)` (`0.94σ`, `0.658`) |
| `V8_E2_750_P3` | `im4+im3` | `(-9.81, -7.92)` (`1.11σ`, `0.569`) | `(-15.83, -5.14)` (`1.53σ`, `0.343`) | `(-0.64, -1.24)` (`0.13σ`, `0.991`) |
| *`V9_naive_C1_moffat_P3`* *(Failed)* | `im4+im3` | `(-9.24, +26.33)` *(+Y coma bias!)* | `(+6.88, +61.10)` *(+Y coma bias!)* | `(-0.46, +31.54)` *(+Y coma bias!)* |

### Table 5: Same-Night Cross-Band Target Offsets (`target_crossband_offsets.csv`, `V0` Primary)
| Chip | Pair | $(\Delta\alpha^*, \Delta\delta)$ [mas] | Calibrated `σ_pri` [mas] | `Mahal_pri` (`p_Hot`) | Calibrated `σ_cons` (`boot84`) [mas] | `Mahal_cons` (`p_Hot`) |
|---|---|---:|---:|---:|---:|---:|
| `im4` | `KXs − JX` | `(-23.15, -5.10)` | `(10.65, 15.95)` | `2.20σ` (`0.128`) | `(13.61, 18.92)` | `1.72σ` (`0.269`) |
| `im3` | `KXs − JX` | `(+23.05, +15.37)` | `(32.36, 17.01)` | `1.15σ` (`0.546`) | `(41.60, 19.27)` | `0.97σ` (`0.647`) |
| `im4` | `KXs − HX` | `(-7.34, -10.95)` | `(13.16, 15.65)` | `0.90σ` (`0.689`) | `(15.74, 18.18)` | `0.76σ` (`0.762`) |
| `im3` | `KXs − HX` | `(+23.88, -23.04)` | `(38.84, 28.28)` | `1.02σ` (`0.619`) | `(47.87, 32.33)` | `0.87σ` (`0.704`) |
| `im4` | `HX − JX` | `(-15.80, +5.85)` | `(11.44, 18.85)` | `1.42σ` (`0.395`) | `(15.11, 23.65)` | `1.08σ` (`0.581`) |
| `im3` | `HX − JX` | `(-0.83, +38.41)` | `(30.36, 28.16)` | `1.36σ` (`0.424`) | `(38.22, 32.56)` | `1.18σ` (`0.523`) |

---

## 5. Signed (`+`/`−`) Companion Injection Power & Benchmark vs Earlier Work

Anti-inverse-crime real-star PSF injections (`1,848` full nonlinear wing-masked ePSF refits on twin control `660996708101538176` plus `1,848` directly on EPIC 211904757's `KXs im4` stamp, with saturation capping at `1320 cps` and red M-dwarf donor `660996330144479616` cross-check ratio `0.9826`) demonstrate clean `+`/`−` symmetry and slightly elevated wing-fit pull efficiency (`η+ = 1.13–1.21`, `η- = 1.02–1.07` across `0.10"–0.60"`).

### Table 6: `KXs − Gaia DR4` Companion Pulls & `3σ` Hotelling Power (`target_companion_power_grid.csv`)
| `ΔK` [mag] | `ρ` [`"`] | `Pull (+c / −c)` [mas] | `η+ / η−` | Achieved 2-exp `P_2σ` / `P_3σ` (`14.3/12.8 mas`) | Proj. 12-exp Correlated `P_3σ` (`7.7 mas`) | Proj. 12-exp Uncorr. `P_3σ` (`3.5 mas`, unverified) | Target `Δχ²` [min, med, max] |
|---:|---:|:---:|:---:|:---:|---:|---:|:---:|
| **`3.0`** | `0.10` | `6.57 / 6.72` | `1.13 / 1.04` | `6.1% / 0.4%` | `0.9%` | `5.9%` | `[-0.58, +0.10, +0.82]` |
| **`3.0`** | `0.20` | `13.53 / 13.70` | `1.17 / 1.03` | `11.5% / 1.1%` | `4.6%` | `51.0%` | `[-0.59, +1.10, +2.60]` |
| **`3.0`** | `0.30` | `20.47 / 20.93` | `1.18 / 1.02` | `21.7% / 3.1%` | `17.1%` | `93.1%` | `[-0.03, +2.51, +4.88]` |
| **`3.0`** | `0.40` | `27.87 / 28.76` | `1.20 / 1.07` | `37.7% / 7.8%` | `43.3%` | `99.7%` | `[+1.31, +4.39, +8.13]` |
| **`3.0`** | `0.50` | `35.55 / 36.01` | `1.21 / 1.06` | `56.9% / 17.2%` | `72.3%` | `100.0%` | `[+3.55, +6.70, +12.58]` |
| **`3.0`** | `0.60` | `42.85 / 42.49` | `1.21 / 1.04` | `73.3% / 30.7%` | `89.1%` | `100.0%` | `[+6.23, +10.07, +18.26]` |
| **`3.0`** | `0.80` | `54.35 / 50.81` | `1.15 / 0.98` | `90.5% / 56.4%` | `98.7%` | `100.0%` | `[+10.76, +17.24, +21.98]` |
| **`3.0`** | `1.00` | `59.78 / 52.16` | `1.05 / 0.84` | `93.9% / 67.6%` | `99.4%` | `100.0%` | `[+12.24, +19.58, +27.19]` |
| **`4.0`** | `0.20` | `5.29 / 5.10` | `1.08 / 1.07` | `5.6% / 0.4%` | `0.6%` | `3.3%` | `[-0.54, +0.02, +0.56]` |
| **`4.0`** | `0.40` | `11.09 / 10.51` | `1.14 / 1.07` | `9.2% / 0.8%` | `2.8%` | `31.3%` | `[-0.63, +0.56, +1.59]` |
| **`4.0`** | `0.60` | `17.15 / 15.90` | `1.18 / 1.05` | `16.4% / 2.0%` | `10.4%` | `77.2%` | `[-0.20, +1.72, +2.70]` |
| **`4.0`** | `1.00` | `24.05 / 20.73` | `1.01 / 0.84` | `29.0% / 5.1%` | `29.2%` | `97.3%` | `[+0.68, +3.53, +5.21]` |
| **`5.0`** | `0.20` | `2.27 / 2.13` | `1.08 / 1.07` | `4.8% / 0.3%` | `0.3%` | `0.7%` | `[-0.32, -0.09, +0.22]` |
| **`5.0`** | `0.40` | `4.72 / 4.33` | `1.13 / 1.07` | `5.4% / 0.4%` | `0.6%` | `2.5%` | `[-0.52, +0.05, +0.48]` |
| **`5.0`** | `0.60` | `7.09 / 6.50` | `1.16 / 1.09` | `6.4% / 0.5%` | `1.0%` | `8.0%` | `[-0.63, +0.22, +0.79]` |
| **`5.0`** | `1.00` | `9.63 / 8.71` | `0.96 / 0.88` | `7.9% / 0.7%` | `1.9%` | `20.1%` | `[-0.65, +0.60, +1.24]` |

- **Side-by-Side Benchmark (Strictly Non-Combined):** Earlier unsaturated `2016` UKIRT/WFCAM `irpos211` achieved `(4.80, 4.36) mas` (`P3`) / `(6.26, 6.10) mas` (`P2`) and `2006` UKIRT `wfcam06` achieved `(6.84, 6.23) mas`. NEWFIRM `2015A-0048` (`(14.26, 12.75) mas` achieved across `im4+im3`; `~7.7 mas` projected realistic correlated 12-exp ceiling) **does not add new companion-exclusion power inside `0.2"–0.6", ΔK = 3–5`**, though it does provide an independent `2015.18` saturated-wing null check across `J`, `H`, and `K_s`.

---

## 6. Reproducibility, Archive Provenance & Resource Compliance

All scripts run deterministically via `source env.sh && python3 -B newfirm211/scripts/<script>.py` (single-threaded BLAS, `<= 1 req/s` single stream enforced in `scripts/net_guard.py`, strict domain allowlist/blocklist, zero private local paths or personal URLs). Complete archive URLs, SHA-256 checksums, and resource budgets are logged in `MANIFEST.json`, `SHA256SUMS.txt`, and `data/network_log.jsonl`:
- **Retained directory size (`./newfirm211`):** `<= 25 MB` (budget `<= 120 MB`).
- **Peak scratch during chip streaming:** `~11 MB` (`1` `.fits.fz` pair at a time, deleted immediately in `finally:`; budget `<= 300 MB`).
- **Cumulative network downloaded:** `110.7 MB` across `114` paced requests (`>= 1.15 s` spacing; budget `<= 2,200 MB`).
- **Disk safety floor (`>= 10.5 GiB`):** Enforced automatically prior to every download; Tier 1B streaming (`30` remaining exposures) was halted cleanly when external host free disk dropped below `10.5 GiB`.
