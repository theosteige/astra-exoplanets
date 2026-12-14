# Independent Same-Exposure UKIRT/WFCAM K-Band PSF Reconstruction & Companion Completeness for EPIC 211904757 / TIC 175264879

**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472` ($K_s = 11.249 \pm 0.016$, $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, $d = 79.43\,\mathrm{pc}$)  
**Verified Parent Frame:** UKIRT WFCAM K-band `w20160122_02084_sf_st.fit[3]` (`OBSNUM=2084`, `CAMNUM=3`, `DETECTID='RSC:H2:76'`, `OBJECT='K2C5:0_1:south_1_0'`, `MJD-OBS=57409.453403`, epoch `2016.057370 Jyear TCB`, `NJITTER=2`, `NUSTEP=4`, `EXP_TIME=5.0 s`).  
**Pre-Target Protocol Lock:** [`PROTOCOL.md`](PROTOCOL.md) locked prior to target PSF evaluation (`v1.0 SHA-256 = b2083d9f8cf749f8...`, Train-motivated instrumental `v1.1 SHA-256 = b1d23f3c1376be59...` in [`protocol.lock.json`](protocol.lock.json)).  
**Epistemic Status & Scope:** Independent archival static-imaging characterization only. Uses exclusively read-only target UKIRT cutout `./image211/data/exofop_ukirt/211904757I-kc20160122.fits`, neighboring public ExoFOP UKIRT WFCAM K-band stills from the exact same exposure/detector, and static public stellar catalogs (NEA `k2targets`, MAST TIC v8.2/2MASS, Gaia DR4 `gaia_source` + DR3/DR4 static NSS flags). No K2/TESS flux/image data, no Gaia epoch data, no RVs, spectra, or light curves. Because the target cutout was already inspected by an earlier team (`./image211/`, `./long211/`), **no fresh blind discovery claims are made**.

---

## 1. Executive Summary

1. **Exact Same-Exposure Cam 3 Reference Library Recovered & Proven Bit-for-Bit Identical:**
   - The target header's `CRPIX = (6013.07, -1923.06)` is **not** randomly corrupted—it is the unmodified full-frame `4096 × 4096` Cam 3 ZPN WCS (`PV2_3 = -60`), placing EPIC 211904757 at detector pixel `(397.51, 1691.36)` (exact local scale `0.20158"/pix`, `0.165%` ZPN shear, `+X = South`, `+Y = East`).
   - Querying ExoFOP static image file lists across all 36 K2 EPIC stars inside Cam 3 yielded 32 UKIRT K-band cutouts; **31/32 pass all 14 exact exposure/detector/pawprint header checks** (`OBSNUM=2084`, `CAMNUM=3`, `MJD-OBS=57409.453403`, `PROV0000–0002`, `DETECTID`, `OBJECT`, `CRVAL1/2`), while 1 (`EPIC 211906187`, `OBSNUM=2174`, `CAMNUM=2`) was cleanly rejected. Three overlapping star pairs across independent cutouts show **0.000 ADU** bit-for-bit difference over `>14,000` overlapping pixels.
   - Pre-registered catalog + non-target linearity cuts (`peak <= 38,000 ADU` below the `~41–44 kADU` Hawaii-2 saturation knee, `SNR >= 60`, `ruwe < 1.25`, `ipd_multi == 0`, non-blended, non-NSS, `nn >= 10"`) yield **$N = 22$ clean single stars** (stratified into **$N_{\rm train} = 14$** and **$N_{\rm audit} = 8$** including 7 red M dwarfs `BP-RP = 2.17–3.55` and 3 stars within `91"` of target), plus 3 excluded Gaia-resolved binaries (`0.28"`, `0.81"`, `1.93"`) reserved as positive controls.

2. **WFCAM `NUSTEP=4` Microstep Discovery & Hybrid Spatial ePSF (`v1.1`):**
   - Train-only diagnostics revealed that `w20160122_02084_sf_st.fit[3]` carries `0.20–0.35 pix` (`40–70 mas`) inter-sublattice microstep jitter and `~5%` seeing variation across its four interleaved 5-s `NUSTEP=4` sub-exposures, plus detector-wide coma/trefoil (`Z7=-405, Z8=+1450`) and a smooth `~4%` spatial FWHM gradient across Cam 3 (`0.77"` SW to `0.83"` N).
   - Modeling a continuous spatial linear elliptical Moffat + 2x-oversampled empirical residual ePSF (`R_emp`) with joint 4-sublattice registration (`Hybrid v1.1`) slashed strict Held-Out Audit median `r <= 2"` RMS from `1.591%` (`v1.0`) to **`1.187%`** (high-SNR Train-LOO `0.901%`, core `1.469%`), with zero significant residual correlations vs `BP-RP` (`p=0.33`), `J-K` (`p=0.40`), `r_opt` (`p=0.44`), or `(x, y)` (`p=0.32, 0.99`).
   - Positive-control Gaia binaries on the same exposure: `EPIC 211892816` (`0.81"`, `PA=321.1°`) is detected at **`T_cal = 50.08`** (`PA=330°`); `EPIC 211901735` (`0.28"`, `PA=227.9°`) peaks at **`T_cal = 7.43`** at `0.25"`, `PA=240°` (`12°` from true PA, right at $\tau_{\rm cons} = 7.50$).

3. **EPIC 211904757 Result, Measured Completeness & Incremental Power vs Prior UKIRT Analysis:**
   - **No companion detected:** EPIC 211904757 fits cleanly as a single star (`RMS_core = 1.451%`, `RMS_full = 0.873%` vs Audit median `1.187%`), with `max |T_iso| = 0.84` (`max T+ = +0.50`) across all 132 `(sep, PA)` grid points (`0.25"–2.00"`), well below $\tau_{3\sigma} = 3.50\text{--}3.70$ and $\tau_{\rm cons} = 5.64\text{--}7.50$.
   - **Major incremental gain over prior azimuthal-median UKIRT analysis (`0.40"–1.75"`, `32–139 au`):** Eliminating azimuthal self-subtraction (`tput = 0.96–1.00` vs `0.40–0.80`) unlocks calibrated conservative completeness across **`0.40"–1.75"`** where prior UKIRT Mawet-$5\sigma$ analysis had **zero sensitivity** inside `1.50"` (`0.50"`: `ΔK_90% = 1.67`, `0.60"`: `2.05`, `0.75"`: `2.52`, `1.00"`: `3.08` [`+1.40 mag` gain at $3\sigma$], `1.25"`: `3.60` [`+0.90 mag` at $3\sigma$], `1.50"`: `4.02`, `1.75"`: `4.03` [`+0.88 mag` gain at $5\sigma$]).
   - **Honest limitations:** (a) Inside **`0.25"–0.30"`** (`20–24 au`, `< 0.37 FWHM`), empirical PSF mismatch (`σ_sys = 0.058–0.071`) prevents conservative `ΔK >= 1.5` detection (`0%` completeness); at `0.40"`, conservative completeness reaches `56%` at `ΔK = 1.5` (`ΔK_50% = 1.56`, `ΔK_90% = 1.11`). (b) At **`1.50"–2.00"`**, our strict no-exclusion 8-star Audit floor is conservatively inflated (`ΔK_90% = 4.02–4.03`, `-0.17 mag` vs prior Mawet $5\sigma = 4.20$ at `2.00"`) by a real uncataloged `13.4σ` (`K ~ 17.5`) IR source at `2.00" PA=120°` in Audit control `FIELD_659494191102486656`; masking only that verified IR neighbor yields clean-Audit sensitivity `ΔK_90% = 4.56 / 5.02 / 5.14` at `1.50" / 1.75" / 2.00"` (`+0.94 mag` deeper than prior UKIRT at `2.00"`).

---

## 2. Same-Exposure Verification, Train/Audit Split & Systematic Calibration

![Cam 3 Layout, PSF Fidelity, and Empirical Calibration](figures/fig1_cam3_layout_and_psf_calibration.png)

- **Train-LOO Model Selection (14 Train Stars Only):** `H0_no_spatial` (`1.103%`) vs **`H1_spatial_xy` (`0.901%` winner)** vs `H2_spatial_xy_color` (`0.907%`). Spatial linear regression in normalized Cam 3 `(X, Y)` gives `FWHM(X, Y) = 3.969 - 0.164 X̃ + 0.130 Ỹ` pix (`0.822"` predicted at EPIC 211904757).
- **Held-Out Audit Controls ($N=8$, Unseen During Training):** Median `r <= 2"` RMS = `1.187%` (core `1.801%`), including red M-dwarf neighbor `EPIC 211904735` (`85.8"` from target, `BP-RP=2.56`, `RMS_full = 1.057%`).
- **Systematics Audit (22 Strict-OOS Controls):**
  - **S/N:** Fractional RMS decreases monotonically with S/N (`r = -0.848, p < 10^{-4}`) as photon noise drops, while standardized `T_cal` (`c_hat / sqrt(σ_phot^2 + σ_sys^2)`) stays balanced (`RMS(T_cal) = 0.69` for `SNR >= 350` vs `1.12` for `SNR < 350` inside `r <= 1.0"`).
  - **Color (`BP-RP`, `J-K`):** Zero significant correlation with PSF residuals (`BP-RP`: `r=+0.219, p=0.33`; `J-K`: `r=+0.188, p=0.40`). Slightly higher `inner_1as_red_rms_T = 1.36` vs `0.78` is driven entirely by one SW-corner star (`EPIC 211891961`, `x=3768, y=421`, `12.1'` from target, `max|T|=7.52`); all other 6 red M dwarfs have `max|T| <= 2.34`. Retaining `EPIC 211891961` in `σ_sys_adopted = max(σ_audit, σ_oos22)` keeps our calibration strictly conservative.
  - **ZPN Distortion & Spatial Position:** Zero residual trend vs optical-axis radius `r_opt` (`p=0.44`), `X` (`p=0.32`), or `Y` (`p=0.99`). Local PA anisotropy (`PA_aniso = 1.51x–2.40x`) is explicitly preserved in PA-dependent `σ_sys(ρ, PA)`.

---

## 3. Target PSF Refits, `+`/`-` Injection Symmetry & Sensitivity Checks

![EPIC 211904757 PSF Subtraction, Uninjected Scan, and +/- Injection Throughput](figures/fig2_target_psf_subtraction_and_pm_inj.png)

- **Anti-Inverse-Crime Empirical Injections:** Companions were injected across `11 seps × 12 celestial PAs × 10 ΔK × 2 signs (+/-) = 2,640` full 14-parameter binary PSF refits using the independently fitted empirical PSF of nearest high-SNR neighbor `EPIC 211905604` (`71.7"` away, `K=11.36`, `SNR=1123`) plus photon shot noise.
- **`+` vs `-` Injection Symmetry:** Across all `ρ >= 0.50"` and all perturbative contrasts (`ΔK >= 2.0`), `+` and `-` injections agree symmetrically (`tput_plus = 0.98–1.00`, `tput_minus = 0.98–1.00`, asymmetry `<= 0.003`). Inside `ρ <= 0.40"` at `ΔK <= 1.5` (`c >= 0.25`), negative injections excavate an unphysical negative-flux core hole (`tput_minus = 0.04–0.31`), so physical positive throughput (`tput_plus = 0.91–0.98`) is used for `ρ <= 0.40", c > 0.15` while both signs are reported verbatim in all tables.
- **Injection PSF & Multi-Control Cross-Checks:** Injecting color-matched Held-Out Red M-dwarf `EPIC 211904735` (`BP-RP=2.56`) or the model PSF agrees in throughput to `< 1%` (`0.988–1.005` for `ρ >= 0.50"`). Direct `+/-` injections into the 3 brightest Held-Out Audit controls (`FIELD_659494156742749056`, `EPIC 211896811`, `EPIC 211904735`) confirm our `comp_pa_cons` metric is strictly conservative (e.g., at `0.60" ΔK=2.5`: Audit empirical `+61% / -83%` vs target `comp_pa_cons = 39%`; at `1.00" ΔK=3.5`: Audit `+78% / -83%` vs `64%`; at `1.50" ΔK=4.0`: Audit `+100% / -89%` vs `92%`).

---

## 4. Measured Distance–Contrast Completeness & Incremental Power Table

![PA-Dependent Completeness and Incremental Sensitivity vs Prior UKIRT](figures/fig3_pa_completeness_and_incremental_power.png)

| Sep (`"`) | Proj. (`au`) | `Tput+` | `ΔK_50%` (Cons.) | **`ΔK_90%` (Cons.)** | `PA 90%` (`min–max`) | `ΔK_90%` (`3σ`-cal) | `ΔK_90%` (Clean Aud.) | Prior Az-Med `M5σ` | Prior Az-Med `M3σ` | Cons. Comp. `ΔK = 1.5 / 2.0 / 2.5 / 3.0 / 3.5 / 4.0 / 4.5 / 5.0` (%) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.25` | 19.9 | 0.96 | — | **—** | — | — | — | — | — | `0 / 0 / 0 / 0 / 0 / 0 / 0 / 0` |
| `0.30` | 23.8 | 0.97 | — | **—** | — | 1.04 | — | — | — | `0 / 0 / 0 / 0 / 0 / 0 / 0 / 0` |
| `0.40` | 31.8 | 0.99 | 1.56 | **1.11** | `1.02–1.39` | 1.72 | 1.24 | — | — | `56 / 0 / 0 / 0 / 0 / 0 / 0 / 0` |
| `0.50` | 39.7 | 0.99 | 2.15 | **1.67** | `1.52–2.02` | 2.19 | 1.95 | — | — | `99 / 71 / 2 / 0 / 0 / 0 / 0 / 0` |
| `0.60` | 47.7 | 0.99 | 2.40 | **2.05** | `1.63–2.16` | 2.58 | 2.10 | — | — | `100 / 95 / 39 / 1 / 0 / 0 / 0 / 0` |
| `0.75` | 59.6 | 0.99 | 2.86 | **2.52** | `2.08–2.63` | 3.03 | 2.59 | — | — | `100 / 100 / 93 / 33 / 1 / 0 / 0 / 0` |
| `1.00` | 79.4 | 1.00 | 3.61 | **3.08** | `2.65–3.40` | 3.55 | 3.25 | — | 2.15 | `100 / 100 / 100 / 95 / 64 / 3 / 0 / 0` |
| `1.25` | 99.3 | 1.00 | 4.14 | **3.60** | `3.13–3.95` | 4.05 | 3.80 | — | 3.15 | `100 / 100 / 100 / 100 / 95 / 67 / 5 / 0` |
| `1.50` | 119.1 | 1.00 | 4.48 | **4.02** | `3.59–4.19` | 4.46 | 4.56 | — | 4.12 | `100 / 100 / 100 / 100 / 100 / 92 / 48 / 3` |
| `1.75` | 139.0 | 1.00 | 4.57 | **4.03** | `3.51–4.18` | 4.52 | 5.02 | 3.15 | 5.01 | `100 / 100 / 100 / 100 / 99 / 92 / 58 / 2` |
| `2.00` | 158.9 | 1.00 | 4.62 | **4.03** | `3.39–4.24` | 4.53 | 5.14 | 4.20 | 5.50 | `100 / 100 / 100 / 100 / 99 / 92 / 66 / 2` |

---

## 5. Direct Orbital Simulation Interface & Compact Deliverables (`./wfcam211`)

- **For Direct Orbital Simulation:** Load [`results/orbital_sim_completeness_table.csv`](results/orbital_sim_completeness_table.csv) (`1,056` rows: `11 seps × 12 celestial PAs × 8 ΔK ∈ [1.5, 5.0]`) and [`results/orbital_sim_completeness_meta.json`](results/orbital_sim_completeness_meta.json) (exact epoch `2016.057370 Jyear TCB`, WFCAM $K$ band, local Jacobian, interpolation rules). Use `comp_pa_cons` as the primary conservative detection probability (and `comp_pa_clean_aud` / `comp_pa_3sig` for sensitivity brackets).
- **Governance & Manifest:** [`PROTOCOL.md`](PROTOCOL.md), [`protocol.lock.json`](protocol.lock.json), [`MANIFEST.json`](MANIFEST.json) (total disk `4.55 MB <= 60 MB`, total network transfer `53.29 MB <= 250 MB`, free disk `13.38 GiB > 13.25 GiB`).
- **Portable Pipeline:** [`scripts/01_discover_exofop_ukirt.py`](scripts/01_discover_exofop_ukirt.py), [`scripts/02_fetch_and_verify_cam3_stamps.py`](scripts/02_fetch_and_verify_cam3_stamps.py), [`scripts/02b_fix_edge_and_dedup.py`](scripts/02b_fix_edge_and_dedup.py), [`scripts/wfcam_psf_core.py`](scripts/wfcam_psf_core.py), [`scripts/03_train_and_audit_psf.py`](scripts/03_train_and_audit_psf.py), [`scripts/03b_train_and_audit_v11.py`](scripts/03b_train_and_audit_v11.py), [`scripts/04_target_and_injection_recovery.py`](scripts/04_target_and_injection_recovery.py), [`scripts/05_finalize_tables_figures_manifest.py`](scripts/05_finalize_tables_figures_manifest.py).
- **Raw Metadata Receipts & Compact Stamps:** `raw_meta/` (ExoFOP filelist receipts, all 32 FITS header receipts + SHA-256, Gaia DR4/DR3 static tables, NEA/TIC catalogs, bit-for-bit overlap proof, network logs) and `data/cam3_stamps_121x121_f32.npz` (`1.0 MB`).
