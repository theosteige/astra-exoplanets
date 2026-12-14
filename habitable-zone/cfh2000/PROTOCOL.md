# Pre-Retrieval Locked Protocol: 1999–2000 CFHT CFH12K Static Astrometry & Background Clearance for EPIC 211904757

**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472`  
**J2000 Reference Position:** `RA = 130.146463 deg`, `Dec = +18.796941 deg`  
**Gaia DR4 Reference (ICRS, J2017.5 TCB):** $\alpha_0 = 130.1467108207^\circ$, $\delta_0 = +18.7964923020^\circ$, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$ ($d = 79.43\,\mathrm{pc}$), $\mu_{\alpha^*} = +48.27844 \pm 0.01130\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.23222 \pm 0.00727\,\mathrm{mas\,yr^{-1}}$, $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, `ruwe = 0.9810`, $v_r^{\rm astro} = -63.181\,\mathrm{km\,s^{-1}}$  
**Scientific Objective:** Incremental spatial astrometric test for a low-mass stellar companion pulling EPIC 211904757 off Gaia DR4's linear proper-motion prediction over a 17.2–18.4 yr baseline (precision goal `< 6 mas` at 79.4 pc for contrast $\Delta G > 5$), plus fixed-background star clearance at the 2015–2026 sky positions (`1.72"–2.82"` SE of the 1999–2000 star position).

---

## 1. Governance, Scope, and Two-Stage Pre-Measurement Lock

1. **Pre-Retrieval Lock (`protocol.lock.json`):** This protocol, the exact target/control Gaia DR4 static table (`./cfh2000/data/gaia_dr4_locked_field.parquet`), and the exact CADC file list are locked with UTC timestamp and SHA-256 digests **prior to requesting any new CFH12K images from CADC**.
2. **Pre-Target-Measurement Calibration Freeze (`calibration.lock.json`):** After image retrieval, all plate-quality audits (footprint, chip gaps, WCS verification, PSF FWHM/defocus, detector saturation/non-linearity), control-star selection, empirical PSF construction, distortion/chromatic plate fits, and LOO empirical floor calibrations will be executed **strictly on non-target control stars with a `15"` blind mask around EPIC 211904757**. The frozen estimator and calibration parameters will be SHA-256 locked in `./cfh2000/calibration.lock.json` **before** measuring EPIC 211904757's target stamp.
3. **Strict Scope & Prohibitions:**
   - Spatial characterization of EPIC 211904757 only; zero temporal analysis, transit clocks, light curves, spectra, RVs, or extractions at any other K2 target.
   - Public CADC services only (`<= 1 req/s`, `<= 1.2 GB` transfer, `<= 240 MB` peak disk, `<= 65 MB` retained disk, `> 10.5 GiB` free disk, single numerical worker, `< 1 GB` RAM).
   - Zero access to ExoFOP, MAST, ESA TAP, arxiv.org, or any other archive imaging.
   - Never treat any outcome as planet validation, blind confirmation, or combine with existing probabilities. If a frame or epoch lacks astrometric utility (e.g., off-chip, chip gap, severe defocus, core saturation/non-linearity, or poor plate precision `> 6 mas`), demonstrate the empirical limit honestly.

---

## 2. Locked File Inventory (1999–2000 CFHT CFH12K Only)

Metadata-only CAOM-2 reconnaissance (`./cfh2000/data/01b_caom2_detail.json`) confirms **exactly 6 CFH12K exposures** from 1999–2000 whose mosaic footprint covers `(130.146463, +18.796941)`:

| ObsID | Product(s) | Cal Level | Filter / Exp | MJD-OBS (UTC) | Epoch (TCB) | $\Delta t$ vs J2017.5 | Mosaic Center Offset from Target (`dRA*, dDec`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `476857` | `476857o.fits` | 1 (raw) | `R` / `180 s` | `51220.2967824` | `1999.1124` | `-18.3876 yr` | `(-6.48', +3.25')` |
| `476869` | `476869o.fits` | 1 (raw) | `R` / `180 s` | `51220.3387153` | `1999.1125` | `-18.3875 yr` | `(-6.31', +2.75')` |
| `476881` | `476881o.fits` | 1 (raw) | `R` / `180 s` | `51220.3788773` | `1999.1126` | `-18.3874 yr` | `(-6.25', +2.85')` |
| `531859` | `531859p.fits.fz` (`531859o.fits`) | 2 (Elixir) | `R` / `5.0 s` | `51668.2314342` | `2000.3388` | `-17.1612 yr` | `(+19.85', +7.02')` |
| `531862` | `531862p.fits.fz` (`531862o.fits`) | 2 (Elixir) | `R` / `300.0 s` | `51668.2433834` | `2000.3388` | `-17.1612 yr` | `(+20.61', -0.45')` |
| `531870` | `531870p.fits.fz` (`531870o.fits`) | 2 (Elixir) | `R` / `300.0 s` | `51668.2821636` | `2000.3389` | `-17.1611 yr` | `(+20.51', -0.37')` |

**Pre-Existing Local Reference Cutout (Previously Seen in `./image211`):**
- `./image211/data/cutouts/cfht_cfh12k_R_5s_531859.fits` (`SHA-256 = ab624f09ffe421e031afbbd834ec8727f5c31ee8811443c6ca08cb2a98293d45`): header audit shows `chip05`, `Elixir failed to find an astrometry solution`, `IQ = 19.58 pix`, and WCS sky coordinates `(130.771, +19.031)` — `36'` East of EPIC 211904757.

**Deterministic Retrieval Policy (Disk & Transfer Safe):**
1. First request CADC SODA `CIRCLE` cutouts (`130.146463 18.796941 0.083333` = `5'` radius, ~10'×10' field) for `531859p.fits.fz`, `531862p.fits.fz`, `531870p.fits.fz`, `476857o.fits`, `476869o.fits`, `476881o.fits`.
2. Verify every SODA cutout's WCS and actual sky footprint against non-target Gaia DR4 stars.
3. If SODA `CIRCLE` fails OR returns an off-target chip (due to CFH12K WCS/flip bugs or raw `cal=1` nominal WCS), sequentially download the full mosaic (`85–87 MB` for `p.fits.fz`, or `206 MB` for `o.fits` only if `cfh2000` `< 25 MB` and free disk `> 10.7 GiB`), record all 12 CCD headers/footprints, extract ONLY the single chip(s) covering `(130.146463, +18.796941)` (trimmed/compressed cleanly to `<= 10 MB`), and immediately delete the full mosaic before downloading the next exposure so peak disk never exceeds `240 MB` and retained disk stays `<= 65 MB`.

---

## 3. Locked Target & Control-Star Set

- **Locked Catalog:** `./cfh2000/data/gaia_dr4_locked_field.parquet` (`3,957` sources within `±25'` of target, `2,109` Gaia-clean control candidates, `265` within `10'` including `128` with $G < 18$ and `71` color-matched red dwarfs $G_{\rm BP}-G_{\rm RP} \in [1.9, 2.9]$), derived from `./external_pixels/211904757/optical/field/GaiaSource_1021_001_001.parquet` + `./long211/data/field_nss_flags.json`.
- **Gaia-Level Clean Control Cuts (Strict Non-Target):**
  - `source_id != 660995883467817472`
  - `astrometric_params in {31, 95}`, not in any Gaia DR4 NSS table (`in_long211_nss == False`), `unreliable_astrometry == False`, `blended == 0`
  - `ruwe < 1.25`, `ipd_frac_multi_peak == 0`, `astrometric_excess_noise < 0.5 mas`
  - Finite `bp_rp`, `nearest_gaia_arcsec > 4.0"`, propagated Gaia 1D error at epoch `< 4.5 mas`.
- **Image-Level Quality Cuts (Applied Identically to Controls and Target):**
  - Active `DATASEC` interior, at least `20 pix` from chip edges, overscan, bad columns, and chip gaps.
  - Strictly inside the empirically verified linear detector regime (below both `0.85 * SATURATE` and the empirical onset of non-linearity measured from control-star flux/peak vs Gaia $G, G_{\rm RP}$).
  - Peak `SNR >= 30` (primary) and `>= 15` (sensitivity variant); finite pixels inside stamp; PSF FWHM within `[0.65, 1.45]×` chip median.

---

## 4. Astrometric Propagation, Calibration & Validation Design

1. **Timing, 3D Propagation & Parallax:**
   - Mid-exposure `MJD_mid_UTC = MJD-OBS + 0.5 * EXPTIME / 86400.0` converted rigorously `UTC -> TCB` (`astropy.time.Time`).
   - Full spherical proper motion + RV perspective acceleration + barycentric annual parallax (`get_body_barycentric('earth', t_tcb)`) projected into the gnomonic tangent plane centered at EPIC 211904757's J2017.5 ICRS position (`+xi = East`, `+eta = North`, mas).
   - Full 5p/6p Gaia DR4 covariance propagated via exact Jacobian $\mathbf{J}\,\mathbf{\Sigma}_{5p}\,\mathbf{J}^T$ (target Gaia uncertainty: `(0.212, 0.132) mas` in 1999.11; `(0.201, 0.124) mas` in 2000.34).
   - Residual sign convention: $\mathbf{d} = (\Delta\alpha^*, \Delta\delta)_{\rm obs - Gaia6p}$.
2. **Detector Linearity, PSF & Centroiding:**
   - For raw `cal=1` frames (`476857o/69o/81o`), apply overscan bias subtraction from `BIASSEC` (`[2050:2080,...]`) and check/document flat-field / background gradient stability.
   - Empirically measure detector non-linearity and saturation knee on non-target control stars (`log10(flux)` and `peak ADU` vs Gaia $G$, $G_{\rm RP}$, and `FWHM` vs `peak ADU` for brighter-fatter effect).
   - Primary centroiding: out-of-sample spatially weighted empirical PSF (`EmpPSF`), with pre-registered variants `Moffat2D`, `EllGauss2D`, `WinGauss`.
3. **Distortion, Chromatic (DCR + Lateral Color) & Magnitude-Term Plate Model:**
   - Map normalized chip coordinates `(xn, yn)` and color `c = (G_BP - G_RP) - 1.5` to tangent-plane `(\xi, \eta)` via Huber-IRLS ($k=2.5$) with inverse-variance weights $w_i = 1 / (\sigma_{{\rm cent},i}^2 + \sigma_{{\rm Gaia},i}^2 + \sigma_0^2)$.
   - Spatial polynomial degree (`deg=2` vs `deg=3`) selected strictly by minimum non-target LOO MAD during Lock 2 (`deg=3` default if $N_{\rm ref} \ge 35$, `deg=2` if $18 \le N_{\rm ref} < 35$).
   - Include free 2D linear color vector $(c_\xi, c_\eta)$ (cross-checked against exact Maunakea $R$-band atmospheric DCR direction & amplitude) and audit a magnitude-dependent term $(m_\xi, m_\eta)(G - 16)$ for charge-transfer inefficiency (CTI) / brighter-fatter bias.
4. **Out-of-Sample Audit & Empirical Floor Calibration:**
   - Strict leave-one-out (LOO) excluding each control star from both PSF template and plate fit.
   - Calibrate 2D $\mathbf{\Sigma}_{\rm floor}$ (plus bootstrap p84 conservative floor) on LOO controls so median Mahalanobis $d^2 = 2\ln 2$; audit color-matched red controls ($G_{\rm BP}-G_{\rm RP} \in [1.9, 2.9]$), excluded Gaia NSS field stars (positive control), and Spearman correlations with $x, y, G, G_{\rm BP}-G_{\rm RP}, \varpi$, sub-pixel phase.
5. **Usability Gate & Honest Empirical Limits:**
   - A frame is astrometrically usable for EPIC 211904757 ONLY IF: (a) target lies cleanly inside the active CCD avoiding chip gaps/edges, (b) target is strictly unsaturated & linear (no core clipping/blooming), (c) PSF is focused and well-behaved, and (d) non-target LOO calibration converges with well-characterized $\mathbf{\Sigma}_{\rm floor}$.
   - If a frame fails (a)–(c) or achieves LOO floor `> 6 mas`, we explicitly quantify the empirical limit (including saturation ceiling, PSF degradation, and plate-solution floor) rather than forcing a biased measurement.
6. **Injection / Binary Checks & Fixed-Background Clearance:**
   - **Injection Check:** Inject synthetic astrometric offsets (`5, 10, 20 mas`) and faint bound companions (`dR = 4–7 mag` at `0.1"–0.5"`) into real control stars / frame stamps to verify unbiased estimator recovery and actual photocenter pull.
   - **Companion-Pull Power:** Evaluate simulated low-mass stellar companions at $d = 79.43\,\mathrm{pc}$ ($\Delta G > 5$, $M_2 \in [0.08, 0.30]\,M_\odot$, $a \in [1, 100]\,\mathrm{au}$) over the 17.2–18.4 yr lever arm against both the `< 6 mas` precision target and the existing Gaia DR4 + CFHT 2007.86 (`./long211`) baseline.
   - **Fixed-Background Clearance:** Using the `1.80"–1.92"` (to 2017.5) / `1.72"–2.00"` (to K2 2015–2018) / `2.65"–2.82"` (to 2026) proper-motion shift, measure sky residuals directly at the future 2015–2026 coordinates of EPIC 211904757 after empirical PSF/opposite-PA wing subtraction, calibrated with Mawet et al. (2014) small-sample statistics and artificial background-star injection/recovery.
