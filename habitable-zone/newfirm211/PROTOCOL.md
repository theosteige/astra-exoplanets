# Frozen Pre-Retrieval Protocol: NOIRLab NEWFIRM `2015A-0048` (`2015-03-09`) Static `J/H/K` Photocenter & Companion Audit of EPIC 211904757

**Lock Status:** FROZEN PRIOR TO ANY PIXEL RETRIEVAL (0 image pixels downloaded; public NOIRLab Astro Data Archive & CADC NOAO metadata/headers only).  
**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR4 `660995883467817472` = 2MASS `J08403514+1847490`  
- Gaia DR4 (`J2017.5 TCB`, `MJD 57936.375`): $\alpha = 130.14671082^\circ$, $\delta = +18.79649230^\circ$, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$ ($d = 79.43\,\mathrm{pc}$), $\mu_{\alpha*} = +48.2784 \pm 0.0113\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.2322 \pm 0.0073\,\mathrm{mas\,yr^{-1}}$, $v_r = -63.18\,\mathrm{km\,s^{-1}}$.  
- Static photometry: $G = 14.660$, $G_{\rm BP}-G_{\rm RP} = 2.404$, $J = 12.038$, $H = 11.450$, $K_s = 11.249$.  
- Propagated to `2015-03-09` (`MJD 57090.1522 UTC`, $\Delta t = -2.316829\,\mathrm{yr}$ from `J2017.5 TCB`): PM shift `(-111.85, +213.69) mas`, Earth barycentric parallax shift `(+7.79, -2.14) mas`, total shift `(-104.07, +211.54) mas`.  
**Epistemic & Archive Boundary:** Strictly static time-integrated direct imaging from KPNO 4-m Mayall NEWFIRM program `2015A-0048` (`2015-03-09` UT) via public NOIRLab Astro Data Archive (metadata cross-checked via CADC NOAO), anchored read-only to static Gaia DR4 field `./cfh2000/data/gaia_dr4_field_cfh12k.parquet` (100% spatial coverage of all in-scope chips). Zero time-domain light curves, orbital phases, transits, RVs, spectra, or other target queries. Zero queries to `arxiv.org`, OpenAlex, MAST, ESA TAP, or ExoFOP. Earlier `./irpos211` and `./wfcam06` are used purely as conceptual methodology benchmarks and are **never** combined into joint summaries. Zero validation claims.

---

## 1. Header-Only 4-Detector Footprint & Seeing Audit (Zero Pixels Downloaded)

All 4,208 `instcal` science images of `2015A-0048` were queried via NOIRLab `adv_search/find` and cross-matched against the 465 CADC NOAO `2015A-0048` records. Full 5-HDU FITS headers (`HDU 0` + Orion InSb arrays `im1`–`im4`, `2046×2046`, `0.40"/pix`) were fetched via `/api/header/<md5sum>/` for all 78 candidate exposures on `caldat=2015-03-08` (UT `2015-03-09`) plus 1 `2015-03-07` verification exposure:

1. **Exact Footprint Resolution (`54` CADC coarse hits $\to$ `39` on-chip $\to$ `36` cleanly interior):**
   - `2015-03-07` (`K4N15A_20150304_0145`): misses by `-1163 pix` (`-7.8'`); excluded.
   - `2015-03-09` West Tile (`KRouleaux`, `SEQID 0014 JX`, `0015 HX`, `0016 KXs`, 13 dithers/band): `8` dithers miss East of `im3`/`im1` (`margin = -442` to `-5.7 pix`); `1` dither grazes the top edge of `im1` (`SN019`, `margin = 6.6–8.8 pix` = `2.7"–3.5"`, excluded); **`4` dithers per band land cleanly inside `im3` (`SN013`, `margin = 81.6–263.7 pix` = `33"–105"`)**.
   - `2015-03-09` East Tile (`KRouleaux`, `SEQID 0017 KXs`, `0018 HX`, `0019 JX`, 13 dithers/band): `5` dithers miss West of `im4`/`im2` (`margin = -48.9` to `-6.2 pix`); **`8` dithers per band land cleanly inside `im4` (`SN011`, `margin = 40.4–452.8 pix` = `16"–181"`)**.
   - **Total Cleanly Interior Exposures (`frozen_36_exposures.csv`):** **`12` per band (`36` total)**: `8` on `im4` + `4` on `im3`, each `EXPTIME = 10.0 s`, `NCOADD = 1`, `FSAMPLE = 1`, `GAIN = 8.0 e-/ADU`, `BUNIT = counts/s`.
   - **Seeing & Airmass (`36` interior exposures):**
     - `JX`: `seeing = 0.96"–1.26"` (median `1.00"` on `im4`, `1.12"` on `im3`), `ZD = 20.5°–26.7°`, `airmass = 1.069–1.119`, `SKYMODE = 60–78 cps`.
     - `HX`: `seeing = 1.02"–1.30"` (median `1.10"` on `im4`, `1.22"` on `im3`), `ZD = 21.6°–25.6°`, `airmass = 1.076–1.109`, `SKYMODE = 360–385 cps`.
     - `KXs`: `seeing = 0.98"–1.22"` (median `1.02"` on `im4`, `1.15"` on `im3`), `ZD = 22.7°–24.6°`, `airmass = 1.085–1.099`, `SKYMODE = 226–235 cps`.
2. **Pre-Retrieval Saturation Warning (Critical Hypothesis to Test Blindly on Controls):**
   - Every header lists `SATURATE = 1000.0` (`counts/s`, i.e., `10,000 ADU` in `10.0 s` $\approx 80,000\,e^-$ for NEWFIRM's Orion InSb arrays).
   - From header `MAGZERO` (`22.61` in `JX`, `22.72` in `HX`, `21.86` in `KXs`) and Moffat ($\beta=3$) peak fractions at `seeing ~ 1.0"–1.2"`, EPIC 211904757's predicted peak count rates are:
     - `JX`: **`1,205–2,007 cps`** (`1.21–2.01× SATURATE`),
     - `KXs`: **`1,500–2,155 cps`** (`1.50–2.15× SATURATE`),
     - `HX`: **`2,391–3,645 cps`** (`2.39–3.64× SATURATE`).
   - Whether `SATURATE = 1000.0 cps` is a hard core-clipping ceiling (saturating EPIC 211904757 in 1–3 bands) or a conservative linearization limit MUST be established empirically on **non-target field controls** before touching any target pixels.

---

## 2. Frozen Non-Target Control Catalog & Strict Sealing Architecture

All `36` interior chip footprints lie 100% inside `./cfh2000/data/gaia_dr4_field_cfh12k.parquet` (`RA [129.93, 130.38]`, `Dec [18.72, 19.02]` inside `[129.50, 130.80] × [18.15, 19.45]`). Using strictly static catalog cuts (`sep_tgt >= 45"`, `ruwe < 1.25`, `ipd_frac_multi_peak == 0`, `blended == 0`, `unreliable_astrometry == False`, `in_long211_nss == False`, `nn_gaia >= 8.0"`, `e_pm <= 0.35 mas/yr`, `e_plx <= 0.35 mas`, finite `bp_rp`, `K_pred ∈ [8.5, 16.2]`, `n_hit_im4 >= 3` or `n_hit_im3 >= 2`), we froze `./newfirm211/data/frozen_control_catalog.csv` deterministically stratified by brightness/color (`rank % 3 == 1 -> AUDIT`):
- **`TRAIN` ($N = 130$):** `17` bright probes (`K_pred <= 12.2`), `36` red M dwarfs (`BP-RP >= 2.0`), `34` mid linear (`12.2–14.5`), `43` faint linear (`14.5–16.2`).
- **`AUDIT` ($N = 66$, strictly held-out):** `9` bright probes, `18` red M dwarfs, `17` mid linear, `22` faint linear.
- **`POSITIVE_CONTROL` ($N = 11$):** `8` Gaia-resolved pairs (`0.18"–2.5"`) + `3` isolated high-RUWE binaries (`RUWE >= 2.2`).
- **`TARGET_SEALED` ($N = 1$):** EPIC 211904757 (`660995883467817472`). During streaming of each `instcal` (`ooi`) + `dqmask` (`ood`) file (`~11.2 MB` compressed, deleted immediately after cutout extraction so peak scratch `<= 30 MB`), all non-target `51×51` (`20.4"×20.4"`) cutouts are written to `control_cutouts_*.npz` while the target cutout is written directly to a separate sealed file `target_sealed_*.npz` that **no calibration script opens** until Stage 2 `calibration.lock.json` is hashed and locked.

---

## 3. Two-Tier Streaming & Blind Linearity / Feasibility Gate

1. **Tier 1A Probe (`6` exposures = sharpest best-margin `1 im4 + 1 im3` per band, `~67 MB` network):**
   - Stream `ooi` + `ood` for the 6 `TIER1A_PROBE` exposures (`frozen_36_exposures.csv`), extract non-target cutouts + sealed target cutout, immediately delete raw `.fits.fz`.
   - Strictly on **non-target controls** spanning `K_pred = 8.7–16.2`, characterize per chip and band:
     - Empirical `DQMASK` (`ood`) bit flags in `5×5` core vs `peak_raw_cps` and `m_inst`,
     - Empirical saturation/nonlinearity knee (`peak_sat_emp`, flux loss `Δm` between core aperture `r=3 pix` and wing annulus `r=3.5–6 pix`, FWHM broadening vs fainter linear controls),
     - Single-exposure held-out `AUDIT` astrometric plate RMS for (a) unsaturated linear stars and (b) bright matched-flux controls (`J ~ 11.5–12.5`, `H ~ 11.0–12.0`, `K ~ 10.7–11.7`) under both core-included and `DQMASK`/wing-masked PSF fits.
2. **Pre-Registered Gate & Tier 1B Expansion Rule:**
   - **Unsaturated Linearity Gate (per band):** Passes at EPIC 211904757's flux if non-target controls at that flux have (i) zero core `DQMASK` saturation bits, (ii) `peak_raw_cps <= 0.85 × peak_sat_emp`, (iii) core-to-wing compression `<= 0.05 mag` and FWHM broadening `< 5%`.
   - **Tier 1B Decision Rule:**
     - If ANY band passes the Linearity Gate, OR if wing-masked PSF astrometry on saturated bright matched-flux controls achieves single-exposure held-out RMS `< 12 mas` (where averaging `12` dithered exposures could reach `<= 4–5 mas`), proceed to **Tier 1B** and stream the remaining `30` interior exposures (`~337 MB`, total `405 MB` `<< 2.2 GB` budget) to complete the full 12-exposure/band multi-chip analysis.
     - If ALL THREE bands are heavily saturated at EPIC 211904757's flux AND wing-masked astrometry on matched-flux controls shows degraded/systematically biased single-exposure RMS (`>= 12 mas`) that cannot deliver meaningful `2–4 mas` leverage even over 12 exposures, document the failure cleanly, verify the saturation state on the target cutout after Stage 2 lock (or stream only the least-saturated band if borderline to lock down an empirical multi-exposure upper bound), and stop without overcommitting.

---

## 4. Frozen Astrometric, DCR, Cross-Band & Signed Injection Plan

1. **Exact Gaia DR4 Propagation (`J2017.5 TCB = MJD 57936.375`):** Propagate every star to exact per-exposure `MJD_MID = MJD-OBS + 0.5 * EXPTIME / 86400` using 3D spherical proper motion + RV perspective acceleration + exact Earth barycentric annual parallax (`astropy.coordinates.get_body_barycentric('earth', t_mid)`) + full `5×5 -> 2×2` covariance propagation, projected into the ICRS gnomonic tangent plane centered on EPIC 211904757 (`+xi = East`, `+eta = North`, mas).
2. **Centroiding & Plate Models (Selected Strictly on `TRAIN` LOO, Evaluated Blindly on `AUDIT`):**
   - Centroiders: `C1_ell_moffat` (weighted elliptical Moffat), `C2_hybrid_epsf` (elliptical Moffat + 2x-oversampled empirical residual ePSF), `C3_wing_masked` (masking any `DQMASK != 0` or `pix > thr_lin` pixels).
   - Per-exposure plate models from exact chip pixel coordinates `(x, y)` (initialized via header `ZPX`/`CD` WCS) to tangent-plane `(xi, eta)`: `P1_lin` (3p/axis), `P2_quad` (6p/axis), `P3_cub` (10p/axis), `P4_quart` (15p/axis), plus `+BP-RP` color/DCR sensitivity (both free 2D and projected along KPNO zenith unit vector `PA_zenith ≈ 47°–55°`, `tan(z) ≈ 0.37–0.50`).
   - Multi-exposure combination (`8 im4 + 4 im3 = 12` exposures/band): inverse-variance combination with empirical **inter-exposure residual correlation** measured directly across held-out `AUDIT` stars (comparing `im4` vs `im3`, exposure-averaged `AUDIT` RMS vs naive `1/sqrt(N)` scaling, and `boot84` conservative floor).
   - Same-night cross-band differential astrometry (`KXs - JX`, `KXs - HX`, `HX - JX` for passing bands): direct multi-exposure differential plate canceling Gaia PM/parallax error and isolating chromatic photocenter shifts + DCR.
3. **Anti-Inverse-Crime Sign-Symmetric (`+`/`-`) Companion Injections:**
   - Inject an independent high-SNR clean same-chip real star PSF (cross-checked with a red `BP-RP >= 2.0` star) with **both `+c` and `-c` signs** across `rho ∈ {0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 1.00}"`, 12 PAs (`0°..330°`), and `ΔK ∈ {2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0}`, passing every injection through the exact frozen centroid + saturation/masking + multi-exposure pipeline to measure empirical pulls `μ+(ρ, PA, ΔK)` and `μ-(ρ, PA, ΔK)`, `+`/`-` asymmetry, and finite-DOF Hotelling $T^2$ ($2\sigma$, $3\sigma$) power vs earlier `irpos211` and `wfcam06` (compared side-by-side only, never combined).
