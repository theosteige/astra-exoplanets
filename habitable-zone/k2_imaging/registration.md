# Pre-Registered Static Imaging & Blended-Source Audit Protocol: EPIC 212609826

- **Target**: EPIC 212609826 / TIC 178927572 / Gaia DR4 `3623596635563322112` / 2MASS `J13184159-1022026`
- **Reference Astrometry (ICRS, Epoch 2017.5, Gaia DR4)**:
  - `RA = 199.67311737220714 deg`, `Dec = -10.367396820388777 deg`
  - `pmRA = -41.367162 mas/yr`, `pmDec = +1.371399 mas/yr`
  - `parallax = 14.723064 ± 0.035346 mas` (`d ≈ 67.92 pc`, `1" ≈ 67.9 AU`)
- **Reference Photometry**: `G = 16.052`, `BP = 17.805`, `RP = 14.745`, `Kp = 14.978`, `T = 14.669`, `J = 12.901`, `H = 12.357`, `Ks = 12.095`
- **Reference Hashes**:
  - `forecast.json`: `516fd9873f799b86bfdff1c6a8402a0ba3f1ddd961663a5978a8d6ed888a03e3`
  - `protocol.md`: `700d693579dd83f6fe3dd6d8dc7f09db5ddfb8649f0d84e7affae1bcdecfd8af`
- **Nominal Signal Depth & Blend Requirement**:
  - Depth `~5800 ppm` (`0.0058`) -> maximum allowable blended companion contrast in the Kepler bandpass:
    - $\Delta K_p \le 5.585\text{ mag}$ for a 100% total eclipse (absolute upper limit).
    - $\Delta K_p \le 4.832\text{ mag}$ for a 50% equal-mass eclipsing binary.
  - Because EPIC 212609826 is a very red mid-M dwarf ($g - i = 2.87$, $BP - RP = 3.06$, $G - K_s = 3.96$), blend contrast limits MUST be translated across bandpasses separately for bluer background stars (G/K dwarfs) vs. red bound companions (late-M dwarfs).
- **K2 PRF Context**: K2 difference-image PRF localization (`prf_local.csv` / `prf_injection_summary.csv`) yields combined offset `(+0.28" E, +0.74" N, r = 0.79")`, empirical 95% containment `1.13"–1.64"` (C6: `r = 1.98"` NNE; C17: `r = 0.71"` E). Thus, credible, non-optimistic limits across **0.2"–3.0"** (especially in the N/NE/E quadrant) are the highest priority.

## Strict Blinding & Scope Rules

1. **Static images and static catalogs only.** No access to Gaia epoch photometry, epoch astrometry, epoch images, Gaia XP/RVS spectra, radial velocities, or Kepler/K2/TESS/ground time-series light curves.
2. **Pre-registration before network queries.** This file and `registration.json` are hashed and locked in `registration.sha256` before any archive query or cutout retrieval.
3. **Empirical PSF injection-recovery only.** No idealized analytic/Gaussian shot-noise limits. Every injected companion uses an empirical field-star PSF, is injected into the real target image, requires a mandatory re-fit of the single-star PSF (accounting for centroid pull and flux absorption), and is judged against empirical annular noise with small-sample correction (`Mawet+ 2014`) and control-star single-PSF residual distributions. Sub-seeing separations where field-PSF variation prevents calibrated recovery will be reported honestly as unresolved ("no credible limit").
4. **Resource caps**: Raw downloads in `./k2_imaging/raw_data` kept `< 200 MB`, free disk `> 14 GiB`, max 2 simultaneous network connections (sequential preferred), receipts + SHA-256 preserved for every retrieved product.
