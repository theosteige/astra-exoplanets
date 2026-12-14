# `./cal211` — Strictly External Gaia DR4 `EPOCH_IMAGE` Positive Control Set

## 1. Purpose & Scope
This directory contains an independently constructed, strictly external **positive-control binary set** for Gaia DR4 `EPOCH_IMAGE` 1-D optical PSF analysis (supporting the parent pipeline for EPIC 211904757 without touching EPIC 211904757 itself).

- **No Gaia image modeling or recovery assertions** are performed here; only archival retrieval, bitmask/schema validation, and strictly external ground-based binary geometry predictions are provided.
- **Zero target leakage / guardrail compliance**:
  - `EPIC 211904757` (`source_id = 660995883467817472`): **0 accesses, 0 rows**.
  - **No photometric or spectroscopic time series** retrieved (static Gaia DR4 catalog metadata + 1-D `EPOCH_IMAGE` windows only).
  - **No reserved TESS/K2/other campaigns** accessed (strictly public peer-reviewed VizieR catalogs and anonymous ESA Gaia DR4 CDN).
  - Adapted read-only from `./ccd211/fetch_epoch_image.py` (verified SHA-256 `c830c2feb836c12431a5297ff4215bb7e154087a6c6178b64f1e57b9e7f51169`).

## 2. Control Sample Summary
- **Retrieved total**: **27** known close pairs (`PC01`–`PC27`) at primary Gaia $G = 13.21\text{–}15.52$ (within $13.1\text{–}15.95$).
  - **26 validated `g_class = 2` positive controls** (22 with 100% / $\ge 98\%$ `g_class = 2` 1-D transits; 3 with minor `g_class = 1` 2-D transits [`PC07`, `PC24`, `PC26`]; 1 with 3 faint `g_class = 3` 1-D transits [`PC19`]), providing **18,924 clean 1-D `g_class = 2` AF CCD windows** across **2,420 transits**.
  - **1 transparent `g_class` failure (`PC08`, `source_id = 313386725455221760`)**: despite catalog `phot_g_mean_mag = 13.45`, Gaia's onboard Sky Mapper assigned 68/70 transits to 2-D `g_class = 1` because the blended flux of the 0.202" pair exceeded the onboard $G = 13$ threshold. Retained transparently in `./cal211/data/` and flagged `FAIL_ONBOARD_GCLASS1` in all tables.
- **Parameter coverage across the 26 validated `g_class = 2` controls**:
  - **Separation**: $0.039\text{–}0.612''$, with **14 controls inside the priority $0.08\text{–}0.25''$ window** (plus 2 ultra-close at $0.039''$ and $0.059''$, and 10 medium-wide at $0.287\text{–}0.612''$).
  - **Contrast ($\Delta G_{\rm est}$)**: $0.38\text{–}4.70$ mag ($F_2/F_1 = 0.013\text{–}0.703$), with **23 of 26 in $\Delta G \approx 1.0\text{–}4.7$ mag** (including **13 of 14** in the priority $0.08\text{–}0.25''$ window at $\Delta G = 1.13\text{–}4.70$).
  - **Colour**: **16 of 26 red** ($BP - RP \ge 1.61$, including **13 M dwarfs** at $BP - RP = 2.00\text{–}4.01$), plus **10 multi-epoch / high-contrast K–G optical speckle & HST benchmarks** ($BP - RP = 0.85\text{–}1.34$).
  - **Window truncation**: 24 of 26 validated controls have **0** AC-trimmed transits (`PC16` and `PC17` have 1 trimmed transit out of 126 and 87 respectively); 23 of 26 have `ipd_frac_odd_win == 0%` (remaining 3 $\le 3\%$).
  - **Scan-angle baselines**: 12 controls have `max_gap_mod180 <= 12 deg` (nearly complete azimuthal coverage), 6 mid-latitude ($36\text{–}68^\circ$), and 8 ecliptic-band ($71\text{–}90^\circ$).

## 3. Schema Verification
- Every Parquet file in `./cal211/data/pc*_epoch_image.parquet` matches the exact 35-column Arrow schema and types of `./ccd211/data/comp1_sky_adjacent_661185755383916160_epoch_image.parquet`.
- Embedded `IVOA.VOTable-Parquet.content` XML (`./cal211/data/epoch_image_voparquet_schema.xml`) matches `./ccd211/data/epoch_image_voparquet_schema.xml` **byte-for-byte** (SHA-256 `cbf085061f498b4057490835699b9c605f929e6a3fac069fc98a6a5d3b1a721e`).
- All 27 accessed ESA CDN Parquet files matched official ESA `_MD5SUM.txt` entries (`27/27`), with full HTTP Range SHA-256 receipts logged in `./cal211/provenance.json`.

## 4. Key Deliverables
- [`positive_controls_master.csv`](./positive_controls_master.csv) — Master metadata, ground binary reference geometry, optical-to-$\Delta G$ conversion, Parquet validation stats, SHA-256 hashes, and citations for all 27 controls.
- [`predicted_binary_geometry_vs_time.csv`](./predicted_binary_geometry_vs_time.csv) — Clean predicted $(\rho(t), \theta(t), \Delta G, F_2/F_1)$ with uncertainties on a 0.5-yr grid from `2014.5` to `2020.5` (covering the full Gaia DR4 baseline), derived strictly from external ground speckle/AO measurements + Keplerian orbital motion uncertainty priors.
- [`ground_measurements_ledger.csv`](./ground_measurements_ledger.csv) — Every individual peer-reviewed VizieR ground measurement (exact epoch, filter/wavelength, sep, PA, raw/resolved quadrant, $\Delta m$, bibcode) for all 27 controls.
- [`negative_evidence_audit.csv`](./negative_evidence_audit.csv) & [`negative_evidence_summary.json`](./negative_evidence_summary.json) — Transparent accounting of all 289 Gaia DR4 matched systems at $G = 13.1\text{–}15.95$, including `PC08` (`FAIL_ONBOARD_GCLASS1`), 13 systems missing `has_epoch_image` in `gaiadr4.all_source_flags`, 73 excluded for `ipd_frac_odd_win > 10%`, 35 NIR-only pairs, 7 low-transit systems, and 7 CDN-verified systems left unfetched to respect the network cap.
- [`data/`](./data/) — 27 ZSTD-compressed Gaia DR4 `EPOCH_IMAGE` VOParquet files (`pc01_*.parquet` .. `pc27_*.parquet`) + `epoch_image_voparquet_schema.xml`.
- [`provenance.json`](./provenance.json), [`parsed_summary.json`](./parsed_summary.json), [`citations.bib`](./citations.bib), [`citations.json`](./citations.json), [`SHA256SUMS.txt`](./SHA256SUMS.txt), [`SIGNED_RECEIPT.json`](./SIGNED_RECEIPT.json).

## 5. Methodology Notes for Downstream PSF Modeling
1. **Optical-to-$\Delta G$ transformation**:
   - Where dual-band optical speckle/HST bands bracket $\lambda_{G,\rm eff}(BP-RP)$ (e.g., 562/832 nm, 692/880 nm, HST F555W/F775W), $\Delta G$ is interpolated linearly in $\log\lambda$.
   - For single-band optical contrasts (`562`, `692/700`, `Robo-AO i' 754 nm`, `SOAR I 824/879 nm`, `832/880 nm`), main-sequence colour-contrast scaling ($\times 0.88$, $\times 1.00$, $\times 1.10$, $\times 1.18$ respectively) is applied with conservative systematic uncertainty added in quadrature. Both raw optical $\Delta m$ and estimated $\Delta G$ are reported.
2. **Time-dependent binary geometry & orbital motion**:
   - Multi-epoch pairs with physical velocities consistent with Keplerian bounds use weighted Cartesian linear fits $(\Delta\alpha^*(t), \Delta\delta(t))$; short-period ($P_{\rm est} < 15$ yr) nearby M dwarfs (`PC03`, `PC10`, `PC19`) are tight near their 2019.5–2020.8 SOAR epochs and flagged `ORBITAL_PHASE_LARGE_EXTRAP` when extrapolated to early Gaia epochs (`2014.5–2017.0`).
   - Single-epoch or quasi-static pairs propagate Keplerian circular RMS angular velocity uncertainty $\dot{\alpha}_{\rm rms} = (2\pi\rho/P_{\rm est})/\sqrt{2}$ in quadrature with measurement uncertainty.
   - Known 180° speckle quadrant flip in Colton+ (2021) for `PC14` (`KOI-190`, 2013.73) was resolved using Keck/NIRC2 (2015.56) and documented in `ground_measurements_ledger.csv`. Potential 180° speckle ambiguity is flagged per control (`pa_180_ambiguity`).
3. **Filtering `g_class == 2`**:
   - For the 4 controls with minor non-`g_class=2` transits (`PC07`, `PC19`, `PC24`, `PC26`), filter rows on `g_class == 2` and standard `ccd_acq_flags`/`ccd_proc_flags` masks (as in `./cal211/parse_validate_controls.py`). Exclude `PC08` from `g_class = 2` analyses (retained strictly as transparent negative evidence).

## 6. Resource Audit
- **Total ESA CDN network**: `1.596 GB` (plus `< 15 MB` VizieR/Gaia TAP static catalog queries; strictly `< 2.5 GB` total).
- **Persistent `./cal211` disk usage**: `~8 MB` (strictly `< 150 MB`).
- **Peak RSS**: `221.2 MB` during CDN fetch, `71.7 MB` during validation (strictly `<= 1.2 GiB`).
- **Free disk at completion**: `> 14.3 GiB` (strictly `>= 13.5 GiB`).
