# `rv_coord` Campaign Status

- **Status:** **COMPLETE** (Rigorous 7-Prong Multi-Archive Blind RV Campaign; **0 confirmed previously unreported HZ planets**; **1 underpowered open northern GP-CARMENES lead**, `LP 462-27` at `23.47 d`, requiring higher-precision follow-up; **3 instructive false-positive refutations**, `HD 225213`, `HD 165222`, `LP 816-60`).
- **Date (UTC):** 2026-12-13
- **Workspace Boundary:** Strictly self-contained under `./rv_coord/` (zero modifications outside `./rv_coord/`, zero git operations, zero TESS/K2 flux downloads, zero credentials/private data).
- **Disk Footprint:** `38 MB` total (`1.1 MB` portable Git-ready files in `scripts/`, `locks/`, `predictions/`, `reports/`, `STATUS.md`; `38 MB` raw caches in `data/` excluded via `rv_coord/.gitignore`). Free disk: ~19 GiB.

## 1. Audit of `./rv_neon/` & Systematic Bugs Fixed
1. **HARPS `km/s -> m/s` 1,000x unit bug** (`rv_neon/scripts/12_prong2_harps_discover_and_freeze.py`): sentinel rows (`99999` / `0.0`) inflated `np.std(rv_raw)` above `0.5` before clipping, skipping the `* 1000` conversion on 9+ stars (including `HD 85512`, `tau Cet`, `HD 69830`). Fixed by filtering `abs(drs_ccf_rvc) < 500`, `!= 0`, `drs_dvrms < 500` first and always scaling `(drs_ccf_rvc - med) * 1000.0`.
2. **ESPRESSO commissioning corruption (`rjd < 58390`)**: 1.6 km/s commissioning jumps on `HD 85512` inflated `rv_neon` ESPRESSO jitter to `49.99 m/s`. Fixed with `ESPRESSO_SCIENCE_MJD_MIN = 58390.0` + `>200 m/s` jump guard (`HD 85512` jitter dropped `49.99 -> 1.41 m/s`).
3. **Archive coverage & DACE anonymous-pool diagnosis**:
   - DACE `ESPRESSO19` ~94k blank-`target_name` rows are ~99.9% `has_rv == False` (proprietary/calibrations). Year-sliced `has_rv == True` extraction yielded `33,247` spectra (`194` coordinate clusters $\ge 8$ post-commissioning nights, ending ~Jan 2024).
   - Untruncated ESO Phase 3 `ObsCore` (`MAXREC=200000`, year-sliced) uncovered **`25,667` public ESPRESSO spectra through April 2026 (`336` clusters; `114` with $\ge 10$ post-2024 nights)** and **`100,943` public post-2017 HARPS spectra through Dec 2026 (`1,284` clusters)**.
   - Direct primary-header HTTP Range extraction from `dataportal.eso.org/dataportal_new/file/{dp_id}` (`Range: bytes=0-230399`) retrieves all ESPRESSO `ESO QC CCF RV/BJD/FWHM/BIS/CONTRAST/BERV` headers in memory with zero FITS saved and zero `archive.eso.org` TAP/DataLink timeouts.
   - Mapped independent northern precision RV archives: **HADES HARPS-N** (`J/A+A/664/A65`, 56 M dwarfs), **Tal-Or+2019 Keck/HIRES** (`J/MNRAS/484/L8`, 1,672 stars), **DACE HARPN** (43 stars, 5,425 spectra), **unsearched CLS M/K dwarfs** (124 bright northern stars absent from `$PREV`'s 557-star search & `rv_neon`), and **CADC SPIRou** metadata.

## 2. Summary of All 7 Blind Prongs (A–G)

| Prong | Discovery Pool (All Disjoint from `$PREV` 557) | Holdout / Confirmation Dataset | Stars | SHA-256 Seal (prefix) | Novel Leads Tested | Confirmed HZ Planets | Positive Controls Recovered |
|---|---|---|---:|---|---:|---:|---|
| **A** | Unsearched HARPS M/K (`harps.parquet`, unit-fixed) | DACE + ESO P3 ESPRESSO (2018–26) & DACE HARPS 2021–23 | 61 | `6d196994...` | 8 (12 tests) | 0 | `L 98-59 f` (`z_pb=+5.01, dlnL_pr=+6.50`); `HD 85512 b` (`z_pb=+2.35`) |
| **B** | Unsearched DACE + ESO P3 ESPRESSO M/K (Ep 1) | Strictly unretrieved ESPRESSO Ep 2 (thru Apr 2026) | 52 | `3f1888b7...` | 2 (2 tests) | 0 | `LHS 1140 b` (`z=+5.01, dlnL_pr=+21.27`); `TOI-700` (`z_pb=+4.13`) |
| **C** | CARMENES DR1 `celerite2` GP (87) + DACE HARPN Ep 1 (16) | Strictly unretrieved Tal-Or+19 & untouched CLS HIRES | 103 | `51292185...` | 3 (7 tests) | 0 (*1 open underpowered*) | `GJ 15 A b` (`z=+7.09` TalOr / `+10.27` CLS); `GJ 686 b` (`z=+3.70`) |
| **D** | HADES HARPS-N Northern M dwarfs Ep 1 (`J/A+A/664/A65`) | Strictly unretrieved HADES HARPS-N Ep 2 | 32 | `159079cd...` | 6 (6 tests) | 0 | **5/5**: `GJ 625 b`, `GJ 3998 c`, `GJ 3998 d`, `GJ 15 A b`, `GJ 686 b` |
| **E** | Remaining unsearched ESO P3 ESPRESSO 2018–26 M/K/G (Ep 1) | Strictly unretrieved ESPRESSO Ep 2 (untouched) | 31 | *(none — 0 clean)* | 0 | 0 | N/A (0 clean leads; Ep 2 left unretrieved) |
| **F** | Unsearched bright northern CLS M/K dwarfs Ep 1 | Strictly unread CLS Ep 2 + independent APF | 124 | `72f94b18...` | 11 (19 tests) | 0 (*`HD 165222` refuted by HARPS*) | `HD 95735 b` (`z=+7.30/+7.18`), `HD 219134 d` (`+11.10/+9.97`), `HD 156668 b` (`+8.61/+4.62`) |
| **G** | Virgin sub-m/s HARPS M/K dwarfs Ep 1 (`harps.parquet`) | Strictly unread HARPS Ep 2 + ESPRESSO/CLS/CARMENES audit | 72 | `768eaf25...` | 9 (9 tests) | 0 (*`HD 225213` & `LP 816-60` refuted*) | **5/5**: `Proxima b`, `Ross 128 b`, `GJ 273 b`, `Wolf 1061 c`, `GJ 667 C c` |
| **Total** | **7 Disjoint Prongs** | **Multi-instrument + Disjoint Temporal Epochs** | **475** | **6 SHA-256 Seals OK** | **39 leads (55 tests)** | **0 confirmed** | **22/29 positive-control tests (`z_pb>=3.5 & dlnL_pr>1`), 0/10 neg controls `z>=3`** |

## 3. Key Scientific Outcomes & Open Lead
- **Open Unconfirmed Northern Lead (`LP 462-27` / `J23216+172` / `GJ 4333`, `P = 23.47 d`, `3.48 M_earth`, Optimistic HZ):** Emerged cleanly in CARMENES DR1 after `celerite2` RotationTerm GP absorbed the `67.9 d` stellar rotation (`dlnL_GP = 10.80`, all 8 activity indices clean `min_p = 0.061`, half-split `cos(dphi) = +0.90`, 100% novel across NEA/ExoFOP/arXiv/Skydex/Exofinder). Blind Keck/HIRES holdouts (`Tal-Or+19 n=16`, `CLS n=23`) were noise-limited (`se_K = 2.55–3.71 m/s` vs `K_pred = 1.53 m/s`, `K_hold = +0.97` to `+1.59 m/s`). **Caution:** `23.47 d` lies near $P_{\rm rot}/3 \approx 24.9$ d (`P_rot_cat = 74.7 d`), so it must NOT be claimed as a planet without higher-precision follow-up (e.g., SPIRou LBL/APERO or MAROON-X/NEID/EXPRES).
- **Critical False-Positive Refutations (Why Multi-Instrument + Joint-GP Audits Are Essential):**
  1. **`HD 225213` (`GJ 1`, `P = 67.99 d`, `5.67 M_earth` CONS HZ):** Passed blind HARPS Ep 2 at `z = +4.24, GP = +6.53, det_z = +4.34` and showed positive projections in ESPRESSO (`z = +2.00`) and Tal-Or+19 (`z = +1.80`). Deep 3-instrument audit proved HARPS Ep 2 spanned only `73.9 d` (`1.08` rotation cycles directly adjacent to Ep 1), while full HARPS `ccf_contrast` (`p = 0.00002`, peak `59.0 d`), `ccf_fwhm` (`57.0 d`), `spectro_rhk` (`57.0 d`), ESPRESSO `ccf_fwhm` (`p = 0.0023`), and CLS (`60.8 d`) match Suárez Mascareño+2015's $P_{\rm rot} = 60.1 \pm 5.7$ d, and the 3-instrument joint `celerite2` GP crushed the signal to `dlnL_GP = +0.74`.
  2. **`HD 165222` (`GJ 701`, `P = 89.77 d`, `10.1 M_earth` CONS HZ):** Passed blind CLS Ep 2 (`z = +2.74, dlnL_pr = +3.22, z_pb = +3.35`) and aligned marginally in CARMENES (`z = +1.80`), but was decisively refuted by 152 nights of sub-m/s HARPS (`K = -0.42 ± 0.30 m/s, z = -1.38, dlnL_pr = -31.77, berv p = 0.0000`).
  3. **`LP 816-60` (`P = 31.65 d`, `4.56 M_earth` CONS HZ):** Passed blind HARPS Ep 2 (`z = +2.59`), but collapsed under Ep 2 GP (`+0.35`), lies near $P_{\rm rot}/2 = 67.6/2 = 33.8$ d, and was refuted by CARMENES DR1 (`n=36, K = -0.26 ± 0.59, z = -0.44, dlnL_pr = -5.18, GP = +0.04`).

## 4. Reproducibility & Key Files
- Verify all 6 SHA-256 seals & regenerate master summary: `source env.sh && python3 rv_coord/scripts/verify_all_seals.py`
- Full report: `rv_coord/reports/final_report.md`
- Master blind summary table: `rv_coord/reports/master_blind_summary.csv` & `rv_coord/reports/seal_manifest.csv`
- Disjoint pool lockfiles: `rv_coord/locks/prong{A,B,C2,D,E,F,G}_*.json`
- Cryptographic seals: `rv_coord/predictions/seal_prong{A,B,C,D,F,G}.{json,sha256}` & `frozen_predictions_prong*.json`
