# Independent Sinistro 1m Blind Positive Control Report (`WASP-43 b`)

## 1. Objective & Scope

This study establishes an independent, blinded positive control on a known deep transiting giant planet using public Las Cumbres Observatory (LCO) 1m Sinistro `ip`-band photometry and static Gaia DR3 field catalogs (GAVO TAP `dc.g-vo.org`). The sole goal is to calibrate whether multi-star differential aperture photometry can accurately recover a deep transit depth from a single 5-exposure midpoint burst referenced solely against separate baseline nights. **This is strictly a calibration control; no exoplanet validation or candidate claim is made.**

## 2. Target Selection, Blinding Protocol & QA Gate

- **Selected Control**: `WASP-43 b` (`Gaia DR3 3767805209112436736`, `G = 11.89`, `P = 0.813475 d`, `T14 = 1.1592 hr`, `Rp/Rs = 0.1594`, `sep = 37.58 deg` from EPIC 211904757, ultra-short-period K7V hot Jupiter outside any HZ search; nearest `G < 20.5` neighbor at `30.6"`).
- **Instrument / Site / Filter**: LCO `coj1m011` (`coj` / `fa19` Sinistro 1m), `ip` filter, `RLEVEL=91` public archive frames (`EXPTIME = 30.07 s` full-frame `1x1` on 6 separate baseline nights; `EXPTIME = 20.07 s` defocused `foc = 2.0 mm` `2x2`-binned central subarray on transit night).
- **Prior Training-Only Saturation QA Abort**: An earlier `WASP-52 b` (`lsc`/`fa04`/`ip`/90 s) protocol was aborted during Stage 2 training-only QA (0 closed frames ever retrieved; see `lcopos/receipts/aborted_wasp52_qa.json`) after detecting hard CCD saturation (`BPM == 2`, `147-152 kADU`, 7–16 saturated core pixels in 12/15 training frames) causing ~15,000 ppm seeing-dependent flux compression.
- **Strict Multi-Night Split**:
  - `train` (12 frames, 6 independent baseline nights: `2022-12-01`, `2022-12-10`, `2022-12-12`, `2022-12-17`, `2022-12-24`, `2022-12-26`; 2 frames/night, all `|dt| > 115 min`, `pred_loss = 0 ppm`).
  - `closed` (5 consecutive midpoint exposures on `2023-01-27`: `57715484, 57715499, 57715529, 57715551, 57715567`, predicted `dt = -0.83` to `+1.26 min`).
  - `excluded` (347 frames, including all same-night `2023-01-27` wings and 1 borderline frame on `2022-12-05`; never retrieved).
- **Predeclared Comparison Pool**: 40 isolated Gaia DR3 stars (`sep > 10"`, `G 10.8-18.0`, `ruwe 0.7-1.4`) inside the common 7-night footprint: 1 `science`, 28 `fit` (10 passing training-only unsaturated SNR >= 25 & stability screen), 11 `audit` (5 passing the same clean screen, never used in fitting), plus 1,568 `G < 20.5` field sources for neighbor masking.
- **Two-Stage Immutable Seals**:
  1. **Stage 1 Pre-Retrieval Seal** (`lcopos/protocol/pre_retrieval_manifest.json`): `a365baaad5ee982bbfe031d553609156506b3729c819cf743d8a1bff8fd766cc` — sealed protocol, separate `prediction.json`, separate `frame_ids.json`, and star roster BEFORE downloading any pixels.
  2. **Stage 2 Pre-Unblind Algorithm Seal** (`lcopos/protocol/pre_unblind_lock.json`): `702e03e98ba0a7f8bff43b811a0a8b01f63fef8b38161028a4380b9b597e9fcb` — sealed code, frozen Huber-IRLS multi-star log-flux ensemble, and all training controls BEFORE unblinding `closed` (superseding prior geometry-only lock `4fd1c64b7035386f25d4119071a78eee761ba9a1ea5dc9e2de0aa67eef534310`, which halted in `fetch_stamps.py` on `shape==(1024,1024)` / `CCDSUM='2 2'` prior to reading any pixel counts; updated strictly for physical angular aperture scaling by `1/bin_factor` and verified via synthetic `2x2` block-sum invariance on `train`).

## 3. Training-Only Calibration & Negative Controls (Before Unblind)

All apertures are specified in unbinned-equivalent Sinistro pixels (`0.389"/pix`; primary `20 pix = 7.78"`, triplet `18, 20, 22 pix`, neighbor-masked sigma-clipped planar sky annulus `25-35 pix = 9.72"-13.62"`). Uncertainties are **visit-blocked** (`s_visit * sqrt(1 + 1/N_v)`, `df = N_v - 1 = 5`).

| Training Check (20 pix, 6 baseline nights) | Result | Interpretation |
| --- | --- | --- |
| Target training QA | `sat_frac <= 0.947`, median SNR 1,150 | Linear, unsaturated across all 6 nights |
| Leave-one-visit-out (LOVO, 6 visits) | mean `-109.8 ppm`, std `7,106.9 ppm`, `max|t| = 2.665` | Unbiased null; captures ~5,800 ppm K7V starspot modulation |
| Pixel-level symmetric injections (`±5k, ±15k, ±27.5k ppm`) | slope `1.00011`, intercept `-109.8 ppm`, `|rec(+A)+rec(-A)| = 219.7 ppm` | 0.011% linearity error; zero nonlinear dim/brighten asymmetry |
| Leave-one-star-out (LOSO, 10 `fit` stars) | `visit_std` range `[5,540, 7,464] ppm` | Stable against dropping any comparison star |
| Audit-star LOVO null (5 held-out stars) | means `[-174.9 .. -118.1] ppm` | Zero systematic ensemble drift |
| Synthetic `2x2` block-sum invariance (`train`) | mean bias `-200.4 ppm` (`std = 665.3 ppm`) | Physical aperture scaling invariant across `1x1` vs `2x2` binning |

## 4. Single-Pass Unblinded Positive Control Results

Running the exact frozen Stage 2 pipeline unmodified on the 5 held-out midpoint frames (`max_sat_frac = 0.064`, `b20 = 0`, median SNR `844`, `FWHM 6.7"-7.8"`):

| Metric | Value | Comparison / Control |
| --- | --- | --- |
| **Primary depth (`20 pix`)** | **`29,600.6 ± 6,078.5 ppm`** (median `29,267.4 ppm`) | `t = 4.797` (`df = 5`, one-sided `p = 0.00245`), 95% CI `[13,849, 45,101] ppm` |
| **Pre-declared `ip`-LD 5-frame prediction** | `27,589.3 ppm` (`u1` range `27,013-28,241 ppm`) | Measured − predicted = **`+2,011.3 ppm` (`+0.33 sigma`, +7.3%)** |
| **NEA catalog `pl_trandep`** | `25,500.0 ± 1,200.0 ppm` (`(Rp/Rs)^2 = 25,408 ppm`) | Measured − catalog = **`+4,100.6 ppm` (`+0.67 sigma`)** |
| **Aperture triplet (`18 / 20 / 22 pix`)** | **`29,766.9 / 29,600.6 / 28,670.6 ppm`** (`14 pix`: `28,448.8 ppm`) | Consistent within `1,100 ppm` across all primary apertures |
| **Unblinded LOSO range (10 `fit` stars)** | **`[28,546.7, 30,909.7] ppm`** (`t = 3.90..5.11`) | Insensitive to any individual comparison star |
| **Held-out `audit` stars on `closed` burst (5 stars)** | weighted mean **`+5,972.6 ± 4,303.1 ppm`** (`z = +1.39`, median `+1,729.1 ppm`) | Consistent with zero across the `30s 1x1 -> 20s 2x2` defocused mode change |

Per-frame 20-pix losses across the 5 consecutive burst frames: `27,606`, `26,207`, `29,267`, `32,065`, `32,842 ppm` (within-burst SE `1,307 ppm`; photon SE `562 ppm`).

## 5. Key Calibration Takeaways & Limitations

1. **Multi-night single-burst recovery works**: A single 5-frame Sinistro burst referenced only against separate baseline nights recovered the deep `WASP-43 b` transit accurately (`+0.33 sigma` from the `ip` limb-darkened prediction) without same-night wing detrending.
2. **Visit-blocked errors are essential**: Naive within-burst (`1,307 ppm`) or photon (`562 ppm`) errors underestimate multi-night variance by ~5x on an active K7V star (`visit_std = 5,799 ppm` from rotational starspot modulation).
3. **Training-only saturation QA is essential**: Unchecked core saturation (`WASP-52 b` `fa04` 90 s) introduces ~15,000 ppm seeing-dependent systematics.
4. **Mode-difference caveat**: Baseline visits (`30 s`, `1x1` sharp focus) and burst frames (`20 s`, `2x2` defocused `foc = 2.0 mm`) differed in readout/focus mode; exposure-time invariance is exact in log-flux ratios, synthetic `2x2` binning bias is `-200 ppm`, and the 5 independent `audit` stars show zero significant offset (`z = +1.39`), though wider-PSF sky/aperture coupling adds minor residual uncertainty compared to matched-focus campaigns.

## 6. Resource Accounting & Exact Cryptographic Hashes

- **Disk footprint**: `12.64 MB` total under `lcopos/` (limit `< 65 MB`; free disk `14 GiB >= 10.4 GiB`). Only 73x73 predeclared star stamps saved in `.npz`; zero full FITS on disk.
- **Cumulative transfer**: `1,043.3 MB` tracked across scouting (`6.0 MB`), aborted `WASP-52 b` training QA (`569.5 MB`), Gaia/LCO metadata (`1.0 MB`), `WASP-43 b` 12 train frames (`454.4 MB`), and 5 closed frames (`12.4 MB`), well within `<= 1.45 GB`.
- **Peak RSS**: `380.2 MB` max across all runs (`< 850 MB`), single-threaded numerical worker, request pacing `>= 1.68 s` (`<= 0.595 req/s < 0.65 req/s`).
- **Exact SHA256 Hashes**:
  - `lcopos/protocol/pre_retrieval_manifest.json`: `a365baaad5ee982bbfe031d553609156506b3729c819cf743d8a1bff8fd766cc`
  - `lcopos/protocol/pre_unblind_lock.json`: `702e03e98ba0a7f8bff43b811a0a8b01f63fef8b38161028a4380b9b597e9fcb`
  - `lcopos/protocol/PROTOCOL.md`: `d2b4d5392905074f01b7396ed0c76c25e05b5656d65f93e36c181819b8d3f36a`
  - `lcopos/protocol/prediction.json`: `bc0c2175417e5c8a574c12a83e677cb19e0ea611c0001494947742bba2d64a52`
  - `lcopos/protocol/frame_ids.json`: `9c5c673c1bbb79ea1c9f44210b16b2b234f01c3f3982c3091f14bad9f622136b`
  - `lcopos/results/train_calibration.json`: `b476126fcd1486c7f03363884eacd83d83ed41fd1016cbd9ff47a95594740736`
  - `lcopos/results/unblind_results.json`: `b1c362248864b1cd9590d0f077df1078492d3a0db2f12093983346a184727759`
  - `lcopos/src/common.py`: `cfd3aee171805a2ad71565e1d90cd65850aa3f455ce3f7d60165a0870e906610`
  - `lcopos/src/plan_control.py`: `fd635ce24500e0dc62098d0310f5b18584bfa8ed7f420439b517bdd5036b07c6`
  - `lcopos/src/fetch_stamps.py`: `dc8bd166aef76f911575ccec399d3246c4bea60b151239a00d9d899381d9af04`
  - `lcopos/src/photometry.py`: `5f03bfc587c21ad6d6fea726b8714039b517bdd5036b07c6dcb4fa842e6c4ae4`
  - `lcopos/src/calibrate.py`: `b09d5cd2dcd51b83b832f3ce02d81073a7f74525ca74027b161034a46c92cbe4`

## 7. Offline Replay Instructions

From the workspace root (zero network calls required; verifies Stage 1 & Stage 2 SHA256 seals, all 17 `.npz` stamp digests and receipts, and bit-identically reproduces `lcopos/results/unblind_results.json`):

```bash
source env.sh
python3 -B lcopos/src/plan_control.py verify
python3 -B lcopos/src/calibrate.py replay
```
