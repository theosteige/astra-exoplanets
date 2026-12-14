# Pre-Retrieval Blind Positive Control Protocol

- **Created (UTC)**: `2026-12-14T12:16:03Z`
- **Target**: `WASP-43 b` (`Gaia DR3 3767805209112436736`, `G = 11.907`, `sep = 37.58 deg` from EPIC 211904757)
- **Instrument / Filter / Site**: LCO 1m Sinistro `fa19` on `coj1m011` (`coj`), `ip` band (`RLEVEL=91`, public archive; 30 s full-frame baseline visits, 20 s central-2k burst exposures — linear ratio cancels exposure time)
- **Prior Training-Only QA Note**: An initial `WASP-52 b` (`fa04`/`ip`/90 s) protocol was aborted during Stage 2 training-only QA (0 closed frames fetched; see `receipts/aborted_wasp52_qa.json`) after detecting hard CCD saturation (`BPM == 2`, 147–152 kADU) in 12/15 training frames.
- **Design**: Strict multi-night positive control calibrating single-burst (5 consecutive in-transit exposures centered on predicted midpoint on `2023-01-27`) depth recovery against 6 independent out-of-transit baseline nights (`2022-12-01, 2022-12-10, 2022-12-12, 2022-12-17, 2022-12-24, 2022-12-26`, 12 frames total, all `|dt| > 90 min`). All remaining frames (same-night wings/ingress and any frame with `|dt| <= 90 min`) are excluded and never retrieved.

## Blinding & Two-Stage Cryptographic Seal

1. **Stage 1 (Pre-Retrieval Seal — this manifest)**: Freeze target selection, Gaia DR3 comparison/audit star roster (`positions.csv`: 1 science + 28 fit + 11 audit), neighbor catalog (`field.csv`: 1568 sources with `G < 20.5`), frame allocation (`frame_ids.json`, `frames.csv`), and transit depth prediction (`prediction.json`) with SHA256 BEFORE downloading any science pixels.
2. **Stage 2 (Training Calibration & Pre-Unblind Seal)**: Retrieve ONLY the 13 `train` stamps (73x73 pixels around predeclared coordinates; full FITS never stored on disk). Verify unsaturated linear pixel counts (`BPM == 0`, `sat_frac < 0.75`), calibrate circular aperture photometry (primary 20 pix; robustness triplet 18, 20, 22 pix; neighbor-masked clipped sky annulus 25–35 pix), robust multi-star differential calibration, visit-blocked error estimator, symmetric dim/brighten injection recovery, and leave-one-visit-out / leave-one-star-out / audit-star null controls. Seal the frozen algorithm and parameters in `protocol/pre_unblind_lock.json` + `.sha256`.
3. **Stage 3 (Single-Pass Unblind)**: Only after Stage 2 lock verification, retrieve the 5 held-out `closed` in-transit stamps and run the frozen pipeline unmodified to measure the transit depth and compare against `prediction.json`.

## Guardrails & Constraints

- No signed URLs, tokens, or local filesystem paths persisted anywhere under `lcopos/`.
- Only target + predeclared comparison stamps retained on disk (`< 65 MB` total; cumulative transfer `<= 1.45 GB`; pace `<= 0.65 req/s`; peak RSS `< 0.85 GB`).
- Positive control calibration only; no planet validation or candidate claim.
