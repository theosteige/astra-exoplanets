# Test of late TESS images on stars lacking two-minute photometry

**None of the 76 dimming and 156 brightening forecasts passed.** The 21 dimming forecasts with at least two eligible cycles and expected signal-to-noise of five or more had a maximum calibrated score of 1.84. The other cases have lower sensitivity or too few cycles. A failure does not exclude a habitable-zone planet on that sightline.

## What was held out

The [allocation](ALLOCATION.md) assigned early TGLC data for 14,718 science directions. The [decision rules](validation/PLAN.md), complete roster of 220 later visits, signs and 2,048 prediction samples per clock were sealed in commit `97244e791b4be6b0e0fd2745691bab33ccd86635`. The [digest](validation/lock.sha256) binds the lock and 480 inputs. Four archive requests initially returned HTTP 303 without pixel data. A [transport-only change](validation/transport.json) permitted the specific public staging URL and was committed before the first cutout. The first successful request began at 10:06:36 UTC on December 14, 2026. The last extraction finished at 10:24:00 UTC.

The 265 distinct earlier star-sector pairs on the 60 selected stars share none of the 220 later pairs. The [receipts](validation/result/receipts.json) account for all 220 across 48 sectors spanning S56–110, with 2,614,645 time samples and 2,458,219 finite quality-zero samples before extraction cuts. Each entry includes the original download digest, hashes of physical arrays and WCS, and the calibrated product digest. A rebuilt ZIP can have a different file timestamp. Compare the physical hashes and do not silently replace a discrepant product.

## What recurred

| Direction | Forecasts | Stars | ≥2 eligible cycles | Expected ≥5 with ≥2 cycles | Score ≥3 with ≥2 cycles | All rules |
|---|---:|---:|---:|---:|---:|---:|
| Dimming | 76 | 25 | 67 | 21 | 2 | 0 |
| Brightening | 156 | 36 | 132 | 2 | 4 | 0 |

Several periods use the same early events. One star contributes both signs. The two groups differ in expected precision and period coverage. These counts alone cannot estimate an astrophysical false-positive probability.

The largest dimming score was 5.95 for TIC 11518132 at 32.7183 d. Its three event amplitudes in units of predicted depth were −0.245, +3.319 and +0.681. The score after removing the largest contribution was 1.09. The off-phase tail fraction was 0.0276 before accounting for other forecasts. The event consistency probability was 4.6 × 10⁻¹². The S97 variation persists past the nominal 5.1 h window, which weakens a transit interpretation.

TIC 101916338 at 39.0489 d had a brightening score of 7.68. The score fell to −0.17 after removing the largest contribution and reversed to −1.48 with the small aperture. In the S110 event, sky background rose rapidly while the fitted and aperture fluxes moved in opposite directions. That pattern warrants caution about background modeling. The [hourly windows](validation/result/extreme_windows.csv) are retrospective medians relative to the local 32-hour median. Stellar fluxes are in fractional units, motion in pixels, sky and raw aperture in count-rate units.

The full [scores](validation/result/scores.csv), [events](validation/result/events.csv) and [unrounded decisions](validation/result/test.json) preserve failures and missing coverage. No period, phase, error model or cut was changed after opening the images. The visits are now spent.

## Sensitivity

In the exploratory [coherent search](evidence/coherent), 643 of 832 trial systems supplied at least three events in two or more earlier sectors. Before final screening the search found 0 dimming and 0 brightening injections at 1 Earth radius, 1 and 1 at 1.6, 65 and 72 at 2.4, and 399 and 394 at 3.6. These signals were added after extraction. The survey has little discovery power for Earth-size planets in this population. The larger injections are controls only.

The separate [known-host test](validation/control_scores.json) recovered HATS-7 b at 9.41 with relative amplitude 0.99. TOI-5143 c scored 41.35 but the recovered amplitude was 0.76. K2-43 b and K2-124 b reached only 3.83 and 3.39. K2-332 b had one eligible event. K2-242 b had poor timing extrapolation. In [translated tests](validation/injection.csv.gz) on previously used data, 31 of 36 individual dimmings and 30 of 36 reverse-sign injections exceeded five when expected strength was at least six with two or more events. These checks quantify recovery on the calibration curves only.

## Verification

Run from the habitable-zone directory for an offline check of the sealed inputs, assignment, retrieval chronology and all ten decision criteria.

```sh
python3 -B src/frontier_postcheck.py
(cd frontier && shasum -a 256 -c audit.sha256)
```

With the calibrated archives in the working directory, the following commands also verify every cached product, reproduce the extreme windows and rerun all likelihoods. Both checks passed. The second scoring run asserted exact equality with both saved JSON records.

```sh
python3 -B src/frontier_postcheck.py --cached
python3 -B src/frontier_release.py score 595952e17d2776169c806143df9e43560b7434d9713351bef0f4c64b363e7fd0
```

The optional [staged archive client](../src/frontier_staged.py) uses the same lock digest as its sole argument to request missing cutouts. It is a network operation and is unnecessary for checking the stored decisions. The [training inventory](training.jsonl.gz) records the larger discovery cache. The remote package includes compact review tables and injection results. Individual calibrated files remain separate from this audit bundle.
