# Later TESS sectors did not recover a planet in the distant sample

All 26 forecasts failed. None of the twelve dimming signals reached 3 in calibrated signal-to-noise. All had weak detection power, so a missed prediction here cannot exclude planets generally. The analogous brightening search supplied more apparent detections than the targeted sign.

## Sample and independence

* The original [selection](PLAN.md) retained 197 of 204 directions after catalog screens. It assigned 4,791 visits to discovery, 2,496 to independent follow-up and 287 to exclusion. We tested 26 forecasts in 21 fields and did not inspect the balance of the reserved visits in this experiment.
* Early choices were exploratory, including cuts chosen after viewing 182 short fits of both signs. The tested family includes twelve dips on ten stars and fourteen brightenings on thirteen stars. Two stars contribute to both. These are correlated trials. Some forecasts, including one at 2.56 Earth radii, were explicitly diagnostic.
* The [forecast lock](prospective/lock.json) has SHA-256 `bf00d3546e04c6fbe7b7eb65114447018fbc1c0cda5bff858884d32fa069c741`. Private commit `e269dc96941d2477588f91cf30f1cadb1115b580` preceded the first later-sector requests. Four redirect responses were rejected before receiving any observations. The [transport record](prospective/transport.json) fixed the allowed delivery mechanism in `fdf6e63f8670a3dfa0562203236b78e3c0802b9c` before any follow-up measurement. Forecasts, apertures and [rules](prospective/PLAN.md) did not change.
* All 276 requested later visits were reduced, from 2026-12-14 12:49:42 to 13:09:10 UTC, with a pause at the storage margin. Of 3,096,816 samples, 3,039,278 had zero quality flags. There were no shared discovery and follow-up visits. All 26 forecasts had at least two eligible events. The twelve dimming forecasts had 74 event windows in total, counting all hypotheses.

## Controls and power

The discovery search recovered all [seven reference planets](explore/controls.csv), six at rank one. In a separate set of [discovery injections](explore/inject.csv.gz), neither sign recovered any of 50 injected clocks at 1.50 Earth radii. At 2.25 Earth radii, 15/50 injected dips and 11/50 brightenings recovered the clock. These rates refer only to the sampled stars and clocks. The later-sector statistic was also checked on known systems and on shifted, signed injections before opening the target windows. See [reference measurements](prospective/controls.json) and [injection tests](prospective/injection.csv.gz). The forecast signal-to-noise for the dips ranged from 1.49 to 3.49 against a minimum of 5. The decision rule also required event deletion, alternate extractions, predictive likelihood, depth agreement and a phase-tail cutoff retaining the earlier factor of 232.

## Measured outcomes

| TIC | Period in days | Sign tested | Windows | Calibrated signed score | Predictive log gain |
|---|---:|---|---:|---:|---:|
| 441717644 | 30.759 | Dip | 10 | −1.73 | −8.66 |
| 306508608 | 39.931 | Dip | 8 | +0.03 | −1.57 |
| 376880903 | 87.225 | Dip | 3 | +2.00 | +2.03 |
| 339770659 | 71.208 | Brightening | 6 | +3.29 | +5.49 |
| 233605950 | 107.428 | Dip | 3 | −23.56 | −15.11 |

The highest positive dip score, on TIC 376880903, has uncorrected empirical phase-tail probability 0.0612 and drops to 1.38 on the worst event deletion. The largest brightening drops to 1.66. None meet the required threshold of 2 after deletion. The complete [scores](prospective/result/scores.csv), [event windows](prospective/result/events.csv), [retrieval receipts](prospective/result/receipts.json) and [per-method results](prospective/result/test.json) are retained.

For TIC 306508608, an early 0.55415-day modulation aligns near 72 cycles per proposed orbit. Fitting two harmonics reduced the discovery statistic. Independent [static checks](../../bibfar3/report.md) also flag higher published temperatures and possible unresolved blending for TIC 441717644. The separate TIC 32034254 citizen-science glitch tag is a target-level warning only. The timing was withheld, so coincidence with the proposed period is unestablished. Bibliographic timeouts remain gaps.

## Why one extreme signed score is unreliable

At the predicted sector 78 center for TIC 233605950, BTJD 3435.343905, the primary event alone scored −35.52 with a local linear baseline. In that same 39.6-hour window the residuals tracked all three comparison profiles (correlations 0.957–0.979), pointing in the two axes (−0.910 and +0.936) and one sky gradient (+0.940). The center is in a strongly curved common trend. A quadratic fit gives +5.18 for that single event and +2.02 for the whole forecast. This is strong evidence of systematic contamination. The frozen primary result and the failure stand. The [post-test reconstruction](prospective/result/pointing_78.csv) uses exactly the same 512-draw subsample and signed calibration as the decision statistic. It does not add a test. The initial diagnostic using all 2,048 samples gave −37.48 and failed its agreement assertion before writing any result.

## Reproduction

From the campaign root, `python -B src/beyond_check.py` verifies the archived decisions and separation. With the local reduced files, add `--cached` and run `python -B src/beyond_background.py` to verify the common trend. Running `python -B src/far_release.py score bf00d3546e04c6fbe7b7eb65114447018fbc1c0cda5bff858884d32fa069c741` twice reproduced the same per-trial results. The transport fallback is in [far_delivery.py](../../src/far_delivery.py). These tests give no independent detection, mass, or statistical validation.

