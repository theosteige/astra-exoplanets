# Campaign 16 family of three K2 timing forecasts

## Independence and scope

This is a precommitted test of three selected clocks from a [C5 and C18 exploratory study](../../README.md). Exactly three EPIC identifiers, one period each, are eligible. No other Campaign 16 target, no TESS or ground data, no pixels and no radial velocities are authorized by this protocol. The original K2 split assigns C5 and C18 to discovery and C16 to testing. The [overlap checks](../../../../../design/coherent/checks.csv) on the parent roster remain in effect. Each target needs separate literature clearance and a verified remote timestamp before its designated Campaign 16 products may be retrieved. No replacements are allowed.

An investigator doing public alias checks encountered a published stellar rotation value for EPIC 211908826 in Campaign 16. That value was withheld from the forecast author. The investigator reported no C16 target flux, transit timing or candidate ephemeris from the snippet. The communicated C5 and C18 rotation periods were 12.47 and 13.36 d. EPIC 211934092 is also known as AD 3413, a roughly 1.03 d variable. No literature rotation value enters the timing model or decision rule. Unrelated C16 stars were previously opened, including earlier registered tests. Their outcomes inform context and the need for caution. No such observation enters the fits for these three hosts.

## Forecast convention

Time is BKJD, BJD TDB minus 2454833. At cycle j calculate epoch + j × period for each [joint timing draw](../parameter_summary.csv). The five quantities are epoch in BKJD, period in days, first-to-fourth-contact duration in days, fractional ingress duration and flat-bottom depth in ppm as seen in the aperture. The epoch may correspond to an event within the first campaign, with negative cycle indices for earlier events. Finite exposures are 0.02043348 d long. No timing, width or angle search is allowed during testing. A clock's timing intervals are conditional on a selected topology, independent linear ephemeris and data reduction. Their uncertainty excludes unknown transit timing changes, mistaken cycle counts and systematic detector errors.

| EPIC | Cycle | Median BKJD | 95% interval | Timing standard deviation |
|---|---:|---:|---:|---:|
| 211423671 | 26 | 3271.923492 | 3271.905109–3271.936183 | 10.45 min |
| 211423671 | 27 | 3307.512487 | 3307.493547–3307.525658 | 10.84 min |
| 211908826 | 19 | 3267.727716 | 3267.700533–3267.750950 | 17.75 min |
| 211908826 | 20 | 3316.995956 | 3316.967094–3317.020431 | 18.74 min |
| 211934092 | 26 | 3265.691946 | 3265.657587–3265.765624 | 41.03 min |
| 211934092 | 27 | 3301.200646 | 3301.165133–3301.277032 | 42.57 min |
| 211934092 | 28 | 3336.709313 | 3336.672771–3336.788508 | 44.12 min |

Use the [forecast generator](../../../../../fold_family.py) on FCOR samples with zero SAP and FCOR quality. The discovery trapezoid is centered within 0.62 trial durations of each outermost included event. Log duration is uniform between 0.56 and 1.68 times the trial duration and ingress duration is uniform from 0.035 to 0.35 of the total duration. The nonnegative common depth has half-normal scale 5,000 ppm. A scrambled Sobol grid has 65,536 proposals. Effective support is about 2,164, 4,381 and 1,143 draws in target order. Use 2,048 resampled draws for each local likelihood. The [other reductions](../times.csv) offer diagnostics only.

## Tests

The raw endpoints in the registration are the EVEREST first table, MAST long-cadence light curve and K2SFF default aperture. Equivalent MAST routes are permitted. Match timestamps within 0.0001 d. Require zero SAP and FCOR quality and valid flux in the tested reduction. Preserve source URLs, retrieval times and byte digests. A single verdict is written before any individual event is inspected. A release applies only to the named member, and the same denominator of three trials is used even if any other member cannot be tested.

Use the [locked decision function](../../../../../fold_family_score.py). Evaluate signed phase scores both for dips and for brightenings. The [translation calculation](../../../../../heldout.py) uses every eighth joint draw and a comparison distribution from shifting the entire template on the same data. The local model uses unsmoothed values, a separate line within 3.65 median durations or 0.16 d on each side, whichever is larger, and an exponential covariance component estimated from out-of-transit scatter. Repeat with a quadratic, with local offsets across pointing corrections near each center and with a 1.15 cadence buffer around correction times or gaps.

A covered event requires at least two supporting samples and integrated template area of at least 40% of a full-duration box. An event is sensitive if also expected to yield at least 1.35 root-mean-square local signal-to-noise. Require two sensitive FCOR events and two covered events in each additional reduction. If any is missing the outcome is insufficient coverage. A covered third event, when available, enters the depth and likelihood calculations. Uncovered windows contribute no likelihood preference.

For positive depth vector h, measured fractional light variation y in ppm and projected precision K, the forecast log ratio against flat is −hᵀKy − hᵀKh / 2. Include a 10% chance of zero information by mixing each ratio with 0.1 times unity. Multiply across covered windows at a shared parameter draw and average over draws. Repeat for the opposite sign. The photometric reductions share photons. Never multiply across reductions.

## Decision and multiple trials

1. Multiply each translated rank by three, capped at one. Require an adjusted FCOR rank no larger than 0.0025 and a corrected dimming score of at least 4.30 that exceeds the brightening score. Require FCOR depth between 0.35 and 1.80 of the prediction, two sensitive windows with individual scores of at least 1.50, no covered window at or below −1.50 and reduced depth inconsistency at most 5. Require a total FCOR predictive log ratio of at least 2, greater than the opposite sign, and positive ratios with step and quadratic baselines.
2. Both alternate reductions must show positive scores favoring dips. At least one must reach 2.50, rank at most 0.025, measured depth strictly between 0.20 and 2 times predicted, two local scores above 0.35 and none at or below −1.50. The guard buffer is diagnostic. No PDC or K2SFF statistic can stand in for failure of FCOR.
3. With sufficient coverage all criteria are required for recovery. Otherwise record a miss. The Bonferroni factor addresses this prospective family of three targets only. Correlated translations, stellar activity and the earlier discovery selections preclude interpreting a translated rank as a global false-alarm probability. Even a recovery alone does not validate a planet.

The [signed C5 injections](../injection_tests.csv) use nine translations per host after discarding the original candidate and intervening phases. At the predicted depths 4, 3 and 5 dimmings passed for the three hosts respectively. Four placements in total lacked coverage and eleven dimmings missed. No brightening or unmodified control passed. The tests are dependent and occur after upstream reductions. These counts do not establish detection completeness.

## Reproduction

Use the K2 project environment from the K2 root, one CPU thread and Python assertions enabled. Set SEAL to the independently confirmed digest. Existing outputs are checked for byte identity. For the optional original data restoration use the following commands.

```sh
python fold_family_register.py --verify "$SEAL"
python fold_family_register.py --restore "$SEAL"
python fold_aperture.py
python fold_rotation.py
python fold_stability.py
python fold_geometry.py
python fold_family.py
python fold_family_score.py
python fold_family_register.py --verify "$SEAL"
```

The registered forecasts and their original inputs cannot be overwritten by rerunning the registration. After a separate release, use `python fold_family_test.py "$SEAL" "$EPIC" --retrieve` for an individual released member. Use the same command without `--retrieve` to replay from its local data with networking disabled. The result is compared to the archived decision and source digests.
