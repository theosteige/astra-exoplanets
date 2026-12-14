# Discovery reanalysis of separated K2 sky groups

**No signal passed the registered dimming search.** All 22 primary stars provided enough clean discovery measurements to be searched. No return campaign, external observation, or new pixel value was used. The [protocol](../../design/compacts/PROTOCOL.md) excludes further tests on the other members of these groups. K2SFF and EVEREST measured the same exposures. Their agreement can identify sensitivity to a reduction but cannot validate a candidate.

## Provenance and diagnostics

The [registration](../../design/compacts/registration.json) and 365 dependencies were verified in private commit `3dd15aa65794d229787d37f7428e399d677c013d` before the [authorized run](authorization.json) began on 2026-12-14 at 11:47:35 UTC. A [last Kepler field check](remnant.json) was also clear, with a minimum distance of 294,186 arcseconds. All 20 newly fetched and two locally available discovery mission products were projected into time and detector status only. The projections finished at 11:48:25 UTC. [Receipts](status/) store source hashes and exact projected arrays. The three published control stars use previously examined C5 measurements.

Of 74,591 matched science cadences, 74,443 passed the basic mask, 72,963 passed the search mask and 72,039 passed the strict stress mask. The mission timeline showed 1,653 optimal-aperture rolling-band marks. Of those, 1,483 occurred in matched pairs and were missing from the FCOR status column. Overlap with a basic veto is possible. [Status vectors](status.csv) report the counts per target. The registered screening also excludes any template touching a flagged contact on the full timeline, even when a cadence was absent from the paired series.

## Blind search and positive controls

For science targets alone the [search grid](grid.csv.gz) contains 492,370 period entries over the trial durations. Of 717,543,297 phase or pair attempts, 387,674,102 met the kernel eligibility rules. Neighboring trials share cadences, so these counts cannot be treated as independent statistical tests.

| Direction | Retained clocks | Diagnosed clocks | Stars diagnosed | Broad screen | Timing and profile | Both |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dimming | 457 | 107 | 19 | 0 | 74 | 0 |
| Brightening | 528 | 132 | 22 | 33 | 49 | 10 |

The [full clock table](tests.csv.gz) retains stronger brightenings alongside all misses. The sign asymmetry cautions against interpreting an extreme value as a Gaussian false-alarm probability. Three of four [known planets](controls.csv) ranked first among recovered dimmings, reaching the required three in the top six. K2-117 c ranked eleventh. All four passed the fixed-clock profile check for dimming and all four failed the corresponding brightening test.

| Injected radius in Earth units | Dim, ranked | Dim, full | Bright, ranked | Bright, full |
| --- | ---: | ---: | ---: | ---: |
| 1.0 | 5 | 2 | 2 | 2 |
| 1.6 | 11 | 9 | 9 | 8 |
| 2.5 | 14 | 10 | 14 | 11 |

Each cell gives recoveries from 22 injections, including inadequate coverage. Only 14 per radius and sign had three or more clean events. The [individual injections](injections.csv) use one assigned geometry per star. The [totals](injection_totals.csv) describe this sample and cadence mask. They cannot establish survey completeness or a population upper limit. The preflight failure of six synthetic injections in a marginal three-event geometry remains in the registration.

## Descriptive checks after the formal miss

The strongest dimming in the [combined ranking](context/margin.csv) was EPIC 212596094 at period 17.04802746 d, epoch 2390.90230886 BKJD (BJD TDB minus 2454833) and duration 0.06041 d. The combined score was 4.895, below 5.15. The original protected depth was 1,745 ± 322 ppm. Four signed local scores were 2.14, 2.94, 3.13 and 4.21 for the separate profile test. The summed profile score was 6.21 and remained 5.46 after deleting each event’s central cadence. Both reductions favored a dimming, with scores 5.37 and 3.84. The most restrictive stable-pointing selection left just one contributing event. [Coincidence diagnostics](context/neighbors.csv.gz) found no other clock meeting the signed coincidence rule at the three inspected centers. This limited check uses selected trials and cannot exclude common systematics. Twenty of 21 other stars had a stronger brightening. The catalog radius and flux proxies are 1.11 Earth radii and 0.94 times Earth irradiation, without dilution correction.

The largest combined dimming on EPIC 212790999 has period 12.63638 d outside the nominal optimistic interval. The first-ranked search period of 21.7279 d lies in the nominal conservative interval but also fell below threshold with combined score 4.61. The brightening versus dimming comparison on EPIC 212627348 is especially adverse. Its large profile statistic favored asymmetric pulses over a transit, with a log likelihood ratio below −646.

### Geometric sensitivity only

The [projection](context/ephemerides.csv.gz) uses nominal campaign date bounds, a one-day edge exclusion, and a linear timing covariance model. Each discovery event has a timing uncertainty in quadrature from a floor of the larger of 0.16 cadence or 0.028 duration and an approximate noise term equal to the square root of half the cadence times the duration divided by its expected score. These calculations ignore aliases, selection bias, transit timing variations and shared calibration errors. No actual dates, quality flags or measurements from withheld campaigns entered these checks.

For the two C6 examples above, the [nominal geometry](context/nominal.csv) gives three interior event centers each. The [power calculations](context/power.csv) extrapolate the C6 protected per-event noise to equal-information events with Gaussian errors. They integrate the offset and residual slope covariance, using a 13.5% ingress trapezoid averaged over a full exposure. A common time-shift grid spans at least ±3.5 standard deviations at a step no larger than 0.9 cadence or one third of a duration. Each calculation uses the closest shift. The additional 30-group sensitivity check covers both signs, with 1% divided over all 60 signed groups and every time shift. Smaller and larger exploratory family scales are recorded separately.

For EPIC 212596094 the three central predictions have approximate one-sigma errors of 0.174 to 0.180 d. At 69 shifts the nominal threshold is 4.572. The estimated probability of the nearest template crossing that threshold is 49.3% at the full discovery depth with all three events, 19.8% if one is lost, and 8.4% or 2.5% respectively at 70% depth. The analogous values on EPIC 212790999 are 48.3% and 19.2% at full depth. These are conditional planning figures. Neither the true duty cycle nor the probability of satisfying morphology, empirical-noise and detector vetoes is measured. The two clocks remain exploratory formal misses. No new observation has been authorized by these calculations.

## Reproduction

From the K2 root, follow the [discovery protocol](../../design/compacts/PROTOCOL.md) for the exact input files and environment. An immediate second offline pass over the same inputs reproduced the registered score tables byte for byte. Then run the following commands for the tabular audits and post-search projections.

```sh
python compacts_context.py
python compacts_geometry.py
python compacts_report.py --seal
```

The [digest ledger](sha256.json) covers the result files, supplementary scripts and original registration and seal. The late spatial audit uses the preserved field summary. It does not authorize any observations.
