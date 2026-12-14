# Repeated K2 survey, exploratory discovery results

The [registered protocol](../../design/deep/PROTOCOL.md) was verified at private commit `21fd70d2ae7a83fdcebd0db467995331bd3cb3bc` by 2026-12-14 10:56:01 UTC. The discovery run began at 10:56:09 UTC. It reused previous campaign data under the original split. All 144 pairs of K2SFF and EVEREST files passed the input inventory. The two reductions share photons. None of the 109 reserved campaigns or any TESS, ground-based, pixel or velocity data were used.

## Main results

No star clears a discovery or validation threshold from this pass alone. The search yielded 14 dimming periods on 10 stars and 160 brightening periods on 73 stars. The best dimming score of 5.76 is exceeded by brightening scores on 55 other stars. None of the dimmings reached 6, and 46 stars had brightenings at or above 6. Additional diagnosis requires a separate analysis.

| Control | Blind dimming rank | Blind brightening match | Score at public epoch |
|---|---:|---:|---:|
| K2-117 b | 1 | no | 39.87 |
| K2-117 c | 11 | no | 28.92 |
| K2-332 b | 1 | no | 11.67 |
| K2-95 b | 1 | no | 36.90 |

The rank-11 peak for K2-117 c identifies the known period but falls outside the six selected for follow-up. The table's last column is a fit at a supplied ephemeris. It differs from the search rating.

| Injected radius (Earth) | Trials per sign | At least 3 events | Ranked dimming | Screened dimming | Ranked brightening | Screened brightening |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 37 | 28 | 9 | 7 | 11 | 7 |
| 1.6 | 36 | 29 | 22 | 16 | 21 | 16 |
| 2.5 | 36 | 26 | 26 | 22 | 26 | 21 |

Zero injections recovered the opposite sign at the right ephemeris. The polarity-matched recovery is broadly similar across signs despite the unequal real tails. Recovery at the injection stage cannot measure upstream reductions, survey selection, or failure to validate. The high-score columns in `recovery.csv` are conditioned on fitted score at the actual injected epoch and should not be interpreted as prospective detection rates.

### Cases for further checks

EPIC 211401870 has a 19.91413-day fit with seven measured events, aggregate protected score 6.30 and nominal proxy 1.61 Earth radii. The 58-minute duration is only 44% of the central circular prediction. A single time sample can carry up to 77.5% of a single event's unweighted squared template. Other screened dimming periods on the same star are 16.57955, 16.56252 and 18.72506 days. Five brightenings also pass. EPIC 212005981 has a 19.20840-day fit with six events, protected score 5.83 and nominal proxy 1.07 Earth radii. Excluding nearby pointing resets and activity reduces the score to 5.26. Both have multiple predicted later events, but none of those measurements entered the analysis.

The supplemental geometry simulation gives nominal effective repeat opportunities of 2.41, 20.06 and 41.50 across the three radii. Potential TESS coverage adds less than 0.001, 0.14 and 1.87, falling to less than 0.001, 0.034 and 0.94 under stress. This independent simulation uses slightly different noise and counting assumptions from the advance selection audit. It does not replace its results.

## Interpretation

A positive sign denotes a dimming. The combined score rewards agreement across reductions and robustness to variability and influential events. It is neither Gaussian significance nor a probability of planetary origin. The search examined many correlated trial epochs, periods, durations, stars, aliases and reductions. Intrinsic activity, flares and the instrument can make the two score tails asymmetric. Brightenings provide a diagnostic of background events, with limited resolution for 109 stars. The number of aliases must not be used as the number of independent discoveries.

## Additional descriptive tables

The comparisons in `context/` and `geometry/` were added outside the locked ranking. All registered screen outcomes are in `tests.csv.gz`.

* `context/margin.csv` counts competing stars with equal or stronger selected peaks. A paired rival shares at least two event centers within half the sum of the two fitted durations. The listed rival can fail the main screen. Both the common epochs and dependence of the products limit the independent information.
* `context/ephemerides.csv.gz` estimates period and timing errors from expected information with a 0.16-cadence and 0.028-duration lower floor, assuming a single clock. This neglects correlated errors and competing cycle counts. The number of potential repeat events uses published campaign dates, trimmed by one day at each edge. No actual test observation times are used.
* `context/neighbors.csv.gz` counts simultaneous excursions in other selected trials, using 28 time offsets as a local reference. Only stars with selected excursions enter, so an empty neighborhood cannot establish isolation.
* `geometry/` extrapolates static TESS coverage and noise using earlier schedules and a population model. It assumes a transiting planet, a log-uniform optimistic-zone period and one fixed radius per scenario. It requires at least three K2 discovery events and nominal discovery score 8, then at least two K2 repeat events or two TESS events with aggregate predicted score 5. The K2 repeat adds a minimum 2.5 per event. TESS is a hypothetical alternative and cannot be used without a new overlap review and test. Simulated totals are effective numbers of hosts assuming all are transited. They omit the occurrence rate, prior-search completeness, timing likelihood penalty, instrumental artifacts and full vetting losses.

## Verification

After the protocol replay, the following commands regenerate the summaries. They check byte identity against any files already present.

```sh
python deep_report.py
python deep_context.py
python deep_margin.py
python deep_opportunity.py
python deep_report.py --check
```

Times are BKJD, BJD TDB minus 2454833 days. Periods, epochs and durations are in days. Depth, flux error and scatter metrics use parts per million, except for bolometric irradiation `flux` in present Earth units. Radius `R` is the undiluted uniform-disk proxy in Earth radii. It does not include stellar or grazing uncertainty.
