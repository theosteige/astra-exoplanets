# C12 repeat-host search and directed K2 checks

## Outcome

The search recovered eight cataloged planet periods among the first ten dimming ranks on four control stars. None matched a brightening rank. The best apparent long-period discovery was a short-period alias of a published signal. Two weaker C12 patterns project into useful nominal return coverage. These are exploratory signals, without an identified planet, a resolved host assignment or a calibrated discovery probability.

The [discovery registration](../../design/tail19/PROTOCOL.md) covers exactly 143 C12, one C2 and one C15 star plus four previously used controls. Retrieval of the 145 new discovery pairs began at 04:42:03 and ended at 04:46:55 UTC on 14 December 2026. All 145 pairs were available, with at least 2,132 shared times each and a median match fraction of 99.17% relative to eligible FCOR cadences. The seven ambiguous fields, C19 and external observations remained unopened throughout these analyses. The [inventory](inventory.csv) contains the reduction digests and times.

The [second analysis](../../design/quality19/PROTOCOL.md) was motivated by FCOR extremes seen in the two directed visits. Its [quality table](quality/quality.csv) gives the counts removed. The raw top periodic fit on EPIC 204414551 yielded a spuriously large FCOR ratio of 130.95 but only 0.26 in K2SFF. Neither this star nor EPIC 205530323, after masking both published candidate periods, passed the signed selection in either analysis. These results do not rule out additional planets on those stars.

| Retained summaries | Base dips | Base brightenings | Matched dips | Matched brightenings |
|---|---:|---:|---:|---:|
| Highest passing periodic clock per star and sign | 5 | 37 | 8 | 66 |
| Individual events passing the isolated screen | 2 | 12 | 2 | 18 |
| Paired event alternatives, including harmonics | 11 | 88 | 14 | 124 |

Flare peaks and discontinuities could contribute to the large positive tail. No symmetry of the empirical null, false-alarm rate or planet occurrence can be inferred from these counts. Signed controls and the same data cuts in both directions are essential. The two passes use the same photons and share many of the same detections.

The [matched injections](quality/injections.csv) recover 18/145 artificial dimmings and 17/145 artificial brightenings at least in timing. Full period recovery, including correctly spaced pairs, is 9/145 of each sign. No opposite-sign recovery occurred. Ten objects of each sign had no sampled event. At estimated signal-to-noise at least eight with three sampled events, 5/7 of each sign recovered the correct period. Small samples and low sensitivity at Earth size preclude population conclusions. The earlier [periodic injections](fold_injections.csv) found a matching seed on 10/17 dimmings and 8/17 brightenings. The [sparse test](sparse_injections.csv) recovered six of 22 dimming pairs, three of 22 brightening pairs, two of 22 isolated dimmings and six of 22 isolated brightenings. These use different signal distributions from the exploratory matched rerun.

## Shorter periods and local checks

The [alias scan](aliases/folds.csv.gz) searched the retained periodic dips and the subset of high-scoring brightening controls with the wider published-control period grid. It also tested period divisors 2 through 20 down to 1.24 days using only [intervening events](aliases/intervening.csv.gz), excluding every predicted event of the original longer clock. These are diagnostic searches. No tests were selected from return-visit data.

EPIC 246049351 is best described by a 4.33336 d signal at BKJD 2906.75744 with 17 sampled events. The 25.99358 d and 30.33221 d alternatives select every sixth and seventh event. Even removing all selected centers leaves intervening-event ratios of 12.88 in FCOR and 8.28 in K2SFF at the sixth-period alternative, 13.94 and 9.42 at the seventh. An independent [Universidad de La Laguna source, page 106](https://riull.ull.es/xmlui/bitstream/handle/915/24297/491505_1260670.pdf?sequence=1#page=106) already reports the short period and epoch. The signal fails novelty and HZ selection. No release of its C19 measurements is required.

For the other leaders, [local tests](stress/results.csv) use the matched quality data and linear and quadratic baselines around each C12 predicted event, retaining the [per-event table](stress/events.csv). The sensitivity calculation removes one core sample at a time and finds the lowest fitted signed score. If removing a sample makes support inadequate, the failed-removal count is essential. The most pessimistic successful fit cannot be interpreted as an unconditional bound. The [contemporaneous survey](stress/field.csv) fits the same epoch and duration to other C12 stars. The clipped sum of signed scores divided by the square root of the comparison count is a common-mode warning, not an independent Gaussian significance.

* EPIC 246149330 has common-mode scores 3.12 and 4.56 across at least 139 comparison stars at two of three epochs. EPIC 246320132 falls from a stacked FCOR ratio of 5.52 to 1.79 after the influence test, with a fourth predicted epoch in a field-wide gap.
* EPIC 246296954 has only three core samples per event. Two of three deletion attempts in each event lack sufficient support. Linear FCOR and K2SFF ratios are 5.74 and 4.51, dropping to 4.60 and 3.66 with quadratic baselines. The short duration could imply a high impact parameter and a larger physical radius than the simple area estimate.
* EPIC 245953583 has six to seven core samples per event, linear ratios of 5.10 and 4.06 and worst-sample stacks of 3.56 and 2.92. Its middle event has a nearby FCOR outlier at roughly seven times the nominal noise.

## Timing and separate feasibility study

The [timing draws](power/parameters.csv) condition on three selected centers per star, with no alternative cycle counts or timing variations. They use a 50/25/25 mixture of linear FCOR, quadratic FCOR and linear K2SFF fits and marginalize duration, ingress and positive depth. The local covariance includes the measured scatter and an exponential time correlation. A planning approximation for chord duration and orbital geometry uses the frozen stellar metadata. These conditional draws are not a transit validation or a prior probability of either clock.

| EPIC | Period in days | Predicted C19 center BKJD | Conditional 95% interval | Fraction inside nominal interval |
|---|---:|---:|---:|---:|
| 246296954 | 26.17369 | 3543.40581 | 3543.15610–3543.68348 | 98.8% |
| 245953583 | 35.32622 | 3542.67732 | 3542.05023–3543.20566 | 100% |

The [calendar calculation](power/schedule.csv) uses the [official C19 nominal window](https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html) and [TESS sector 42](https://tess.mit.edu/observations/sector-42/), [70](https://tess.mit.edu/observations/sector-70/) and [92](https://tess.mit.edu/observations/sector-92/) calendar dates alone. It ignores intra-sector gaps, edge losses and minute-scale barycentric corrections. Using [NASA's TESS count conversion](https://heasarc.gsfc.nasa.gov/docs/tess/faq.html), the photon-limited, known-timing median ratios are only 1.46 in S92 for EPIC 246296954 and 3.55 over all three sectors for EPIC 245953583, before sky, throughput, read noise, crowding or clock uncertainty.

The [C19 planning simulation](power/power.csv) uses 8,192 synthetic signal draws and 8,192 null draws per star under a continuous nominal cadence window, known baseline and white noise at four fractions of the observed C12 scale. The test statistic marginalizes over all 2,048 predicted shapes. At the C12 noise and a one-sided empirical null tail of 0.5%, simulated power is 0.460 and 0.563, respectively. With 50% higher noise these fall to 0.159 and 0.221. These optimistic estimates are independent of any actual C19 measurements and do not define the separate C19 acceptance rule.

## Reproduction

Restore the signed [base inputs](../../design/tail19/PROTOCOL.md), observing the [compatibility correction](COMPATIBILITY.md). Use the following commands with one CPU thread. The first two digests identify the original discovery and exploratory selections.

```
python tail19_replay.py ed93c9a3e70f6b5400a7b12f902fa3c1fa883159f8e2b98edad386a84e3f7273
python tail19_quality.py 8ed0ad4b6eb218e8bf8b06c53c77256fb158dc5783d421325ab397a748f4c5b8
python tail19_aliases.py
python tail19_stress.py
python tail19_power.py
python tail19_report.py
```

All stages above are discovery-only. Archived results are immutable and replayed CSV products must be byte-identical at the specified precision on the same platform. The external schedules do not authorize additional downloads.
