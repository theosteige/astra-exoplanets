# Timing artifacts in the censored K2SFF sample

No entry merits spending the hidden interval on this evidence. The nominal search produced many more strong brightenings than dimmings. Every leading dimming retains a serious alias, shared instrumental feature, dependence on missing data or size concern. These results support declining to promote any of these clocks. They do not rule out planets in the sample.

## Frozen post-search challenge

This supplement uses the exact masked data behind the original search. It was registered after the first search and before these 622 diagnostic fits. The signed labels and limits are in METHOD.md and the immutable receipt is in plan.json. Each quantity below counts clocks. Aliases can share one or more events.

| Sign and nominal cut | Original rows | Both rotation models passed | Synchronous peer anomaly | Single peer at least 4 | Narrower inspection | Distinct inspected stars |
|---|---:|---:|---:|---:|---:|---:|
| Fading | 152 | 50 | 74 | 94 | 16 | 10 |
| Brightening | 470 | 230 | 135 | 181 | 143 | 65 |
| Fading, optimistic zone and radius ≤2.5 | 131 | 45 | 66 | 83 | 14 | 9 |
| Brightening, same cut | 353 | 167 | 102 | 131 | 103 | 51 |

Tests overlap, so the columns are not sequential losses. Seven fading rows and ten brightening rows lacked enough reference stars or reference times for the ensemble test at all events. The synthetic check recovers a transit and its sign reversal at identical scores. An artificial simultaneous signal on 13 other stars triggers the corresponding signed contamination diagnostic in both orientations.

One notable example is EPIC 220510421. Its 16.6082 d solution is the only nominal multi-event dimming that passed the inspection gate. The first peak at BKJD 2566.561 also appears in EPIC 220600373 with standardized score 5.66. This single peer triggers inspection even though the campaign stack fell below the common anomaly threshold. The middle supported event scores only 1.19 on the drift model. Several alternate pairs use the same first peak.

## Additional gap sensitivity check

This check was motivated by seeing suspicious gaps in the leading windows and is explicitly exploratory. For every candidate, known control and signed injection, refit the fixed ephemeris on the original masked flux with a local line and ±3.75-duration window. Remove both endpoints of every time step exceeding 1.5 cadence units, then repeat the fit without changing the ephemeris. The persistence indicator requires at least two usable events, common score 5.1, leave-one-event score 2.75 and per-event core point deletion stack 2.8. Define the core by exposure-integrated template response above 0.08. Lost template weight is the removed sum of squared template values divided by its original sum, averaged across windows per clock. This is a diagnostic proxy. It does not account for the covariance matrix or for polynomial leverage.

| Cases | Terminal core sample just before gap | Any core sample touching gap | Median lost template weight | Clocks persisting |
|---|---:|---:|---:|---:|
| Inspected fading | 14 / 33 | 23 / 33 | 47.9% | 3 / 16 |
| Inspected brightening | 50 / 344 | 119 / 344 | 8.2% | 55 / 143 |
| Recovered published transits | 28 / 174 | 65 / 174 | 12.1% | 16 / 18 |
| Recovered fading injections | 11 / 51 | 23 / 51 | 16.1% | 11 / 17 |
| Recovered brightening injections | 9 / 44 | 20 / 44 | 15.0% | 11 / 15 |

The controls differ in duration, depth, coverage and host variability. Several real signals lose support under this cut. Treating every gap as a deterministic false positive would be unjustified. In the edge tables the inspect field denotes the narrower label for search rows and the original recovery label for controls. The observed event counts include repetitions under alternate periods.

EPIC 229028730 had two exceptionally strong apparent events, but the first lies beside a positive excursion and the second loses independent support under this cut. EPIC 211675114 loses both supporting windows, with 94% of template weight on gap neighbors. Of the three retained fading clocks, the 31.2496 d solution for EPIC 210456166 has an apparent 2.71 Earth radii and a strong opposing peak. Its 24.8471 d alternative loses a window. The remaining two clocks belong to EPIC 246417776.

## EPIC 246417776 and the pointing cycle

Periods of 29.31863822 and 29.68644086 d both link an early event to the same final event in Campaign 12. The early events are separated by 36 K2 exposures. All three end just before an isolated missing exposure. The [K2 mission handbook, sections 2.1.2 and 3.7](https://archive.stsci.edu/k2/manuals/k2_handbook.pdf#page=43) documents pointing checks every 12 long-cadence exposures and the flux discontinuities that can follow. [Vanderburg & Johnson 2014, section 3](https://arxiv.org/pdf/1408.3853#page=4) describes excluding observations during firings. This timing comparison uses the visible K2SFF timestamps only. No firing flags, telemetry, images or hidden observations were examined.

Number the cadence nearest each observed timestamp by rounding the elapsed days since the first timestamp divided by 0.02043348 d. The largest deviation from an integer was 0.331 cadence or less. In the early arm all 63 isolated one-exposure gaps follow slots congruent to 10 modulo 12. In the late arm 79 of 82 follow slots congruent to zero. The three candidate terminal slots, 190, 226 and 3096, follow these exact dominant phases.

For each gap with ten uninterrupted samples before and five after, fit a line to the earliest four and final five samples. Standardize downward residuals by a robust adjacent-difference noise estimate. Among 139 complete windows, 23 showed an average decrement of at least two noise units in the last five samples before the gap, including the three candidate windows. Normalize each of the 20 other windows to unit norm and take the componentwise median as an empirical ramp template. Fit a nonnegative amplitude to each of the selected events. For comparison, optimize amplitude and center of an exposure-integrated symmetric trapezoid at each of 31 widths spanning 0.046–0.20 days.

| Terminal BKJD | Cosine similarity to ramp | Ramp RMS | Trapezoid RMS |
|---|---:|---:|---:|
| 2909.46379 | 0.973 | 0.886 | 0.920 |
| 2910.19935 | 0.988 | 0.719 | 1.256 |
| 2968.83835 | 0.926 | 1.167 | 0.936 |

The data favor a recurring pointing-related disturbance as a credible alternative. The third event fits a transit better than the empirical ramp, and the 20 references were chosen for negative contrast. This comparison is descriptive. Actual thruster activity has not been demonstrated.

## Reproduction

After the primary masked search and postblock.py, run from the K2 root with a single numerical thread.

    python blockchallenge_synthetic.py
    python blockchallenge.py 06109f80ef6d3fbb92a098fdecff9a3c284a992de24781d95ef5e8c5d90b3b99
    python postchallenge.py
    python blockedge.py
    python blockroll.py
    python postchallenge.py --release

All timestamps and data accesses remain within the original masked training products. Retain all withheld rows and external archives for independent work.
