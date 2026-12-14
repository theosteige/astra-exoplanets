# Fixed-clock diagnostic on two K2 signals

Both signals passed the [discovery-data review gates](../../design/anchored/PROTOCOL.md). This allows consideration of a separately registered prediction. Neither signal has an independent recovery from this work, and the evidence does not establish a planet.

The 107-pair protocol and all 178 dependencies were checked at private commit `e509d3af79d417369db2ab1634b7afcaadec5c89` by 11:11:10 UTC on 2026-12-14. Offline execution on the previously examined C5 and C18 pairs began at 11:11:35 UTC. No other observations were accessed.

| Fixed result | EPIC 211401870 | EPIC 212005981 |
|---|---:|---:|
| Period in days | 19.91412856 | 19.20839720 |
| Reference time in BKJD | 2350.58392 | 2341.25613 |
| Duration in minutes | 57.64 | 122.52 |
| Measured windows | 7 | 6 |
| Fitted depth in ppm | 2788 ± 469 | 821 ± 155 |
| Score before field correction | 5.91 | 5.00 |
| Score after field correction | 5.94 | 5.31 |
| Score after projecting out each central sample | 3.12 | 4.88 |
| Score after deleting each most extreme core sample | 2.79 | 4.07 |
| Score on quiet windows | 5.94 | 5.17 |
| Weakest campaign score | 3.82 | 3.62 |
| Odd/even difference in standard errors | −0.88 | 0.35 |
| Log evidence difference against fixed impulses | 4.82 | 13.09 |
| Against best of 12 tails | 1.30 | 1.07 |
| Against independent pulses | 8.20 | 21.25 |

The log evidence differences are relative shape diagnostics with a common assumed amplitude scale. The flare separation is small. For EPIC 211401870, the C5 window near BKJD 2330.67 has score 0.25. Three of its seven windows have a reset proxy one cadence from a core sample. For EPIC 212005981, the C5 window near 2379.67 was flagged by a 4.07-scale simultaneous excursion of a star on the same channel. Its exclusion is included in the quiet score. These tests cannot replace centroid checks or establish target attribution. The comparison stars are distant and the retained data have no direct pointing coordinates.

## Calibration and selection

All four published planet clocks passed in dimming and none passed in brightening. The result at K2-117 c has odd/even discrepancy 2.83 and substantial excess scatter. No claim of a calibrated noise likelihood follows from these controls.

| Matched shifted trials | Positive transit | Negative transit | Blank either sign | Impulse either sign |
|---|---:|---:|---:|---:|
| EPIC 211401870 | 15/32 | 11/32 | 0/64 | 0/64 |
| EPIC 212005981 | 43/61 | 32/61 | 0/122 | 0/122 |

Positive denotes dimming. These conditional trials use the indicated star, fixed period and observed depth, with shared noise across signs and phase shifts. The remaining shifts lacked comparable coverage and remain in `shifts.csv.gz`. Zero blank passes in these small sets cannot bound the probability of a false alarm in the original period search.

Six more dimming fits and two of the twelve originally selected brightening fits also passed the local gate. In particular, the 16.57955 and 16.56252 day alternatives on EPIC 211401870 have local scores 6.28 and depend on some of the same points. The control and alternative rows are retained in `fixed.csv`. Both original and inverted signs were measured. The local analysis is conditioned on discovery selection. It must not be counted twice or used to replace a failed external prediction.

Run `python anchored_report.py --check` from the K2 directory to verify the digest and summary. The protocol describes replay. Times are BJD TDB minus 2454833, periods and window scales are in days, and flux and depth are in parts per million.
