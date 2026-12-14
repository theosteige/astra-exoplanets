# EPIC 211718187 Campaign 16 outcome

**The outer signal did not recover. Neither period is established.** The [frozen rule](protocol.md) returned insufficient coverage because the last shared event had expected local signal-to-noise of only 1.10 in PDC, below the 1.50 requirement. The cadence itself was covered. This was a sensitivity failure. Even if that prerequisite were omitted, the full-period predictive scores and individual shared events would fail the recovery thresholds.

The [seal](seal.json) had SHA-256 `80b7e68d2aa33f5fd77b4c113bb6bdcbf4feab3be691729d95787f1c5d7579e0`. Its remote registration was verified before the [release](release.txt). The [first verdict](verdict.json) was serialized at 03:36:03.752030 UTC on 14 December 2026 before inspecting any event scores, with SHA-256 `aee099389331d152396cca7a28a4e1a86188d72e8e686d8a64cab01e4d436ce4`. A network-disabled replay reproduced the verdict.

| Reduction | Known inner score | Full period score | Half period score | Standard log ratio of short to long | Step-baseline log ratio |
|---|---:|---:|---:|---:|---:|
| FCOR | 9.23 | 1.79 | 3.06 | 2.43 | −0.74 |
| K2SFF | 6.72 | −0.92 | −0.98 | 1.71 | −2.16 |
| PDC | 4.18 | −0.96 | 0.90 | 2.43 | 3.81 |

The standard FCOR log ratio exceeded the threshold of log(10) as a standalone number. Its sign reversed under both the pointing-step and reset-buffer checks. The registered test requires recovery of the common events before comparing periods. That condition failed. The known inner ephemeris is a positive control and remains separate from the proposed outer clock.

| Window | Nominal prediction BKJD | FCOR depth, ppm | K2SFF depth, ppm | PDC depth, ppm |
|---|---:|---:|---:|---:|
| 43, short only | 3271.185792 | 885 ± 387 | 1386 ± 476 | −494 ± 908 |
| 44, shared | 3293.124708 | −11 ± 392 | −797 ± 717 | 487 ± 774 |
| 45, short only | 3315.063556 | 655 ± 431 | −1575 ± 487 | 2620 ± 839 |
| 46, shared | 3337.002400 | 1098 ± 388 | 46 ± 522 | −1556 ± 1255 |

The local depths use component-wise median template parameters. The prediction column is the median of the joint timing draws. A negative depth denotes brightening. All three reductions share exposures and cannot be counted as independent campaigns. No additional exposure or alternative ephemeris was used to change this result. This is a failed recovery of a selected clock, with no independent validation or habitable-zone claim.
