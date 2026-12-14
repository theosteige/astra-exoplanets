# Discovery results for HD 176986 and GJ 328

No new planet met the [pre-registered criteria](RO_PLAN.md). All 16 evaluated peaks failed. None justified opening the 129 reserve nights. The 43 exclusions, the 17 additional GJ 328 ESO products, and all image attachments remain untouched. This is a sensitivity-limited search with no mass upper limits. The numerical projected masses below are circular fits to rejected signals.

## Main results

| Star | Discovery fit | Leading period (d) | Q | Projected Earth masses | Adjusted probability |
|---|---|---:|---:|---:|---:|
| HD 176986 | Baseline | 144.048 | 4.26 | 8.69 | 1 |
| HD 176986 | Activity terms | 251.607 | 5.89 | 13.24 | 0.1230 |
| GJ 328 | Baseline | 77.970 | 4.85 | 11.99 | 1 |
| GJ 328 | Activity terms | 78.551 | 4.56 | 11.93 | 1 |

The [ranked results](ropes/results/verdict.csv) retain every veto. The two models used 491 grid frequencies for HD 176986 and 145 for GJ 328, with local optimization. Each replicate retained the maximum over both models. Six noise assumptions, two stars and 4,095 replicates give [49,140 null maxima](ropes/results/nulls.csv.gz). The larger probability under the six assumptions was multiplied by eight for the two targets and up to four selected peaks, then capped at one. GJ 328 also has [544 distinct sign combinations](ropes/results/discrete.csv.gz) in the coarse rotation and 91-day checks. The null calibrations are conditional and approximate.

HD 176986's 144-day alignment declines to a signed score of 1.41 with the richer nuisance model. The line width and S-index both show scores above 5.5 in the first era. The 252-day peak exceeds the allowed projected mass. It has a white-noise probability of 0.00024 but a rotation-block probability of 0.01538 before adjustment. Omitting the cycle term reduces the signed statistic to 0.85. The second era shows a strong barycentric velocity projection at the same period. See the [stress fits](ropes/results/stress.csv.gz) and [indicator tests](ropes/results/activity.csv.gz). Such projections flag timing and correlation risks without identifying a unique cause.

The GJ 328 baseline peak is within 0.326 cycles over the discovery span of the third harmonic of the known 241.8-day orbit. Its rotation and 91-day Gaussian multiplier probabilities are 0.260 and 0.268. The corresponding exact sign checks give 0.188 and 0.123. Neither the stronger peak nor the weaker alternatives survive [rival-clock tests](ropes/results/rivals.csv.gz).

## Controls and coverage

All 288 discovery nights passed the primary [quality cuts](ropes/results/quality.csv). The [known controls](ropes/results/controls.csv) for HD 176986 b and c yield signed scores of +9.09 and +8.45. Their opposite signs give −9.09 and −8.45. Cross-era phase transfer scores are at least 3.25. The d control is an important exception. Its prescribed phase yields −4.41, opposite the catalog direction, and its unconstrained phase gives Q = 5.04. Before receipt of the measurements we had recorded the identical catalog conjunction times for c and d and required a free-phase check for d. This passes, but absolute-phase recovery fails and cannot be cited as a success. GJ 328 b and c give +37.69 and +4.73, with opposite signs giving equal negative scores. The short GJ 328 baseline does not independently measure the full long-period orbit.

The HD 176986 discovery visits include previously seen HARPS exposures. They count only for discovery. The release uses just the CCF series before stellar activity correction, without the full-archive fitted Model or the alternative line-by-line series. GJ 328 uses the first three observing seasons from HARPS-N. Shared calendar nights with unrelated targets enter only as masks. No measurements from those other stars enter the fit. The original HD 176986 masked power calculation had only 21 dates for 20 nuisance columns. Its invalid worst-phase result is retained in [the timing table](ropes/timing/power.csv). Neither that subset nor the 11-night stricter mask has adequate conditional power. The [synthetic rehearsal](ropes/mock.csv) recovered all 24 injected signs and missed four injected frequencies on GJ 328.

## Timing and replay

The date-only lock was verified at a8aef9e2 and the retry at 89b3ed03. The discovery allocation was verified at 93c2d5bb before data retrieval, by 13:09:47 UTC on 14 December 2026. The label-only [GJ 328 preflight](ropes/preflight/GJ.json) encountered two non-table responses and a timeout before the valid table. The second seal was verified at 3e0ba6e3 by 13:13:58 UTC. Both science requests succeeded on their first attempts, initiated at [13:14:07 UTC](ropes/discovery/HD.json) and [13:14:23 UTC](ropes/discovery/GJ.json). Every row matched the approved identity, date and instrument. Publicly fitted prior parameters and all above calendar limitations remain relevant even for measurements set aside here.

Run `python -B ro_replay.py --local` in the released directory using the mission Python environment. The network-disabled replay verifies all file hashes, masks and selectors, reconstructs both chronology and sensitivity calculations, reproduces the injected checks, then refits the archived discovery rows and compares every result table. Use `--verify` for the hash and scope checks only. The [earlier timing protocol](RO_TIME.md) and [data plan](RO_PLAN.md) specify data sources and limitations.

