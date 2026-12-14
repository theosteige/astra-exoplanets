# Two discovery clocks and the unexamined C18 calendar

## Status

This exploratory reuse of selected C5 data changes no Interlock result. No C18 exposure, timestamp list, status value or return measurement was used. The only return geometry is the public calendar in the frozen model, BKJD 3418.5 to 3468.5, eroded by a day plus half a duration at each end. Each of these two stars has a C5 discovery campaign and one withheld C18 campaign. Neither has a C16 test in this allocation. Their return windows concern the same spacecraft campaign and cannot be pooled to support either star.

The original survey included 818,504,319 phase placements on 36 stars and retained 1,706 signed solutions. Fourteen dimming and twenty brightening clocks passed the original screening. Both hosts discussed here had one passing dip and two passing brightenings. Their strongest brightening clocks merit continued caution. See the [original decisions](../interlock/decision.json) and [full control results](../interlock/RESULTS.md) including K2-117 c outside the top eight.

The [audit plan](PLAN.md) and its [dated hashes](plan.sha256) were fixed locally after seeing discovery results and before reading the target discovery fluxes for this supplement. The bound applies equally to both directions. The diagnostic metrics below inherit discovery selection. None is a calibrated false alarm probability, posterior planet probability or independent confirmation.

## Repeated measurements

The [calendar](geometry.csv.gz) lists all 96 original and 32 profiled solutions on these hosts. Of 24 original dimming solutions per star, 16 for EPIC 211604848 and 20 for EPIC 211636079 meet the nominal optimistic period limits and predict at least two interior centers. The corresponding brightening counts are 21 and 21. Near-duplicate periods keep their own entries, and earlier efforts remain [prior searches](../interlock/prior_clocks.csv.gz). No additional period has been selected.

| Discovery-only statistic | EPIC 211604848 | EPIC 211636079 |
|---|---:|---:|
| Original P, days | 18.35539644 | 21.79567257 |
| Epoch BKJD | 2317.073243 | 2308.922050 |
| Duration, hours | 1.498 | 1.634 |
| Quadratic baseline, all measured exposure fractions, z | 5.03 | 5.53 |
| FCOR / K2SFF z | 5.07 / 3.41 | 5.54 / 4.49 |
| Linear / cubic baseline z | 4.31 / 5.07 | 4.67 / 5.57 |
| Remove within two cadences of resets | 4.59 | 5.52 |
| Worst one / two cadence deletions | 4.17 / 3.65 | 4.96 / 4.47 |
| Delete one most supportive core sample per covered cycle | 3.56 | 3.94 |
| Half-phase z | 1.27 | 1.41 |
| Same-sign positive depth local log evidence ratio | 8.73 | 10.40 |
| Same, with uncertainty multiplied by 1.35 | 4.01 | 4.45 |

These stacks apply the same exposure-integrated model and projected local polynomial errors in each reduction. FCOR and K2SFF share photons. The deletion estimates refit the local baseline but condition on the protected global detrending. All signed [variants](variants.csv.gz), [event overlap and flags](event_check.csv.gz), [individual measurements](samples.csv.gz) and [worst deletions](worst_deletions.csv.gz) are retained.

The nominal EPIC 211604848 event at BKJD 2335.42864 has one quality flag 2048 in four possible central cadences and 0.622 integrated coverage after masking, below the original 0.63 floor. The visible portion scores +0.79. Its [conditional log likelihood increment](drop_cycle.csv.gz) in the denser grid is −0.81. The other three cycles give +1.10, +4.41 and +4.68. The low coverage provides a reason to avoid counting this cycle as fully measured. Its data still weaken the model. No shifted window matches this low coverage closely enough. The two companion brightening clocks are particularly strong here, at 6.66 and 7.19 compared with 5.03 for the dip.

For EPIC 211636079 all four nominal events have full coverage, with leave-one-cycle-out log increments +1.28, +5.58, +0.91 and +4.31. The dense-grid calculation integrates duration, reference shift, linear drift and positive depth with common predeclared geometry cuts. The two weaker individual events have at least 6/135 and 4/159 equally or more extreme [nearby shifted placements](shifts.csv.gz). These correlated placements are descriptive and include no post-selection correction. The first event also coincides within a cadence with an opposite-direction hit on EPIC 211792422 on another channel, from the earlier [signed context](../interlock/context/events.csv.gz). The two corresponding brightening stacks are 5.31 and 5.25. No additional comparison flux was opened.

## Competing clocks

The [alias table](aliases.csv.gz) tests P divided by every integer through six, and two and three times P at every residue. It includes contributions from partial windows. For both stars all shorter integer aliases are too hot under the nominal stellar model. The P/2 log contrast falls below the original fixed clock by only 3.13 and 1.82 respectively. The stronger of the 43.59135 d aliases for EPIC 211636079 is anchored at BKJD 2330.71772. It predicts only the first and last nominal C18 centers. Weak measurements at the middle center would make the alias difficult to resolve. The 36.71079 d aliases of EPIC 211604848 both predict one interior event. The [activity spectra](activity.csv.gz) outside protected epochs are dominated by timescales comparable to or longer than the C5 span, with maxima at 69–90 days. They cannot reliably establish or rule out a rotation harmonic.

## Conditional calendar power

The [time grid](timing.csv.gz) and [weights summary](propagation.csv.gz) condition on the original solution neighborhood and its discovery cycle assignment. Nominal C18 centers for EPIC 211604848 are 3436.7524 and 3455.1078 BKJD. The denser extrapolation puts their means at 3436.541 and 3454.892, with standard deviations 0.268 and 0.273 d. For EPIC 211636079 the nominal centers are 3420.5014, 3442.2970 and 3464.0927. The denser means are 3420.424, 3442.218 and 3464.012, with standard deviations 0.154, 0.157 and 0.160 d. With the larger errors the largest standard deviations rise to 0.334 and 0.259 d respectively.

The [power scenarios](power.csv.gz) use optimistic white-noise transfer and 80% whole-event retention independently at each opportunity. On the dense local posterior the calendar admits two and three events respectively throughout the allowed timing grid. Requiring two retained events alone gives probabilities 0.640 and 0.896. With the 96-clock timing penalty, 1.35-fold inflation on discovery errors and nominal return amplitude and noise, the optimistic joint powers are 0.253 and 0.519. A 25% amplitude reduction gives 0.057 and 0.163. Increasing return noise by 35% instead gives 0.053 and 0.153. Applying both penalties gives 0.009 and 0.030. These calculations predict no coverage gaps, timing variations or correlated noise beyond the stated retention model. Magnitude- and campaign-matched control recovery must precede any inference.

Only EPIC 211636079 merits a further calibration attempt at present. Keep both returns closed. A new experiment would need disjoint control campaigns, sign-symmetric injections, a precommitted threshold, checks of shorter and longer rival clocks, an independent priority review and a verified forecast. This audit supplies no release.

## Reproduction

From the package K2 directory use one BLAS thread. Verify the original release and analysis with `python -B clock_stress.py --check`. To regenerate the audit tables with the original paired discovery cache and projected status present, run `python -B clock_stress.py --spent-only`. This reuses only the two previously authorized pairs. The input checks also enforce offline access, original hashes and campaign assignment. The immutable CSV products use fourteen significant digits and gzip with a zero timestamp. Timing or backend differences may require comparing numerically in a fresh checkout.
