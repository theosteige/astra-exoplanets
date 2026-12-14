# Fixed-clock challenges on the Spectators discovery data

The [original search](../spectators/RESULTS.md) advanced two dimmings alongside five comparable brightenings. This audit keeps all seven. Its [plan](PROTOCOL.md) contains no later observations, return schedule or optimized clock choices. One star had no passing clock and supplied no further measurements.

## Results

All four published controls passed at their fixed times, with positive scores 25.99, 43.98, 10.75 and 40.48 and exactly opposite scores in the brightening direction. The four published ephemerides and seven selected science clocks gave 15 signed reference tests. Numerical results below include local quadratic subtraction, projection of estimated serial correlation and masks around all selected centers before detrending. Depth errors are conditional on a fixed searched ephemeris. Scores and log likelihoods are diagnostic, with no correction for the earlier search.

| EPIC | Dimming period (d) | Full events | Depth (ppm) | Full-event score | Including partial events | Weakest after one event removed | Weakest after two core points removed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 212464711 | 11.913467 | 5 | 1663 ± 305 | 5.45 | 5.37 | 3.99 | 4.35 |
| 211840719 | 12.376451 | 6 | 1724 ± 327 | 5.27 | 5.27 | 4.37 | 4.20 |

The deletion tests include partial events. For EPIC 212464711 the observed full-event errors span about 700 ppm. A sixth expected center at 2393.0494 BKJD has 59% coverage, two nonzero mission flags and a partial score of 0.75. Removing the strongest measured point at every covered epoch simultaneously gives 3.66. The two-cadence reset guard gives 4.21. The individual FCOR and SFF stacks give 5.14 and 5.31 including partial windows. The paired difference gives −0.97. The two reductions share the same source photons.

For EPIC 211840719 the second event has a coverage fraction of 0.67, score 0.43 and one nonzero mission flag. Removing the highest-contributing cadence per event gives 2.57. Excluding observations within two cadences of a reset gives 3.98. FCOR and SFF give 5.20 and 3.70, with −0.14 in their difference. The score is sensitive to how the few available measurements are used. The strongest selected brightenings reach 6.09 on EPIC 212662489 and 6.02 on EPIC 212464711. No low-false-alarm inference follows.

## Alternative periods

The [165-row alias table](aliases.csv.gz) includes every selected sign and control. For EPIC 212464711 the five shorter integer aliases lose at least 10.79 in conditional log likelihood ratio, integrated over nonnegative depth. The odd double-period alternative at 23.826934 days and 2404.96287 BKJD gives a 5.03 score from three events, only 1.58 log units lower. This alternate ephemeris needs explicit consideration. The even double-period residue loses 10.79. For EPIC 211840719 all checked alternatives lose at least 5.70. These comparisons assume the same duration and preserve the selected period, so they cannot exclude all other clocks.

For EPIC 212464711 the common fundamental inferred from the dip divided by four and the brightening divided by five differs by 13 seconds between estimates. Their midpoint is 2.97844 days. A fixed alternating signal gives −0.19 over 46 covered centers, and −2.54 over the 35 extra centers after omitting the selection windows. The latter is the lowest signed value among 96 phase choices. The dip-based and brightening-based references give −2.18 and −2.40 after omission. For the midpoint, FCOR alone gives −2.82, SFF −1.28 and the difference −2.46. The extra events do not support the proposed shared pattern in the observed sign. The strong reversed score and pipeline discrepancy warrant caution. The phase scan is conditioned on the selected clocks and includes the opposite pattern half a cycle away. It cannot assign a probability of a systematic or physical origin.

## Record of the stopped run

The [original source](../../neighbor_aliases.py) and [initial log](failed_output_count.txt) retain the first failure. An output assertion expected 357 records based on four reductions. The implemented calculation already included the paired-difference stream, producing a fifth. It stopped before writing or displaying any numerical scores. A [separate frozen wrapper](row_count.json) checks that the sole syntax change is that assertion and requires 375 rows, from three signs or combinations, three timing references, five streams and two scopes, plus 95 additional phases in the midpoint test. No science calculation changed. This concerns only the current exploratory discovery audit. The unrelated failed [EPIC 211636079 calibration](../repeat079/RESULTS.md) remains closed.

Use the following from the K2 directory to verify the packet, or replace `--check` with `--spent-only` for replay after restoring the Spectators discovery inputs. No new data are needed.

```
python -B neighbor_audit.py --check f1d8c3ce3d9f3f054b24c71a2ef41673e0476b4228f82b98a0dcf4f1395dd30e
```
