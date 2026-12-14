# Neither C6 timing prediction recurred in Campaign 17

The two [preselected C6 discovery misses](../compacts/RESULTS.md) both received a **miss** under the [registered exploratory return test](../../design/interval17/PROTOCOL.md). The C6 failures and the two additional Campaign 17 results are retained together. No neighboring star, alternative period or outside observation was opened.

The parent verified all 155 inputs and private commit `b1b8c24c9bd07c9348ebf9b0ab8dc4188b28d2e7` by 12:32:00 UTC on 14 December 2026. The [opening record](authorization.json) was created at 12:32:26.953506 UTC. The six products were [recorded](receipts.json) between 12:32:28.767364 and 12:32:40.148177 UTC. Only the mission timestamps and status flags, EVEREST FCOR and default K2SFF entered the analysis. The two flux reductions use the same observations. An offline repeat reproduced the decision and trial tables.

## Recovery and controls

Positive score denotes the sign being tested in each row. The signed [trial summary](summary.csv) reports the best timing-weighted offset within the respective C6 prediction. The score in the last column is the rank fraction on the three nominal interior cycles under the additional temporal randomization check, prior to trial penalties.

| EPIC | Sign | Shift in days | Usable events at offset | FCOR score | K2SFF score | Fitted depth magnitude in ppm | Log predictive ratio | Time rank fraction |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 212596094 | Dip | +0.09195 | 2 | 1.39 | 0.08 | 658 ± 473 | −2.12 | 0.421 |
| 212596094 | Brightening | +0.14712 | 2 | 3.15 | 1.15 | 1,493 ± 474 | +1.09 | 0.052 |
| 212790999 | Dip | −0.34941 | 3 | 2.62 | 3.41 | 1,897 ± 725 | −2.22 | 0.839 |
| 212790999 | Brightening | −0.38619 | 2 | 5.20 | 12.45 | 4,581 ± 880 | +7.94 | 0.907 |

At zero shift the dimming scores were −0.08 and −1.17. Both best dimming trials had working Gaussian weighted tails of one after family adjustment. Neither survived either the four-test rule or the 60- and 478-test stress checks. At the best brightening offset on EPIC 212790999, a single event at 3395.2128 BKJD had score 8.07. The remaining event had score −0.90. The joint score fell to −0.007 upon removal of each local peak cadence. This sign failed the shape test and ranked 32,579th of 35,937 on the additional check. Its small Gaussian working tail alone would have been misleading.

The clean common time series had 2,903 and 2,897 measurements with FCOR dispersion estimates of 853 and 1,631 ppm. The timing prior mass with at least two usable events was 0.973 and 0.962. Restricted to assignments with similar coverage, the dimming rank fractions were 0.413 and 0.796, with 34,130 and 19,419 combinations respectively. Restricting comparison to nearby translations gave 0.425 and 0.805. These comparisons describe sensitivity to timing and changing coverage. Correlated phase blocks and temporally varying noise limit their interpretation. The exposure-conditioned Gaussian crossing proxies of 0.631 and 0.821 are optimistic. The much lower [noise-matched injection recovery](../../design/interval17/randomization/rates.csv) of 5/44 and 6/44 shows why these misses cannot rule out every possible weak planet.

## Reproduction

From the K2 root, set `SHA` to `286f9dab8e42c8a001cc713588fd1a78391658899c25f8fc370716e49562331f`. Run `python interval17_freeze.py --check "$SHA"` and `python report_interval17.py` to check the forecast and complete result products. Use `python interval17_access.py "$SHA"` for offline scoring with the original local inputs, or add `--restore` for checksummed recovery after this completed result has been installed. The [input and decision hashes](sha256.json) cover all saved trial, timing, status and comparison summaries, including every timing bin and both polarities. The [decision](decision.json) has SHA-256 `30c42901fa5062a914bf7b7c4ff2cb0e8c6acc988df055eb867b83be5c520980`.
