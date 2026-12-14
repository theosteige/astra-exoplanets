# Two Campaign 16 recurrence tests

**Both predictions missed.** All four covered events on each star were clean enough for a decision. Only one event per star reached a local score of one in the predicted direction. Neither reversed-sign control passed. These data supply no independent recovery for either period. The tests had limited power for small planets, so the misses do not rule out temperate planets on these stars.

## Timeline and scope

The [protocol](../../design/returnpair/PROTOCOL.md) and 230 dependencies were checked at private commit `5a4c92e2d1bbb46a6c1ec89964a051607ceeb169` by 2026-12-14 11:26:30 UTC. The [authorization](authorization.json) was recorded at 11:27:49 UTC. All six public source requests began between 11:27:51 and 11:28:03 UTC. The program recorded both sets of [receipts](receipts.json) before scoring either target and completed the first adjudication by 11:28:04 UTC. The [decision digest](verdict.json) is `5731e8a40b6fff795b9f739a7cd47235828d4c83c5929902f1cb349771cac5b9`. The offline numerical replay and receipt audit passed.

Only the specified EVEREST FCOR table and K2SFF default aperture supplied flux. These are correlated reductions of the same photons. The mission product supplied TIME and SAP_QUALITY alone. The primary, basic and stricter masks agreed on all 3,273 retained samples on EPIC 211401870 and 3,288 on EPIC 212005981. Neither direction had an optimal-aperture rolling-band flag in its C16 status timeline. No other campaign, target or external archive was opened in this release.

## Frozen scores

Positive sign denotes dimming. The family rank is the one-sided fraction of matching or larger phase scores multiplied by four and capped at one. It accounts for two stars and both signs within this fixed test. The discovery search involved many more trials. Scores and ranks are conditional diagnostics. See [all vetoes](summary.csv) and [per-event calculations](verdict.json).

| EPIC | Sign | FCOR phase score | Family rank | K2SFF phase score | FCOR local score | Log predictive ratio | Supporting / clean |
|---|---|---:|---:|---:|---:|---:|---:|
| 211401870 | Dip | 0.385 | 1.000 | −0.512 | 0.576 | −2.518 | 1 / 4 |
| 211401870 | Rise | −0.385 | 1.000 | 0.512 | −0.576 | −4.793 | 0 / 4 |
| 212005981 | Dip | 1.070 | 0.514 | 1.290 | 0.855 | −1.067 | 1 / 4 |
| 212005981 | Rise | −1.070 | 1.000 | −1.290 | −0.855 | −4.655 | 0 / 4 |

For EPIC 211401870 the 19.91413-day prediction gave FCOR local event scores 1.02, 0.57, 0.08 and −0.45. Its local depth was 390 ppm against a discovery estimate of 2,774 ppm. Removing the strongest event left a score of 0.057. This was the lower-reliability prediction. Quality flags in C5 and C18 had already reduced seven nominal events to three usable ones, all in C5.

For EPIC 212005981 the first of five 19.20840-day predictions, at 3263.25919 days since BJD TDB 2454833, preceded the first usable exposure at 3264.14329. It carries no timing evidence. The four remaining local event scores were 1.59, 0.28, 0.36 and −0.45. The fitted local depth was 183 ppm against a discovery estimate of 821 ppm. Removing the strongest event left a score of 0.074.

Both stars had usable odd and even sites and informative intervening half-period sites. Neither period won the required likelihood comparison. Log margins were −2.856 and −1.067 respectively. Widening timing uncertainty, fitting quadratic baselines or projecting out resets left negative log predictive ratios for both dimming hypotheses. Competing clocks were vetoes only and cannot replace the two original forecasts.

## Sensitivity and replay

The prior flagged-noise rehearsal recovered 1/32 artificial dimmings and 1/32 artificial brightenings on EPIC 211401870. Corresponding counts for EPIC 212005981 were 15/32 and 10/32. All four known control planets gave the correct sign. The resampled discovery noise includes a substantial rolling-band burden for EPIC 211401870 that was absent in C16. It cannot be used as a calibrated C16 false-alarm or missed-planet rate. The C16 observations are now spent for both directions. All other reserved visits remain closed.

From the K2 directory with the original caches available, run the following. For a separate copy without these six cached products, add `--restore` to the second command to fetch the approved products and enforce the original digests.

```sh
SHA=fe0fb64e7b11af3f54362add346492c11f73bfa96d4837258d1da3b2aef694c2
python returnpair_register.py --check "$SHA"
python returnpair_test.py "$SHA"
python returnpair_release.py
```
