# HD 164922 and HD 99492 discovery results

No new planet passed the [frozen selection](XR_PLAN.md). Both known systems were recovered. All 16 evaluated peaks failed the study-level significance test and at least one other requirement. The 362 reserve and 145 excluded measurements remain closed. No new confirmation, validation, occurrence rate or mass upper limit follows from this result.

## Evidence

| Star | Model | Period, days | Q | Nominal projected Earth masses | Corrected probability |
|---|---|---:|---:|---:|---:|
| HD 164922 | Baseline | 365.427 | 4.49 | 9.46 | 0.766 |
| HD 164922 | Activity | 365.571 | 4.42 | 9.33 | 0.951 |
| HD 164922 | Activity | 202.639 | 3.44 | 5.31 | 1 |
| HD 99492 | Baseline | 250.412 | 3.60 | 11.28 | 1 |
| HD 99492 | Activity | 250.453 | 4.24 | 12.93 | 1 |
| HD 99492 | Activity | 271.933 | 2.67 | 9.51 | 1 |

These are selected [rejected fits](xrayrv/results/verdict.csv). The 444 and 573 grid frequencies per model were searched again in each of 4,095 replicates of each noise model, retaining the larger statistic across the two tracks. The [57,330 simulated maxima](xrayrv/results/nulls.csv.gz) cover seven noise assumptions and both hosts. The trial adjustment covers this particular study. The projected masses use the fitted sinusoidal amplitudes without any inference on inclination.

- **HD 164922.** The annual signal appears in both instruments. Including an annual nuisance term reduces its baseline signed score to 0.04. The peak near 427.36 days triggered the predeclared yearly alias veto involving twice the long planet's period. The strongest remaining peak at 202.64 days shows positive cross-instrument scores of 2.82 and 1.71. A 30-day correlated covariance reduces its signed statistic to 2.20. Its projected reserve strength of 3.17 is below 3.25 even under the simplest transfer assumption. Those tests, [the alternatives](xrayrv/results/rivals.csv.gz) and the family correction rule it out as a promotion.
- **HD 99492.** The 250.45-day fit exceeds the projected mass ceiling and has negative [held-in instrument transfers](xrayrv/results/transfer.csv.gz) of −2.10 and −1.43. The weaker 271.93-day fit also transfers with opposite signs. The [primary cuts](xrayrv/results/quality.csv) retain 87 of 88 HARPS measurements. One datum with product ID ADP.2018-03-16T01:01:35.043 is approximately 480 m/s above the median. The registered loose reduction retains it, reversing the signed diagnostic for the leading fit. No cause is assigned. The upper-mass and transfer failures already hold in the primary fit.

The [quality ledger](xrayrv/results/quality.csv) reports 452 HD 164922 instrument nights across 51 early HIRES, 152 later HIRES and 249 APF bins. HD 99492 has 41 early HIRES, 101 later HIRES and 30 HARPS bins after rejection. The [signed controls](xrayrv/results/controls.csv) for HD 164922 b, c, d and e give +37.97, +11.91, +7.73 and +11.15, with the sign-reversed templates returning the corresponding negatives. These use phases derived using legacy data, so recovery is a pipeline check. The proximity of e to rotation remains a physical ambiguity. HD 99492 b gives +17.52, and c has free-phase Q of 7.66. The latter is specifically a phase-free control.

These data have limited sensitivity to three-Earth-mass planets. The [calendar forecasts](xrayrv/sensitivity/power.csv.gz) yield white-noise median discovery strengths of 1.88 and 1.46 at three Earth masses and 6.28 and 4.85 at ten. The red model reduces the latter pair to 4.69 and 3.96. The severe masks avoiding observations of unrelated targets leave inadequate independent coverage, including 14 [failed sensitivity calculations](xrayrv/sensitivity/failed.csv). None was counted as positive evidence.

## Audit and reproduction

The [date-only scope](XR_TIME.md) was verified remotely at f4f3b420 before the date projections on 14 December 2026. The [allocation](xrayrv/allocation.json) was verified at 9c3033aa by 13:34:12 UTC before repeating discovery identities. The [confirmed identifiers](xrayrv/confirm.json) were verified at cf589363 by 13:35:05 UTC. The three [HD 164922](xrayrv/discovery/cls164.json), [HD 99492 HIRES](xrayrv/discovery/cls994.json) and [HD 99492 HARPS](xrayrv/discovery/harps.json) legacy projections began at 13:35:18 UTC. No external observation or image retrieval occurred during the velocity analysis.

Use `python -B xr_replay.py --local` inside the release with the mission Python environment. This verifies the files, repeats the instrument and date exclusions, sensitivity calculations and alias masks, then reruns discovery on the complete authorized archive and compares every table. The optional `--full` also repeats all synthetic cohorts and positive and vetoed examples. The `--verify` mode checks hashes, roles and projected observations only. All three modes are offline. A namespace collision in a pre-release calendar replay helper was resolved before packaging by selecting the calendar builder explicitly. This did not alter any sealed model or score.
