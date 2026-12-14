# Three independent Campaign 16 misses

The [registered family decision](protocol.md) returned zero recoveries from three separate target tests with no substitutions. The test period, permitted products and common depth model remained fixed. A remote receipt for commit `409de3997211509120e82f7483c2ecc5f78559d7` preceded the opening by 27 minutes. The first request began on 14 December 2026 at 04:09:44 UTC after clearance. The last verdict ended at 04:10:00 UTC. Running the test driver again with networking disabled reproduced all three verdicts byte for byte. See the per-target JSON for URLs, hashes, observation windows, local models and the separate signed tests.

| EPIC | Sensitive FCOR events | FCOR corrected z | SFF corrected z | PDC corrected z | Measured to expected FCOR depth | FCOR family rank probability |
|---|---:|---:|---:|---:|---:|---:|
| [211423671](211423671_verdict.json) | 2/2 | 0.267 | 0.384 | −0.368 | 0.072 | 1.000 |
| [211908826](211908826_verdict.json) | 2/2 | 0.626 | 0.151 | −0.237 | 0.202 | 0.757 |
| [211934092](211934092_verdict.json) | 3/3 | 0.141 | 1.090 | −0.874 | 0.044 | 1.000 |

EPIC 211934092 illustrates why a large local likelihood cannot suffice. The linear-baseline event scores were +6.83, −1.08, −2.13 in FCOR, +2.08, −2.68, −0.79 in SFF and +1.71, −0.87, −5.60 in PDC. A single FCOR excursion near BKJD 3265.69 drove the local dimming log likelihood gain to +16.12. The FCOR event-consistency statistic was 18.97 with three events. The subsequent bright excursions and nearly null common depth fail the intended repeated-transit check. Each reduction uses the same photons. The tests constrain these three specific clocks and do not exclude other planets or establish an astrophysical explanation of individual outliers.
