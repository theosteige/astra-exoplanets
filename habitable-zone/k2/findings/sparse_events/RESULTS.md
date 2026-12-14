# Sparse-event search and follow-up

The [one- and two-event search](../../design/sparse_events/PROTOCOL.md) reused 643 discovery stars from the earlier single-campaign survey, including three systems with four known clocks. It is exploratory. The local design was sealed on 14 December 2026 at 04:04:09 UTC. The scan started at 04:04:37 UTC under the continuation authority, the same recorded second as independent verification of remote commit `69469a9b2e84b9defb1202b5889d800338ee77c7` and before that message reached the analyst. No new K2 products or return visits were opened. Repeating the scan with network access disabled reproduced all seven primary tables byte for byte.

## Sensitivity

The [search](counts.csv) produced 17,784 signed peaks and 10,151 fits. Planet-host controls do not enter the numbers of science solutions. Among 640 science objects only one dimming and 39 brightenings passed the isolated screen. Six dimming and 255 brightening interpretations passed the paired screen, with five distinct dimming hosts. Many pair counts share the same departure. Ordinary stellar flares and detector artifacts contribute to the opposite sign. These are descriptive comparisons, not false-alarm probabilities or counts of planets.

The [known ephemerides](known.csv) had the following positive raw seed matches, with zero reversed seeds in these windows.

| Planet | Matched / predicted events | Meets paired component cuts |
|---|---:|---:|
| K2-117 b | 9/58 | 4 |
| K2-117 c | 11/14 | 10 |
| K2-332 b | 4/4 | 4 |
| K2-95 b | 8/8 | 0 |

On 61 predetermined stars per test the [injection study](injections.csv) found 51 feasible single and 60 feasible paired clocks per sign. Single-event recovery was 18/51 for dips and 15/51 for rises. Paired recovery was 15/60 for dips and 12/60 for rises. No wrong-sign injection met the same recovery criterion. The low power, particularly at short duration or with only a few exposures, limits exclusion claims.

## A possible single transit

EPIC 211950843 had a transit-like 3.08 h departure at BKJD 2309.178691 in C5. The local linear depth was 1,822 ± 298 ppm in EVEREST FCOR and 2,750 ± 381 ppm in K2SFF. Quadratic baselines return z 4.81 and 5.76. Six illuminated cadences had no reset flags. The inferred area radius is 1.83 Earth radii if the event occurs on the star. Only 4.59% of the adopted period and geometry weight survives the extra-event constraints. Its central 80% then spans 72.93–89.24 d. This is a weighted search heuristic. There is no orbital solution.

The event lies 3.41 min before the catalogued epoch of K2-124 b, separated on the sky by 3.81 degrees. Applying that clock to this object, the [next 11 windows](k2124_clock.csv) give +8 ± 97 ppm in FCOR and −222 ± 132 ppm in K2SFF with linear baselines. This disfavors a repeating copy of that known signal. [Near-field and campaign tests](ensemble.csv) compare a clipped sum in other discovery light curves to the same sum at other times. At the single event, 24 nearby stars had z 2.74 and a one-sided rank fraction 0.0024, compared with z 0.59 in all 229 usable comparisons. Local polynomials in [each star](circle.csv) gave a smaller clipped mean z of +0.082 and +0.297 respectively in FCOR and K2SFF. EPIC 212023593 has z 3.32 and 3.49 there. The [local residuals](target_neighbors.csv) help distinguish shared cadence features. A weak local instrumental contribution cannot be excluded. This case remains untested.

## End-point aliases

The [conditional model comparison](alias.csv) uses one observed pair at a time. We retain the leading pair per object and the original three weak three-dip ephemerides from the [earlier survey](../singlefold/TIMING_CORRECTION.md). Brightening models are retained as stress tests. In each alternative the period is the endpoint spacing divided by a trial cycle count. The first and last centers have uniform offsets within 0.56 of the search duration. Finite exposures, duration, ingress, nonnegative common depth, stellar density and chord length are modeled. The alias weight includes the Jacobian, phase probability, approximate geometric transit probability and a log-uniform period prior. Local trends and a residual noise covariance are fitted on the discovery data. The comparison includes predicted intervening events whenever supported by local coverage. Different detrendings of the same observations are reported separately.

| EPIC | Interpretation | Consequence |
|---|---|---|
| 211949497 | The 55.93 d pair admits two weaker dips between them with a period around 18.66 d. | Short, hot alternative takes 94.6–99.7% of the modeled alias weight. Excluded from HZ follow-up. |
| 212456147 | BKJD 2387.507896 and 2450.483881. The predicted middle transit is in a gap bracketed by 2418.95246 and 2419.09548 in both reductions. | Nominal 31.49 d HZ alternative and 62.98 d cool alternative are unresolved. A C17 discriminator could be useful if independently authorized. |
| 212552611 | A 52.97 d spacing is favored in all three baseline checks. | The first event coincides with a field excursion of z 2.52. The ideal timing-known return score is only 3.4–3.8. |
| 212008913 | The same events admit 19.09 and 38.18 d interpretations. | The projected area radius at the initial detection is 2.72 Earth radii. |
| 212792259 | At 17.38 d one further predicted event is opposite sign. | Low paired rank, 2.22. |

These are alias weights conditional on the chosen features and assumptions. They exclude the possibility of instrumental or stellar origin. A planetary probability cannot be inferred from them. Projected return times use the known broad campaign windows only. The idealized z assumes continuous sampling, fixed timing and discovery white noise. It is an estimate of sensitivity before any search penalty.

For EPIC 212456147, a second weak feature occurs near 2387.2695, about 5.7 hours before the first selected dip. [Fixed-spacing checks](quarter_phases.csv) include the nominal 12-cadence reset interval and offsets of one cadence in both directions. The two selected windows are near the stronger few percent at this spacing, a comparison affected by selection. A severe unrelated FCOR excursion near BKJD 2431.60 is carried by exposures with flag 4227072. Those are absent from K2SFF. They inflate some diagnostic maxima to about 745 at very poor residual fit and must be excluded in any strict-quality likelihood. Neither selected event shows this flag. [Frequency diagnostics](quarter_spectrum.csv) give the strongest long-period peak near 26 d in both reductions. [Individual candidate cadences](quarter.csv) use a robust scale from the surrounding campaign and a local trend. The two contemporaneous field scores are +0.21 and −0.36, with nearest-star scores +0.54 and −0.06. No result here establishes novelty, a unique orbit or a planet.

## Reproduction

Restore the earlier singlefold inputs as documented in its design and search reports. Run the following from the K2 directory. Use the archived SHA-256 of the release JSON as an optional second argument of the final command.

```sh
D=ff81c19b99b03f3a06a348a474e82403cffcfaf44da49b6fdcb2c1e5f5a817fc
python sparse_event_search.py "$D"
python sparse_ensemble.py "$D"
python sparse_neighbors.py "$D"
python sparse_alias.py "$D"
python sparse_quarter.py "$D"
python sparse_release.py "$D"
```
