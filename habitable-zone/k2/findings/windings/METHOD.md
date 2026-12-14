# Comparing periods in the masked K2 data

This is a discovery-only analysis, following the signed Unused19 and Faint19 searches. No measurements inside the original omission, or the later six-hour margins, are used. All expected events inside that omission are forecasts. No additional imaging or photometry enters the calculation. An observed lack of sampling in either training arm is recorded separately from a deliberately withheld interval.

## Integer cycle alternatives

For each selected star use two predicted reference centers in its original signed search, selected after inspection. The first is the seed epoch. The last is that epoch plus a stated integer multiple of the initial period. Fit a positive dimming across the observed parts of both arms. Also evaluate the opposite sign. A cycle count n implies an orbital period equal to the fitted time difference between the endpoints divided by n.

| EPIC | Original cycles between anchors | Cycle counts included | Motivation |
| --- | ---: | ---: | --- |
| 245940514 | 4 | 1–8 | Two strong dips with an additional shallower event and a natural break in coverage |
| 205961768 | 7 | 1–14 | Test the short clock against longer periods and strong stellar variability |
| 220591432 | 2 | 1–7 | Two strong visits and a weaker later event |
| 213844354 | 6 | 1–13 | Adverse comparison with strong losses near cadence gaps |
| 203735292 | 2 | 1–5 | Nominal clock is too warm and a longer period might miss the interior window |
| 220348689 | 3 | 1–9 | No interior forecast at the initial period |

All counts are conditioned on these selected endpoints. The model does not include every possible orbit, nonperiodic artifacts or background stars. Mixture weights cannot establish the existence, identity or planet probability of a source. Multiple periods can predict exactly the same event times over a short follow-up.

## Local likelihood

For each alias evaluate every predicted center in the discovery arms. Ignore unsampled times in the likelihood and record them explicitly. The local covariance is the same white plus exponential model used for the discovery checks. Use a baseline over 5.51 initial durations on each side with an enlarged exclusion for the central interval. Fit either a line or a quadratic after projecting out the local nuisance parameters. Keep windows, clipping and covariance fixed for each integral.

The primary case increases the independent variance at both sides of each sampling discontinuity by three times the local white variance, following the conditional cadence diagnostic. The comparison cases use ordinary linear fits, complete removal of those points with a quadratic, a drifting stellar model, or a 1.30 multiplier on all noise. For the drifting model mask every possible fitted winding window before estimating stellar variation, using the same arm correction across counts.

Use a scrambled Sobol sequence with 32,768 points per count. Sample each endpoint within 0.42 seed duration of its reference, duration log-uniformly between 0.53 and 1.76 times the initial duration, and fractional ingress uniformly between 0.04 and 0.38. The trapezoid is convolved with a 0.02043348 d integration. Duration denotes first through fourth contact, with equal ingress and egress fractions of the duration. Depth is positive for a loss of light and measured in ppm before cadence averaging. Integrate the amplitude with a half-normal prior of scale 7,000 ppm. Report inverse-sign likelihoods separately.

A chord approximation averages 19 impact parameters with 0.18 scatter in log duration, using a 1.6 Earth-radius reference and the original catalog stellar quantities. The nominal conditional rank uses a log-flat period density, uniform phase, circular transit probability proportional to period to the power −2/3 and the endpoint Jacobian 1/n. Combined these contribute period to the power −8/3 divided by n. Equal count weights with and without the chord correction are sensitivity checks. No ranking includes a prior favoring an HZ classification. The primary draws in posterior.csv.gz are equally weighted *within each n*. Use the soft rows of models.csv for the relative count weights. Epoch is BKJD and period and duration are in days. Radii inferred directly from transit area ignore the specific intensity distribution over the stellar disk.

## Forecast opportunities

For each significant component, sample template shapes from the discovery fit at blinded trial centers on the existing arms, exclude all windows of the initial signal, and characterize the empirical matched-filter noise and projected signal. A constant phase grid samples real holes and changes in precision. Reuse these measured noise environments in 4,096 simulated sets of interior events. Require at least two core points and 55% integrated area. An inadequate window contributes zero to the simulated trial. The estimated score-five fractions are algebraic template additions in the fixed observed noise, conditional on the ephemeris, depth model and discovery arms. They do not forecast actual timestamps, extreme systematics or calibrated test performance. They cannot authorize a measurement.

The independent stellar-color table is used solely to display the consistency of alternative periods with the optimistic and conservative zones and to stress area-based size estimates. Preserve the original stellar assumptions in the clock ranking. Different color and extinction cases are scenarios and must not be averaged as if independent measurements.
