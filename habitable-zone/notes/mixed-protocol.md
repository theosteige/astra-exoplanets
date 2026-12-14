# Prospective recovery of mixed-cadence TESS signals

The [allocation](../survey/hybrid/split.json) assigns entire sectors to a target before transit selection. The forecast records each actual discovery product and a single reserved product per test sector. Missing or failed downloads are gaps. Other reductions of a sector always refer to the same exposures.

Freeze the conditional median clock from the corrected flux and retain the intact 2,048 draws from a local trapezoid fit with independent polynomial baselines and a six-component white and correlated noise mixture. Times are BJD in TDB minus 2,457,000 days. The discovery search uses both signs. Report a brightening forecast from the same discovery data and test both signs in the phase comparisons. Both period hypotheses for TIC 423840582 share exposures and are correlated. The initially stronger multi-event search peak has the longer period. Include its half-period rival because extra intervening dips are present. For TIC 178659582 the initial clock uses only S9, S99 and S100. The S111 visit was allocated to discovery but lacks a pipeline product in that input bundle. Pixels from that visit, if accessible after the lock, give an ancillary forward check excluded from the reserved score.

For each forecast, score the entire reserved set at fixed ephemeris, with no tuning using withheld data. Use corrected flux with per-event local linear backgrounds, 14% ingress and egress, finite integrations, robust baseline weighting, and local red scatter inflation. Use aperture flux as a consistency check. Compute predictive log likelihood separately with the timing and shape draws. The phase control considers 1,023 uniform offsets, skipping less than 2.5 durations from zero, requiring at least half the observed event count and 0.44 to 2.30 times the observed information. Divide the fixed z by the larger of one and the robust off-phase scale.

For a signal to pass the recovery screen require all of the following.

* At least 100 eligible controls and add-one ranks at most 0.01 against each sign.
* Adjusted z at least four, corrected fixed Gaussian log likelihood improvement at least four, predictive log likelihood improvement at least three and aperture z at least two.
* When two or more events are covered, removing any one leaves z at least one. A single event is only corroboration. Uncovered clocks have no score.

This per-clock screen measures repeatability. It gives no family-wide false alarm probability or planet validation. The separate [known-system experiment](../reports/discovery/mixed_controls.csv) tests discovery sensitivity. Six of seven controls rank first and the seventh ranks sixth. Those products are calibration data only.

## Source test on the same photons

After registration, check the signed difference image of each available sector at the fixed forecasts, keeping the two alternatives separate. Compare the target and catalog neighbors using camera-specific PRFs, propagating proper motion. Fit per-event spatial backgrounds and assess control shifts, single-event influence, field registration, and brightening artifacts. A displacement toward a neighbor, repeated dimmings at an additional secondary epoch, or evidence of a distinct shorter clock needs investigation. Neither same-exposure reprocessing nor a freely optimized epoch can promote a failed test to a pass.
