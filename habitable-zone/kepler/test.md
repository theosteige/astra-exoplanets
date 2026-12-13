# Prospective Kepler test

All epochs, including fields called `btjd` by the shared time-series library,
are BKJD, or BJD in TDB less 2,454,833 days. Use only the quarters in the
original reserved allocation. The local discovery fit specifies one fixed
prediction at its marginal medians plus an equal-weight ensemble of 2,048
conditional draws. No refit or scan in the reserve is part of this test.

Each science star contributes one dimming and one brightening trial,
selected in discovery. Mask other published KOI clocks. Fit exposure-averaged
trapezoids with a linear baseline, symmetric out-of-transit robust weights and
a red-noise allowance on standardized windows. Use quality-zero finite values
in both channels. The dip template has 14% ingress and egress for the fixed
test. In the separate predictive likelihood average over the discovery
draws, including ingress and over a mixture of covariance models. Both
reductions share exposures. SAP serves as a robustness test.

Continue investigation for a covered trial only if all conditions hold.

* PDCSAP covers at least two events, the fixed signed depth is at least
  four formal errors above zero and stays above 1.6 after removing the
  single highest signed event. The SAP result must reach 2.5.
* The discovery-weighted PDCSAP log likelihood ratio against a zero-depth
  baseline is at least four.
* At least 100 of 384 phase shifts across one period are outside 2.5
  durations, cover at least 60% as many events and have error below
  1.6 times the primary error. At most 1% match or exceed the primary
  score in each direction with an add-one correction.

These are triage criteria. The phase tests involve correlated timings.
Neither their ranks nor the local likelihood are experiment-wide false-alarm
rates. An independent search over many stars, periods and duration choices
can yield apparent hits. Report failed and uncovered forecasts as such.
Further work would need to address aliases, stellar parameters, prior art,
astrophysical and instrumental confounders and source localization.

For sensitivity checks report the fixed-template results for nine published
benchmark systems and the known inner planet of Kepler-1650. Use the catalogue
periods and epochs for these checks, including published information from the
reserve. They test photometric response at known times. The separate blind
search exercise in the discovery quarters tests period recovery.
