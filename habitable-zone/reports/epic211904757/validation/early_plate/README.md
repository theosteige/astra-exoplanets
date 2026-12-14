# What do the first two UKIDSS epochs add?

EPIC 211904757 remains a candidate. The older near-infrared images put useful limits on some blends. Their sensitivity falls at the low masses that still matter most. The fractions below are a sensitivity analysis for the host of the K2 signal. They cannot replace the native TRICERATOPS results or serve as new detections of the transit.

## How the measurement enters

The [instrument study](../../../../wfcam06/REPORT.md) identified the correct WFCAM detector. Starting from the same centroids, we reproduced its original fit and corrected a quarter-day reference epoch offset in the catalog propagation of the target and field stars. The resulting east and north residuals in milliarcseconds are (+4.88, +1.12) in K in 2006 and (+7.51, −1.47) in J in 2009. H was saturated. Z in 2006 is a check with two alternative color approximations. It does not enter the K and J estimate.

We measured the two-coordinate change from 29,520 artificial perturbations on two control templates with both signs, at separations up to 1 arcsecond and magnitude differences from 1.5 to 8. The response is periodic in position angle and interpolated per unit photocenter fraction. Outside the measured domain, the affected joint term receives unit weight. A direct image contrast limit from these same exposures would reuse pixels, so we omit it.

For every orbit, propagate both stars through the Gaia visits and each of the old exposures. Remove the displacement absorbed by the six-parameter Gaia fit, including parallax. The calculated shared Gaia error correlation with the WISE position is below 0.02 in absolute value. We ignore that residual correlation. The four-coordinate K and J comparison uses the measured target plate uncertainties and cross-correlations estimated on [28 stars](matched_controls.csv) common to K, J and Z. The reference halves the off-block correlations toward zero. The full and zero cross-block choices are in the grid.

The [coverage check](empirical_coverage.csv) places 27 of 28 comparison stars inside the nominal 95% region. Mean squared standardized residual per coordinate is 1.51, so we also retain larger error bars. These stars contributed to calibration. This is a retrospective check with limited precision. In the [fixed-separation test](empirical_sensitivity.csv), at 0.4 arcseconds the K and J measurement recovers only 24% of 0.08 solar-mass examples and 54% at 0.09 solar masses under the 5 Gyr color model. The threshold produces two null crossings in 28 stars. The mirrored injections and different angles reuse these same stars.

## Sensitivity to assumptions

All entries use the original radius population, the flat-prior optimal K2 extraction and the paired binary treatment in the [host analysis](../joint_limits/README.md). E1 uses three velocity components with broad tails and a constant star formation rate. E2 with a logarithmic age prior gives greater weight to young systems. Entries give modeled false-host or eclipse fractions, in percent.

| Change to the model | E1, constant | E2, logarithmic | Fixed 1 Gyr |
| --- | ---: | ---: | ---: |
| Earlier reference | 0.878 | 1.055 | 1.511 |
| Include K and J | 0.693 | 0.807 | 1.094 |
| Larger plate uncertainties | 0.749 | 0.883 | 1.224 |
| Adverse response envelope | 0.910 | 1.099 | 1.583 |
| Weaker prior constraints and adverse response | 0.996 | 1.215 | 1.835 |

The adverse envelope retains the least penalizing response among the two templates, both directions, both injection signs and three Gaia blending prescriptions, with 80% response and 1.25 times the enlarged plate errors. It is a stress bound. Additional scenarios, including relaxed Gaia constraints, field and binary changes, remain in [grid.csv.gz](grid.csv.gz) and [stress.csv.gz](stress.csv.gz). A modeled fraction below 1% for one choice does not settle the host assignment.

## Replay

From the habitable-zone directory, run the following commands in the numerical environment used for the joint analysis. The first and last two can also run on the archived intermediate tables. The simulation checks each incoming reference weight and the final aggregation verifies all 4,488 overlapping rows.

```sh
python -B src/epic211_early_plate.py calibrate
python -B src/epic211_early_plate.py inject
python -B src/epic211_old_motion.py simulate a5 a1 a8 young a2 a3 a10 cold hot bright faint
python -B src/epic211_plate_check.py
python -B src/epic211_old_motion.py combine
```

