# Independent Campaign 8 prediction for EPIC 220166618

## Scope and timing

The TESS discovery sample for TIC 248342667 shows a fitted 14.495792 d signal. The expected depth is 0.70% and the duration is only 0.73 hours. The earlier K2 data and TESS Sector 42 are still reserved. The public prior-art checks to date have found no matching clock. Two bulk K2 photometric products on ExoFOP are excluded from inspection pending the C8 decision. Catalog checks and scholarly indexes can miss reports. Neither the forecast nor a future positive test establishes novelty or origin.

Freeze both signed TESS clocks, their complete parameter draws and the C8 observing test before retrieving K2 flux. Use the signed median parameters, with BKJD equal to BTJD plus 2167 and a 29.42 minute exposure. No new fit, period or local phase optimization is permitted in the decision. The TESS Sector 42 test and K2 test are separate. Run both regardless of either result. For each test the primary product is required. Alternative reductions are sensitive to shared detector systematics.

## Signed checks

Use three previously known C8 positives on different stars. The periods and epochs come from the NASA Exoplanet Archive k2pandc default entries for [K2-151 b](https://exoplanetarchive.ipac.caltech.edu/overview/K2-151%20b), [K2-150 b](https://exoplanetarchive.ipac.caltech.edu/overview/K2-150%20b) and [K2-384 f](https://exoplanetarchive.ipac.caltech.edu/overview/K2-384%20f). Use approximate fixed durations of 1.45, 1.95 and 1.95 hours, respectively, with ingress fraction 0.16. Test signal-to-noise and persistence for controls. The additional fixed depth and marginalized likelihood requirements apply only to the two TESS forecasts.

Use EVEREST FCOR with quality zero as the primary light curve. Compare to K2SFF default and PDCSAP quality zero. At each clock fit a straight local baseline to the samples outside the event, using a 0.34 d half-window, a 0.035 d additional exclusion and equal weights. Account for the variance in the fitted baseline. Keep the in-transit measurements intact. Project a 31-subsample integrated trapezoid and pool the depths by inverse variance. Calibrate scatter against 1024 phase shifts with similar precision and coverage. Compare both signs, with any increase of the noise carried through every likelihood gain. Evaluate every eighth row of the original parameter draws.

Require three or more events, adjusted score of five or higher, at least three after dropping any one, both comparison tail fractions at most 0.01 among at least 128 comparable shifts, and depth consistency p greater than 0.001. Require fixed-depth and marginalized log likelihood gains of at least four for the science clock. Require at least two working positives and a score of three in either alternate pipeline. A passing independent brightening clock vetoes promotion. A failed or inconclusive control cannot improve the interpretation.

If the star or a reduction lacks coverage, report the missing data. Changes after release remain visible and must not rescue a failed locked test.
