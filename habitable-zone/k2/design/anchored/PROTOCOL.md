# Fixed-epoch shape and artifact challenge

## Interpretation and scope

This exploratory analysis was designed after the 109-star Deep search. Its input clocks have already been selected on the observations being analyzed. It cannot count as independent planet evidence or provide a false-alarm probability for the search. The earlier screens, misses and signs remain unchanged. Nothing in this procedure authorizes new observations.

The two focal dimmings are EPIC 211401870 at 19.914128555702 days and EPIC 212005981 at 19.208397196102 days. No period, epoch or duration can move. All 24 original diagnostic clocks for these stars and four known planetary controls are tested at both signs. The controls are K2-117 b and c, K2-95 b and K2-332 b at published ephemerides. The new aperture scope is exactly 75 pairs in C5 and 32 in C18 from the previous release. Each pair contains the same exposures in default K2SFF and EVEREST FCOR. No C6, C16, C17, unseen C18, new reduction, pixels, external observation or network access is allowed. The input table lists immutable archive hashes.

## Field correction and pointing checks

Seventy other stars contribute C5 data and 30 of those also contribute C18. The two focal targets and three control hosts are excluded as peers. No retained peer is within 360 arcseconds plus a 20-year proper-motion margin. Each focal star has a known same-channel comparison in both campaigns. Channel information comes from static metadata for previously examined products and is absent for 40 of the 70 C5 peers. A null result cannot rule out a spatially localized defect. No detector images or direct pointing coordinates are available in these two reduction tables.

Align by nearest time to within 0.30 long cadence without interpolation across gaps. Remove a running median from each peer. Calculate signed common flux and absolute scatter, frequencies of gaps or resets, fractions of extreme positive and negative points, and residuals on any known same-channel peers. Use observed quality flags and time gaps as a proxy for roll resets. A 0.14–0.48 day interval between neighboring proxies permits up to two roll phase harmonics. Other predictors include time from or to reset and visibility. The correction for the 75% FCOR plus 25% SFF mixture is predicted using the other three of four interleaved groups of 2.30-day blocks with robust ridge regression. Exclude the predicted windows of the current clock before preparing its baseline and learning corrections. Exclude both K2-117 planets together when fitting that system.

## Profile diagnostics

Keep exposures with simultaneous FCOR and SFF in the prior Deep reduction. Require two sampled transit points above 2.5% of peak, at least 63% of the expected integrated trapezoidal area, both flanks and 14 samples in the fit window. Use an exposure-integrated 13.5% linear ingress and egress, local quadratic, and a stationary AR(1) approximation estimated outside the prediction. The locked center, period and duration are identical for every model. Compare the mixed field-corrected curve with uncorrected and individual reductions, local linear fit, and a symmetric 3.5-scatter clip. Project out one arbitrary central spike per event to estimate the remaining wing significance. Also delete the most extreme projected core sample as a severe data-dependent stress. Removing it is expected to bias even genuine events down.

Compare half-normal depth integrals of scale 3,000 ppm. Competing models use the same predicted event area before gaps. They include a single impulse per event at the locked center, 12 integrated exponential tails at three fixed onsets and two timescales in both time directions, and an independent positive impulse in any one of the sampled core exposures of each event with uniform timing mass. Report the best and average flare comparison separately. Gaussian local errors, depth priors and the fixed templates are approximations. These statistics are not astrophysical false-positive probabilities.

## Fixed review gates

1. At least three measured events, joint score ≥4.5, core-projected wing score ≥1.8, score after removing the strongest event ≥3, quiet-window score ≥2.8, each observed campaign ≥1.5, and absolute odd/even discrepancy below 3.3 if measurable. The exact quiet-window definition is in `anchored_model.empirical_cases`.
2. Log marginal likelihood differences favoring the transit must be at least 2 over the fixed impulse, at least −2 against the best flare and at least −1 against independent impulses. The field-adjusted, zero-shift value always determines the verdict.
3. Both campaigns must contribute to a focal trial. FCOR, SFF and the clipped joint fit must exceed or meet 3.5, 2.1 and 3.7, respectively.
4. Known controls must pass gates 1–2 for at least three of four planetary clocks, with no opposite-sign successes. Calibration uses 64 fixed phase displacements for each focal period and both signs. In each case measure an unchanged series, a synthetic trapezoid and a synthetic impulse applied after detrending at the previously fitted depth, using SFF attenuation by a factor 0.89 in the mixed amplitude. Exclude whole windows overlapping the original prediction mask. Keep all outcomes. The control gate is evaluated on shifts with both campaigns and at least the larger of three events or the original number minus one. For each sign independently require at least 20 eligible shifts, transit success ≥15%, blank and impulse success each ≤5%. Off-phase trials are correlated.
5. A pass only justifies considering a separate prediction. Every candidate clock, failed control, sign and low-power outcome is retained. No events are imputed in gaps. A pass or failure makes no change to the prior selection or reserved data.

## Replay

Use the exact previously checked Deep data and the receipt hash in `seal.json`. The artificial test checks the AR precision matrix against direct covariance inversion and verifies that projecting out an arbitrary central impulse equals deleting the exposure. It also tests both signs on transits, isolated pulses, asymmetric flares and empty cases. The synthetic curves serve as computational checks.

```sh
python anchored_freeze.py --check "$SHA"
python anchored_mock.py
python anchored_run.py "$SHA"
python anchored_report.py --check
```
