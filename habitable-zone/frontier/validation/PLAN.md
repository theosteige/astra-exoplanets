# Frozen recurrence test on FFI-only stars

The exploratory discovery sample uses only the earlier TGLC data on 14,718 science directions. No later observation entered target selection or the decision rules.

## Assignment and chronology

Keep all rows admitted by frontier_predict.selected on the initial fits. Apply the same criteria to both signs. The second fit cannot remove a trial, even where the recalculated radius exceeds the mission limit. There are 232 clocks on 60 stars, comprising 76 dimmings on 25 stars and 156 brightenings on 36 stars. One star contributes both signs. Many clocks share early events. This balance warns of a high false alarm burden.

Each row has an aperture fit with 2,048 joint draws in samples, in the order BTJD, period in days, first-to-fourth contact duration in hours, fractional ingress, signed depth in ppm. A positive depth denotes a dip. Unsigned summary depths in forecast.csv.gz take the separate sign. The calendar in cycles.csv includes cycles within 17 days of each assigned midpoint. Evaluate the full prediction on actual exposure centers including any additional boundary cycles. The times alone establish coverage.

The early.json inventory binds discovery sectors and hashes. The priority.json file binds preliminary checks of every dimming target. No matching planet emerged. A truncated ExoFOP response for TIC 131798951 required a successful retry. Seven entries for TIC 349827821 concern Gemini speckle images and curves under tag 437825. A survivor requires a deeper file inspection and recheck of aliases, neighbors and literature. A Skydex numeric substring belonged to an unrelated target.

After the seal is committed and independently verified, open only the 220 sector-specific MAST TESSCut URLs in access.json (S56–110). Instrument response and static Gaia fields have been checked separately. Times use TDB and a target-specific barycentric correction. Preserve retrieval attempts, original and physical hashes. Retry errors at the same addresses. Record missing sectors without substituting other visits, epochs or search intervals. A gap is missing evidence. Observed windows without the predicted dips count against a forecast.

## Scoring

Use a fitted pixel response including linearized motion, a static response and a small background-subtracted aperture. Propagate field stars from Gaia DR3. Retain finite quality-zero exposures without clipping individual brightenings or dimmings. No ephemeris enters extraction. Use a local affine baseline and a quadratic stress test. The primary statistic averages a smeared trapezoid over 512 regularly spaced samples from the prediction. Integrate predictive and inverse log likelihoods over all 2,048 draws at a common clock across visits. No recentering or additional jitter fit is allowed.

Require four exposures on each side of the time guard and at least 53% of ideal template energy. Combine repeated coverage of the same event before the deletion test. Calibrate on matched off-phase trials with a noise scale floor of unity. Start with 2,048 offsets and increase to 65,536 for a primary score above 3.9 with at least two cycles. Nearby phases are excluded. Many offsets overlap, so this measures tail area on the observed series. The offset count is numerical resolution. Both signs receive the same tests.

All requirements below must hold to advance under frontier_release.decisions.

* At least two eligible cycles, two positive contributions in the predicted direction, and no cycle over 80% of information.
* Primary calibrated score at least 5 and at least 2 after dropping the largest favorable numerator. One-sided phase tail times 232 below 0.05 on the full offset grid.
* Small aperture and quadratic scores at least 2.5 and static response score at least 3.
* Predictive log likelihood difference at least 5, inverse below 0, event consistency probability above 0.001.
* Relative amplitude between 0.35 and 1.8 and agreement with unity within 3.5 calibrated standard errors. Report any clock recovery failing the depth rule separately.

## Controls and limits

Six controls reuse seven previously studied images of other stars. HATS-7 b passes. TOI-5143 c reappears strongly with a depth discrepancy. K2-43 b misses the strength cut. K2-124 b and K2-332 b have limited precision or coverage. K2-242 b has a poor timing extrapolation. Keep all six. Translated trials in injection.csv.gz apply a randomly selected clock draw to previously used light curves in both signs following extraction. They test integration and noise treatment. They cannot establish completeness on any new star or measure losses from blending or detector response.

A passing brightening is a false-alarm warning. A passing dimming nominates a direction for scrutiny. Require the original mission's size, insolation, priority, instrumental, neighbor, astrophysical and validation checks before a claim. Never reuse this interval as a blind test after opening it.
