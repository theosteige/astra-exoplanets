# C17 forecast for EPIC 212609826, TIC 178927572

The question is whether an approximately 17.954 d signal from the five apparent C6 transits will recur in C17. This is a conditional recovery test. It cannot establish that the clock is a planet, quantify its astrophysical false-positive probability, or establish novelty.

## Selection and timing

The primary release split assigns C6 to discovery and C17 to testing. The search found a five-event clock in K2SFF. This target survived checks on its C6 PDC, EVEREST and target-pixel measurements. The data reductions share photons. The target is a fast rotator, twice the nominal period is close to 81 stellar rotations, and several flares contaminate the local baselines. At the chosen clock the depths after rotation correction remain coherent. None of the usable comparison clocks displaced by 1 to 38 measured rotation periods in either direction produces a comparably strong dimming. An unfiltered brightening can be comparably strong. The 1 to 2 sampled points per event and the many discovery trials are major limitations.

The forecast uses C6 PDCSAP only, with the original K2SFF clock setting the local integration domain. The model subtracts a five-harmonic stellar fit over ±3 d that excludes a ±0.16 d neighborhood of each event. It rejects positive flares above 3.5 local noise scales and fits a local quadratic background. The posterior is conditional on four elapsed orbital cycles. The finite-exposure trapezoid, single common depth, fixed quadrature and 1,024 frozen predictive draws are in the accompanying code and table. BKJD means BJD on the TDB scale minus 2454833. The campaign dates in the [mission notes](https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html) imply orbital cycles 54 through 57. The C17 1σ timing uncertainty grows to about two hours. The event itself lasts roughly one hour.

## Test

Retrieve only the designated C17 products after externally committing the input digests. Primary data are MAST PDCSAP, finite positive samples passing the bit mask 1130799. The secondary check uses the K2SFF default aperture. Both reductions use the same fixed waveform filter at every phase. Fit a five-harmonic, linearly trending stellar model at 0.44344162 d over ±3 d around each 0.25 d time bin, omitting its central ±0.25 d. Take the largest of the local residual scale, global robust scatter, adjacent-difference scale and 200 ppm for the noise, then cap standardized residuals at ±6.

For each of the 1,024 C6 draws compute a Gaussian log likelihood difference relative to no transit using the predicted loss in each C17 exposure. The primary statistic is the log of the mean of the likelihood ratios across all frozen draws. It penalizes the width of the prior timing uncertainty. The off-phase test repeats this entire calculation at shifts of k times the median forecast period divided by 881 for integer k from −440 to 440, excluding shifts within ±0.5 d. Calculate the plus-one rank and repeat with the sign reversed. Nearby shifts are correlated. The rank is a conditional diagnostic, not a survey-wide significance.

Use the C6 draw with greatest C17 likelihood for the following predeclared event and depth diagnostics. No subsequent period, phase, duration, depth window or data filter may be used to change the verdict. The depth statistic is the weighted linear depth at this template. Count only events with at least 35% integrated coverage for the event count, positive count and depth consistency. Apply all the following gates equally to dips and rises.

* Log mean likelihood ratio greater than 5 and corresponding shifted-phase rank at most 0.005.
* Common-depth score at least 5 and score after omitting the strongest event at least 3.
* Three or more covered events, at least three with the predicted sign, and reduced depth scatter χ² at most 4.
* Fitted depth between 45% and 165% of the C6 median inclusive.

For a recovery the dimming must clear all gates, the brightening must fail at least one, and the primary log mean likelihood ratio must be larger for dimming than brightening. The K2SFF series must also show a dip with score at least 3.5 and at least two covered positive events at the exact draw identified from PDCSAP. No independent evidence multiplier is assigned to this second reduction. Missing data or an unavailable required product leaves the test inconclusive. A usable set of observations missing any requirement is a miss.

## Scope

A synthetic approximately 6,100 ppm dip injected into shifted C6 measurements was recovered by this test using three events. The code includes this diagnostic. All performance measures on C6 are exploratory. No C17 photometry, pixel data, external TESS measurements, RVs or ground photometry entered this forecast. The designated ExoFOP K2phot upload can be checked for prior reporting after the timestamp. It cannot count as independent recovery. External archives remain closed pending a separate registration.
