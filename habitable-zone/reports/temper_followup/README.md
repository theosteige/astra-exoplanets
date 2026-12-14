# Why two single-quarter signals failed

Both were selected after reviewing multiple flagged periods, so these diagnostic tests cannot establish a new detection. They explain why a large score at a single predicted time was insufficient. The registered phase tests and predictive likelihoods stand. Dimming is positive. Times in these Kepler files use BKJD even where the model field inherited the name btjd. PDCSAP and SAP use the same photons.

## KIC 10959297

At the 290.0735-day trial, quarter 11 at BKJD 1033.7981 gave 330 ± 67 ppm in corrected photometry and 291 ± 86 ppm in aperture photometry. The former is 4.95 formal errors, with 0.036 of the available phase controls as large and a marginalized log likelihood ratio of −3.20. The [original table](../../temper/fourteenth/blind/scores.csv) includes both signs and all test opportunities.

The star varies strongly. Its strongest out-of-window timescale in quarter 11 was 23.18 days. The reference time falls on a rise of roughly 9,000 ppm that is monotonic in the available quarter-duration bins across the local region. In [local fits](10959297/local.csv) to the same corrected points, the inferred depth with a line fitted over ±2 durations is −84 ppm, compared with +278 ppm over ±3.05 and +493 ppm over ±5. Quadratic fits give +82, +39, and +173 ppm. These are simple linear fits with common weights and independent-error diagnostics. Their nominal errors omit the correlated stellar variability. The registered estimator used additional weighting. Its value is recorded separately.

A two-component Matérn 3/2 Gaussian process trained away from the central window, with an exposure-integrated trapezoid and a fitted quadratic baseline, gives −27 ± 88 ppm in corrected flux and −3 ± 89 ppm in aperture flux. Each position lies in the body of 781 [comparison measurements](10959297/empirical.csv). The Q1 predicted center has no usable coverage and is omitted from the combined diagnostic. Treating the measured depths as independent given the noise fit, a constant depth across the four covered quarters has a nominal chi-square tail probability of 0.0098 for the corrected flux, 0.258 for aperture flux. These tail probabilities have selection bias. The additional times implied by divisors 2 through 12 have a maximum corrected-flux score of 1.92. There is no reliable 290-day recovery.

## KIC 6936966

The trial was 399.8633 days with an expected duration of 23.47 hours and depth of 140 ppm. The trial does not match the previously rejected 36.472-day KOI 7797.01, which was masked. Quarter 12 produced 74 ± 20 ppm in corrected flux at the registered phase. Its empirical phase tail was about 0.054 and the predictive log likelihood ratio was −5.35. See the [eighth release](../../temper/eighth/blind/scores.csv).

With the same type of correlated-noise check, the quarterly corrected-flux scores are 1.77, 2.30, 0.71 and 5.99 for Q3, Q8, Q12 and Q16. Q12 gives 21 ± 30 ppm in corrected flux and 12 ± 40 ppm in aperture flux, with empirical dimming tails of 0.216 and 0.394. Removing Q16 leaves about 49 ± 21 ppm and 48 ± 25 ppm respectively. A single strong discovery event drives the result. The [additional epochs](6936966/extra.csv) predicted at integer divisors through 12 are also weak.

## Reproduction

Use the same local cache and original allocation as the registered tests. Run `python src/temper_6936966.py` followed by `python src/temper_6936966_audit.py` for the first investigation. Run `python src/temper_followup.py 10959297` for the extended analysis of the other star. The local regressions in the latter include the full range of window lengths. Both use the already spent quarters and require exact source digests.

The empirical injection columns measure conditional linear-filter response using the fitted covariance and original timestamps. They leave detrending and outlier masks fixed. They do not measure completeness of the discovery survey.
