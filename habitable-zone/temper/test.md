# Reserved-quarter tests

Use whole quarters of Kepler long-cadence photometry, with times in BKJD (BJD TDB minus 2,454,833). The shared library calls the epoch btjd. Use the quarter assignments from the frozen roster. The acquisition routine rejects a different KIC, quarter, time standard or unexpected checksum. A missing FITS leaves a missing observation. Neither missing dates nor disappointing results can trigger reassignment.

## Selection and prediction

This is an exploratory survey with a strict holdout. Use local PDCSAP and SAP regressions, a quadratic detrending check, event consistency, a leave-one-out score, the inverted search and previously published event diagnostics to rank stars. A calendar constructed from discovery controls provides approximate coverage only. Include the actual selection with each registration. All decisions about exclusions and which alias to test precede access to test photometry.

For each science target freeze one ranked dimming and one top-ranked brightening from the same search. Mask all non-benchmark KOIs. The conditional fit uses 65,536 scrambled Sobol samples in period, epoch, depth, duration and ingress near each selected discovery alias. Average the predictive likelihood over 2,048 systematic, equal-weight draws. Effective sample size, trial scores and scatter are local diagnostics. Do not maximize over ephemerides, shifts, durations or aliases in the reserve.

The first batch also includes the seven confirmed benchmark hosts with nominal test coverage, independently of whether the discovery pipeline recovered them. Use a published timestamp forecast to check photometric sensitivity and a second forecast from the blind search, including failures. The latter uses the best matching recovered rank when available, otherwise the strongest unrelated dip. Published candidate stars in this roster serve only for discovery sensitivity checks.

## Decision rule

Use the fixed median discovery prediction, integrated trapezoid with 14% ingress, local linear baselines and an out-of-transit noise allowance. Keep all finite quality-zero samples in both reductions. In parallel test the mixture-of-covariances predictive likelihood. Compare with 384 fixed phase offsets spanning one orbit. Omit phases within 2.5 durations, with fewer than 60% of the primary number of events, or with estimated error above 1.6 times the primary error. Require at least 100 comparable offsets. With add-one correction, at most 1% may equal or exceed the fixed score in either sign. Offsets are correlated. These measures do not account for all searched stars or forecasts.

* Multiple events require a signed PDCSAP score of at least 4, at least 1.6 after the strongest event is removed, a signed SAP score at least 2.5 and a posterior predictive log likelihood ratio against no transit of at least 4.
* A single event has a separate flag only if the signed PDCSAP, SAP and predictive log likelihood ratio reach 5.8, 4 and 9 respectively, and both phase comparisons pass. A single event still needs an additional independent check.
* Evaluate brightenings identically. Report missed, out-of-coverage and known signals. A hit warrants investigation. It cannot establish planetary origin, source location or novelty.

