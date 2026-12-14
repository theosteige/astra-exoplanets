# Prospective K2 timing prediction for EPIC 211716629

This registration targets one dimming sequence at TIC 21247885. Only C5 and C18 were used for discovery. C16 is reserved under the original K2 assignment and the second EVEREST roster. The registration must be independently timestamped before requesting any C16 product of this star. No TESS, ground photometry, imaging or RV values are used here. ExoFOP metadata include six K2 file descriptions. Their payloads remain outside this test.

The clock is exploratory and selected after examining many periods and stars. Seven candidate dimmings span 64 cycles in EVEREST FCOR. PDCSAP and K2SFF show weaker signals in the same exposures. PDCSAP in C18 shows a broad 8.916-day modulation after masking the predicted primary events. The proximity to half the selected period motivates the predefined challenge below. The nominal insolation is sensitive to the adopted temperature and extinction. A timing success would leave localization, stellar parameters, novelty, statistical validation and the habitable-zone classification unresolved.

## Fixed predictions and statistic

Use the 1,024 conditional EVEREST draws from `draws.csv`, ordered by epoch in BKJD, period in days, first-to-fourth contact duration in days, fractional ingress and intrinsic trapezoid depth in ppm. BKJD here means BJD TDB minus 2454833. For draw j, epoch plus an integer multiple of period gives the center. The extrapolation considers cycles 53 through 57. The predicted medians are 3261.39234, 3279.23113, 3297.06992, 3314.90875 and 3332.74753. An endpoint may lack coverage. No post-retrieval choice among fits, epochs or cycle numbers is permitted.

The 131,072 Sobol proposals span end timing shifts of ±0.65 discovery durations, log-uniform durations over 0.60–1.65 times the initial trial, and fractional ingress from 0.04 to 0.40. A linear baseline, correlated noise estimated from the wings and a half-normal 10,000 ppm common depth prior define the conditional model. The star has a median period of 17.8388013 days, nominal duration of 0.966 hours and median depth of 2,813 ppm under this clock. These estimates are conditional on one alias and the transit hypothesis.

Use C16 EVEREST FCOR as the primary series. PDCSAP and K2SFF must be evaluated separately as reduction checks. The scores are correlated and must never be combined as three independent detections. The nominal, reverse-sign, shifted-phase and event statistics are produced by `c16_score.py` and `heldout.py`. Evaluate the posterior-mean long-cadence template without refitting. Off-phase shifts, spaced by a fifth of one cadence, exclude the timing envelope. The corrected statistic subtracts the median and divides by the robust off-phase dispersion floored at one. The empirical rank is one-sided with an added count. Neighboring phase samples are correlated.

## Locked decision rule

A usable event has at least two supported cadences, integrated template coverage of at least 0.40 and one of the five listed cycle numbers. Fewer than three usable events in any reduction yields an inconclusive outcome. Other nominal failures are misses.

1. Every reduction must show a positive dimming score larger than the reverse-sign score. At least one of PDCSAP and K2SFF must reach a corrected score of 2.75 with phase rank at most 0.025, a measured depth between 0.25 and 1.95 times the median prediction and at least two event scores above 0.5.
2. FCOR must pass the same requirements and reach 4.5 with rank at most 0.002 and depth ratio from 0.40 to 1.70. It needs two event scores of at least 1.5, none at or below −1.5, a leave-strongest-out score of at least 2.5 and a reduced depth scatter of at most 5.
3. Fit a linear trend and sine/cosine terms at the 8.916-day modulation and its second and third harmonics in each series. Protect the primary and secondary windows from the regression. Use the fixed four-iteration clipping and masks in `suppress_rotation`. FCOR must retain a score of at least 3.5 and rank at most 0.012, otherwise flag rotation sensitivity.
4. Translate every forecast draw by half of its own period. A secondary dimming score of at least 3.5 with rank at most 0.01 in any reduction flags an additional eclipse and precludes recovery. All other requirements must also pass.

The sealed synthetic tests translate C5 timestamps and inject either sign, or no signal, off the original clock. Two of three positive injections and none of the six other cases passed. The three offsets are illustrative checks of the implementation. They do not estimate survey completeness. Earlier known-planet control forecasts are replayed independently. No recovery criterion may be relaxed after retrieval.
