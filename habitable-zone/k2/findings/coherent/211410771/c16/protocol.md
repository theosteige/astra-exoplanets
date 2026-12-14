# EPIC 211410771, independent Campaign 16 prediction

## Selection and exclusions

This is the second star advanced from the [two-campaign survey](../../../../COHERENT_SEARCH.md). The survey selected many more brightenings than dimmings. This star is fifth in the ranked dimming list and was chosen after examining the discovery results. It has four apparently small events and a bright host, and retains all four on the common quality-zero intersection. FCOR scores are consistent between three local continuum models. This selection is exploratory. All quoted scores are conditional and cannot establish statistical validation.

The same direction appeared in two TESS rosters. An unrelated preliminary TESS clock near 21.2333 d was disclosed during the overlap check. We used no TESS measurements or dates as input. No TESS exposure, including the reserved sector 44, may be opened here. Only EPIC 211410771 in K2 Campaign 16 is proposed for testing. The [overlap ledger](../../../../design/coherent/checks.csv) places the nearest previous Campaign 16 use 1,234.7 arcsec away and the nearest other eligible target 879.9 arcsec away. The full prior-art review must clear the signal and the private remote must verify the registration before retrieval.

The identifiers are TIC 443965408, Gaia 602102879587825536 and 2MASS J08400985+1148136. The rough geometric radius at a stellar radius of 0.287 solar is 0.57 Earth radii. This estimate omits dilution, limb darkening and impact parameter. Radius and irradiation remain conditional on the clock and host.

## Original results and new diagnostics

The immutable [discovery leader](../../leaders.csv) has a period of 35.21527764 d, duration of 0.089492908 d and epoch of 2329.472774 BKJD. Its original FCOR and K2SFF scores are 5.51 and 4.76. [Fitting the additional two events](../../anchor_aliases.csv) after conditioning on one event from each campaign favors 32 cycles between the anchors. The zero-flag FCOR score from the additional two alone is 3.88. At 53 cycles the resulting 21.262 d alternative gives a score of −1.20 in its four other events. The opposite phases on the 35.215 d clock have no corresponding train of dips.

[Separate local estimates](../summary.csv) give 380 ± 58 ppm in FCOR, 378 ± 79 in K2SFF and 234 ± 106 in PDC on intersected quality flags. PDC is weak and its first measurement has the opposite sign. [Four custom aperture models](../sap_summary.csv) predict the raw response as a function of time and the two spacecraft position coordinates. None of the four events or their intermediate phases enters training. The spline model with the smallest overall off-event scatter gives 340 ± 67 ppm. Three local polynomial models give 364 to 408 ppm. The first Campaign 18 measurement is negative in those three and weakly positive in the spline fit. The same photons feed all estimates, so their likelihoods cannot be combined as independent evidence. A detector or stellar explanation is still plausible. Signal localization has yet to be established.

## Forecast

Time is BKJD, BJD TDB minus 2454833. The [FCOR timing posterior](../draws.csv) is conditional on cycles 0 and 1 in Campaign 5 and 31 and 32 in Campaign 18. Each draw contains the BKJD epoch, the period in days, the total first-to-fourth-contact duration in days, ingress duration as a fraction of total duration, and measured flat-bottom depth in parts per million before a dilution correction. All test centers are epoch + cycle × period.

The model has local lines in fixed discovery windows of radius 3.65 trial durations, a correlated noise component derived from their wings, and a symmetric trapezoid integrated over 0.02043348 d. Uniform endpoint shifts extend ±0.62 trial durations around the two extreme centers. Log duration is uniform over 0.56 to 1.68 trial widths. Each ingress or egress spans 0.035 to 0.35 of the total width. A half-normal prior on depth uses scale 1,200 ppm. A scrambled Sobol grid of 65,536 proposals yields approximately 1,694 effective draws. The [sensitivity table](../parameters.csv) compares alternate masks and reductions.

| Cycle | Median BKJD | Central 95% timing interval | Conditional standard deviation |
|---|---:|---:|---:|
| 27 | 3280.281879 | 3280.265068 to 3280.299360 | 11.79 min |
| 28 | 3315.496949 | 3315.479878 to 3315.514724 | 12.14 min |

The medians of the individual fit parameters are epoch 2329.475359, period 35.215047 d, duration 0.084122 d and depth 332 ppm. Covariance affects the medians of predicted times. Their uncertainties omit model selection and transit timing variations. There is no campaign-specific timing search or phase adjustment.

## Rules

Acquire only the designated EVEREST first table, MAST long-cadence light curve and K2SFF default aperture text. Equivalent MAST endpoints for identical products are allowed. Use common zero FCOR and SAP quality rows with finite flux for the individual reduction, matched to the MAST time array within 0.0001 d. Record endpoints, times and hashes. Calculate the fixed phase scores in both signs using every eighth posterior draw and the [translated-template procedure](../../../../heldout.py). Use all 2,048 draws for the [local calculations](../../../../coherent771_model.py).

Each window must have at least two supported exposures and covered template area of at least 40% of a full-duration box. An FCOR window must also have expected root-mean-square signal-to-noise at least 1.35. If either FCOR window fails sensitivity or either window in any reduction fails coverage, record insufficient coverage. Alternate reductions require measured support regardless of their expected sensitivity.

For each supported, sensitive window compute the likelihood ratio of the predicted dip to no dip after projecting away the continuum. For positive depth vector h, fractional light variation y in ppm and projected precision K, the log ratio is −hᵀKy − hᵀKh / 2. Mix each ratio with 10% unit likelihood for a missed or lost event. Multiply across windows with a shared parameter draw and average over draws. Unusable windows have unit likelihood. Repeat with reversed sign, reset-specific intercepts, a guard removing exposures within 1.15 cadences of pointing corrections or gaps, and a quadratic baseline.

The exact decision is in [assess_all](../../../../coherent771_score.py). For recovery require the FCOR dimming score to exceed the brightening score, reach 4, have translated rank at most 0.0025, depth ratio strictly between 0.35 and 1.8, and both local event scores at least 1.5. The depth discrepancy must be at most 2.5 combined standard deviations. Require joint predictive log ratio at least 2 and positive log ratios with step and quadratic baselines. Both other reductions must favor positive dips over brightening. At least one must reach 2.50, rank at most 0.025, depth ratio strictly between 0.20 and 2 and both local event scores above 0.35. With adequate coverage, failure is a miss. The reset buffer is diagnostic. No other ephemeris, aperture or lower threshold can reverse the verdict.

The [injection checks](../injections.csv) use 13 translations of Campaign 5 with the original events and half phases excised. Three dimming injections passed, eight missed and two lacked coverage. The brightening injections and untouched controls each had eleven misses and two coverage failures. They are dependent copies of the same photometry and omit upstream pipeline attenuation. Treat their low success rate as a warning about sensitivity. Neither an isolated weak positive nor a failed prediction measures the astrophysical false-positive probability.

## Reproduction

From the K2 root, set the SEAL environment variable to the independently recorded SHA-256 digest of the seal. Use the project Python dependencies with assertions enabled. The following commands restore only previously studied Campaigns 5 and 18 if missing and reproduce their analysis.

```sh
python coherent771_register.py --verify "$SEAL"
python coherent771_register.py --restore "$SEAL"
python coherent771.py
python coherent771_aperture.py
python coherent771_model.py
python coherent771_score.py
python coherent771_register.py --verify "$SEAL"
```

The registration was created once with `python coherent771_register.py --register` and cannot be overwritten. After independent release, `python coherent771_test.py "$SEAL" --retrieve` obtains the designated Campaign 16 files and checks any archived verdict on replay. Omitting `--retrieve` requires the local campaign cache and disables networking.
