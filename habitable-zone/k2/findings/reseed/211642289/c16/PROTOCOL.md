# EPIC 211642289 prospective Campaign 16 recurrence test

## Allocation

EPIC 211642289, TIC 21336595, Gaia 657573550446835712 is the sole new direction. Discovery consists of previously accessed K2 Campaigns 5 and 18 from the [paired survey](../../../coherent) and [reanalysis](../../RESULTS.md). These timings share one strong dip near BKJD 2319.64 and are competing hypotheses. No detection significance from selection is carried into C16. At registration all C16 products for this star remain closed. Only the three named C16 time series for this EPIC can be released. TESS, pixels, external data, other targets and other campaigns are excluded. A separate independent literature clearance and verified remote registration are required before retrieval.

Two other retained leaders, EPIC 211757404 and 211886612, remain withheld from this return test. A new proposal would need to address the former's approximately two-cadence duration and the latter's duration excess and activity with spent discovery data, followed by another public-priority review and independently timestamped registration. This decision stands regardless of the outcome here.

## Forecasts and host scale

Each [posterior file](../parameters.csv) uses the five fields epoch_bkjd (BJD TDB minus 2454833), period_d, duration_d (first to fourth contact), ingress_fraction (each of ingress and egress as a fraction of that duration) and positive depth_ppm. Predict center as epoch plus integer cycle times period. The [forecast table](../forecasts.csv) gives quantiles from the joint draws. Keep correlations when extrapolating. The admissible calendar bracket is 3250 to 3350 BKJD. The nominal 3261 to 3338 interval is solely descriptive. Score all usable observations. In particular, any extra edge visit in the bracket is eligible.

| Clock | Median period in days | Median depth in ppm | Nominal centers in BKJD | J / K flux in Earth units | Area radius in Earth units |
|---|---:|---:|---|---:|---:|
| reseed_full | 26.826417 | 1353 | 3285.383, 3312.209 | 0.773 / 0.751 | 1.25 |
| reseed_half | 13.413399 | 533 | 3271.977, 3285.390, 3298.804, 3312.217, 3325.631 | 1.949 / 1.892 | 0.78 |
| coherent_full | 27.172715 | 1370 | 3270.690, 3297.863, 3325.036 | 0.760 / 0.738 | 1.25 |
| coherent_half | 13.586300 | 1127 | 3270.692, 3284.278, 3297.865, 3311.451, 3325.037 | 1.916 / 1.860 | 1.14 |

The [independent host table](../host_forecast.csv) is an exact snapshot of reports/epic211642289/host_forecast.csv in the parent study at revision 683c6738d5be3a1912e0794fdcdc9b12c1aaee80. Its primary extinction bracket gives M=0.289 and R=0.311 in solar units. J and K bolometric corrections give 3306 and 3282 K respectively. The [physical comparison](../physical.csv) rescales insolation by the period ratio to the power −4/3 and recomputes the area radius from each fitted mixture. The quoted flux ranges omit ephemeris uncertainty, which is small relative to the stellar uncertainty. Area radii condition on the median stellar radius and neglect dilution, limb darkening and grazing geometry.

The J and K optimistic period ranges are 16.42–69.60 and 16.07–68.24 d, respectively. Conservative ranges are 23.40–64.25 and 22.90–62.99 d. Both full-period models are nominally conservative and both half-period models are too hot under every tabulated stellar scenario. A successful hot-period recovery cannot satisfy the habitable-zone criterion.

Each model is independently fitted on its own C5 and C18 epochs in EVEREST FCOR, PDC and K2SFF with a local linear baseline and a correlated noise floor from the off-transit wings. The half periods include all intervening windows. A trapezoid is integrated over 0.02043348 d. The endpoints move independently by up to 0.62 initial durations, the duration has a log-uniform factor from 0.56 to 1.68, and the ingress fraction ranges from 0.035 to 0.35. A half-normal depth scale of 5000 ppm is used. The [convergence table](../convergence.csv) gives effective support in 65,536 scrambled Sobol samples per fit. Each clock uses a 2,048-draw mixture of 1,024 FCOR, 512 PDC and 512 K2SFF draws. The mixture propagates alternate reductions of one photon stream and never multiplies their likelihoods.

## Test statistics

The exact implementation is [r289_score.py](../../../../r289_score.py). Evaluate every clock in both signs without a phase adjustment. EVEREST FCOR is primary. Use PDC and K2SFF as sensitivity checks. Align each time to the PDC grid within 0.0001 d. Require zero PDC and FCOR quality flags, finite flux and more than 500 points in each series. Invalid products or missing archives block completion and do not license substitution.

1. The global statistic uses the symmetric smoothing, clipped rapid-modulation removal and robust scale in search.prep. Predict the mean attenuated depth curve with every eighth posterior draw. Use a template-shift grid finer than one eighth of a cadence over one period. Include shift zero once and keep every neighboring shift. Compare among shifts having at least 40% of the maximum template information. If zero is outside this class or fewer than 400 phases qualify, mark the phase score unavailable. Center on the phase median and divide by the greater of 1 and a Gaussian-scaled median absolute deviation.
2. Compute each one-sided rank as the fraction of eligible phase scores at least as large as the observed one in the nominated direction. Cap four times that rank at one for the four-clock dimming family. Report the corresponding eight-test ranks too. This Bonferroni adjustment controls the nominal family error under phase exchangeability. Correlated shifts and nonstationary spacecraft or stellar noise limit the empirical calibration. Neither the rank nor the formal score is a validation probability.
3. Independently evaluate local windows at the parent full-period mixture's shared and intervening centers using the unfiltered aligned fluxes. A local line is fitted over ±3.65 median full durations, at least ±0.16 d. Estimate a correlated floor from both wings, allow symmetric clipping outside the core, and use common coverage masks for the two models. Each must cover at least half of the mean template area and two points above 10% of a full-depth template. Expected signal-to-noise of at least 1.10 defines sensitivity. Include covered weak windows in the likelihood. A genuinely missing interval supplies no likelihood evidence.
4. For each posterior draw form the Gaussian log likelihood ratio for a signed flux change versus flat, projecting out the local baseline. Weight each event likelihood ratio by 0.93 and add 0.07 for a missing event. Multiply over all covered predicted events, including weak or contrary measurements, then average over draws before taking a logarithm. The full model predicts no changes in its extra windows. The separately fitted half model uses its own ephemeris and depth. A tied half model repeats each full draw between events. Its incremental log evidence compares the same underlying full-depth prediction with and without those extra dips. Quadratic, reset-step and reset-buffer variants repeat the calculation. The last removes samples within 1.15 cadences of a flagged reset or gap.

## Fixed decisions

For each sign and clock, all of these conditions apply.

- At least two covered FCOR events and an available phase score. Require corrected score ≥3.5, four-trial rank ≤0.01 and a ratio of measured to expected depth strictly between 0.30 and 2.0.
- At least two sensitive local events reach signed score 1.0, at least two remain positive when their most influential core sample is removed, no covered event is ≤−1.5 and the common-depth reduced chi-squared is ≤5.
- The primary local log ratio exceeds or equals log 10 against both flat and the reverse sign. Quadratic and reset-step log ratios must be positive. Require a positive buffer log ratio if at least two windows remain covered in that variant.
- Both PDC and K2SFF must have available, positive global scores. At least one must reach 2.0 with one-sided phase rank ≤0.05, measured-to-expected depth strictly between 0.10 and 2.5, two event scores above 0.25 and a positive local log ratio.
- To distinguish a period, additionally require a primary log ratio at least log 3 above every other clock in the same sign. At least one sensitive interleaved interval is required. A full-period recovery also needs the tied half model to lose at least log 3 against the full model. A half-period recovery requires at least log 3 of extra-window evidence in its own fitted model and at least one sensitive extra score ≥1.5.

A qualifying brightening gives a signed-control alert. Exactly one distinguished dimming gives a clock recovery. If a dimming meets the signal criteria without an identified period, report unresolved period. If no clock has adequate coverage, report insufficient coverage. Other cases are misses. A recovery is held-out photometric support only. It cannot establish a planet or its host.

## Rehearsal and replay

The [known controls](../known.csv) use catalog ephemerides on spent PDC observations of K2-343 b, K2-343 c and K2-124 b. All six campaign and planet combinations favor dimming, with formal phase scores of 2.15–14.71 and one-sided ranks below 0.007. These are fixed-clock diagnostics, outside the EPIC 211642289 family.

The [full rehearsal](../signed_controls.csv) retains all 21 inputs and eight directional tests per input. Idealized 220 ppm white-noise controls distinguished all four injected dimmings and flagged all four brightenings. A blank input and an isolated event both missed. Hiding every interleaved window left an unresolved period, and losing all predicted windows gave insufficient coverage. In a second rehearsal using one shifted EPIC 211642289 C5 noise realization, all eight signed injections missed one or more cuts. The full dimming injections reached 3.38 and 3.91 with four-trial ranks 0.00076 and 0.01206. The former missed the score cutoff and the latter missed the rank cutoff. Thresholds remain as implemented for the ideal and noisy rehearsals. These tests have limited power at the prospective depths. A miss cannot exclude all small planets around this star.

From the K2 directory, use the [discovery cache instructions](../../RESULTS.md) and a single numerical thread. Replay the forecasts, tests on synthetic and spent data and seal verification with the first three commands below. The last command is for an already released, locally cached C16 test only. Reacquisition needs the same authorization record and the additional flag --retrieve. A sealed test without authorization must remain unopened.

```sh
python r289_predict.py
python r289_controls.py
python r289_register.py --verify "$seal"
python r289_test.py "$seal"
```
