# EPIC 211407372 comparison release

The sole purpose of this release is to measure the efficiency and false-alarm behaviour of a signed single-event scan before considering any new exposure of the target. Only the 100 rows of [independent.csv](independent.csv) are released for this step. Each was used earlier as a K2 discovery target with both C5 and C18 in the original training sample. Here only the exact earlier C18 light curves are reprocessed. No comparison pixels or earlier holds are released. There is **no** access to EPIC 211407372 C18, any other K2 measurements or any other archive under this protocol.

## Sampling and non-independence

The first comparison sample contained 100 previously spent C18 stars within one magnitude of the Kp 14.411 target and without previously catalogued planet flags at original selection. The first-stage scores are exploratory and helped develop the shape guard. The highest-scoring positive comparison was a separate discovery at EPIC 211904757. It remains in the sample. Both signs are preserved together for every star.

The new comparison sample uses the next 100 previously spent stars by absolute difference in Kp, excluding all first-stage stars, known planets and control flags. Each star lies at least 315 arcsec away from all earlier selections and over three degrees from the target. No star is on the expected target channel 53. Spacecraft common-mode effects can be measured. A channel-specific effect cannot be excluded using this ensemble. The new stars are generally fainter. Report the actual magnitude and coverage distributions with the results. These are disjoint stars under a shared observing calendar. Earlier survey use of their discovery light curves precludes claiming wholly independent space-mission data.

## Test frozen for the second sample

For each star score the unmodified observations and, at the same fixed random epoch in [trial.csv](trial.csv), one simulated 2330 ppm transit and one equal brightening. The [shape](../template.csv) is the orbital-posterior mean, integrated through a long-cadence exposure. The [time density](../clock.csv) is derived from C5 and the public C18 calendar, with no target duty information. The draw is restricted to the original broad calendar trimmed by one day at each end. Trials landing in gaps stay in the denominator. Injections multiply each reduced series before the local fit. They measure conditional sensitivity without propagating new signals through the original pipelines. All comparisons use the same times for both signs.

The score from [fill_return_score.py](../../../fill_return_score.py) is computed across the entire 3416–3472 BKJD grid at one-quarter cadence. Earth and solar units are not needed in this test. Require 1,000 good points and at least 18 percent trial coverage separately in EVEREST FCOR, K2SFF and PDCSAP. The FCOR prior mass covered must be at least 0.22. Otherwise record inadequate coverage. Quality must be zero in the official product. Exclude unusable EVEREST cadences separately and retain EVEREST-only outlier flags to test astrophysical excursions. Use only one FCOR Student-t location alternative with 24 degrees of freedom and seven relative depth values. Sum the full grid with the trial timing weights. Missing prior mass contributes unit likelihood. Never multiply evidence across reductions that share pixels.

A local positive requires the pre-existing morphology and alternative reduction vetoes, a trial-adjusted Student reference tail below 0.001, integrated log score at least 3 and log weighted local score at least 2.3. The detector fit simultaneously projects the signed template and a local polynomial in time and measured pointing onto raw SAP. The unchallenged star statistic is the smaller of integrated log score and weighted single-grid log score plus 1.5. A missing compatible raw SAP peak scores minus 1000. Record both signs. The Student reference is a diagnostic, not an empirical guarantee.

The first comparison sample produced 0 positive and 8 inverted local passes among 95 usable stars. Add a veto at the already selected single peak only. No alternate peak is considered. [fill_flare.py](../../../fill_flare.py) fits a common local linear baseline and the signed exposure-integrated transit, or a bank of two-sided exponential pulses with rapid rise and slower decay in either time direction. With a nonnegative signed amplitude, the transit must improve the fitted log likelihood over the best flare by at least ln 3. This is a shape diagnostic and carries no prior odds. A veto scores minus 1000. Both signs and all unchallenged scores remain on record. No star may be removed because of its score.

For each simulated trial use the larger of the two challenged unmodified scores from each other usable comparison star. A recovery needs the local gates, a challenged paired rank p at most 0.02 with at least 75 other comparison stars, no opposite local challenged pass and an epoch match within 0.041 d. Use one plus the number at least as large divided by one plus the number of usable comparison stars. This is a conditional empirical diagnostic. Magnitude differences and correlated instrumental noise limit an exchangeability interpretation.

The secondary matched-noise experiment rescales the deviations from each reduction's median by 335.901 divided by the unmodified FCOR short-time scatter, clipped to 0.075–3.0. Repeat all three scores and both signs with its own rescaled null. This changes true stellar variability along with noise and cannot be treated as a new independent observation. Keep the fixed physical-depth, unscaled result primary.

## Quality gate

- Each known C5 K2-117 planet needs aggregate clipped z above five and more positive than negative events in FCOR, SFF and SAP, at least one known event with the correct sign preferred over the pulse family, and none passing the inverted shape challenge.
- At least 75 of 100 whole stars must be usable in each of the pilot, unscaled and matched-noise groups. The fraction of those stars passing either sign's challenged local requirements cannot exceed 0.05.
- In the pilot 250–450 ppm scatter group at least 20 stars and 10 recovered injections are required in each direction. This benchmark was selected after viewing that pilot.
- In the independent sample the primary unscaled 125–450 ppm group with geometric support must recover at least two injections in each sign for which there are ten or more such cases. If this group is smaller, tabulate its low power explicitly. The secondary scaled sample must recover at least ten of each sign, counting every attempted star.
- Report exact binomial intervals, magnitude, cadence counts, missing events and both signs. Cases with inadequate coverage remain in the overall denominator. No pooling across signs or counting multiple projections as independent.

A failed quality gate keeps the target closed. A successful quality gate still requires a separate forecast lock, an independent timestamp and authorization before C18 target retrieval.

## Replay

From the K2 package root, use the hashes in the respective registration receipts. Replay the previously authorized discovery stages first, retaining their exact checksums. The analysis scripts are offline after authorization. The second-stage program never contacts the archive.

```sh
python fill_return_data.py "$C5_PIXELS"
python fill_return_controls.py "$C5_PIXELS"
python fill_return_challenge.py "$C5_PIXELS"
python fill_return_verify.py --check "$COMPARISON_SHA"
python fill_return_verify.py "$COMPARISON_SHA"
```
