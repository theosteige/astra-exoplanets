# Discovery audit of the two apparent K2 singles

These are exploratory checks on the discovery exposures, following the [six-star search](../../fill/RESULTS.md). All estimates concern the old K2 C5 or C6 and already released TESS products. No return campaign data, including forecast-coverage measurements, entered this audit. All epochs use BJD TDB minus 2454833.

## Missing repeats

The discovery filter assigned zero weight at several predicted epochs because it lacked enough support to fit a window. Individual samples can still rule out a large predicted dip. We evaluated the same integrated trapezoid on every measured cadence, using a local linear baseline outside ±0.14 d within ±0.55 d. The quoted local errors scale with the off-event median absolute deviation. [The complete table](clock_missing.csv) preserves both signs, the registered mask, zero-flag samples and the variant allowing only the EVEREST outlier bit.

* EPIC 212663784, 19.94495 d, would require 21,413 ppm. At 2393.8542, 2433.7441 and 2453.6890 the unflagged estimates are 3,064 ± 2,405, 795 ± 1,702 and −702 ± 1,306 ppm. Its apparent event centers on 2413.7991. The deepest sample carries flag 4194304, followed by a gap. Reject this clock.
* EPIC 211407372, 41.00052 d, would require 2,276 ppm. Four zero-flag samples constrain the extra event at 2324.2110 to 295 ± 224 ppm. Reject this period. The same discovery data previously rejected 47.94376 d from an unrelated 2317.2631 pairing.
* The 2365.22 dip itself contains five zero-flag mission measurements. The final three carry 16777216 in EVEREST. That pipeline marks a rejected outlier with bit 25 and bad input with bit 23, as specified by its [definitions](https://github.com/rodluger/everest/blob/master/everest/config.py#L49-L58) and [FITS writer](https://github.com/rodluger/everest/blob/master/everest/fits.py#L175-L181). The missing PDCSAP samples immediately after the event and conflicting baseline estimates preclude treating a pipeline score as a significance.

## Pointing and other stars

The five cadences 110418–110422 immediately follow a thruster flag at 110417. The [exposure table](stamp.csv) includes the subsequent missing PDCSAP samples. [Mission flag definitions](https://github.com/lightkurve/lightkurve/blob/main/src/lightkurve/utils.py#L137-L154) distinguish desaturation, fine pointing, two rolling-band flags and two thruster flags. The target has zero values for all five mission flags during the dip. There was no spacecraft desaturation on any of the 685 earlier PDC comparison products in the interval. Ten to thirteen stars per cadence carried the aperture rolling-band flag during the event, none on the target.

We verified 2,531 C5 K2SFF discovery files and 685 C5 PDC discovery products against their [receipts](sources.csv.gz). For each center use a five-cadence core and two six-cadence sidebands at offsets −9 to −4 and +4 to +9. A line through the sideband centroids predicts the mean at sampled core times. Require four core and three samples on each side, then standardize within each star using its campaign median and median absolute deviation. Count both signs and compare with all usable windows at least 10 cadences away. Adjacent windows overlap. The results are relative ranks.

The nearest grid center to BKJD 2365.2214 is cadence 110421. Of 2,530 other stars, 34 had positive and 42 negative scores beyond three robust scales. At least this high a dip rate occurred in 2,325 of 3,495 reference windows. Centering at 110420 aligns the five post-thruster samples and yields 38 versus 37. None of 27 neighbors within one degree crossed ±3 at either alignment. PDC at 110421 gave 14 dips and 7 brightenings among 637 usable stars, with 493 of 3,516 reference windows at least as dip-rich. [Full comparison](tallies.csv).

K2fov predictions reproduce all 685 PDC channel assignments. The independent reported C5 dip on EPIC 211732823 lies on channel 44, about 5.5 degrees away, according to its archival direction. No observations of that star were used. Among the 22 other SFF stars on the target's channel 53, none exceeded either threshold. One of 36 on channel 44 did. No earlier PDC comparisons had channel 53. The check is insensitive to a highly localized defect at the target itself. [Channel results](channel_epoch.csv).

## Raw aperture flux

For every five clean exposures immediately following a thruster flag, exclude a ±3.85-cadence block before modeling the background. With quadratic time trends at short scales and quartic trends at longer scales, the [post-thruster audit](post_reset_target.csv) gives 1,828–1,861 ppm for EVEREST and 1,826–1,835 ppm for K2SFF. None of 117 or 127 comparable runs has a larger absolute score. The two reductions use the same photons. PDCSAP gives 4,056–4,378 ppm, with 7–10 of 125 other runs as significant in the same direction.

A fifth-order position model plus cross-track terms applied to raw aperture flux gives 1,530–1,894 ppm over 0.78, 1.7 and 3 d scales. Cubic position models show lower signal-to-noise. Quadratic fits have large extrapolation errors and inconsistent signs. All variants remain in [the full table](post_reset.csv.gz).

Independent local fits predict each exposure from neighboring positions in the same star, excluding the event block. Solve a clipped weighted local regression in time, along-track and across-track coordinates. The 1.5 and 3 d models give 1,525–1,730 ppm deficits with either motion corrections or measured centroids. No equally high or low score occurred in 125–127 other eligible post-thruster blocks. The narrow 0.8 d neighborhood lacks support for the full five samples. [Neighbor support](interpolation_support.csv) and [results](interpolation_target.csv) show the uncertainty. This local cross-validation does not establish a survey-wide false-alarm rate.

## Competing periods

We evaluated 327,680 log-spaced periods within the provisional optimistic zone at fixed C5 epoch 2365.2214, duration 0.093638 d and 2,200 ppm amplitude. Compute a fixed-depth Gaussian score on the four released TGLC profiles. A prior C5 event supported by the profile contributes a nonpositive log penalty if disfavored. As described above, this approximation misses the 41 d exclusion in sparse windows. Values are diagnostics before a physically calibrated absence penalty.

Independent circular shifts of the nonzero filtered profile in each TESS sector preserve usable windows and change the phase of the structure. The maximum log-likelihood gain 8.25 is ordinary among 511 shifted trials, one-sided rank probability 0.760 with the observed trial included. The C5-conditioned log-mean gain is 0.235 with rank probability 0.410. The inverted case has rather larger conditional gain 3.697, also ordinary for that sign. [All tests](phase_stats.csv) include both directions. The null conditions on the already selected C5 anchor and these observation times. It cannot quantify the survey false-alarm probability.

The leading periods at 63.8252 and 81.4185 d carry roughly 3.4 and 1.8 percent of these diagnostic weights in neighborhoods spanning ±2 durations of drift at the last epoch. Mode neighborhoods can overlap. Neither peak establishes a period. The TESS reductions, ±0.007 d epoch changes and duration and depth changes give 0.619–0.655 conditional geometric coverage of at least one event in the generic C18 calendar, with unknown gaps and detection efficiency. These estimates use no C18 data. [Model summary](phase_models.csv).

## Replay

Run the following after the [parent search](../../fill/RESULTS.md). The ensemble routines check the earlier discovery SHA values and require the old local archive files.

```sh
R=d6e58789713c5f184be3f575c0e30de0a9abd3a97d83c2f256205476b055304f
python fill_missing.py "$R"
python fill_ensemble.py
python fill_channels.py
python fill_roll.py
python fill_match.py
python fill_alias.py "$R"
```
