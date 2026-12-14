# A single simultaneous ground visit to EPIC 211904757

**No independent recovery.** The [fixed signed test](result/status.json) on Las Cumbres Observatory data gives a dimming of 5,518 ppm. The uncertainty is about 5,963 ppm in log flux. The statistic is +0.928, consistent with both no event and the K2 depth. All twelve eligible reductions give the same sign, but they reuse the same five images and the same reference field. The result supplies no planet-validation weight.

## What was observed

The public [Las Cumbres archive](https://archive.lco.global/) holds 269 i′ exposures of 150 seconds from program KEY2017AB-003c aimed at K2-101. Five overlap the forecast for cycle 38 on 2018 February 5. Camera fl12 at Siding Spring recorded the sequence from 0.28 to 13.23 minutes after the predicted center in mid-exposure time. The [forecast](frames.csv) gives about 992 to 1,002 ppm loss during those frames for a depth like K2. All five pass the quality tests. They constitute one visit, during an event also measured in K2 Campaign 16. There is no baseline that night. The primary estimator interpolates from the nearest usable nights on the same camera.

The [assignment](assignment.json) was sealed before obtaining any image. The [measurement](MEASUREMENT.md) and [control lock](control_lock.json) precede control measurements. The [final lock](test_lock.json) was on the remote branch at `04a0466e2a1a11a455d2ac544b832138eccdf73b` by 12:08:11 UTC on 2026 December 14. The [first event request](retrieval_closed/7930527.json) began at 12:08:16.372 UTC. No new threshold or normalization was chosen using that visit.

## What the controls permit

The formal term alone is 1,085 ppm and the frame calibration term is 2,006 ppm. Shared nightly uncertainties, interpolation and the fixed audit multiplier matter. The primary log contrast of 5,534 ppm gives the quoted flux loss after exponentiation. Among 81 off-event contrasts on 21 stars the plus-one dimming rank fraction is 9/82. Among 23 comparison stars on the event visit it is 2/24. All comparison stars that night are within 1.27 standard errors of zero in the primary reduction. The [sensitivity reductions](result/case.csv) span 4,062 to 8,208 ppm and +0.66 to +1.68 standard errors. The model-dependent one-sided upper limits are 17,395 ppm at 95% and 25,272 ppm at 99%. The [pre-opening power analysis](COVERAGE.md) shows why no empirical exclusion or independent detection follows. No 1,000 ppm injection reached three standard errors. The 81 overlapping residuals cannot resolve a one-sided rank below 1%.

An [independent stellar-continuum diagnostic](../../../../../burst211/REPORT.md), received after scoring, used the K2 measurements outside masked windows only. Its February 4 and 6 interpolation predicts a small burst-minus-reference continuum difference in ppm, +11 ± 127 for FCOR, −19 ± 139 for K2SFF and +155 ± 156 for HORNE. Clipped placebo scatter is 134 to 185 ppm and the unclipped FCOR single-cadence value is 442 ppm. Those estimates describe the K2 band and depend on how flares are treated. We leave the frozen ground result unchanged. Combining all other cameras into a flat reference would introduce large continuum and camera offsets.

## Replay

From the research workspace with the package source directory on the Python path, run the following. The first two commands check cached stamps or retrieve the public frames and compare hashes. The last command repeats the control calibration and event measurements against the saved tables.

```sh
proof=b6f9c66371d1250b6876e8e2597538b91244c0c91b2ad649b0e8724c3eccf5f5
python3 -B src/epic211_lco_images.py train
python3 -B src/epic211_lco_images.py closed "$proof"
python3 -B src/epic211_lco_test.py replay "$proof"
```

The offline replay passed for all 37 images. The independent stellar diagnostic is separate from this replay.


## Positive control in another field

A separate [control experiment](../../../../../lcopos/REPORT.md) recovered a known deep planetary transit of WASP-43 b with a five-frame burst and reference observations on six other nights. The visit-blocked depth was 29,601 ± 6,079 ppm against a prediction of 27,589 ppm. Its five matched check stars averaged +5,973 ± 4,303 ppm. This tests bright, deep transits on the same telescope and filter. Camera fa19, the brighter star, a different reduction and a change of focus and binning limit transfer to fl12. The preliminary WASP-52 field saturated and was abandoned at training. A separate offline run verified all 17 stamps and the control outputs.

