# EPIC 212609826 in TESS

## What is being tested

Treat all K2 campaign 6 and campaign 17 measurements as discovery data for this test. The earlier registered joint campaign 17 criterion failed even though its primary statistic passed. This record leaves that outcome unchanged. The TESS test asks whether the K2 timing, shape and depth distribution predicts the independent TESS photons. Success here would support recurrence. It could not establish the nature, location, size or mass of the occulter.

The two sectors were selected from pointing geometry. Only frame names from the STScI listings and optical models for this sky position have been used in advance. The candidate is outside the previous TESS search regions in our working sets. No alternative TESS reductions of this star have been searched. The 7 comparison images cover 6 different stars. They have no detector pixels in common with this target.

## Prediction

Calculate BTJD as epoch_bkjd minus 2167 plus the integer cycle times period_d. Use all 4096 equally weighted joint rows in the K2-only posterior. In each row expose a trapezoid over one actual FFI duration, with depth_ppm at the flat bottom, duration_d between first and fourth contacts and ingress_fraction on each side. No shift, broadening or selection of an ephemeris is allowed at prediction time. The alternate 2048-row posteriors omit K2 events within one and two cadences of a reset, respectively. The archive filenames are approximate UTC start times. The analysis uses barycentric midpoints with the camera correction replaced by the Earth's light time toward the target. The omitted TESS to Earth component is of order a second.

## Reduction and decision

Use both TESSCut stamps in full at spacecraft quality zero, finite central pixels, and the assigned sector and detector. Apply the same optical model and spatial extraction as on the other fields. A simultaneous weighted fit to the flight response of Gaia neighbors, sky polynomial and two scene-motion modes yields the primary flux. Static-weight fits and the 1.55-pixel aperture share these photons and serve as sensitivity checks.

Fit up to three harmonics of the K2 rotation period of 0.44344162 days plus a constant and drift within 2.12 days on either side. Apply two passes of symmetric 4.5-scale baseline clipping outside the protected core. Project a local straight line out of both template and flux. Keep all samples in the fitted window, including extreme values. Require 55% of template area and local shoulder coverage per event. The scale is the larger of baseline scatter and adjacent-difference scatter divided by the square root of two, both from median absolute deviations. The signed statistic is minus the precision-weighted inner product of residual flux and predicted loss, divided by the precision-weighted norm of the loss. Positive values indicate dimming. Average the template over the K2 timing distribution first. Separately evaluate the log average of Gaussian likelihood ratios across the joint draws, accumulating all visits within each draw before averaging.

Use 1024 common phase offsets, excluding the central 0.2 days on either side, and recompute the entire baseline at each offset. Comparable trials require at least two events, at most one fewer event than the prediction, and between 48% and 172% of its information. Report the plus-one upper-tail rank, both brightening statistics and exact rotation offsets. Adjacent offsets overlap. The rank is a diagnostic of this specific clock, with no survey-wide or independent-trials interpretation.

The coverage gate requires at least two events and 250 comparable uniform offsets. A recovery requires all of the following.

* Signed statistic at least 3 and upper-tail phase rank at most 0.005.
* Predictive log likelihood ratio at least 2.
* At least two positive events and a positive score after dropping any single event.
* Depth scale consistent with unity within three standard errors including 0.25 in quadrature for bandpass and aperture uncertainty.
* Positive scores with both reset exclusions, the static extraction and the small aperture.

A lack of power is plausible. The two-sector comparison using scaled K2-242 flux and signed injections recovered only 11 of 133 synthetic dimmings at a signed statistic of at least 3. The shifts share data and this is a transfer check, not a completeness estimate. The K2-242 catalogue ephemeris itself is uncertain by hours. Its nominal clock failed, as recorded with every other reference. Some other published control times incorporate TESS observations. Those controls check extraction and timing conventions only.

## Reserved evidence

The same hashed K2 draws define the original transit prediction at any other epoch. Dedicated analysis plans must precede access to any ground photometry, Gaia epoch data, target spectra or radial velocities. A new fit using the TESS measurements would require a separate label and could not replace the registered K2-only forecast.
