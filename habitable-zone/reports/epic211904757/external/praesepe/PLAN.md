# December ground-archive window test

## What was already known

A prior field search exposed aggregate calendar information including the dates and start/end times of LCO groups, PTF program counts and the dates of long stares. Those are inputs to this plan. No target photometry or science pixels from either archive have been used to choose it. The [metadata audit](../../../../praesepe211/REPORT.md) identified 269 possible LCO frames and 568 PTF frames by position. Their nominal footprints may include gaps or bad regions. The star is a foreground field dwarf.

## Authorized scope of the first step

The only new data for this step are identifiers, fields, instrument, filter, public-release status, exposure duration, and observing times from LCO and IRSA. No image, photometry, target object measurements or spectra. Compute a coverage and optimistic information bound. The query point is the earlier J2000 location used by the field audit. The clock is barycentric and uses the existing K2 direction. Convert UTC to TDB, add the Earth barycentric position dotted into the direction and divided by the speed of light, and neglect the observatory displacement (less than 0.022 seconds). Use start plus half an exposure. Recheck with twice the duration and 1 h extra at each end for availability and with 2 min extra for timestamp conventions. Do not optimize times or phases.

The 4,096-draw K2 26.6715-day posterior is primary. The three previously known separate dips near a 75.665-day sequence have only exploratory status and cannot confer multiplicity credit. The known planet K2-101 b is a calendar control only, conditional on observing its sky position. Its nominal trapezoid uses a 15% ingress fraction and the NASA composite period, epoch, duration and depth. The latter are from different fits. Draws use independent Gaussian catalog errors on epoch and period. Retain both signs in an exact synthetic test. No absence from a geometric footprint constitutes a photometric null.

For each archive report near-contact count and effective shape norm across all frames. The optimistic precision references are 1,000 ppm per LCO exposure and 5,000 ppm per PTF exposure. Even those reference cases assume perfect calibration and no correlated noise. Report both the unit response and projected S/N using the depth-weighted template. Any further measurement requires a separate analysis plan and freeze before opening science data. No blind validation is implied by this calendar calculation.
