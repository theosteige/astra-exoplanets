# Timing gaps on the two leading C6 examples

Both stars remain **formal discovery misses** under the original [analysis](../compacts/RESULTS.md). This supplement only rechecks the [registered C6 timestamp and status projections](../compacts/status/) and earlier event summaries for one exploratory purpose. No new exposure, flux, timestamp or quality vector was requested. C17 is untouched.

## Status rule

Read the first two available ranks of each sign for the two previously discussed stars. At each predicted C6 center, integrate the original trapezoid (13.5% ingress and egress, 0.02043348 d cadence) over actual timestamp intervals. Apply the mission component of the original mask, including 131072. The coverage proxy requires at least 63% of the full template area, two surviving samples above 2.5% of peak, and no optimal-aperture rolling-band contact. The [K2 Handbook, Appendix A](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/KSCI-19116-002.pdf#page=37) identifies bit values 1048576 and 524288 as thruster firing and possible firing. The [cadence table](cadences.csv) records all intervals within the full contact window and an additional two samples on each side in cadence units. The area and squared-template energy use different weights. The latter approximates the fraction of expected information under independent equal-variance noise. Neither accounts for local baseline fitting, lower coverage in a different reduction, or correlated noise.

The [event tables](events.csv) retain the earlier published signed summaries. [Removal calculations](eroded.csv) discard an entire event from the prior weighted score when a possible or definite firing overlaps its contact window, then expand that deletion window by one and two additional cadences per side. Comparisons with 512 equally spaced phase offsets retain only those having the same number of C6 centers. The [offset table](geometry.csv) is a check on the frequency of poor coverage under the mission mask alone. It cannot provide a false-alarm probability.

## EPIC 212596094

The 17.0480274593 d clock predicts five C6 centers. The missing center at 2407.950336 BKJD has two exposures centered within its nominal duration. Their offsets are −15.05 and +14.37 minutes. Both have thruster flags. The first also has flags for loss of fine pointing and wheel desaturation. Only 21.8% of the nominal integrated duration and 7.2% of the squared-template energy remain. This is effectively a lost transit opportunity. The center at 2442.046391 BKJD also touches a flagged exposure, retaining 81.0% of the duration and 89.3% of the squared-template energy.

Discarding both affected events leaves three at every tested window size. The protected score declines from 5.424 to 4.474. The EVEREST-only and K2SFF-only scores become 4.326 and 4.167 respectively. Among 321 reference offsets, 46.7% also lose one or more events to the status-only criteria. These facts remove the concern that the missing event was well covered. They do not establish the other events as astrophysical.

## EPIC 212790999

At 21.7279039471 d the center at 2439.580013 BKJD retains 62.1% of integrated area and 54.9% of squared-template energy. Its profile failed the coverage threshold. The original protected score of 5.427 becomes 5.283 after deleting this event. Padding the window by one then two cadences leaves two events and one respectively, with scores of 4.347 and 1.927. At the widest padding K2SFF alone is at 0.715. The signal is more sensitive to reset proximity than the first example.

From the K2 root, `python -S compacts_c6_status.py` verifies the original result digests and reproduces all four numerical tables using only the Python standard library.
