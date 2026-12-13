# EPIC 211756629 prospective K2 campaign 16 test

This is one science timing hypothesis, selected after the first and cleaned K2SFF signed searches. No C16 measurements of this target, including uploaded community photometry or images of the time series, have been read. Neither the target nor its TIC appears in the list of close cross-assignments at 60 arcsec. No TESS measurements enter. No candidate, novelty or validation claim follows from this registration.

The discovery reduction is the default K2SFF product from C5 and C18. Fit the positive trial at 32.17475221257143 days and its specific cycle count. Freeze the resulting 256 draws of epoch, period, duration, ingress fraction and depth. The two predicted centers in C16 are close to BKJD 3293.0024 and 3325.1777. The nominal 95 percent intervals are [3292.9803, 3293.0184] and [3325.1542, 3325.1943]. The draws define the prediction, including all timing uncertainty. The preceding cycle near 3260.83 lies earlier than the C16 science coverage. There is no alternate period or timing adjustment in the primary test.

At these discovery times the quadratic fits to K2SFF, PDC and EVEREST FCOR give common depths of approximately 1100 ± 180, 570 ± 157 and 596 ± 131 ppm respectively. All are measurements of the same photons. The C5-only K2phot 2D fit gives −385 ± 563 ppm. Flares in the discovery data can alter the baseline, particularly near the first and third events. The best brightening outranks the best dimming on the first pass. These are substantial reasons to expect a failed independent test.

Use the sealed `heldout.py` prediction on all C16 K2SFF default-aperture measurements. No period, epoch, morphology or quality selection will be adjusted in response to the measurements. Require all of the following for a recovery.

1. The calibrated predictive score is at least 4.5 and the one-sided phase rank is at most 0.003.
2. Each of cycles 30 and 31 has at least three supported in-transit measurements and a signed local depth divided by uncertainty of at least 1.5 at the median discovery model.
3. The two depths agree within three times the quadrature sum of local errors.

Report missing coverage as inconclusive and any failure at available events as a miss. Alternate reductions cannot rescue a failed primary prediction. The phase rank compares correlated phase offsets and has no interpretation as a planet probability. The score does not correct for searching over a stellar sample and trial periods. A passing signal would still require a full multiplicity, source-localization, contamination, public-priority and false-positive audit.
