# Independent within-segment calibration

## Motivation and boundary

The first C18 comparison study [failed its sensitivity gate](../../findings/fill_return/external_comparison/RESULTS.md). Its blocking brightening followed a spacecraft pointing reset. The EPIC 211407372 C5 discovery also began immediately after a reset. The two [stored example intervals](excluded_examples.csv) both **fail** the new eligibility requirement. A positive result elsewhere cannot remove that caveat about C5. The earlier signed scores and all failures remain unchanged.

This pre-registration asks whether a recurrence test restricted to an independent, uninterrupted pointing segment has adequate sensitivity. It releases only previous C18 SAP, PDCSAP and K2SFF discovery products on the 77 commissioned [comparison directions](sample.csv) and the [two positive controls](positive.csv). The directions are disjoint by at least 360 arcsec from the earlier 200 comparisons and each other. They are over three degrees from the candidate and outside its expected detector channel. Each earlier retrieval and the compact derivative used here have frozen digests. Archived C5 and the earlier failed C18 comparison event enter only as already published local calibration tables. There is no access to EPIC 211407372 C18, any further measurements of the target, C16, external visits, FCOR, new pixels or other new products.

## Contrast test on one continuous segment

For each quarter-cadence grid point [in the original forecast](../fill_return/clock.csv), require a 15-exposure window including seven exposures on each side. All 15 must carry zero mission flags, finite position corrections and positive finite SAP and K2SFF flux. No gaps are allowed. Every separation must be within 1.5% of 0.02043348 d. The largest pointing step must fall below both 0.105 pixel and the greater of 0.028 pixel and four times the local median step. There must be at least 100 valid central cadence positions, at least 380 eligible grid positions and at least 0.08 forecast probability covered for the star to be measurable. These cuts intentionally sacrifice any forecast recurrence adjacent to a reset.

Use a QR projection on time through degree two, adding both measured position coordinates in raw SAP. Remove the same nuisance subspace from flux and transit template on the same contiguous exposures. Reject near-singular nuisance matrices and any projection leaving less than 0.4 squared template norm. Thus the estimator uses no extrapolation across a thruster change or across flight paths. Use the C5 physically reweighted exposure-integrated [shape](../fill_return/template.csv) only for the main trials.

The common signed statistic is the mean of the raw SAP and SFF z-scores. Per-reduction scatter is the median absolute deviation of projected amplitudes multiplied by the square root of residual template energy. Use a minimum scatter of 12 ppm and inflate any noisier local fit by the residual term in [the scoring code](../../fill_track_score.py). Use a harmonic mean uncertainty, which gives the signed statistic without independence gains across reductions. The seven-point 2330 ppm depth prior and one Student-t(24) location score are unchanged from the earlier experiment. Unusable times retain unit likelihood. Reference tails multiply the full quarter-cadence grid count and a factor of two since a mean above threshold implies at least one of the two scores exceeds it. The reference model is approximate under correlated noise.

For either sign require the following simultaneously.

- The mean z is at least 3. Each format gives z at least 2.5, depth between 0.24 and 1.98 of the forecast and no one exposure exceeds 0.65 of the absolute score. The combined relative depth is 0.5 to 1.6. Require agreement of the two depths within 2.5 times their uncertainties added in quadrature. Require PDCSAP z at least −1 where measurable.
- Select only the highest weighted passing grid peak. On the same 15 samples compare the signed transit shape to a bank of two-sided exponential pulses in both time directions, integrating over each exposure and projecting out the same nuisance space. Vary transit duration by factors 0.88, 1 and 1.12 at up to half a cadence in center displacement solely for this veto. The mean improvement in maximized log likelihood must be at least ln 3 and both individual improvements greater than −1. A failed peak cannot be replaced.
- Require trial-adjusted one-sided Student reference tail below 0.005, single-grid log weighted score at least 2.3 and campaign marginal log score at least 3. The comparison statistic is the lesser of this campaign score and grid score plus 1.5. Unsupported shapes receive −1000. Hold out the entire comparison star, including its opposite sign. Use the largest unmodified signed score on each other measurable star. Require at least 50 such stars and rank p no greater than 0.02, using one plus the number at least as extreme over one plus the reference count. A local pass by the opposite sign vetoes the outcome.

## Calibration and gate

K2-124 b and K2-343 b and c are positive controls, using the default [NASA ephemerides](known.csv) fixed before this release. At the nearest grid time use the same projection with each published duration, integrated trapezoid with ingress fraction 0.12 and no timing search. Require four or more usable crossings in total, aggregate signed z clipped to ±6 per event and divided by square root of count at least 5, and more z ≥ 2 than z ≤ −2. Both systems must each have a positive z ≥ 2 event.

For every comparison star preserve both signs of the unmodified campaign. Separately inject one event at a time, in both directions, at each of its three [fixed epochs](injections.csv). Apply each multiplicative signal to SAP, K2SFF and PDCSAP before fitting. These experiments preserve the real brightness, stellar variability, instrumental excursions and noise. No noise scaling is used. Injections into already extracted light curves do not test upstream reduction losses. Require a final accepted recovery within 0.041 d of the injected time. Cases without any valid interval remain in the denominator. Group repeated injections by star for interval estimates and report the fraction of hosts with at least one recovery, with magnitude and availability.

At least 51 of the 77 comparison stars must be measurable. No more than 5% of measurable null stars may pass either sign's local gates. At least 25 injection times must be supported in each direction. Each direction must produce at least six correctly timed detections over at least four distinct stars. All conditions, including the positive controls, are required. Failure keeps the target sealed. Passing permits considering a separate target lock and does not authorize any access on its own. These tests concern conditional technical sensitivity, not planet validation.

## Replay

The [original split](../split.json), receipt tables and registration hashes must match. Use the independent comparison receipt from the release package and the same already acquired comparison products.

```sh
python fill_track_data.py --check "$TRACK_REGISTRATION"
python fill_track_mock.py
python fill_track_calibrate.py "$TRACK_REGISTRATION"
```

The first local integrity preflight exited before authorization because a Path import was missing in the verifier. The import was supplied and the preflight regenerated before publication. No exposure or comparison was opened and no detector rule changed.
