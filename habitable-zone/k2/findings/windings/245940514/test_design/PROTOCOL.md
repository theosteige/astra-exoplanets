# EPIC 245940514 internal C12 prediction

## Scope and provenance

The only requested release is the previously censored segment of this star's original K2SFF Campaign 12 long-cadence default-aperture product. The earlier acquisition recorded the SHA-256 of the whole response while filtering rows by time. It retained 2,482 rows outside the omitted 19 days. No withheld flux was used for this registration. The 867 excluded rows include an additional six-hour inner guard at each boundary that stays unused. Require both estimated exposure edges to lie inside [2933.831411864, 2952.331411864) BKJD. For retrieval, require the matching original byte count, URL, archive digest, discovery reconstruction digest, origin and counts. Use no substitute product. Record the timing of retrieval, count and digest of the separately retained interior.

The upstream aperture and corrections were computed for the entire campaign. This test separates observation times but shares that processing. It is a lower-grade internal prediction. Independent external data, localization and validation would still be required. No later campaign, other K2 product, contemporaneous comparison star, TESS sector or external measurement is authorized. A separate check of the remote registration and explicit release must precede retrieval.

## Statistic

Use the soft discovery model in models.csv and the fixed 1,024 equally weighted samples within each cycle count in posterior.csv.gz. Period, total duration and epoch use days. Depth in ppm is defined before long-cadence averaging. Ingress fraction is the duration of one ingress divided by the total duration. Propagate each draw to every event within the retained interval. Count one predicts none. Counts two through four predict one each. Counts five through eight predict two each.

For each template h at predicted depth and a positive sign for dimming, evaluate −hᵀKy − hᵀKh/2. Reverse only the first term for brightening. Here K is the inverse noise covariance projected off the local baseline and y is the relative flux in ppm. The local window extends 0.4644 d each side of the median prediction, with a protected center of approximately 0.147 d each side for the outer baseline fit and clipping. Require four off-center samples on each side and the broad template support required by joint.win. Sum terms over events in a draw before averaging likelihoods over draws. A missing local fit contributes no information. Include the one-cycle null prediction at unit likelihood. Mix over counts using each fixed prior separately. Save all per-count log scores and conditional weights for each sign. These scores condition on estimated noise and chosen endpoints. They are not statistical planet-validation probabilities.

The primary model uses a line with white plus exponential noise. At any gap exceeding 1.5 nominal cadences, add three times the local white variance to the two adjacent points before evaluating the likelihood. Alternative models remove the variance penalty, use a quadratic and inflate all noise by 20%, delete the affected points using a conditional precision update, or perturb event times by a fixed random realization of 0.010 d scatter clipped at two standard deviations. Each sensitivity calculation uses the same discovery weights. Do not optimize period, epoch, profile or window after opening.

## Decision rule

Form one fixed mean transit profile near 2941.607 using the preferred discovery weights among the even counts and their sampled depths and durations. A sample is in the core if the predicted profile divided by mean depth exceeds 0.08. Adequacy requires a valid primary fit, at least three core measurements and 80% of the common profile probability with at least 55% of the integrated transit area sampled. Inadequate sampling means inconclusive. With adequate sampling require every condition below for recovery.

1. Primary score at least 4.0, minimum score after deleting any one contributing core point at least 2.40 and fitted depth between 0.40 and 1.75 times prediction.
2. Both preferred and equal-count integrated log scores for dimming at least ln(100) and both brightening scores at most zero. Record the additional flat-shape case without substituting it.
3. The unpenalized, quadratic and jitter models each have a score of at least 2.5 and a positive preferred log score for dimming. The gap-deleted model has a valid fit and a score of at least 1.8.
4. Use the same 128 systematically spaced draws per count at zero and 910 circular phase shifts across 18.5 d, excluding offsets within 0.5 d of zero. Shift all components together and retain native sampling, including gaps and window losses. Require at least 360 shifts meeting the same support rule. For both priors and both the full and supported shift sets require the fraction (1 + number of shifted dimming log scores at least the nominal value) / (1 + size of the shift set) at most 0.005. Record the symmetric brightening ranks. Neighboring shifts are correlated. These fractions are diagnostics, not independent trials or a survey-wide false-alarm rate.

Failure of any criterion with adequate support is a missed internal prediction. No alias is allowed a separate pass. A failed test is evidence against some clocks without proving that the original signals are spurious. A successful test cannot determine a unique period because the main clocks share the midpoint.

## Development controls

The same scoring code was exercised on previously inspected discovery arms, with original discovery windows masked and intervals translated to the forecast calendar. Both translated intervals were tested at zero, plus and minus 3,500 ppm, and plus and minus 7,000 ppm. The primary-depth injection passed in the right arm only. No uninjected or inverted case passed. Both stronger injections failed the full conjunction, one on phase rank and one on depth consistency. The controls demonstrate limited power and were available while developing the rule. The full_panel.csv file includes all ranks, supplementing the preliminary synthetic.csv. Published K2-332 b, K2-95 b and K2-133 d centers were scored on previously exposed samples in both signs. Fourteen of fifteen scored at least three, with no successes for the reversed sign. These checks reuse discovery data and cannot establish an independent recovery rate.

## Replay

From the K2 working directory with the registered discovery products restored, run the following commands using single-thread BLAS and the recorded package environment. Never use an optimized Python interpreter that suppresses assertions.

```sh
for star in 245940514 205961768 220591432 213844354 203735292 220348689
do
    python discovery_windings.py "$star" 15
    python windings_power.py "$star"
done
python winding_stellar.py
python c12_mock.py
python c12_complete_controls.py
python c12_selftest.py
python c12_freeze.py
python c12_archive.py "$DIGEST" --metadata
```

Use the independently recorded registration SHA-256 as DIGEST. The metadata mode verifies hashes without opening any withheld product. After a separate signed release, the archived authorization record permits the same command with --restore to recover the exact product or --offline to replay a previously recovered interior. Save all sensitivity results, all signs, and the original adjudication regardless of outcome.
