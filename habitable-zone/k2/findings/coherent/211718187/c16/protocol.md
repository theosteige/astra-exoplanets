# EPIC 211718187, two-period test in K2 Campaign 16

## Scope

This test uses TIC 437043712, Gaia 610656186698542336, 2MASS J08565583+1609374. The known EPIC 211718187.01 candidate has a period near 5.51633 d. Testing it is a method check only. The new signal comes from [another search of Campaigns 5 and 18](../../../../COHERENT_SEARCH.md). Several older algorithms used those observations. Campaign 16 is an independent forecast test. No TESS, ground, spectroscopy or image measurements are part of this protocol. Prior-art review is ongoing at registration. A separate clearance is required before retrieval.

The earlier survey's signed controls included 157 passing brightening clocks and 35 passing dimming clocks. Only one host from that survey is advanced here. This selection was exploratory. Neither the discovery scores, the phase rank nor the likelihood ratios below can be interpreted as a survey-wide false-alarm probability or a probability of planetary origin.

## Why two clocks

The unmodified [leader](../../leaders.csv) has period 43.87804916 d and duration 0.08887967 d. The original FCOR score is 7.21 and K2SFF score 5.90. Four main dimmings also fit twice as many periods. [The alias comparison](../../anchor_aliases.csv) uses the same anchor events. At 21.939 d the extra C5 window contains a strong positive spike and the extra C18 window straddles a pointing change.

The [independent SAP fits](../target_windows.csv) estimate the local flux using spacecraft position and time. They exclude all six windows and all known inner transits from training. The two positive C5 samples remain approximately +12,300 and +28,300 ppm. These samples carry an additional EVEREST quality flag. Weights for this window are zero in the alias inference. An intrinsic flare, moving light source or local detector effect can obscure a transit. The 17 [comparison stars](../peer_inventory.csv) per campaign share detector channel 24, are at least 634 arcsec away and have previous C5 and C18 discovery receipts. The comparison reveals no comparable collective spike. This cannot exclude a target-specific artifact.

On the common quality-zero mask the C18 extra window gives different [predictive log ratios](../extra_odds.csv) depending on the data reduction. FCOR gives +4.56 in favor of half period with the baseline model below. The SAP fits give +2.45 and +2.61, K2SFF −1.06 and PDC −0.84. The reset buffer leaves insufficient coverage. These estimates all use the same photons. They will neither be multiplied together nor used to adjust the test clock, thresholds or period odds after C16 is opened.

## Frozen forecast

Time is BKJD, BJD TDB minus 2454833. The [2,048 joint draws](../joint_draws.csv.gz) have epoch and full period in days, first-to-fourth-contact duration in days, ingress as a fraction of duration, and model flat-bottom loss relative to the measured aperture continuum in ppm. The depth includes any existing dilution in the observed series. The full clock forecasts epoch + j × period / 2 for even j. The half-period clock uses all j. For either model j = 0, 2, 50, 52 identify the four shared training events. No extra window sets the fit. The [forecast](../forecast.csv) reports the median time of each joint prediction. The per-parameter medians in the registration need not give exactly the same numbers.

| Half-cycle j | Status | Median BKJD | 95% conditional interval |
|---|---|---:|---:|
| 43 | Half period only | 3271.185792 | 3271.174518 to 3271.195812 |
| 44 | Both | 3293.124708 | 3293.113190 to 3293.134858 |
| 45 | Half period only | 3315.063556 | 3315.051770 to 3315.073930 |
| 46 | Both | 3337.002400 | 3336.990276 to 3337.013043 |

The [conditional fit](../../../../coherent187_model.py) uses FCOR on the intersection of zero SAP and FCOR quality. It excludes the fitted inner candidate. Each window has a local line over 3.65 discovery durations in each direction and an exponential covariance contribution estimated from its wings in [joint.py](../../../../joint.py). The trial trapezoid includes a 0.02043348 d integration. Two endpoint shifts are uniform within 0.62 trial duration, log duration is uniform over 0.56 to 1.68 times the trial width, ingress fraction is uniform on 0.035 to 0.35, and a half-normal prior has depth scale 2,500 ppm. A scrambled Sobol grid integrates 65,536 proposals. Approximate effective size is 843. The [posterior](../parameters.csv) is conditional on the timing family, template, data reduction and existence of a periodic signal. No ephemeris optimization is allowed during testing.

## Measurements and controls

The release is limited to the C16 EVEREST first table, the MAST long-cadence light curve and the K2SFF default aperture. Equivalent MAST download endpoints are allowed. The serialized receipt includes hashes, endpoints and retrieval times. Use FCOR as the primary reduction with K2SFF and PDC as checks, all on zero FCOR and SAP quality and their own available flux samples. Match timestamps within 0.0001 day. A fixed linear ephemeris fit to the C5 and C18 inner-candidate times sets a 0.105 d exclusion on either side. For the inner positive control, exclude the outer half-grid by ±0.17 d. Do not adjust the exclusions in response to the test data.

The [phase calculation](../../../../heldout.py) uses the signed predictive dip and brightening templates, symmetric filtering and the relative rank among translated templates. It takes every eighth joint draw, deterministically, and evaluates full and half period separately. The local [event and likelihood calculations](../../../../coherent187_score.py) use all draws and flux without clipping central samples. A usable window must contain at least two supported cadences, effective area of at least 40% of a full-duration box and expected root-mean-square local signal-to-noise of at least 1.5. A partially covered or excluded window cannot establish non-detection. Separate stress tests add local offsets at flagged corrections or timing gaps, replace the line by a quadratic or remove observations within 1.15 cadences of those corrections or gaps. These stress tests use the same measurements as the main reduction.

## Missing-event odds

For each posterior draw and each usable window, let h be the positive depth vector of a predicted transit, y the flux fluctuation in ppm and K the inverse flux covariance after projecting away the local baseline. The log likelihood ratio of transit to no transit is

    −hᵀKy − hᵀKh / 2.

A window has a 10% independent prior probability of contributing only the no-transit likelihood, even when an event is predicted. Its likelihood ratio becomes 0.10 + 0.90 × exp(log ratio). Unusable windows contribute a factor of one. Stress cases use zero and 20% loss. Multiply the factors for j = 44 and 46 at fixed draw for the long model. Use all four for the short model. Average each product over the same draws and divide the short average by the long average. This preserves shared timing and depth uncertainty. The log ratio excludes the discovery wings and uses equal conditional starting odds. It is a predictive period discriminator. An unmodeled transit timing shift, activity, multiplicity or shared systematics could change the result.

## Decision

The exact rule is [classify](../../../../coherent187_score.py). The order matters.

1. Require both common windows to be usable in all three reductions. Otherwise record insufficient coverage. Require a positive FCOR full-period phase score of at least 4, rank no more than 0.003, measured-to-predicted depth ratio strictly between 0.35 and 1.8 and a weaker opposite sign. Both local FCOR scores must be at least 1.5 with depth discrepancy no more than 2.5 combined standard deviations and joint robust log ratio of at least 2 over flat. Both other reductions must favor dips. At least one must have phase score at least 2.5, rank at most 0.025, depth ratio between 0.20 and 2, and both local scores above 0.35. Failure with coverage is a miss, including when only the short-period statistic looks good.
2. After common recovery, require both extra windows in all standard reductions for period assignment. Otherwise leave the period unresolved. Require at least 10 to 1 odds in FCOR, unchanged direction for 20% loss, step and quadratic baselines with both extras usable, and a reset buffer with at least one extra usable. At least one alternate reduction must agree at 2 to 1 and neither may oppose by 3 to 1. Evaluate each reduction separately.
3. Assign the longer period only when both extra windows individually favor no transit. Assign the shorter only when both individually favor transit, both local scores are at least 1 and the full short template meets the same FCOR phase thresholds as the long template. Otherwise retain unresolved period. A missed or ambiguous test cannot be promoted by a local clock search or later exploratory reduction.

[Translated C5 injections](../synthetic.csv) exercised the code before release. At one of three placements with adequate coverage both dimming periods were recovered at their respective clocks. The corresponding two brightenings and unmodified control were misses. Two other placements triggered the coverage flag, including cases of strong signed scores. This is an implementation check with a small sample. It provides no precise completeness estimate.

## Replay

Run from the K2 root with the project dependencies and assertions enabled. First verify the survey and prepare its discovery cache, including the MAST discovery files in the peer inventory. No C16 exposure is used by these first commands.

```sh
python coherent_replay.py
python coherent187_restore.py "$SEAL" --restore
python coherent187_diagnostics.py
python coherent187_model.py
python coherent187_score.py
python coherent187_register.py --verify "$SEAL"
```

The independent digest is the SHA-256 of the published seal. The original call used `python coherent187_register.py --register` once before release. It refuses to overwrite an existing registration. Only after remote receipt and separate prior-art clearance can `python coherent187_test.py "$SEAL" --retrieve` restore the designated C16 files. The default `python coherent187_test.py "$SEAL"` verifies locally with network disabled. Archived verdicts are checked against a full recomputation on replay.
