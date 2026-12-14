# A prospective K2 return test for two C12 clocks

Two weak discovery signals receive one prospective test each. A passing result would count as recovery of the predicted dimming only. An isolated return cannot establish periodicity, host assignment, planetary nature, radius, habitability or novelty. A miss is inconclusive about a planet's existence at low sensitivity.

## Data boundary

The [C12 discovery record](../../findings/tail19/RESULTS.md) and linked inputs predate any C19 access. The C12 search examined both signs and followed a known 4.333 d signal down to its actual shorter period. That source and competing low-quality clocks are excluded. The two [targets](targets.csv) have possible event shapes in both C12 reductions. The first has very few samples per event and the second has a nearby outlier. Prior catalog, raw ExoFOP, community and indexed web checks did not establish earlier publication of these clocks. The literature service coverage is incomplete. No claims of novelty are registered.

The [forecast samples](../../findings/tail19/power/parameters.csv) condition on the three proposed C12 centers at consecutive cycles. Timing variations and alternative aliases are outside this test. Each sample contains an epoch in BKJD, meaning BJD TDB minus 2,454,833, a period in days, a first-to-fourth contact duration in days, an ingress duration divided by total duration and a positive full depth in ppm. Each draw predicts one return at epoch plus cycle times period. Entries below summarize the full 2,048 equal-weight draws, with 95% central timing intervals.

| EPIC | epoch | period (d) | cycle | center | interval | duration (d) | depth (ppm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 246296954 | 2915.23711 | 26.17369 | 24 | 3543.40581 | 3543.15610–3543.68348 | 0.0551 | 1925 |
| 245953583 | 2906.80429 | 35.32622 | 18 | 3542.67732 | 3542.05023–3543.20566 | 0.1473 | 1635 |

After a remote record of the exact registration hash and an explicit release, the only new reads allowed are the MAST long-cadence light-curve FITS products listed in [targets](targets.csv) and [comparisons](sample.csv). All 42 C19 visits count as spent upon release. Full files are hashed, then the reader retains only long cadences 167743–168097 inclusive. The [K2 Science Center](https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html) identifies this interval as nominal pointing with PDC processing. Spacecraft roll affects raw aperture flux. Pipeline detrending could suppress real variations. No pixels, TESS measurements, other fields, other comparison campaigns, ground data or velocities are released. No target substitutions. A failed product check halts execution and must be logged before any technical repair.

Each target receives the 20 listed comparison stars independently chosen within its predicted physical detector module from public identifiers and [static masks](guards.json). The preference score is absolute Kp difference plus 0.38 times separation in degrees, less 1.40 for the same channel. The [ordered selection](selection.csv) applies membership, prior-candidate, overlap, motion and earlier-access guards. Seven comparisons have the same channel for EPIC 246296954 and ten for EPIC 245953583. The comparison sets are disjoint and reserved by all parallel searches. The signed CSV snapshots and their upstream hashes define the assignments. Recreating the historical allocation against an updated archive would change the earlier-access guard.

## Score fixed before C19

The executable definitions in [return19_score.py](../../return19_score.py) and [return19_test.py](../../return19_test.py) govern rounding and ties. There is no refit of the period, timing, shape or prior weights. The primary reduction uses PDCSAP flux, a linear time spline with 0.60 d knot spacing and position terms in the two principal components of POS_CORR1 and POS_CORR2. Mandatory stresses repeat the test on SAP with position correction, PDC with all flags removed, and PDC with only the time spline. These are correlated checks on the same measurements.

1. Permit [quality bits](https://raw.githubusercontent.com/lightkurve/lightkurve/main/src/lightkurve/utils.py) 16, 128, 8192 and 262144 in the main reduction only. Reject every other nonzero bit. Require positive finite flux, at least 170 retained rows initially, 160 after at most three symmetric clipping passes at the larger of 8,000 ppm or eight robust deviations, and at least 90 adjacent differences. Position-based reductions require both position terms. Project both data and templates away from the nuisance space. Scale by the largest of robust residual dispersion, adjacent difference dispersion divided by √2, median relative PDC formal error where applicable and 10 ppm. Allow additional inflation from contiguous sums normalized by √n for n = 3, 6, 9.
2. Use draws indexed 4, 12, …, 2044 for the main comparison. Integrate each trapezoid over 0.02043348 d. Require at least half the exposure-integrated area, at most 88% of unprojected squared shape in any sample and projected squared norm above 10⁻¹². Unsupported draws have a neutral likelihood ratio of one, preserving missing-event prior weight.
3. For a supported projected unit-depth dimming shape, compute z as the signed matched-filter amplitude divided by its uncertainty. Let μ equal predicted depth times projected norm divided by the noise. For sign s = +1 for a dip and −1 for a brightening, use 8.5 times the difference between log(1 + z²/16) and log(1 + (sz − μ)²/16). The score is the natural log of the mean exponentiated contrast across all draws. The weighted z uses the same exponential weights, with unsupported z set to zero. This Student-t contrast is a diagnostic. Correlated data and fitted scale limit its statistical interpretation.
4. Repeat the entire timing mixture at 512 equally spaced phase offsets. Place its median within BKJD 3536.51806924–3543.77302294 by wrapping the shift. Draws near the ends retain their true support and individual draws never wrap. Index zero is the prediction. For each eligible comparison evaluate both signs at every shift. Also inject a signed pair of predicted events using zero-based draw index (83 × one-based slot + 17) mod 256 before detrending and clipping. Store both responses, including failures. These injections diagnose sensitivity. They cannot alter the decision.
5. At the nominal phase, select the supported template with largest primary dip weight solely for the shape and single-sample checks. Reproject the nuisance model for each deletion of a sample above 10% of full shape, holding the scale and membership of the other samples fixed. Evaluate this same template in SAP. The full 2,048 draw mixture is checked at zero shift as a mandatory stress.

## Decision

All requirements in each row are conjunctive. Insufficient coverage takes precedence over other gates. With coverage a failed gate is a miss. Passing every gate is a recovery. The two stars form one family. A valid brightening or an attractive off-phase event cannot substitute for the predicted dimming.

| Gate | Requirements |
| --- | --- |
| Coverage | All four reductions available. At least 16 eligible comparisons including four on the same channel. Eligibility requires at least 50% of draws supported. Target support at least 55% on primary PDC, 45% on SAP and 35% on strict PDC. At least 25% of all primary draws supported with μ ≥ 1.30. |
| Primary | Score ≥ ln(25), dip exceeds brightening by ≥ ln(10), weighted z ≥ 3.2. |
| Trials | Fraction of the target's 512 dip scores at least as high as nominal ≤ 0.025. For each sign, rank against the pooled comparison scores is (1 + number at least as high as primary) / (1 + total). Twice the worse rank must be strictly below 0.01. All comparison nominal dip scores must be strictly lower. |
| Event | At least two samples above 10% of full shape, template z ≥ 3, minimum after each single-sample deletion ≥ 1.2, fitted-to-predicted depth ratio in [0.32, 2.1], largest core contribution to projected numerator at most 80%. |
| Corroboration | SAP dip score positive and above its brightening score, weighted z ≥ 1.3. Same template has at least two core samples, z ≥ 1.5 and depth ratio in [0.24, 2.6]. |
| Stress | Strict and time-only PDC each favor the dip with weighted z ≥ 1. Full mixture dip score ≥ 1.5 and above brightening. |

The pooled phase offsets overlap. Stars may differ in noise and experience shared systematics. The adjusted ranks are conservative screening rules for these two forecasts. They supply neither a calibrated survey false-alarm probability nor an astrophysical false-positive probability. Discovery selection and all earlier failures remain part of the record.

## Checks and reproduction

The [unadjusted](positive.csv) and [position-adjusted](adjusted.csv) single-event controls use 355-cadence segments from individually verified, already opened C5 products for K2-117 b and c, K2-332 b and K2-95 b. The adjusted PDC median weighted z increased in each case. These windows share data and their timing priors are much narrower than the C19 forecasts. [Synthetic contrasts](synthetic.csv) exercise both signs and direct nuisance refits. The [end-to-end mock](mock.json) uses 42 fabricated FITS streams with correlated SAP and PDC noise and known roll. Each positive case passed, while both blank and inverted cases failed. This is only an implementation check.

Use one CPU thread and run from the K2 project root. The offline verification requires no measurements. Rebuilding the control outputs additionally requires the three C5 products with the [specified hashes](known_hashes.csv). The signed data boundary remains unchanged in replay.

```
python return19_register.py --verify SHA256
python return19_controls.py
python return19_mock.py
```

After external clearance only, place the timestamped authorization with the registration digest in findings/return19/release.txt. Run retrieval once and verify identical sealed outputs offline. The receipts preserve raw MAST hashes, observed URLs, retrieval times and local extraction checksums.

```
python return19_test.py SHA256 --retrieve
python return19_test.py SHA256
```
