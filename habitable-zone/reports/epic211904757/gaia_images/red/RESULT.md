# Independent red-star calibration

The [analysis](analysis.md) and 28 hashed inputs were verified at commit 7c6087889dec9df84afbc932de1c4bf2729190ac before measuring any of the 87 audit stars. All six predefined checks passed. These tests quantify the behavior of a profile model on comparable stars. They cannot by themselves localize a transit, rule out a real binary, or establish an astrophysical false-positive probability.

| Test at response 30 | Learning set | Frozen audit set |
| --- | ---: | ---: |
| Stars with at least 25 usable visits | 156 | 87 |
| Trajectories attempted | 4,992 | 2,784 |
| Trajectories meeting the joint response cut | 2,050 | 1,154 |
| Positive perturbations missed on eligible tracks | 0 | 0 |
| Reversed perturbations missed on eligible tracks | 7 | 5 |
| Stars with a reversed miss | 6 | 4 |
| Mean reversed miss fraction per star | 0.31% | 0.43% |

On the audit stars, the upper one-sided 95% binomial bound on the fraction with any positive miss is 3.38%. For the reversed experiment it is 10.21%. The raw audit grid reached −22.37. Five stars have positive peaks above 30 and none has a negative peak below −24. One object, Gaia 658370902535594624, passes both signs in both Sky Mapper fits. Count it as a possible false alarm. A real companion or model residual cannot be distinguished on those scores alone.

The earlier independent sample contributes 24 spatially aligned detections among 26 literature binaries at a score of 30, including 9 of 9 in the red color window. PC12 and PC15 remain misses. The finite control sample, sparse real binaries at the faintest contrasts, non-Gaussian residuals, and conditioning on a strong injected response prevent inferring perfect completeness. In particular, neither the 1,154 trajectories nor the 2,784 total trajectories are independent field stars.

[Learning data](calibration_learn.json), [frozen outcomes](calibration_audit.json), [star-level results](by_star_audit.csv) and [signed path diagnostics](af_paths_audit.csv.gz) retain the other cutoffs, denominators and sign controls. XP was outside this measurement.

