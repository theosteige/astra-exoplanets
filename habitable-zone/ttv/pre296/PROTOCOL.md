# One prospective timing test for Kepler-296 A

This plan is frozen before retrieving any individual timing with tn ≥ 1090 from Holczer et al. (2016), J/ApJS/225/9/table3. The parent split is f1a051ab4137396dce858c2f0ea180dc64c2cad5fd9044949929048a347ae32b. The target is KIC 11497958, KOI 1422, TIC 243271945. The hypotheses are extra bodies between the known planets e and f. This test cannot establish novelty, mass, long-term stability, host assignment or planetary validation on its own. Prior-art screening remains open.

## Events and independence

Only the two server-side queries in transport.py are authorized after separate release approval and a verified remote timestamp. Use exactly the following potential events with 1115 < tn < 1522 in BJD minus 2454900.

| Planet | KOI | N |
|---|---|---|
| e | 1422.05 | 31–39 and 42 |
| f | 1422.04 | 17–20 |

Quarter coverage and the linear tn sequences extrapolated from discovery identify possible slots. Q16 is absent from the target's Kepler long-cadence archive inventory. There is no guarantee of reported observations in the other quarters. Missing or unusable rows receive no substitution. Check event identity, tn to 0.001 day and absence of duplicates. Quarantine an invalid response. Recover measured centers as tn + (O−C)/1440. Use prediction.json as the authoritative forecast in minutes relative to a common discovery-only linear ephemeris. The CSV is a rounded convenience table.

These physical transits differ from every discovery event. Published full-mission ephemerides, classifications, templates, catalog flags and common reduction choices limit independence. No other reduction or light curve of these transits may count as a new test. No other KOI, epoch, photometry, or predicted edge-on transit of a putative perturber is released here. A failed test stays failed.

## Locked predictions

For each hypothesis, average the probability density of the whole observed timing vector over four discovery treatments with equal weights. Preserve all inter-event and inter-planet covariances. The four fits exclude overlaps (base), also exclude weak, duration, depth and uncertainty flags (quality), exclude all outlier and timing marks (clean), or exclude the +136 minute f event N=11 from base (delete11). The latter stresses the discovery outlier independently of omissions from the test set.

The nulls are separate linear ephemerides and the five established planets. The candidates are a44 (44.20–44.66 days) and a49 (48.90–49.01 days). Include a55 (55.54–55.65 days) as a rival only. The mirrors reflect each candidate's shift about the corresponding known-only forecast with the original candidate covariance. The five- and six-body fits use TTVFast with regularized masses and eccentricities and the published primary star scale. The Gaussian approximation propagates local discovery uncertainty within each fitted mode. It does not represent a global posterior. No parameter, epoch, phase, error scale or model is refitted to the test rows.

## Score and decisions

Require finite centers, blank f_O-C, zero overlap and a reported timing error in (0, 120] minutes. The primary subset excludes Out bits 1, 8, 16 and 32 (mask 57). The clean subset requires Out=0. The wide subset makes no Out cut. In quadrature add 8 minutes to the larger of the reported error and 15 minutes for e or 20 minutes for f. Add measurement variance to forecast covariance. Use normalized multivariate Gaussian log densities in natural units. The primary winner is the higher of a44 and a49. Keep that same label for all sensitivity tests.

1. Require at least four e and two f primary events, with at least three e and one f clean events. Otherwise report insufficient coverage.
2. Nominal recovery requires a gain above ln(100) over the better null, above ln(10) over the strongest other branch or a55, and above ln(10) over the strongest mirror. Simulate 32,768 timing vectors for each null over its four variants, using the observed mask and errors, seed 11497958 and the original full covariances. Compare the maximum over both candidates minus the better null with the observed gain. Both add-one upper-tail fractions must be below 0.01. These are conditional forecast checks under specific noise assumptions. They do not measure the survey-wide false-positive probability.
3. For robust timing recovery, require all nominal criteria plus positive gains over the better null after each of the following changes in isolation. Use clean rows, use wide rows, inflate measurement standard deviations by 1.5, project independent intercepts and slopes out of each clock by SVD, score e alone, score f alone, and use only the delete11 discovery fits for every model. Finally, omit each retained primary event in turn and require the original winner to exceed both nulls, both mirrors, the other candidate and a55 each time. These criteria are conjunctive.

Report the full results even on failure, including gains from each separate discovery treatment. Distinguish nominal only from robust timing recovery only. A result below the nominal gate is not recovered when coverage is adequate.

## Preflight

Synthetic complete observations at the quality forecast means and uncertainty floors reject both nulls, both mirrors and the 55-day rival as discoveries. The 49-day injection passes all requirements. The 44-day synthetic case passes nominally but fails f alone and the N=11-deleted forecast. The resulting low sensitivity for a44 is recorded without relaxing any robustness check. These noiseless fixtures exercise the implementation and do not estimate completeness.
