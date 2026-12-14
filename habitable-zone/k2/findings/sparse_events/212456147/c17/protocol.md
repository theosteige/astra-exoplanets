# EPIC 212456147 one-target Campaign 17 return test

## Scope

EPIC 212456147 (TIC 422287868) has two selected C6 features near BKJD 2387.507896 and 2450.483881. The [sparse search](../../RESULTS.md) is exploratory and both features are weak. The original role split assigns C6 to discovery and C17 to testing. Only the previously untouched C17 EVEREST time-series extension and K2SFF default text for this one EPIC are eligible after a separate remote receipt and literature clearance. This protocol does not release other K2 products, TESS sectors, images, ground photometry or velocity data. Other C17 targets were previously inspected, including unrelated discovery tests. Their fluxes play no role here. This is one predictive check selected in an ongoing project with multiple attempted targets. Its ranks describe the present comparison and cannot establish a project-wide discovery rate, planetary nature or novelty.

## Locked predictions

Times are BJD TDB minus 2454833. A draw contains epoch, period and first-to-fourth-contact duration in days, ingress duration divided by total duration and positive observed flat depth in ppm. The linear clock is epoch plus cycle times period. The convolved symmetric trapezoid uses a 0.02043348 d exposure. Uncertainty is conditional on selected features, no transit timing variations and no cycle slips within each alias.

| Alternative | Median period | Cycle | Median BKJD | 95% timing interval | Timing SD |
|---|---:|---:|---:|---:|---:|
| Short | 31.489592 d | 31 | 3363.684518 | 3363.132151–3364.038929 | 5.41 h |
| Short | 31.489592 d | 32 | 3395.174107 | 3394.603844–3395.540569 | 5.59 h |
| Long | 62.976156 d | 16 | 3395.129898 | 3394.495891–3395.504042 | 6.29 h |

The nominal optimistic HZ extends from 13.51 to 56.99 d. The longer orbit would fall beyond that nominal zone. An observation near BKJD 3395 alone cannot resolve the ambiguity. The C6 gap at BKJD 2418.95246–2419.09548 has about 2% integrated support for the original short-clock template. The observed shoulder is included in the fit even though the transit center was missed.

Use the fixed [short](../short.csv.gz) and [long](../long.csv.gz) samples, each with 2,048 joint draws. The [discovery fit](../../../../recurrence_prior.py) uses 32,768 scrambled Sobol proposals for each model. Endpoint timing offsets are uniform within 0.56 trial durations, log duration is uniform between 0.57 and 1.60 times the C6 search duration, ingress is uniform from 0.035 to 0.35, and depth has a half-normal prior of scale 4,500 ppm. The [window fits](../discovery_windows.csv) project out a line or quadratic with a local covariance derived from off-event scatter. The chord-length prior and discrete alias weights use the parent timing conventions. Retain 1,024 FCOR linear, 512 FCOR quadratic and 512 K2SFF linear samples per alias as a fixed mixture. The [other cycle counts](../alias_sensitivity.csv) are sensitivity checks and cannot be promoted using C17.

## Data and quality

The primary [test](../../../../recurrence_test.py) keeps only FCOR quality 0 or exactly 16,777,216. Bit 25 alone is an outlier flag under [EVEREST 2.0, quality table](https://arxiv.org/pdf/1702.05488#page=15). The strict zero-only mask erased every usable K2-95 b event in C5. Keeping outlier-only samples restored all eight and retained the recovery of K2-117 b, K2-117 c and K2-332 b in [independent control stars](../outlier_controls.csv). The original C6 fit used clean FCOR windows. No outlier-only samples occur within 0.34 d of any of the three C6 centers. The very large excursion at 2431.60 has other bits and remains excluded. Run a zero-only FCOR stress test and disclose its verdict even if it disagrees. This cannot rescue a primary miss. K2SFF supplies a required cross-check from the same exposures. The two reductions are never counted as independent data sets. Missing or malformed products abort the comparison, without substitutions or a positive result.

## Signed statistic

Use [the fixed scoring driver](../../../../recurrence_score.py). The local fit projects out constant and linear terms plus a regularized curvature term. The matched profile assumes 13% ingress, eight reference durations between 0.046 and 0.124 days and time step 31.4879927/8192 d. Each draw's nearest width and time are used, conserving trapezoid area. Require at least 56% shape support and local residual scatter below four times the campaign noise. Inflate uncertainties for excess scatter and a campaign-wide median absolute deviation above unity. A missing observation contributes exactly zero to log evidence. Its share of the timing distribution is retained.

For each draw add the signed log likelihood ratios of its predicted observations relative to zero signal using a Student t density with 16 degrees of freedom. Average in likelihood space over all 2,048 draws. Use an equal mixture of the two clocks regardless of the discovery alias ranking. Calculate the identical sign-reversed statistic. Recompute both clocks at all 4,096 common offsets covering one short period centered at zero. The empirical rank is the fraction of scores at least as large as the unshifted statistic, counting the zero offset itself. The timing-averaged ratios and correlated phase offsets are diagnostics under this model. They are not validated astrophysical odds or independent draws from a calibrated null population.

## Fixed decision

A primary recovery requires all conditions below.

* At both short-clock windows FCOR has at least 55% supported draws and at least 45% with expected local z of 1.60 or more. K2SFF has at least 46% support in each window. Failure here is insufficient coverage.
* Both short and mixture FCOR phase ranks are at most 0.010. The natural-log mixture score is at least 3.0, the short score at least 3.5 and the mixture exceeds its brightening counterpart by at least 3.0.
* The short score exceeds the long score by at least ln(10). The separately integrated first-window score is at least 1.5.
* At both windows FCOR mean local z weighted by the joint predictive likelihood is at least 2.10. For shape checks only, use the same maximum joint likelihood draw for both centers. The local linear and quadratic fits must each give z at least 1.6. The linear depth ratio must be 0.36–1.90, maximum single-sample share at most 0.72, reduced residual chi square below 4 and nearby flare z below 6.
* K2SFF short score is at least 1.0 and exceeds its long score, with both corresponding weighted local z values at least 1.25.

If coverage is adequate, any failed condition is a miss. No alternate phase, duration, HZ classification, target substitution or later changes to quality choices can change the decision. A miss does not exclude the planet. A recovery still requires independent vetting and would not validate it.

## Development checks and reproducibility

[Signed C6 injections](../outlier_recovery.csv) used the actual posterior, both signs, 36 short-clock placements per sign at nominal amplitude, 18 stronger placements at 1.45 times depth per sign and 18 long-clock placements per sign. The development ranks use the uninjected C6 offset distribution for speed. Four of 36 short dimmings, seven of 36 short brightenings and zero of 36 long implants passed the short test with nominal amplitude. Stronger test recoveries were eight of 18 dimmings and six of 18 brightenings. The placements reuse noise and demonstrate low sensitivity. The [four first examples](../exact_examples.csv) use the full offset recomputation. The [synthetic pipeline replay](../synthetic.json) intentionally chooses a successful short injection and checks parsing and classification. It is a software check only.

From the K2 directory, restore the parent discovery inputs and verify the external digest before use.

```sh
python recurrence_register.py --verify "$SEAL"
python recurrence_prior.py
python recurrence_dev.py
python recurrence_flags.py
python recurrence_mock.py
```

Only after separate release, run `python recurrence_test.py "$SEAL" --retrieve` and replay offline with `python recurrence_test.py "$SEAL"`. Confirm receipt digests. Keep the external seal timestamp and release entry with the verdict.
