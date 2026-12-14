# Reanalysis of K2 Campaigns 5 and 18

## Scope and outcome

This exploratory pass used [72 science targets](../../design/reseed/sample.csv) and two known systems. No C16, new visit or external fluxes were used. The [original protocol](../../design/reseed/PROTOCOL.md) and [release](release.txt) preceded the analysis. The 38 restored FITS files matched their earlier SHA-256 digests and reproduced the original time, flux and quality arrays. The [scan digest](scan.json) and all ten original outputs matched on an offline rerun. Every reduction of the same visit shares photons.

Of 72 science targets, 71 had usable segments in both visits. EPIC 211401870 had only 634 of 2,360 finite position samples meeting the primary C18 flag cuts and no 170-sample C18 segment. The [quality table](quality.csv) includes rejected visits. Search outputs comprise 4,265 retained trials including the controls and 2,343 further fits. The [first passing timings](leaders.csv) include 42 dimmings and 41 brightenings with three or more measured windows, plus 19 dimmings and 17 brightenings with two. A target may contribute multiple timings. The counts give no evidence that the selection alone reliably separates planets from other signals.

The three catalog periods of K2-343 b, K2-343 c and K2-124 b matched among dimming trials only. Of 15 synthetic ephemerides per sign, 12 had nonzero nominal information in both visits. Five dimmings and four brightenings matched the injection in the retained trials. These figures include the three without two-visit information. The controls test the implementation and describe incomplete sensitivity. They do not estimate a planet occurrence rate or a false-positive probability.

## Supplementary challenges

The [alias plan](alias_design.json) was hashed locally before the survey finished. It is supplementary and exploratory. For each leader take the strongest PDC event in each campaign and test every integer number of cycles giving a period of at least two days. Keep the duration fixed. In each of PDC with pointing adjustment, SAP with adjustment and time-only PDC, subtract the two-anchor log marginal likelihood from the full common-depth log marginal likelihood. Depth has a half-normal prior of scale 4,500 ppm with the nominated sign. Compare rivals with durations 0.2 to 1.65 times an estimated central circular transit duration. A positive difference favors the full sequence relative to two anchors, conditional on those choices. An alternative sharing only one anchor can still fit. Five dimmings and five brightenings have a gap above two log units to the best such rival in **all three** reductions, requiring finite entries in every reduction. This is a descriptive cut applied after selection. The [full contrast summary](competition.csv), [highest rival subset](alternatives_short.csv.gz) and [replay digest for all 196,461 alternatives](alternative_index.json) preserve the results.

The [simultaneous-event screen](coincident.csv.gz) considered 401 windows against the other science directions in C5 and C18. Barycentric times were compared directly. The same-channel count ranged from zero to five with a mean of 2.04. These small sets cannot exclude a detector artifact. For EPIC 211616041, two different on-channel comparisons, 211618995 and 211638150, gave matching scores of 4.31 and 3.17 at two of three events. The 62.25 d timing also dropped to a K2SFF score of 2.84 under a quadratic baseline.

Seven hand-selected multiple-event dimmings, their brightening and paired leaders, and the earlier EPIC 211642289 timing with both half-period alternatives entered a [local contrast analysis](contrast.csv). Its [40 receipts](contrast_receipts.csv) cover only previous C5 and C18 visits. The available streams are PDC and K2SFF for all seven, plus EVEREST FCOR for six. Local generalised least squares used a line over ±4 durations or quadratic over ±3.6 durations with a floor of 0.16 d for the half-width. An exposure-integrated trapezoid uses 13% ingress and egress. The core deletion statistic removes the most influential in-transit point in each event, refitting the polynomial at fixed clipping and noise covariance. The event deletion statistic removes the event that weakens the stack most. Quoted scores are signed depth divided by its formal uncertainty, conditional on previously searched times. A score is not a detection significance after a period search.

| EPIC | Period in days | Quadratic FCOR / K2SFF / PDC scores | Main concern |
|---|---:|---:|---|
| 211616041 | 62.253 | unavailable / 2.84 / 5.70 | Shared detector features |
| 211616135 | 29.777 | 0.70 / 3.81 / 5.82 | C18 K2SFF sign reversal |
| 211642289 | 26.826 | 4.00 / 2.37 / 4.70 | Shares first event with an earlier timing |
| 211642289 | 27.173 | 6.48 / 4.07 / 4.16 | Intervening PDC dips support the half period |
| 211757404 | 26.700 | 3.85 / 3.58 / 4.81 | Very short fitted transit |
| 211828146 | 20.079 | 1.15 / 0.64 / 4.52 | Strong reduction dependence |
| 211886612 | 36.060 | 4.58 / 3.30 / 5.66 | Duration and rotation concerns |
| 212173098 | 34.291 | 3.36 / 2.16 / 9.60 | Large PDC depth mismatch and parity residual |

The [rotation check](rotation.csv) fits a joint trapezoid in the discovery visits, using FCOR as the reference for other reductions. It excludes all selected multi-event epochs and intervening phases for that star when fitting modulation. Harmonic models vary with time and a separate control subtracts nearby stellar rotation profiles. Fitted [modulation periods](periods.csv) need not be genuine stellar rotation periods. Conditions may favor real flares over negative excursions. The normal approximation in the power column assumes every window is covered and uses a one-sided threshold of 0.003/5, the discovery median event error and no timing error. It is solely a ranking proxy. Actual held-out inference would require separate frozen rules.

EPIC 211642289 gives two plausible discovery timings differing by 0.346 d per orbit. They share the strong dip near BKJD 2319.64. Both retain a signed FCOR score above five after the rotation challenge. The strongest brightening also survives. At the earlier 27.173 d solution, additional intervening events yield log contrasts of −0.92 in FCOR, +0.34 in K2SFF and +4.97 in PDC. For the 26.826 d solution the corresponding contrasts are −6.49, −4.36 and −6.68. Separate tests of all four periods would be required before selecting one. Both full periods are consistent with the provisional conservative zone. Both half periods are hotter than the nominal recent-Venus limit.

EPIC 211757404 and EPIC 211886612 remain excluded from return testing in this pass. Their FCOR median duration ratios are 0.39 and 1.46 relative to a central circular transit estimate. The former spans only about two long cadences. The latter has strong modulation near one quarter of its trial period and a prominent brightening sequence. Reconsideration would need an independent physical plausibility and systematics analysis on spent data, then a separate forecast and timestamp. EPIC 211926774 had a high three-stream contrast gap but its approximate area radius is 2.56 Earth radii and strict-quality fits lack two-visit support.

## Public-priority scope

The [identifier screen](identifiers.json) recovered the known EPIC 247458708 entry in the Skydex archive. None of the 72 assigned targets had an exact numeric or 2MASS hit in those three signed snapshots. This limited file-name and byte-content check cannot rule out prior reports by other designations, coordinates, images or container files. It cannot establish novelty. No planet claim is made.

## Reproduction

Start with the commands in the [discovery protocol](../../design/reseed/PROTOCOL.md). Run from the K2 directory with one numerical thread and assertions enabled. For the independent identifier check supply the three ZIP archives in the order H, Exofinder and Skydex using the URLs and digests in the identifier screen. On a new machine restore the older EVEREST and K2SFF products using the optional fourth command. Omit its final flag to verify a local cache. Every subsequent analysis uses local discovery products only.

```sh
seal=7bb71bada8c474d610b102b9fd4b71e743960d5f1511bc9aecce18a947b28234
python reseed_identifiers.py "$h_zip" "$exofinder_zip" "$skydex_zip"
python reseed_competition.py "$seal"
python reseed_restore_contrast.py "$seal" --restore
python reseed_health.py "$seal"
python reseed_common.py "$seal"
python reseed_contrast.py "$seal"
python reseed_rotation.py "$seal"
python reseed_release.py
```
