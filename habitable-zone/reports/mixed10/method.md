# Prospective TESS test, series 10

Discovery photometry came from the [fixed sector split](../../survey/hybrid/split.json). The first cut used an estimated test score above 2.85, a ranking statistic above 5.1 and primary discovery score above 5.45. The [morphology table](morphology.csv) includes 123 exploratory dimming fits. The next screen retained 49 stars with estimated radius up to 2.55 Earth radii, projected test score at least 3.15 and a local log likelihood ratio of at least 5.7 in each of three reductions. The small radius margin allows for stellar uncertainty. Final limits remain 1.6 Earth radii for the preferred sample and 2.5 for the fallback.

## Earlier reports

The [metadata receipts](target_receipts.json), [catalog screen](catalogue_check.json) and [repository search](public_repositories.json) cover names, target fields and community records. Five submatches in the Skydex ZIP occur within unrelated numerical entries. The sixth is a genuine identifier of TIC 453287232 in an exclusion list for wide ultracool companions. This is not a transit or eclipse claim. Lamman et al. imaging data, Gemini records for TIC 136721562 and generic K2 photometry on TIC 248342667 are described in the [file audit](imaging.json) and the [K2 upload audit](../epic220166618/c8/uploads.json). TIC 248342667 had a separate, negative K2 test after its discovery. Keep its original TESS prediction to avoid removing a failure from the series.

The longer ADS/SciX check returned zero for 6 of 49 stars. The others had no usable result. Direct arXiv results were incomplete for 9 targets under rate limiting. For those targets separate [indexed literature searches](../../provenance/literature_mixed10-13.json) returned no matching identifier in the displayed text. There were 96 usable empty results from 98 supplemental Zenodo and DataCite checks. Missing counts remain unknown. These are preliminary checks. Any repeated signal requires an independent review by position, aliases, period and epoch, including close neighbors and previous single events.

## Test

For each [star](targets.json) use the preselected dimming and the leading multi-event brightening or highest available discovery brightening. The [same recovery criteria](../../notes/mixed-protocol.md) apply to each sign. Require at least 100 eligible controls, an add-one tail fraction at most 0.01 against each sign, adjusted score at least four, fixed and predictive log likelihood improvements of at least four and three, and an aperture score of at least two. Removing any one of multiple events must leave a score of at least one. A single event can only corroborate the prediction. No score is assigned without coverage.

The additional DOI hits on the integer 24608625 refer to crop rust records on Zenodo. They are not astronomy reports.

The [additional evidence digests](supplement.json) bind this metadata before opening the TESS test measurements. The series manifest binds forecasts and the individual stellar manifests separately. Neither a ranking value nor a passing recovery screen is a planet validation.
