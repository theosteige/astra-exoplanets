# ESO public discovery protocol

This is a small experiment on challenging stars and low-signal data. Discovery on the authorized products is exploratory. No known or tentative signal on either control star can qualify as a new discovery.

## Audit

The [time-only registration](nirps/time_lock.json) and 160 dependencies were verified at private revision `7a48be6f6543f3cada8f456014e631abd6f09180` before the metadata requests. The first historical ID reader expected strings. The southern protocol embeds IDs in dictionaries. The subsequently reviewed [adapter](nr_adapter.py) selects the approved dp_id only. All 4,006 prior southern identifiers were compared this way. The [guard](nirps/checked_nights.csv) cross-checks 8,608 historical ESO product IDs, including previous follow-up references, and 349 older dates and aliases. There are no duplicate products. Earlier measurements on GJ 3379 and GJ 9066 are over 1,427 days from their ESO samples. Maximum propagated angular distance is 20.5 arcsec. Every NIRPS product carries S1D_FINAL_A in the producer ID. All are from 2023–24. No truncated wavelength product is eligible.

All 275 Gl83.1 SPIRou exposures are protected and ineligible for measurement access. Among 69 Hawaiian nights, 22 intersect the existing SPIRou reserve roster, 32 intersect discovery nights on other stars, and only 15 are on independent dates. This instrument is excluded completely.

## Assignment

[The date allocator](nr_split.py) separates the 182 Chilean nights into 29 observing runs with at least six integer nights between runs. Reserve runs 0, 1, 8, 10, 11, 18, 19, 23, 24 and 28 with zero-based chronological indices. They include the last run. Every observation on every target and both instruments belongs to the same arm throughout each run. Both observing seasons contribute to both arms for every star. Full [allocation](nirps/allocation.csv.gz) and [counts](nirps/counts.csv) are frozen before measurement access. This is a blocked temporal holdout with observations on both sides of most test intervals.

| Source | Discovery nights | Reserved nights | Nominal discovery S/N, 3 and 10 Earth masses |
| --- | ---: | ---: | ---: |
| GJ 3379 | 34 | 16 | 1.41 and 4.69 |
| TZ Ari | 35 | 19 | 2.34 and 7.80 |
| LP 938-71 | 37 | 17 | 1.71 and 5.70 |
| TOI-210 | 62 | 18 | 2.71 at published 6.75 Earth masses |
| TOI-756 | 48 | 17 | 4.15 at published 9.2 m/s |

[Planning figures](nirps/power.csv) assume independent 5 m/s infrared and 8 m/s optical nights on the first two stars and 12 m/s infrared nights on the third, using a slope, offsets, simple rotation regressors for the active targets, RMS over phase, and medians over logarithmic optimistic periods. Low signal, activity, eccentric trends and shared errors may sharply reduce sensitivity.

## Measurement access

Only the [614 ordered D products](nirps/allocation.json) may be projected by the [serial reader](nr_fetch.py) from the public ESO Science Archive. Read only primary header records in memory via bounded requests, starting with 230,400 bytes and upper bound 1,152,000 if needed. Log SHA-256 of the received bytes and primary header. Preserve missing data. Halt on admission or rate restrictions. No alternative products, archive measurements, or additional file types are authorized. Exclude corrupted, mismatched, truncated, nonfinite or sentinel measurements. Verify archive identity, date, instrument, object, reduction version and mode. Reject physically impossible time offsets and nonpositive nominal errors. Apply 100 m/s uncertainty ceiling and conservative symmetric outlier check with separate broad scales for the control hosting a massive giant. Use all qualifying exposures per instrument-night. No first-exposure selection.

**All 254 R products, all 275 complementary SPIRou spectra and every other exposure stay closed.** A later test requires new frozen predictions, independent timestamp verification and explicit release.

## Analysis

Use weighted instrument-night velocities with floor terms for within-run correlations. Fit distinct zero points and jitter, baseline acceleration/trends and known signals simultaneously. Account for published GJ 9066 c around 771 days and the Gaia 764-day solution as alternatives. Test fit with season offsets, per-instrument trends, line width, contrast, bisectors, calibration, air mass and barycentric proxies where available. Include rotation near 1.8 days on GJ 3379 and 1.96 days on TZ Ari. Check harmonics, annual, lunar and daily aliases and finite-correlation noise. Use chromatic tests between NIRPS and HARPS, exposure-half and date deletion tests as appropriate. Investigate strong alternative activity fits before considering test data.

Scan circular signals over the stellar optimistic intervals [listed here](nirps/scope.csv), at least 16 trial frequencies per independent resolution element. Test weekly block sign flips on the null residuals with refitted linear nuisance terms and 8,191 draws using the maximum over the entire grid. Use whole-night and 28-day alternatives. Multiply the weekly probability by three for the three search stars. A possible lead requires adjusted weekly p below 0.05, nominal circular minimum mass at most 10 Earth masses, a compatible stellar calibration, no unresolved previously reported candidate, no convincing activity or instrumental explanation, internally consistent sign and informative timing coverage. Prioritize at most three Earth masses. Independent projections and stellar and orbital uncertainty checks remain necessary before a dynamical inference.

Fit TOI-210 at the published 9.0105414 day transit clock and account for possible inner signals at 2.15 and 3.76 days. Fit TOI-756 b at 1.2392495 days with a 149.4 day eccentric orbit and sensitivity to the 1389 day Gaia trend. Report both signed template and opposite-phase checks. Free phases are sign degenerate. Assess both signs of injected templates at 3 and 10 Earth masses separately from empirical positive controls. A failed or low-power control limits interpretation. Do not infer completeness, validation or evidence of absence.
