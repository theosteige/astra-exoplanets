# Coincident K2 signals and shifted controls

This supplement uses only the original Campaign 5 and 18 discovery observations. It was prepared after the two Campaign 16 registrations, while both tests were still closed. It changes neither forecast nor decision rule.

## Comparisons

The [photometry comparison](../../../fold_control.py) reads the median times in the signed forecasts and fits a common local trapezoid at those times for the other 299 science targets. The two positive controls in the original survey are excluded from this analysis. FCOR uses zero quality and the original per-campaign noise estimate. K2SFF uses its own screened rows. The profile has the posterior median width, 13% ingress and a local linear baseline. The [stack](combined.csv) uses inverse-variance depth weighting. These choices are diagnostic and differ from the original search and reserved test. The [individual controls](per_event.csv) include both extra discovery windows of the short-period hypothesis for EPIC 211718187. Detector subsets use only the PDC channel metadata available from earlier receipts.

| Target | Source | Target stack | Highest other stack | Median other stack | Robust width | Same-channel others | Same-channel maximum |
|---|---|---:|---:|---:|---:|---:|---:|
| EPIC 211718187 | FCOR | 7.14 | 4.62 | −0.16 | 1.27 | 10 | 0.91 |
| EPIC 211718187 | K2SFF | 5.72 | 4.10 | −0.20 | 1.44 | 10 | 0.94 |
| EPIC 211410771 | FCOR | 6.02 | 4.76 | −0.04 | 1.18 | 4 | 1.75 |
| EPIC 211410771 | K2SFF | 4.68 | 4.53 | +0.07 | 1.22 | 4 | 2.02 |

The corresponding FCOR medians over other stars at the four nominal times range from −0.242 to +0.175 for the first object and −0.093 to +0.083 for the second. No contemporaneous field-wide dimming is apparent. The small channel subsets have limited power to exclude local artifacts. No comparison localizes either signal to a star.

## The 35-day group and residual tails

Five dimmings and three brightenings in the retained survey list have periods between 34.95 and 35.65 d. This band was chosen after inspecting the periods. The [nearest event](period_group.csv) of any other clock in this band is more than 1.24 d away from the four events of EPIC 211410771. Their closeness in period alone does not explain the signal by a shared cadence. Similarity in integer cycle counts may reflect the spacing of the two visits. The analysis cannot exclude an unrelated repeated detector phase or period-dependent selection.

Translate each clock in FCOR by ±12, 18, 24, 31, 39 and 50 cadences. The [resulting comparisons](shift_comparison.csv) use the same or opposite sign on these 3,588 measurements per target. Under either clock seven positive stacks reach the unshifted target score. For EPIC 211718187 there are 2,460 complete four-event comparisons, two reaching its total score. For EPIC 211410771 there are 3,175 complete comparisons, five reaching its total score. The brightening counts at least as extreme among complete comparisons are two and eight respectively. None of the complete comparisons has four individual scores all reaching the weakest selected target event in its chosen sign. Some single events in K2SFF are extreme brightenings. The measurements are heavily selected and dependent. These diagnostics cannot estimate a false-alarm probability or support a claim of independent confirmation.

## Reproduction

After the [survey](../../../COHERENT_SEARCH.md) and both forecast packages are present, run from the K2 root with one CPU thread and intact input clocks.

```sh
python fold_control.py
python fold_population.py
```

Both programs disable network access. They use only the two discovery campaigns, the target ephemerides, frozen metadata and discovery tables. A byte comparison is enforced when outputs are already present.
