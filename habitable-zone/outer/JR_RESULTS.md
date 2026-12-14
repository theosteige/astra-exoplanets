# GJ 4274 discovery-only outcome

**No registered forecast qualified.** A 14.95-day peak in two reductions of the same observations survived individual-night removal and activity alternatives. Its statistical calibration was inadequate, and the reserved calendar did not meet the predeclared projection requirement. The entire reserve is untouched. The peak is a research lead only. No validated or confirmed planet, false-positive probability for a planet, or exclusion limit follows from this search.

## Chronology

The time-only design was verified at remote commit `447e51935a5bd2b7ee2ce8eafa1d3ac6abfabb5b` before obtaining [dates](novelrv/dates). The [discovery allocation](novelrv/allocation.json) was verified at `1c068ca94025a39632c0d8a692f6699fe3dbafcb` before [identifier-only requests](novelrv/preflight). All record numbers and date strings matched the exact subsets. The [second seal](novelrv/confirm.json) was verified at `e7e7ed48ca3476104e72157aa344bd4ed2f15f04` before retrieving the [57 discovery LBL velocities](novelrv/discovery/rv.csv), 57 temperature and 52 longitudinal-field records. No new exposure beyond the earlier SP discovery nights was used. Of the published and appropriately paired records, 147 remain reserved and 65 excluded. No new APERO measurements were retrieved.

## Periodic fit and calibration

The [registered search](JR_PLAN.md) covered 1,267 frequencies in the optimistic zone union, 9.267–40.765 days. Both stellar estimates place the strongest feature within the nominal HZ. The earlier SPIRou study had already used the host as an instrumental control, and the published paper selected and reduced data from across this span. No chronological split can remove that information.

| [Discovery fit](novelrv/results/peaks.csv) | Plain | With three published Wapiti components |
|---|---:|---:|
| Period, days | 14.95201 | 14.96675 |
| Semiamplitude, m/s | 4.017 ± 0.771 | 3.477 ± 0.780 |
| Circular minimum mass proxy, Earth masses | 4.93 | 4.27 |
| Q | 5.242 | 4.598 |
| Gaussian maximum tail | 0.00696 | 0.04724 |
| Independent night sign tail | 0.01184 | 0.06445 |
| Weekly block sign tail | 0.06689 | 0.26660 |
| 28-day block sign tail | 0.10083 | 0.38599 |

Errors are conditional on the frequency and modeling choices. The unknown inclination prevents inferring a true mass. The [32,764 null maxima](novelrv/results/random.csv.gz) account for the complete grids and both tracks together. These are conditional estimates for this star and omit wider project selection. Resampling on longer blocks gives more weight to coherent residual fluctuations. The top plain-fit feature has all the nonsignificance diagnostics required for further consideration. The largest tail of 0.10083 misses the primary requirement of 0.01. Its projected fixed-phase reserve score of 3.405 misses the exploratory threshold of 4.5. [None of six distinguished maxima](novelrv/results/selection.csv) met all requirements.

At 14.95201 days, [directed comparisons](novelrv/results/stress.csv) give 4.56 on the Wapiti model, 3.74 with all magnetic and temperature terms, 4.19 under 7-day correlations and 5.71 on the earlier APERO reduction. These reductions share the same photons. Early/late and odd/even indicators were 2.52/3.24 and 2.35/3.81. The [night-deletion minimum](novelrv/results/leave_one.csv.gz) was 4.21. On [36 nights with other SP discovery stars](novelrv/results/comparison.csv), the correlation with their residual mean was −0.009. Removing a shrinkage estimate of that residual still gave 4.70. These diagnostics do not eliminate instrument systematics. Every matched night also occurs in earlier programs on other stars. The journal's common template and component derivation may leak information across nights. The unresolved Gaia and activity caveats in the design remain.

The [known-planet controls](novelrv/results/controls.csv) reproduce the half-cycle problem. Interpreting the tabulated epochs as inferior conjunction gives −5.38 ± 0.91 and −3.94 ± 0.97 m/s for b and c. Their predeclared opposite signs give +5.89 and +4.08 standard errors. The original physical sign failure stands. The underlying RV correlation of 0.919 with the earlier APERO data and the earlier +3.80 signed result on transiting GJ 436 b disfavor a simple global reversal of the velocity convention. The actual source of the published-epoch ambiguity remains unresolved. Neither target is used to predict any transit here.

[Injection checks](novelrv/results/injections.csv) on white background recovered the correct frequency and Q at least five for just 2/96 and 1/96 of the opposite signs at three Earth masses. At ten Earth masses the corresponding counts were 82/96 and 85/96. The stronger sensitivity at the upper end does not measure a population occurrence rate or establish completeness.

## Offline verification

The [manifest](jr_manifest.json) binds the input projection receipts, roles, programs and result tables. From the extracted release, run `python -B jr_replay.py --verify`, then `python -B jr_replay.py --local` with NumPy, SciPy, Astropy, PyArrow, pandas and requests installed. The replay disables sockets, verifies all byte identities, reconstructs the calendar checks, recomputes power, repeats the synthetic rehearsal and regenerates the statistical results including both control signs and all block-null maxima. It compares in memory and keeps the reserve sealed. This is a replay of the archived evidence. The initial all-sky source census depended on external catalogs and is represented by its signed snapshots and provenance.
