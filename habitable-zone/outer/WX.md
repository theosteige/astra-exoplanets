# Wolf 918 independent UVES follow-up

**Neither period recovered at the registered threshold.** The earlier search-wide failure stands. This test found no dynamical confirmation and does not yield an exoplanet candidate suitable for submission. The data also lack power for a general exclusion of low-mass planets.

The exploratory two-clock protocol, including the calibration, was registered before test data access in [WX_PLAN.md](WX_PLAN.md) and [the prediction seal](wolf/forecast.json). The preceding result is preserved in [UV.md](UV.md). Public papers using the same observations pre-date this experiment. The local mask protects individual observer dates and velocities. Published aggregate coverage and reported periods were available during planning. Another literature reviewer saw a UVES survey-level summary statistic and kept it isolated from this forecast.

## Results of fixed predictions

| Object | Period (days) | Expected K | UVES signed K (m/s) | z | Weekly p | Adjusted p |
|---|---:|---:|---:|---:|---:|---:|
| Wolf 918 | 25.905145 | 2.669 | 0.528 ± 0.725 | 0.73 | 0.0955 | 1.000 |
| Wolf 918 | 51.877123 | 2.651 | 0.847 ± 0.716 | 1.18 | 0.0378 | 0.743 |
| GJ 433 b control | 7.370500 | 3.125 | 2.553 ± 0.544 | 4.69 | 0.000061 | calibration only |

The tests retained every authorized row, totaling 103 Wolf 918 exposures on 34 nights and 161 GJ 433 exposures on 53 nights from [Butler et al.](https://doi.org/10.26093/cds/vizier.51580251). Nine same-date rows, GJ 357 and all other UVES stars remained outside the trial. The one-sided Student p values for the two science predictions were 0.236 and 0.124. The prespecified correction uses the larger of that probability and the weekly resampling probability, multiplied by six. The superficially smaller weekly probability at the longer clock rose to 0.155 using 30-day blocks. Neither signal approached the required z of three. Conditioning on the other forecast gave z of 0.49 and 1.05. Adding the second and third rotation harmonics gave 0.39 and 1.30. No new search or period adjustment was performed on the test archive.

Shifting the predicted phase by 180° reversed the signed statistics exactly. The science phases ranked 69th and 38th among the 256 correlated shifts, compared with ninth for the control. Rank is a direction diagnostic. The original periastron sign issue remains visible. The GJ 433 b empirically predicted phase from the discovery archive recovered on the independent sample while the original [Delfosse et al.](https://www.aanda.org/articles/aa/pdf/2013/05/aa19013-12.pdf) convention check gave UVES z = −4.41. No sign or phase was reselected after opening these measurements.

## Reproduction

Run `python -B wx_replay.py --with-discovery --local` from the release directory. The code checks content hashes, reconstructs the seven-star timing audit, replays the historical discovery null, reproduces the forecasts, verifies the exact holdout projections, and recomputes all six follow-up result tables. This uses the staged public projections without network access. The original request and sign-test code are included. The velocity request was released only after the [range checks](wolf/receipt/clearance.json) matched the preassigned record IDs and full BJD dates. The signed outcomes, 65,535-draw null calculations and sensitivity fits are in [tests](wolf/results/tests.csv.gz), [null trials](wolf/results/null.csv.gz) and [sensitivity checks](wolf/results/stress.csv.gz).
