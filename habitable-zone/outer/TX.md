# Additional transit timings and a search for a second transiting planet at TOI-1754

No new planet was identified. The largest timing anomaly involves two already catalogued transit candidates on TOI-6898. The search for an additional transiting object at TOI-1754 gave no convincing detection. Neither experiment opened an independent test observation.

## Allocation and timing search

The signed TX2 allocation in `tx/lock.json` has SHA-256 `e0f67bfc829b0e057ceb7adf560cf7a4f968d4f4343ca59206ccfbebb2789834`. The private remote confirmed commit `c783e69b553e452b49679f4f5e4eaa1f68ca8fca` by 02:25:21 UTC on 2026-12-14, before this analysis. All 526 TESS two-minute star-sector pairs had been opened previously for discovery. The CO exercise below was designed after the timing analysis of TOI-1754. It uses 40 other discovery sectors from the original timing survey and remains purely exploratory.

TX2 selects 54 more stars with 59 transit ephemerides of interest and 21 additional catalogued transiting signals for context. The ranking allows an unseen companion on either side of a known orbit near a low-order commensurability in or close to the optimistic habitable zone. It assigns 12 opportunities to first order, five to second, 26 to third and 16 to fourth. The 6% extension at each HZ period boundary is only a search tolerance. Local catalogue comparisons, public ExoFOP metadata and indexes of earlier search reports in `tx/` support triage. They do not establish public novelty.

The guard in `tx_rank.py` excludes reserved sectors by TIC and sector, checks contemporaneous TESS, FFI, original Kepler and active K2 search directions within 300 arcsec, and requires an existing discovery product with recorded archive and extraction digests. A historical K2 host may appear here through earlier TESS discovery exposures only. No K2 exposure was opened.

The existing two-minute pipeline recovers 58 of the 80 clocks, including 44 of 59 selected signals. There are 8,201,306 quality-selected cadences and 485 strict transit times, 363 of them for selected signals. Fifty clocks have at least three strict times and 24 have at least six. Among the latter, the smallest uncorrected sector sign-flip probability for a repeating timing residual is 0.1152 for the already known TOI-4342 b. There is no convincing periodic timing detection. See `tx/fits.csv`, `tx/events.csv.gz`, `tx/sparse.csv` and `tx/timing.csv`.

## TOI-6898 timing anomaly

TIC 441158994 already has two public [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=441158994) signals. Their respective periods are 18.1081386 and 43.8681595 days. Both are shorter than this star's estimated optimistic HZ period range of 63.51–255.28 days.

Five inner times occur in three seasons. Relative to BJD TDB 2460876.356919 and the public period, cycles −100 and −99 are late by approximately 4 and 2 minutes in sector 28. Cycle −39 is late by 0.3 minutes in sector 68. The expected sector 95 event falls in a data gap. Cycles +20 and +21 are late by 128.5 ± 3.1 and 127.3 ± 3.5 minutes in sector 106. A separate common-shape fit gives 129.7 ± 2.4 and 128.7 ± 4.4 minutes. A comparison ephemeris in sector 106 on a different camera, TOI-240.01, is late by 6.2 ± 3.7 minutes. This check disfavors a universal spacecraft timing shift. Dropping the single sector 68 event reduces the inner linear-fit chi-square from 270.19 to 0.60. The second candidate has just two measured events in the selected data.

We compared those seven times plus two public CTOI catalogue epochs to integrations containing only the two reported signals. We used 5 minutes of uncertainty for each CTOI epoch and added 2 minutes of error in quadrature to the seven fitted times. The CTOI epochs can share data with other catalogue solutions and provide no blind recovery. At each fixed mass pair there are eight adjustable ephemeris and eccentricity coordinates for nine timing values. The accompanying code preserves the preliminary coarse scan, refined examples and a three-dimensional DOP853 check. The latter assigns inclinations using the two fitted widths.

For example, with both masses fixed at eight Earth masses, the largest three-dimensional discrepancy is 1.92 standard errors and the sum of squared normalized timing residuals is 14.13. A four and eight Earth mass example gives 12.90. These sums are large given the small number of residual degrees of freedom. The examples illustrate timing degeneracy, yield no secure mass, do not establish an adequate two-planet fit and provide no evidence unique to an HZ companion. The observing span supplies no long-term stability test. The extra sector 1 QLP light curve and ground measurements were left unopened. Only aggregate public follow-up metadata were collected in `tx/metadata6898.json`.

## Independent signs and trial count for the TOI-1754 transit search

The approximately 1,100-day variation of the known 16.21-day transit and a possible companion near 32 days were already reported by [Santoni](https://doi.org/10.5281/zenodo.25025663). The timing analysis in `TT.md` leaves substantial mass and period ambiguity. A 65.86-day orbit could lie in the optimistic HZ, subject to stellar uncertainties.

We masked the variable known transit, then searched for dips and brightenings using the same grid and sidebands. The grid covers both signs of the offset from period ratios 2, 3, 4 and 5 implied by the measured 1,078.61-day timing cycle. Each band extends ±0.17% around that estimate. Three widths of 144, 228 and 318 minutes and seven multiples of the inner timing waveform from −10 through +6 allow nonuniform spacing. The spacing of the phase trials is 20 minutes. At least three events must contribute, with no single event supplying more than 64% of the signed score numerator. The 81,816 period and template combinations generate 334,374,458 correlated phase trials evaluated at both signs. These are search counts, not independent trials.

A matched synthetic signal at 65.854 days was recovered in its period band at both signs and at 650, 1,200 and 1,800 ppm. This single-geometry control does not measure general completeness. The strongest dip scored 5.85 at 63.93957 days, another scored 5.83 at 65.81986 days, and the strongest brightening scored 5.55 at 49.33104 days. Re-measuring the first dip at exact centers gave 5.73 in corrected flux and 5.30 in raw aperture flux. Its weakest leave-one-out scores were 4.33 and 3.90. Both reductions use the same exposures. The similar opposite-sign maximum and large trial count preclude a compelling detection.

The separate phase check in `co/conjunctions.csv` uses 18 illustrative planar timing solutions and all three widths, without shifting the predicted conjunctions to improve agreement. Across 54 tests the signed corrected-flux scores range from −2.75 to +0.81. Changing the numerical integration step altered predicted times by less than 0.086 seconds. These examples show no convincing transit at the specified phases. Unknown inclinations, possible missed events, timing degeneracies and the limited template bank prevent a general exclusion.

## Replay

Use Python with NumPy, SciPy, Astropy and requests plus a C++17 compiler. Keep the immutable TX2 and TT1 snapshot files together. No live catalogue lookup is required. The script checks every manifest digest and both original allocation hashes, then works in an isolated temporary subdirectory. The tested local mode verifies the 566 inputs against extraction hashes and hard-links them on the same filesystem. Run these commands from the directory containing this report.

```sh
python -B tx_replay.py --part verify
HIST=/path/to/original/exoplanet python -B tx_replay.py --part all --local /path/to/original/outer
```

The local replay reproduced all 20 result tables. Its log in `tx/replay.log` predates the addition of this document and the log itself to the release manifest. The final verification therefore checks two extra files. Use `--part tx` or `--part co` for a subset. The alternative `python -B tx_replay.py --part all` requests only the listed public TESS files, checking archive and decoded-array digests. That network path was not re-run for this release and depends on unchanged archive products and availability.
