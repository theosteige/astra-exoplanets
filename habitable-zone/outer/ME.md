# Ground-selected transit timings tested in TESS

**No repeat met the registered criteria.** Of 101 dimming and 125 brightening hypotheses on 54 stars, 60 dimmings and 81 brightenings had at least two usable TESS epochs. Estimates for 26 of the 60 covered dimmings were at or below 1.6 Earth radii. None had even one individual TESS dimming with a signed score of 3 or more. The tests disfavor specific linear ephemerides and depths. They cannot exclude other aliases, different depths, variable transit times or planets with no usable window.

## Workflow and timing

The parent independently verified each private registration before the corresponding first archive access, all on 14 December 2026 UTC. Hashes link dependencies in the three JSON files.

| Registration | Remote commit | Verification | First read |
|---|---|---|---|
| `mearth/allocation.json` | `d33a6b66676f69bb7794101ca82db3d519cb6109` | 00:45:54 | 00:45:59 |
| `mearth/forecast_lock.json` | `36247f1aac1c46de4e0ed85699447abb954b8209` | 01:03:26 | 01:03:41 |
| `mearth/extra/registration.json` | `9b1df9698b81f3a72e84dc98e7d3bbbbfc4dd840` | 01:08:27 | 01:08:35 |

The search used 191 nearby cool dwarfs selected from [MEarth DR11](https://lweb.cfa.harvard.edu/MEarth/DR11/README.txt) after prior-region and catalog checks. Each had at least 1,500 indexed measurements and at least one telescope with 45 or more nights. Catalog-based stellar radii, masses and temperatures provided screening estimates of the habitable zone. The search used the optimistic interval and required an inner edge of at most 40 days. Brightness, multiplicity, extinction, dilution and stellar-model errors can change the apparent size or habitable-zone classification. No target received a final habitability appraisal.

All 327 preselected tables were acquired, including two calibration stars with three transiting planets. Of 1,806,653 science measurements, 1,374,251 remained after the primary filters, with 703,631 three-minute bins. BJD TDB times were used as supplied. The search excluded flagged data and follow-up measurements triggered in real time. The comparison used symmetric positive and negative boxes after fitting a nightly offset and regularized slope. The 8,166,072 period and cycle-count trials were highly correlated. The retained 30,982 ranked peaks yielded 614 preliminary dimmings and 813 brightenings under two reductions of the same measurements. Stricter weather, seeing, detector, trigger and shape checks left 112 dimmings and 158 brightenings. These exploratory scores have no interpretation as discovery false-alarm probabilities.

LHS 1140 b and c and LHS 3844 b were excluded from the discovery search. At their published periods the untriggered MEarth measurements yielded scores of 53.84, 23.22 and 9.89. Processing the same readings with an independent telemetry trend model gave 49.33, 20.69 and 9.22. The comparison forecasts used a local trapezoid timing model with additional timing floors. Uncertainties are conditional on each trial alias. The two epoch tables contain full BJD TDB times with one-sigma uncertainties in days.

## Archive outcomes

| Test cohort | Sign | Forecasts | Covered | Insufficient | Best covered signed score |
|---|---|---:|---:|---:|---:|
| No prior TCE on target | Dimming | 72 | 41 | 31 | 2.53 |
| No prior TCE on target | Brightening | 94 | 60 | 34 | 3.59 |
| Supplementary | Dimming | 29 | 19 | 10 | 1.70 |
| Supplementary | Brightening | 31 | 21 | 10 | 1.74 |

The first test used 192 prospectively selected [TESS](https://archive.stsci.edu/missions-and-data/tess) two-minute sectors plus 16 retrospective calibration sectors. It retained 3,201,741 cadences. ME087, TIC 175516858 at 17.149102 days, had a measured depth of 1,286 ± 508 ppm in 14 events compared with a prediction of 12,272 ppm. The strongest control brightening was ME160. Its nominal Bonferroni probability was 0.0329 initially and 0.0448 under the wider family.

The extension used 115 other two-minute light curves, eight [QLP](https://archive.stsci.edu/hlsp/qlp) full-frame products and three QLP controls on previously used LHS 3844 sectors. Of 1,822,376 quality-selected points, masks for previously published primary and secondary events removed 502,858. Bright companions to GJ 15 B and ups And B prevent a source attribution based on these data alone. Three GJ 15 B clocks were flagged in advance for period ratios near known GJ 15 A b. The second cohort was selected after seeing the first results. Its 60 clocks were independently registered before any second-cohort TESS access. The combined 226-period correction is conditional on that choice.

The predeclared checks included the signed score threshold of 7, at least two events each at 3, sensitivity to removal of each event, raw and processed aperture agreement, and 65,535 synchronized phase rotations within independent sectors. Both a Bonferroni correction and a maximum-statistic comparison were required at 1%. The rotation null depends on within-sector phase exchangeability. Raw and processed flux share photons. The tests do not establish a population occurrence rate or a statistical validation probability.

Calibration recovered LHS 1140 b and c, LHS 3844 b and the substellar LP 261-75 eclipse at 22.9, 19.3, 76.4 and 256.1 in the two-minute analysis. The QLP calibration recovered LHS 3844 b at 29.35. Its [Exo.MAST](https://exo.mast.stsci.edu/exomast_planet.html?planet=LHS3844b) transit depth of 0.3891 percent was used in the forecast. The stored host summary's inconsistent depth of 696 ppm was excluded from that comparison.

Catalog and prior-event screens used the frozen inputs listed in the registration files, including 122 readable raw ExoFOP target records. The checks cover tags and uploaded-file lists. No survivor justified comprehensive review of every attachment and reference, neighbor elimination, PRF localization, archival velocity work or TRICERATOPS. Nothing was submitted and no planet is claimed.

## Reproduction

Use a writable copy of this directory, Python with NumPy, SciPy, requests and Astropy, and a C++17 compiler named `c++` or set through `CXX`. The archived target and product lists, prior metadata and stellar estimates are fixed inputs. The complete reanalysis uses a temporary directory beneath this one. The two observation caches and the extension cache are intentionally excluded from the release.

```sh
python -B mx_replay.py --part audit
python -B mx_replay.py
```

The first command verifies both linked registrations and exercises simulated signals and control cases. The second retrieves the exact public products and checks the raw hashes, compiles the scan, reconstructs both forecasts, and compares the event ledgers, scores, masks and rotations. The data transfer is approximately 923 MB. For offline use, place the three original extracted caches below `mearth/input`, `mearth/tess` and `mearth/extra_tess` and run `python -B mx_replay.py --local .`. Local verification was performed in a fresh stage with these hash-checked caches. Archive wrappers, data revisions, numerical libraries or compilers that change computed CSV bytes may fail the strict digest checks. Consult `mearth/verified.json` for the exact execution environment.

Key numerical outputs are `mearth/test/outcomes.csv`, `mearth/extra_test/outcomes.csv`, and `mearth/extra_test/first_combined.csv`. Each test directory also contains its exposure receipts and event ledger. For an independently repeated study, preserve the distinction between the exploratory ground data, tested archive exposures, and any measurements that remain untouched.
