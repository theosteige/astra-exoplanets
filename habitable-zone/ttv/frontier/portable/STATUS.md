# Kepler quarter search of 213 cool dwarfs

**No new planet was recovered.** Six weak periodic dimmings from exploratory data failed independent tests. All had enough test coverage. The largest absolute primary score was 0.479, against a predeclared requirement of +4. No signal qualified for pixel localization, mass inference, statistical validation or a discovery claim. This search leaves substantial sensitivity gaps.

## Independent outcomes

These periods are discovery clocks, in days. The forecast column is the discovery-conditioned mean depth. The next column is the measured depth and its estimated uncertainty from the previously sealed quarters. Both are in parts per million, with positive values for dimmings. The last column gives the fraction of admissible phase shifts producing at least as much dimming with plus-one smoothing.

| KIC | Period | Forecast | Held-out depth | Events | Contributing quarters | Score | Phase tail |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3545104 | 22.404559 | 287 | −36.8 ± 76.8 | 17 | 5 | −0.479 | 0.670 |
| 9666798 | 92.093695 | 565 | −5.1 ± 104.6 | 4 | 4 | −0.049 | 0.526 |
| 4471819 | 93.941124 | 206 | −20.5 ± 78.9 | 3 | 3 | −0.259 | 0.597 |
| 12201933 | 76.270997 | 904 | 5.1 ± 250.8 | 4 | 4 | 0.020 | 0.495 |
| 5693289 | 80.470299 | 284 | −4.8 ± 90.9 | 6 | 4 | −0.053 | 0.516 |
| 8191404 | 87.267105 | 708 | 73.1 ± 168.1 | 5 | 5 | 0.435 | 0.336 |

All six failed the primary, off-phase, uncorrected aperture, nominal clock, alternate baseline and omission requirements. Two had a depth discrepancy above three combined errors. Four lacked robust odd/even coverage. The scaled median absolute deviations of the off-phase scores were 0.984–1.070. The independent measurements cover 39 events. The displayed fractions do not quantify catalog-wide significance or astrophysical false-positive probabilities.

As a descriptive check, fitting one common multiplier to all six frozen mean depths gives −0.011 ± 0.105. This calculation assumes fixed, unbiased predictions and independent Gaussian errors. Discovery selection favors upward-biased predictions, and four of six forecast means were below four times the actual test uncertainty. The check cannot establish absence of planets or support occurrence-rate estimates. See [outcomes.csv](outcomes.csv) and [aggregate.json](aggregate.json).

## Selection and controls

The independently frozen sample contains 92 priority stars with nominal temperatures at most 3900 K and radii at most 0.55 solar, 121 more dwarfs up to 4250 K and below 0.73 solar radii, and seven positive controls. The [selection plan](PLAN.md) lists coordinate exclusions, radius estimates and [Kopparapu et al. (2014)](https://doi.org/10.1088/2041-8205/787/2/L29) limits. Discovery used only 2,442 signed Kepler files with 8,079,348 quality-zero cadences. The study retained 1,014 test files until specific forecasts were independently timestamped. The six permitted tests used 28 of them, 13,357,440 bytes and 106,197 quality-zero cadences. **The other 986 files remain closed.** No TESS, K2, ground-based or timing measurements enter this test. Previously available catalog statistics may cover the full Kepler mission.

Both search passes ranked all seven designated control planets first. The second pass downweighted poor local fits and nearby larger extrema. Both found the correct period and epoch at rank one for 26 of 36 synthetic signals in discovery flux and at a retained rank for 27. Of 18 dimmings and 18 brightenings, 14 and 12 respectively ranked first. Rank-one recoveries by injected Earth radii were 4 of 12 at 1.0, 10 of 12 at 1.6 and 12 of 12 at 2.5. At nominal signal-to-noise at least eight, 24 of 25 ranked first, against 2 of 11 below eight. These small simulations use the same shape family in the search and the injections. They omit pixel extraction, dilution uncertainty and correction losses. The two passes share the same data.

The first and second searches generated 4,838 and 4,187 signed candidate profiles for local review. In the exploratory shortlist, 3 dimmings versus 11 brightenings in the first pass and 10 versus 21 in the second reached a composite score of 6.25, counting each science star once per sign. The shortlist in [assess.py](assess.py) allowed a 2.65-Earth-radius margin for rough ranking only. Final test selection included manual review of stability, predicted test coverage, aliases, stellar parameters and neighboring stars. This selection process has no calibrated survey false-alarm threshold.

Three prominent longer clocks showed strong additional short-period structure after masking the proposed long-period events. KIC 11702167 had a 71.025-day trial and a score of 8.17 at one seventeenth the period after variance inflation. KIC 7741987 had a 29.600-day trial and 25.97 at one forty-seventh. KIC 8611876 had a 29.995-day trial and 16.42 at one nineteenth. Those clocks had no independent test. The 32.955-day trial for KIC 2305283 received too much irradiation under several stellar estimates. KIC 10535592, 8293258 and 8805111 have exploratory forecast grids only. They were never released.

## Prior reports and limitations

The [local scan](local.json) records identifier searches over Exofinder, Skydex, [H Company](https://doi.org/10.5281/zenodo.24033274), TOI, CTOI, DR25 TCE and [Lastovka et al.](https://zenodo.org/records/23504163) records. For all six tested stars, the archived [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), [ExoFOP](https://exofop.ipac.caltech.edu/tess/), DataCite, Zenodo, arXiv and [Gaia](https://gea.esac.esa.int/archive/) queries revealed no matching planet report or cataloged eclipsing binary within the tested Gaia cones. The Gaia rotation query for KIC 8191404 required a smaller field selection after two timeouts. The [tag audit](community.json) parsed the original JSON and all ten HTML tables from eleven ExoFOP targets after scoring. Their original snapshots predate each applicable lock. No populated tags or files appeared. Raw responses with extraneous text are omitted. Signed receipts retain the query URLs and hashes.

Indexed searches returned no direct prior transit claim for the six clocks. Direct SciX full-text searches were unavailable, including checks of known positives. Identifier searches can miss unlinked aliases. Novelty is unresolved. Nearby sources, stellar activity, unresolved companions, sparse odd/even sampling and data processing remain plausible complications. No dynamical mass, imaging exclusion, target localization or false-positive probability is asserted.
