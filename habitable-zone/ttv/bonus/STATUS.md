# Kepler background search

**No new planet passed the reserved tests.** A conspicuous 40.29023-day signal on KIC 6146676 was already public. It is a positive recovery, with no new validation claim. Three weaker predictions all failed. No other light curves qualified for a separate test in this pass.

## Discovery boundary

This study searched 24 off-center [KBonus-BKG](https://archive.stsci.edu/hlsp/kbonus-bkg) stars, four [KBonus-APEXBA](https://archive.stsci.edu/hlsp/kbonus-apexba) stars and six control hosts. The stellar estimates and approximate Kopparapu boundaries are in the frozen roster. They are selection proxies. Unresolved neighbors, stellar radius, extinction and uncorrected orbital geometry preclude any firm habitability inference.

The training split has SHA-256 `bc67200c5660d0e5c407e4258cffb286690a4a2565dbf73673e599ec1c3c74c3`. Its independent private timestamp was verified at 03:36:06 UTC on 2026-12-14 in commit `dd84442d9cee3083d65019d98a27c6d5bad8b547`. The first canonical training request began at 03:37:08. The ledger covers 2,024 successful 206 responses totaling 122,437,440 bytes across 325 quarterly tables, including 259 science and 66 calibration tables. There are 1,085,729 retained cadences. All 180 designated test tables were omitted. The ledger distinguishes the 160 BKG tables skipped inside training files from the 20 unseen APEXBA products stored as separate files. No stitched measurements or pixel images were obtained.

There were also 65 requests for layout and quality checks, each matching a canonical training interval and content hash. The prototype used all-zero QUALITY flags on APEXBA as well as SAP_QUALITY. That left 2,666 points on KIC 8958534. The final APEXBA reduction retained 29,171 points by permitting only bits 128 and 8192 of QUALITY while still requiring zero SAP_QUALITY, finite time and finite FLUX. These flags correspond to local and collateral cosmic-ray events in the [Kepler flags](https://lightkurve.github.io/lightkurve/_modules/lightkurve/utils.html). The adjustment used discovery data only. The same exposures were reused across all discovery fits. Upstream PSF and photometric modeling could correlate separate quarters.

## Sensitivity and false alarms

The primary search scanned for dimmings and brightenings with a finite-integration transit profile and local polynomial trend removal. The second fit reduced outlier leverage. The cross-field fit additionally removed common outlier windows using only the other stars, covering 12,313 of 2,279,757 grid centers. Nine pairs of initially overlapping candidate clocks, including a 45.845-day cluster around BKJD 842, fell to zero under either robust reduction. This is a diagnostic of systematics. A lack of overlaps cannot establish a planet.

Each scan ranked five of six control planets first. Kepler-1063 b was missed. Synthetic tests placed seven injections per radius at 1.3, 1.6, 2 and 2.5 Earth radii across the 28 science directions, alternating signs. Of 28 signals the primary scan recovered 13, ten at first rank. The robust and cross-field scans each recovered 15, eleven at first rank. These receipts span different signs on different stars. They provide no precise planet occurrence bound.

KIC 6146676 matched at 40.29022685 days. Its top profile gave 1,890 ppm and a nominal single-template score of 17.82 across 22 usable events. The public [SkySift report](https://doi.org/10.5281/zenodo.23684431) and [independent recheck](https://doi.org/10.5281/zenodo.25108445) preempt novelty. This signal illustrates why absence from a major catalog is insufficient. All of that star's test quarters stayed closed. A masked companion search found no persuasive in-zone second clock.

## Registered tests

The three forecasts were independently verified under commit `a3992a093ff7426b0771ae3aad274afb5ba8edd9` by 03:56:26 UTC. The first test began at 03:57:12 UTC. Each lock names its input hashes, six forecast products, exact intervals, a sign-reversed comparison clock and 513 weighted timing samples. The archived script evaluates fixed predictions without optimizing on the test data. The predetermined gates in PROTOCOL.md include an integrated score of at least 4, phase shifts, signed controls, alternative extraction, omitted events, omitted quarters, parity and secondary checks. The phase fractions use samples of the same test series and cannot be read as survey-wide probabilities.

| KIC | Nominal period d | Test quarters | Usable events | Depth ppm | Signed score | Phase fraction | Mirror score |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 4570168 | 69.775414 | 2, 8, 11, 13, 16 | 4 | 293 ± 420 | +0.698 | 0.240 | −0.938 |
| 5357887 | 41.444307 | 2, 6, 8, 11, 13, 16 | 10 | 147 ± 160 | +0.923 | 0.192 | −1.111 |
| 10844754 | 32.147953 | 4, 6, 8, 11, 13 | 14 | −598 ± 703 | −0.851 | 0.798 | +0.472 |

KIC 5357887's quarter-period alternative also failed on separately predicted events, with a score of −1.312. KIC 10844754 had an early shoulder and a possible close optical neighbor. The test failures close all three trials. Of 180 reserve tables, 16 were opened for the forecasts above and 164 remain unseen. No follow-on optimization, independent pixel localization, validated false-positive probability or dynamical mass is claimed.

The three trial stars had no clear match in the NASA tables, ExoFOP aliases and raw JSON, posted files and community-tag grids, local H Company, Exofinder and Skydex indices, Gaia variable-source queries, or targeted DOI screening. Broad Zenodo requests which failed were shortened and rerun. Parent searches of the source and donor KICs returned no matches through SciX, while longer all-alias requests timed out. These are partial screens. No exhaustive novelty clearance is asserted for failed tests. Both source and donor aliases matter for background stars.

## Replay

Use Python 3.12 or later with the pinned dependencies, a C compiler and a POSIX shell. Run from this directory.

```sh
python3 -m pip install -r requirements.txt
python3 -B replay.py --ledger-only
python3 -B replay.py
python3 -B replay.py --download-train
```

The first replay verifies the release manifest, training interval ledger, extra probes and every forecast dependency. The default offline run also regenerates the primary fits for the three trials, one confirmed control and the previously reported secondary, repeats alternative fits and synthetic software checks, regenerates both timing posteriors and replays the exact frozen tests. Only these reduced light curves ship. The optional last command reconstructs all discovery tables by authorized byte ranges, verifies the downloaded hashes and regenerates the sign scans, masks, injection trials, scores and collision tables. It requires the original archive's range support and unchanged ETags. The acquisition script retains the original disk guard of 13.25 GiB free. An existing original discovery cache can replace the last command using `python3 -B replay.py --cache /path/to/derived`. The replay never reopens a test from the archive. To accommodate small platform differences, `--tolerant` allows absolute or relative numerical differences of 3 × 10⁻⁸ only for recalculated outputs. Raw and archived hashes must still match.

The unit of reproduction is the signed target allocation. The earlier stellar census used external catalogs and project guard lists. Their hashes and selection scripts are preserved as provenance. The package omits those full external catalogs, live target pages, previous project directories and FITS bodies. The manifest and command above suffice from the frozen roster through the fixed test decisions.
