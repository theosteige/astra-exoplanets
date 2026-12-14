# Kepler fields with close companions and known planets

**No new signal passed its independent test.** The two known Kepler-378 planets passed the same recurrence checks. A tentative 237-day signal remains unresolved at a sensitivity below that needed for a strong test. Neither its initial score nor the results below establish a planet.

## Search

The [allocation](allocation.json) and [plan](PLAN.md) identify 40 stars and 559 Kepler long-cadence products. A complete discovery pass covered 354 files and 1,168,315 selected cadences. The search used the same detector on dimmings and brightenings. Among 1,744 local refits, six stars had at least one in-band dimming with search rank score at least 6.5. Nine had at least one such brightening. A strong initial dip alone is unreliable in this sample.

The [calibration](positive.json) recovered all seven published discovery controls at rank one in narrower searches around their catalog periods. Five also produced an inverted match at rank one or two. The injected signals and their brightening copies each returned three of six matches at one Earth radius, five of six at 1.6 and six of six at 2.4. These small counts do not calibrate a general discovery probability.

The [forecast](forecast/lock.json) and [protocol](PROTOCOL.md) fixed four science clocks and two positive controls on 16 held-out files. Independent registration of the discovery allocation and verification forecast preceded their corresponding first retrievals. The test used 56,821 selected cadences. All 370 retrieved long-cadence files passed three FITS checksums each. All 189 remaining verification assignments and every target-pixel product remain outside the analysis.

## Verification

The table gives the frozen single-template period, the number of usable held-out events, the depth inferred using the timing-averaged template, two signed scores for the corrected and raw aperture reductions, and the upper-tail comparison fraction. Positive values indicate dimming. The two data reductions share photons.

| Target | Period (days) | Events | Held-out depth (ppm) | Corrected score | Aperture score | Phase tail | Outcome |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Kepler-378, long trial | 237.41256 | 2 | 160 ± 74 | 2.17 | 0.48 | 0.0150 | Insufficient recurrence |
| Kepler-378, half period | 118.70651 | 4 | −2 ± 36 | −0.06 | −0.19 | 0.5237 | Failed |
| KIC 10328699 | 100.671 | 5 | −78 ± 70 | −1.11 | −2.00 | 0.8591 | Failed |
| KIC 9015810 | 100.375 | 3 | 56 ± 228 | 0.25 | −1.19 | 0.4046 | Failed |
| Kepler-378 b | 16.09228 | 33 | 113 ± 13 | 8.88 | 10.36 | 0.00013 | Known positive recovered |
| Kepler-378 c | 28.90605 | 20 | 101 ± 14 | 7.42 | 8.35 | 0.00013 | Known positive recovered |

For the long trial, quarter 4 scored −0.23 and quarter 6 scored +2.62. One event accounts for the entire apparent recurrence. The assigned measurements would give a nominal score of only 2.46 at the forecast 182 ppm depth. The result is compatible with that depth but fails the integrated, phase, aperture, fixed-template, wide-baseline and omission tests. Additional-event checks at 59.35, 21.58, 10.79 and 5.40 days gave corrected scores of −0.12, 1.09, 1.49 and 1.08. None met the separate alias warning rule. The [machine-readable summary](summary.json) and [full scores](tests/results.json) preserve all tests, including failed checks.

Two nearby stars could mimic the tentative signals on Kepler-378 and KIC 10328699. Nothing here establishes source localization, eliminates a blended binary, produces a mass, yields a validated false-positive probability or proves public novelty. The optimistic habitable-zone bounds are conditional on host properties. No request to announce a candidate follows from this analysis.

## Offline reproduction

Use a compatible CPython 3.12 installation with a C compiler and the versions in [requirements.txt](requirements.txt). In this directory run

```sh
python -B reproduce.py integrity
python -B reproduce.py tests
python -B reproduce.py full
```

The full command verifies the [file manifest](resolved_manifest.json), both releases, assignment disjointness, raw and reduced observation receipts, all 16 test products and the remaining unopened assignments. It replays the fixed tests and independently regenerates the discovery period scans, signed injections, all seven controls, local diagnostics, aliases, clock grids, family, common-mode checks, fixtures and summaries. The compact mode rebuilds discovery searches only for the three tested stars and the two Kepler-378 controls while retaining the other stored scans. Reproduction uses a temporary directory and the included reduced arrays. No network is needed. Floating-point or compiled-code differences across platforms may affect strict regeneration checks.

The [source receipts](receipts.jsonl.gz) record original public URLs, lengths and SHA-256 digests. Raw FITS, HTML, ExoFOP response bodies and large complete survey catalogs are omitted. The original analysis scripts describe metadata acquisition and processing. The replay begins with the signed tabular inputs and reduced measurements. It does not redownload or rejudge the external publication searches. Files in [prior](prior) preserve target-level decisions, upload descriptions and response hashes. SciX and offline text searches were recorded separately by the parent project.

Discovery registration was recorded at `1d950cabb84b026683893bbe4eb69ff0e7e5bf5e` and verification at `70a36f32f1350c4a37031d320f6cdcce9b6d2f4d`. The separate [discovery release](release.json), [verification release](unlock.json) and [start receipt](tests/started.json) document the order.
