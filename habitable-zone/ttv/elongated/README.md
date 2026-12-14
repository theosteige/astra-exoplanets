# Kepler stars with eight to eleven science quarters

**No new planet passed the independent recurrence test.** Five of the six dimming forecasts had at least two measurable events and failed. KIC 8172100 had no usable events under the fixed coverage conditions. Its 200-day hypothesis remains untested. A separate half-period alias check of Kepler-1792 failed. Of six known planets, four passed.

## Search and selection

The [allocation](allocation.json) and [plan](PLAN.md) establish the 98 science stars and six known-positive controls. The discovery pass used 517 long-cadence files and 1,736,599 selected measurements. We retained both flux signs. Among 4,046 local refits, 17 stars had at least one in-band dimming with a rank score ≥6.5, compared with 19 stars having a brightening of that strength. The initial screening retained 135 dimmings and 188 brightenings. Exploratory stability and physical-filter checks reduced these to eight and 13. The clock-fit filter left six and nine. The [protocol](PROTOCOL.md) describes this selection and the counted aliases. The first 28-star intermediate scan and the complete later scans, including discarded solutions, are preserved.

The [calibration results](positive.json) contain all six known planets within the discovery period and epoch tolerances. Only two ranked first. In 18 paired injections the dimming detector recovered one of six at one Earth radius, two of six at 1.6 and three of six at 2.4. Brightening copies returned one, three and four. These tests evaluate the discovery scan on deliberately selected calendars. The [verification algorithm calibration](calibration_test.json) separately recovered all six published clocks on spent discovery measurements and passed the sign-reversal and one-event checks.

## Independent test

The [forecast](forecast/lock.json) specified 44 verification files across 16 targets. The retrieved measurements comprise 155,937 selected cadences from 20,727,360 bytes of original public products. The remaining 337 verification files and all pixel products stay outside this study. All 561 retrieved files passed archive ETag, identity, length and three FITS checksum checks each.

Tables use the fixed period, or its half for the extra interleaved check, and show the depth and score from the timing-integrated model. Positive depth means a change toward the forecast sign. For the brightening table this reverses the photometric dimming convention. PDC and SAP share the same measurements. Phase rank is the unadjusted empirical fraction at or above the observed score, with one count added to numerator and denominator. The protocol also tests the opposite tail and charges both tails for 16 nonreference predictions. A missing field indicates no measurable statistic.

### Dimming and alias forecasts

| Target | Period in days | Events | Depth in ppm | PDC z | SAP z | Phase rank | Outcome |
|---|---:|---:|---:|---:|---:|---:|---|
| KIC 8745800 | 147.38500 | 2 | −275 ± 167 | −1.65 | −0.84 | 0.95160 | Failed |
| KIC 1864065 | 93.02789 | 3 | −29 ± 231 | −0.13 | −0.69 | 0.55724 | Failed |
| KIC 8172100 | 200.15222 | 0 | — | — | — | — | Insufficient coverage |
| KIC 9787456 | 180.33725 | 2 | 67 ± 152 | 0.44 | 0.57 | 0.32393 | Failed |
| KIC 9787456 | 240.44967 | 2 | 333 ± 165 | 2.01 | 1.46 | 0.01156 | Failed |
| Kepler-1792, primary | 117.75884 | 2 | 46 ± 244 | 0.19 | −0.85 | 0.41842 | Failed |
| Kepler-1792, interleaved | 58.87942 | 2 | 362 ± 221 | 1.64 | 1.25 | 0.05616 | Failed |

### Brightening controls

| Target | Period in days | Events | Depth in ppm | PDC z | SAP z | Phase rank | Outcome |
|---|---:|---:|---:|---:|---:|---:|---|
| KIC 8827931 | 189.83921 | 2 | −17 ± 27 | −0.62 | −0.59 | 0.73897 | Failed |
| KIC 8827931 | 379.66225 | 2 | −17 ± 27 | −0.65 | −0.59 | 0.74633 | Failed |
| KIC 7370076 | 142.34568 | 2 | 33 ± 102 | 0.33 | 0.18 | 0.38505 | Failed |
| KIC 7370076 | 213.51852 | 1 | 16 ± 127 | 0.13 | 0.04 | 0.43735 | Insufficient coverage |
| KIC 10212662 | 153.66281 | 2 | −173 ± 111 | −1.57 | −1.01 | 0.93006 | Failed |
| KIC 9271644 | 362.59943 | 2 | −275 ± 94 | −2.94 | −2.68 | 0.98954 | Failed |
| KIC 9271644 | 207.89561 | 2 | −46 ± 61 | −0.75 | 0.78 | 0.77384 | Failed |
| KIC 9271644 | 415.76434 | 2 | −73 ± 59 | −1.25 | 0.61 | 0.87536 | Failed |
| KIC 8835876 | 362.09361 | 1 | −23 ± 92 | −0.25 | −0.57 | 0.59755 | Insufficient coverage |

### Positive controls

| Target | Period in days | Events | Depth in ppm | PDC z | SAP z | Phase rank | Outcome |
|---|---:|---:|---:|---:|---:|---:|---|
| Kepler-722 c | 105.14596 | 3 | 649 ± 95 | 6.82 | 5.66 | 0.00007 | Passed |
| Kepler-1316 b | 87.97242 | 2 | 739 ± 60 | 12.30 | 7.58 | 0.00009 | Passed |
| Kepler-1411 b | 86.11609 | 3 | 806 ± 122 | 6.61 | 6.46 | 0.00006 | Passed |
| Kepler-1599 b | 122.35812 | 2 | 240 ± 75 | 3.20 | 3.21 | 0.00010 | Failed |
| Kepler-1535 b | 138.94402 | 2 | 602 ± 55 | 10.91 | 9.40 | 0.00013 | Passed |
| Kepler-311 d | 232.04033 | 1 | 183 ± 65 | 2.83 | 1.81 | 0.00151 | Insufficient coverage |

## Interpretation

The largest test dimming was the 240.45-day alias on KIC 9787456. Its score of 2.01, SAP score of 1.46 and corrected phase rank of 0.370 fail the registered thresholds, including single-event omission. Both aliases on this star were charged separately. Neither phase-based ranks nor discovery scores are calibrated planetary false-positive probabilities.

The [host analysis](DENSITY.md) finds that the location of the hypothetical long-period orbit around Kepler-1792 depends on the stellar luminosity. Holding the model flux and mass fixed and changing from GSP distance to inverse DR4 parallax moves the estimate outside the optimistic HZ. Even if inside, the expected test score at the forecast depth was only 1.99. The observed depth of 46 ± 244 ppm offers no compelling recurrence. The separate test of additional events at 58.88 days also failed. Neither result excludes a smaller or diluted transit.

No brightening passed the gate. Two brightening forecasts had only one event. Two known references also failed. Kepler-1599 b failed the score threshold and a single-event omission, despite a low phase rank. Kepler-311 d had one usable event. These limitations illustrate incomplete sensitivity. The [machine-readable summary](summary.json) and [full tests](tests/results.json) disclose every result. This study supplies neither pixel localization nor an independent mass or statistical validation. No claim of absolute novelty is warranted.

## Offline reproduction

Use CPython 3.12, the numerical environment in [requirements.txt](requirements.txt) and a C compiler in PATH. Run from this directory.

```sh
python -B reproduce.py integrity
python -B reproduce.py tests
python -B reproduce.py full
```

The [package manifest](elongated_manifest.json) binds the immutable experimental inputs, compressed discovery and verification arrays, reports and software. Integrity mode checks hashes, timestamps, source assignments and the release sequence. Tests mode also replays all tests, reconstructs the summary and checks the tables. Full mode regenerates every discovery scan, the early diagnostic, paired injections, challenge, controls, timing forecasts, aliases, host sensitivity and family in a temporary copy. Compact mode recomputes discovery period scans only for the tested targets, retaining stored evidence and control-calibration products. Reproduction uses strict comparison for generated discovery files. CPU or numerical library differences may change floating-point results.

The raw FITS are represented by reduced arrays and independent original SHA-256 receipts. The optional [source verifier](restore.py) lists spent visits offline by default. A request such as `python -B restore.py train --kic 3967326 --quarter 4` retrieves only the named spent file and checks its digest and arrays. The ExoFOP, Zenodo and other catalog metadata in [prior](prior) preserve response hashes, identifiers, community reviews and upload summaries. Raw online bodies and archived imaging are omitted. An optional `prior --kic 3967326` check calls public catalog services and can fail when content changes. The replay starts from signed input tables and reduced photometry. It does not repeat the external literature search.

The private remote commitments for the split and forecast are `c2a6c9cf4ff269b55646a454ba47e5013d601816` and `4bec240b33febd8690cef4f9d4c3b49192ab9adf`. See the [discovery release](release.json), [test release](unlock.json), [first request record](tests/started.json) and [discovery receipts](receipts.jsonl.gz).
