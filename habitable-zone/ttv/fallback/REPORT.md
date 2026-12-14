# Kepler late-dwarf replay

**No independently recovered new signal.** The strongest proposed dimming, KIC 7298281 at 42.87358 d, scored 1.77 in the reserved measurements. Its quarter and local phase-control probabilities both exceeded 0.68. No new clock in either orientation met the [registered decision rule](PROTOCOL.md). No source attribution or statistical validation is claimed.

## Data and chronology

The 2026-12-14 discovery allocation replayed only the original 413 discovery quarters on 29 eligible non-KOI hosts, four published controls and an excluded activity star. These were already used as discovery data in the project. The independent test commitment preceded every new retrieval. The table gives UTC for the same day.

| Event | Time |
|---|---|
| Discovery release verified on the private remote | 12:27:18 |
| Last discovery reconstruction | 12:28:19.905 |
| [Test lock](forecast/lock.json) produced | 12:52:31.336 |
| Test remote verification confirmed by | 12:53:06 |
| [All historical control byte hashes recorded](tests/spent_before.json) | 12:53:19.749 |
| First request for a new test file | 12:53:20.925 |
| Last new test file received | 12:54:21.881 |

The [discovery allocation](allocation.json) and [test allocation](forecast/lock.json) are separate immutable records. The archive supplied all 42 new Kepler DR25 light curves, 19,788,480 FITS bytes, 158,890 retained cadences. Fifteen previously spent historical control files matched their original source hashes and metadata. The other 69 science reserve quarters remain unused here. There were no TESS, pixel-level or outside instrument tests.

The [discovery search](PLAN.md) compared both signs on the same fixed-period and timing-modulated grids. All four known planets ranked first in both dimming searches. At the discovery stress stage, synthetic smooth-clock recovery reached seven of eight injected dips and eight of eight rises in the matched noise. The corresponding fixed-clock recovery was weaker. The distinctive residual variability of KIC 9991488 makes it a poor stand-alone prior for a new discovery. Keep the activity and null controls alongside the positive trials.

## Independent outcomes

Each row below uses the sign and ephemeris selected in discovery. The z values are the fixed-window timing average, the independently computed SAP score, the original fixed D clock and the first, less efficient D timing posterior. The last column compares the signed D-conditioned forecast with zero depth in natural log units. Negative values favor zero depth under the working noise model. Counts refer to clock-event opportunities and can include overlapping predictions on the same star.

| KIC | Sign | Period (d) | Events / quarters | z | SAP z | Fixed z | Alternate z | Log ratio |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 10426116 | Dip | 90.33471 | 3 / 3 | 0.75 | 0.44 | 1.24 | 0.80 | -1.61 |
| 11013072 | Dip | 113.45939 | 3 / 3 | -0.51 | -0.61 | -1.17 | -0.63 | -2.77 |
| 4140528 | Rise | 68.45353 | 5 / 4 | -0.03 | 0.45 | 0.40 | 0.05 | -3.64 |
| 5002836 | Dip | 58.82653 | 4 / 3 | 0.23 | -0.78 | -0.24 | 0.27 | -4.64 |
| 5180528 | Rise | 106.46873 | 4 / 4 | 1.16 | 1.13 | 0.96 | 1.16 | -1.62 |
| 5442725 | Dip | 32.03524 | 9 / 4 | 1.03 | 1.19 | 1.04 | 1.00 | -0.74 |
| 5514976 | Rise | 38.11445 | 9 / 3 | 0.46 | 0.35 | 0.25 | 0.48 | 0.54 |
| 5603484 | Rise | 36.24561 | 8 / 3 | 1.69 | 1.80 | 1.70 | 1.68 | -0.33 |
| 5603484 | Rise | 36.24606 | 7 / 3 | 1.25 | 1.34 | 1.54 | 1.28 | -1.32 |
| 5603484 | Rise | 80.83492 | 3 / 3 | -0.20 | 0.13 | 0.17 | -0.03 | -6.40 |
| 7298281 | Dip | 42.87358 | 8 / 4 | 1.77 | 1.78 | 2.30 | 1.81 | 0.09 |
| 8685007 | Rise | 40.04532 | 4 / 3 | -0.89 | -0.61 | -0.31 | -0.89 | -4.34 |
| 9991488 | Dip | 58.06291 | 5 / 4 | -0.17 | -0.28 | -0.17 | -0.14 | -6.74 |
| 9991488 | Dip | 68.44746 | 3 / 3 | -0.06 | -0.23 | 0.06 | 0.02 | -4.43 |
| 6444896 | Control | 19.53541 | 14 / 3 | 4.09 | 4.05 | 4.16 | 4.10 | 7.73 |
| 6497146 | Control | 35.23293 | 8 / 4 | 3.58 | 3.67 | 3.53 | 3.57 | 4.85 |
| 8120608 | Control | 129.94869 | 2 / 2 | 3.96 | 4.98 | 4.15 | 3.97 | 9.91 |
| 10027247 | Control | 86.82711 | 4 / 4 | 4.02 | 4.32 | 3.91 | 4.01 | 6.70 |

All 14 science clocks had at least three usable events across two quarters, with 75 of 87 planned slots retained. Seven were dimmings and seven were brightenings. The largest brightening z was 1.69. No science clock showed a severe sign reversal below −3. Two KIC 9991488 forecasts produced working log ratios of −6.74 and −4.43, with −4.64 on KIC 5002836. The remaining dimming clocks also failed, with the most positive ratio only +0.09. These outcomes disfavor specific D-selected amplitudes and times. They cannot exclude all small planets.

Two sets of 131,071 rotations jointly scored all applicable trials and both signs. Each draw preserved the eligible events and shared phase shifts on a common star-quarter support. Full per-event values, both signs, calibration, phase counts and block omission results are in [scores.json](results/scores.json). All empirical maximum arrays are preserved in [phase.npz](results/phase.npz).

## Calibration and limits

Kepler-1649 c, Kepler-438 b, Kepler-186 f and Kepler-1229 b each gave positive scores and predictive log ratios. **None met the registered Gaussian score threshold of 4.55.** Three active controls exceeded 3 in both primary and SAP reductions. Kepler-186 f had only two usable events because its Q2 center fell outside the common support, consistent with the masked neighbor overlap anticipated before the test. The test therefore failed its own control requirement independently of the science failures.

The isolated D-noise sensitivity study is conditional on D-selected local clocks and amplitudes. Individual recovery was 15 of 84 simulated dimmings at that optimistic amplitude scale. The simultaneous noise and timing trials are small and have shared inputs. Low sensitivity and conservative thresholds preclude a strong occurrence-rate conclusion. Nothing justifies tuning the score on these test data or reclassifying any of the failed trials as a candidate. In particular, sky localization, the actual stellar host, diluted depth, eccentricity and residual binaries were not resolved by this experiment. No novel planetary signal advanced to confirmation checks.

See [replay instructions](replay_instructions.md) for the complete offline verification and optional public reconstruction of discovery products.
