# Kepler short-season search

**No new planet passed the reserved-quarter test.** The experiment followed 113 cool stars with three to six available long-cadence quarters. All four science predictions had enough coverage to score. The separate positive control, Kepler-1582 b, passed every predeclared gate. No pixel localization, mass, or statistical validation is claimed.

## Results from the six released files

Every recovered depth below is in ppm of the fitted baseline in the conditioned series. The sign convention is positive for a dimming. A window is an opportunity with sufficient usable samples. These counts do not represent individual detections.

| KIC | Period in days | Test quarters | Windows | Predicted depth | Measured depth ± formal error | PDCSAP score | SAP score | Dim / bright empirical tails |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 9396972 | 23.785924 | 7, 8 | 6 | 2429 | −148 ± 467 | −0.317 | −0.430 | 0.607 / 0.626 |
| 9396972 | 47.572329 | 7, 8 | 2 | 3240 | 414 ± 831 | 0.498 | 0.251 | 0.310 / 0.321 |
| 9475080 | 29.047293 | 7 | 3 | 2621 | 464 ± 589 | 0.788 | 0.793 | 0.226 / 0.234 |
| 1293177 | 60.166735 | 7 | 2 | 2223 | 534 ± 623 | 0.857 | 0.979 | 0.194 / 0.207 |
| 5868793, known positive | 4.838095 | 7, 8 | 25 | 1544 | 1803 ± 216 | 8.358 | 8.401 | 0.000136 / 0.000136 |

The first two rows share measurements. Their periods differ by a factor near two and they are competing hypotheses. The positive control had 23 positive depths in 25 windows. It verifies recovery for this short, repeated signal. Sensitivity for a two-window forecast can be much poorer. The reported numerical tails compare equally spaced trial phases with overlapping windows. They cannot establish a false-positive probability. These null results apply to the specified clocks and signals. They do not establish an absence of planets.

## Evidence trail

[PLAN.md](PLAN.md) specifies the target selection, prior exclusions and initial 290 discovery and 147 verification assignments. [PROTOCOL.md](PROTOCOL.md) specifies the exact follow-up experiment. The private remote commits here provide an internal ordering record. They are not third-party timestamp certificates.

* Allocation SHA-256 `5c378040db6611126d4d86060bb1621a9d7cdc1093aea2d12aeb7d50f412a899` was verified at commit `64082affb63ecc54f3b4843a04451e922bab46c2` on 2026-12-14 at 05:42:41 UTC. The first discovery request started at 05:42:56 UTC. The 290 original files totaled 127,157,760 bytes. They supplied 1,017,554 samples.
* The five forecasts and 310 dependencies were sealed with SHA-256 `51ae43730a4217e194b0fe7a52e85c223658ccbdbe3b6bf568d077e728c8c2d9`. Remote commit `5c05cca5a66b6db6e2a4f9e1eb6130a5183f2d12` was verified at 06:02:44 UTC. The first test request started at 06:02:54 UTC. Six original files totaled 2,580,480 bytes. They supplied 20,557 samples. The other **141** reserve files were left closed.
* The original long-cadence [Kepler data](https://archive.stsci.edu/missions-and-data/kepler) came from MAST. The individual SHA-256 values, public URLs and clock conventions are in the JSON receipts. Each retrieved file was identified as the correct quarter, KIC, DR25 and TDB time series, with three valid FITS checksums. Only quality-zero rows with finite time, SAP and PDCSAP measurements were retained. The two flux products share observations. Quarter measurements are disjoint, but shared upstream processing and aggregate catalog information can introduce dependencies.
* [summary.json](summary.json) and [tests/results.json](tests/results.json) preserve counts, full precision, failed gates and stress tests. [forecast/family.json](forecast/family.json) contains the exact ephemerides, exposure assignments and clock samples. A common score summary is built by [summarize.py](summarize.py).

## Calibration and failure modes

Seven of eight known planets matched the blind period and phase criterion within the top 32 dimming ranks, six as the first dimming. Kepler-1948 b ranked fourth and Kepler-125 c was missed. Seven controls used truncated, previously accessed discovery records. Kepler-1582 b was recovered on discovery data before masking it for the science search. Two controls, Kepler-1805 b and Kepler-1009 b, also had broad inverted matches displaced from their primary dips by about 1.5 and 2.0 hours. The broad recovery window allows nearby bright shoulders. Sign inversion on structured light curves is imperfect.

The local injection design covered eight nominal sensitivity strata with the same phases for each paired dimming and brightening. The top-32 dimming and brightening recovery counts were 2 and 1 of 8 at one Earth radius, 7 and 7 at 1.6, and 8 and 8 at 2.4. This small deterministic grid is a pipeline check. It cannot measure population completeness. Across 2,647 direct science refits, five stars had an in-band dimming with rank score at least 6.5 and 32 had a brightening at that threshold. The discovery ranks are exploratory statistics on asymmetric noise.

The KIC 8869922 trial was rejected before opening any verification quarter. [Martín et al.](https://www.aanda.org/articles/aa/pdf/2013/07/aa21186-13.pdf) discuss stellar activity. The [Yang and Liu catalog](https://doi.org/10.26093/cds/vizier.22410029) supplied 36 flare intervals from the two discovery quarters. Two candidate events were followed by flares within one hour. Omitting the affected windows reduced the local score from 6.89 to 4.62. The flare queries used server-side bounds limited to discovery dates. Three other trials on KIC 12644136, 5175854 and 11597669 showed close rotation harmonics. [PROTOCOL.md](PROTOCOL.md) records the pretest source, neighboring-star and common-mode checks on the retained clocks. The archived priority searches have limited coverage. No novelty inference follows from absence of matches.

## Offline verification

From this directory run one of the following commands. Use ordinary CPython with assertions enabled. The integrity check requires the standard library only. For numerical work use the versions in [requirements.txt](requirements.txt), tested with CPython 3.12.13, Apple arm64 and a C compiler accessible as `cc`. The full and compact modes compile the detector only in a temporary copy. Reproduction never calls an archive. Compressed text comparison is performed after decompression. Exact products may vary with changes to the compiler, libraries or platform.

```sh
python -BS reproduce.py integrity
python -B reproduce.py tests
python -B reproduce.py compact
python -B reproduce.py full
```

The integrity mode checks all listed hashes, the allocation, forecast, measurement identities and chronology. The tests mode also verifies all reduced discovery arrays, repeats every registered test, compares the detailed numerical output within relative or absolute tolerance of 1e-8 and rebuilds the summary. The compact mode adds the four registered stars' discovery scans, the unmasked positive, every forecast fit, the rejected flare clock, the stellar sensitivity tables, the retrospective score controls and the signed artificial fixtures. The default full mode repeats all 113 scans, all eight blind controls, 48 paired injections, all local refits, alias and activity diagnostics, comparison apertures, clocks and gates. Its discovery outputs are compared for exact content on the stated platform. The diagnostic and trial shortlist reflects the archived exploratory choices.

No live literature searches, reevaluation of hidden quarters or reconstruction of the historical discovery choices is part of replay. The original catalog assembly programs and compact references are included for provenance. Some historical preprocessing scripts depend on the larger parent survey and earlier control files. External target-page HTML and raw JSON are omitted. Metadata receipts, query digests and extracted findings are included. The underlying light curves needed for offline reproduction are in the reduced arrays.

For optional public verification of the discovery bytes only, choose an empty destination with over 12.01 GiB free. The original acquisition program verifies the raw bytes and array digests against the archived discovery receipts. This optional command makes network requests and never opens a test file.

```sh
python -B discovery.py --release 64082affb63ecc54f3b4843a04451e922bab46c2 --reference derived --dest /tmp/kepler-short-discovery-recheck --workers 1
```

Do not invoke the original registration or test release paths on the archive. All test scores can be reproduced from the included authorized arrays.
