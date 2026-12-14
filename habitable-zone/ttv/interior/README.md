# Independent tests of shifts in Kepler transit times

**No new planet was recovered.** Eight dimming trials failed the registered comparison. Nine brightening trials also failed and one had insufficient coverage. The six known planets all passed. The 64 designated files supplied 243,305 usable cadences. The remaining 116 reserve assignments, all pixels and external data were left unopened.

The strongest dimming was the 70.83363 d trial on Kepler-777. Its four measured events on four quarters gave an integrated score of 2.27 and a SAP score of 2.59. It failed the integrated, phase, point, broader baseline, linear baseline and both omission requirements. Its corrected phase-tail diagnostic was 0.269. A 166.20 d brightening on KIC 10328458 scored a comparable 2.16. The most interesting Earth-size discovery hypothesis on KIC 6443274, nominally 82.77788 d, scored 0.08 on three covered events in two quarters. The one-event 142.51 d brightening on KIC 6356400 remains untested at adequate coverage.

## Scope and controls

This is an archival sensitivity analysis with historical discovery data. All 572 original discovery files had already been opened in the earlier Kepler and Temper searches. Their time assignments and digests were fixed before replay. No previously exposed test direction was promoted to an independent timing test. Selected stars include 39 science targets and six known transiting positive controls. The science sample contains seven multi-planet or multi-candidate systems. The new search allowed both ordinary clocks and smooth timing shifts, looking at dimmings and brightenings symmetrically. All 18 retained trials use the flexible empirical model.

The diagnostic comparisons, the six separate known planets and the paired injections reveal selection bias. Every one of the 69 selected discovery events for the eight dimmings had the expected sign. The competing ten brightenings had the expected sign for 75 of 76 events. All six published controls ranked first in the training search, but they have shorter periods than the science trials. Training injections recovered 5/12 dimmings and 6/12 brightenings among the initial proposals. For the four dimmings at each tested radius, 0/4 at 1.3, 1/4 at 1.6 and 4/4 at 2.3 Earth radii were recovered. The three initial recoveries of the six timing-shifted dimmings include two missed by a regular search.

Read [PLAN.md](PLAN.md) for allocation and screening, [PROTOCOL.md](PROTOCOL.md) for the prospective decision and physical caveats, and [literature.md](literature.md) for prior-art coverage. The [outcome table](outcomes.csv) is derived directly from the raw test scores held in [results.json](tests/results.json). The test has low expected power on the faintest proposed signals even before timing uncertainty, data gaps and rejection criteria. Absence of a recovered signal does not exclude planets. Discovery scores and empirical translation tails do not establish astrophysical probabilities. There has been no search of pixels, mass inference or statistical validation in this packet.

## Reproduction

Use CPython 3.12 with the packages in [requirements.txt](requirements.txt) and a C compiler on the path. Run from this directory. Enable assertions. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, VECLIB_MAXIMUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 to bound load. The driver sets these for the worker subprocesses. The original run used macOS on Apple silicon, with exact comparisons against the recorded environment. Compilers and linear algebra implementations can differ in their last bits or tie breaking.

```sh
python -BS freeze.py
python -BS test_lock.py
python -B reproduce.py integrity
python -B reproduce.py tests
python -B reproduce.py full
```

The first two commands need only the standard library. The integrity mode checks every package member in [interior_manifest.json](interior_manifest.json), validates archive hashes, verifies the commitments and compares exact exposure inventories. The tests mode independently rebuilds calendar opportunities from earlier data and evaluates the frozen clocks on the included extracts. The full mode also recompiles the C grid search, reruns both signs and both timing models, all injection controls, local shape and activity stress, discontinuity comparisons, timing weights and synthetic sensitivity cases. Computations write only to a temporary copy. The included data are sufficient for offline replay. The initial stellar census and literature search used changing public snapshots and are carried as provenance and reduced records.

The original public response hashes, requested and received times, observation identities and byte counts are included. The local CSV responses and extracted ExoFOP tag and file metadata accompany their hashes. Raw public HTML and external catalogs may change. The optional [restore.py](restore.py) verifies public bytes and derived arrays only for previously exposed visits or checks the recorded static public catalog URLs. Its default inventory mode makes no requests. The train, test and prior modes require an explicit KIC and fail closed if a source has changed. The signed downloader will not release a second copy of the test experiment. Never retrieve an unused quarter through another path for this analysis.

## Commitments

* The 93-input discovery allocation in [allocation.json](allocation.json) has SHA-256 `7c60f45f0d62ed39b4aeb287d519f5e515ca8f01ee9cb552bed691388c5eb834`. Its independently checked reference was `ad60013d307090e9d769be155ad2ddafdc00ed68`.
* The 444-input forecast in [forecast/lock.json](forecast/lock.json) has SHA-256 `59b593fc15eb02ccc71ab30a82950c44b7f581de5498e320d5bffaef59d1c0b2`. The [joint forecasts](forecast/family.json) enumerate the exact signs, draws, windows and file assignments. Independent verification of reference `2ead617c914563f7967a1a8af64ff65367862a3e` preceded the test release. The first query started at 09:27:00 UTC and the last completed at 09:27:13 UTC on 2026-12-14.

These are private workflow commitments. They document the timing of this search and are not public priority claims.
