# Kepler exterior-transit search and reserved-quarter replay

**No new planet was recovered.** Six of seven dimming predictions had at least two usable events in different reserved quarters. All six failed the fixed test. One was inconclusive because only one predicted event had adequate coverage. Four of five brightening controls failed and the fifth lacked coverage. Five of six published control planets passed. The missed control was Kepler-1454 b at a score of 3.19. Retain the limited sensitivity of the experiment when interpreting a null result.

## What was tested

This analysis reuses 1,056 previously exposed Kepler long-cadence discovery files. The search over 80 systems targeted transits outside already known planets or candidates in the optimistic habitable zone. It combined a regular period grid with a second set of phenomenological timing curves near orbital commensurabilities. There were 20 surviving dimmings and 19 surviving brightenings after exploratory stress tests. A common discovery threshold selected seven dimmings and five brightenings for a strictly prospective comparison. Six known planets were tested separately. The combined preliminary lists recovered 15/18 injected dimmings and 16/18 injected brightenings, with 8/9 of the shifting dimmings identified using either grid compared with 5/9 using only regular timing.

The original exploration on these same discovery exposures precludes a second independent claim based on discovery data. The separate verification used only the 49 named test files, with 178,733 usable cadences. This leaves 284 scheduled test files unopened. No pixel, additional timing, RV or TESS measurements were used. Kepler SAP and PDCSAP are coupled reductions of the same photons. The two columns are useful consistency checks but cannot provide independent corroboration.

| Target | Period, days | Predicted curve | Usable events | Test quarters with coverage | Standardized score | Outcome |
| --- | ---: | --- | ---: | ---: | ---: | --- |
| KIC 10388451 | 52.36664 | Shifting | 7 | 4 | 0.835 | Failed |
| KIC 5697395 | 222.16961 | Regular | 1 | 1 | −0.581 | Inconclusive |
| KIC 8229458 | 168.07532 | Regular | 2 | 2 | 1.057 | Failed |
| KIC 12066569 | 185.00877 | Regular | 2 | 2 | 1.347 | Failed |
| KIC 12066569 | 71.46957 | Shifting | 4 | 4 | 0.563 | Failed |
| KIC 12066569 | 83.46188 | Shifting | 4 | 3 | −1.730 | Failed |
| KIC 9775938 | 258.32191 | Regular | 2 | 2 | 0.245 | Failed |

The illustrative 52.37 d clock on KIC 10388451 had the strongest discovery-stage robustness score. Its four-quarter signal was 0.835 in PDCSAP and 0.116 in SAP. The 222 d clock on KIC 5697395 was close to eight times the strongest slow modulation period, and its proposed duration was poorly constrained. KIC 8229458 and KIC 12066569 had conflicting habitable-zone limits under two host prescriptions. No clock here has statistical validation or a dynamical mass measurement.

## Reproduce offline

Use Python 3.12 with the dependencies pinned in requirements.txt and a C compiler named cc. The full mode copies this directory to an isolated temporary location and regenerates the survey from the reduced arrays. Allow about 100 MB scratch space. Single-thread numerical settings are applied by the driver.

```sh
python -BS reproduce.py integrity
python -B reproduce.py tests
python -B reproduce.py full
```

The first command validates the package and both locks. The second also recomputes all reserved scores. The third reruns the blind discovery scans, paired signs, robustness diagnostics, calibration, timing distributions and final test scores. The recorded discovery interruption for KIC 6423922 and the recovery limited to removing entirely unsupported width maps remain auditable via coverage_omission.py. Only previously exposed arrays are required. The original release and registration commands are historical guards and cannot release any new observations in this package.

To list the original sources or optionally verify a spent file byte-for-byte against the public archive, use the following commands. The latter two require network access and do not change any products.

```sh
python -BS restore.py inventory
python -B restore.py train --kic 10388451 --quarter 1
python -B restore.py test --kic 10388451 --quarter 3
```

The allocation, previous training receipts, inventory, signed clocks, comparison ranges and test outputs are preserved separately. The offline numerical replay does not require upstream selection snapshots or mutable public catalog services to be re-queried. Raw prior-art responses are represented by public-source request receipts, dynamic-page tag summaries and file listings. Optional verification of current public responses can fail as those pages change.

## Audit trail

* PLAN.md covers the original discovery selection and its limitations. PROTOCOL.md documents the forecast, multiplicity, known contaminants and power diagnostic.
* allocation.json was sealed before the replay and independently verified at private commit d362f80fa17e8ca945be1ee9e98243be55acd125. The original discovery files had already been seen in the earlier Kepler and Temper programs.
* forecast/lock.json was sealed at 08:50:57 UTC on 14 December 2026 and independently verified at commit 05c4266bc85873b949f74ab8925a8ee948afe7fd by 08:51:34 UTC. The first test request began at 08:51:47 UTC.
* outcomes.csv and outcomes.json include all signed trials. tests/results.json preserves event-level scores, diagnostics and coverage. The interval and model tables in clock/ were computed from discovery data only.
* Underlying catalogs include the NASA Exoplanet Archive and public Kepler archive files mirrored on MAST S3. Public IDs and URLs are in archive_meta.json, sources.json, local.json, history.json, the per-target prior receipts and original photometric ledgers. A successful static scan does not certify comprehensive public novelty. The auxiliary TIC query failed and Gaia DR4 remained unavailable, so the neighbor census uses Gaia DR3.
