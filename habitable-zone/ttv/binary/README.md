# Kepler-560 and five other Kepler systems flagged as binaries

**The sole shortlisted dimming did not recur. No new planet was validated.**

## Observations and discovery

The [original allocation](PLAN.md) covered Kepler-504, Kepler-560, Kepler-83, Kepler-114, Kepler-99 and Kepler-94. All 78 science quarters had previously been used for discovery. All 48 positive-control quarters had also been used. Each light curve matched its original FITS SHA-256 and the mission checksums. The compressed extracts retain 426,956 valid individual cadences. Six stars used a local copy and four used public archives. The assignment was verified on a separate machine-readable copy before the discovery release at 10:45 UTC on 14 December 2026. Exposure assignments are in roles.csv.gz. The [split digest](allocation.sha256) and [forecast digest](forecast/lock.sha256) are distinct.

The discovery search examined 2,091,928,892 linear and 581,288,432 periodic timing templates, including heavily overlapping trials. Among 256 retained groups, seven dimmings and eleven brightenings passed initial cuts. The only stress-screen survivor was the timing-offset branch at 30.35781834 days around Kepler-560, with 25 sampled events. The nominal depth of 270 ± 37 ppm, apparent radius of 0.73 Earth radii and insolation of 1.40 times Earth's are conditional on the selected light-curve model, source attribution and adopted stellar parameters. A broader timing and duration model gave a mean depth near 197 ± 58 ppm.

The four known planets intentionally removed from their own masks ranked first on the appropriate dimming branch. All ten established transiting anchors were visible above a score of five in the discovery data. At 1.3, 1.6 and 2.3 Earth radii the periodic search recovered 6, 6 and 6 dimming injections out of six, and 4, 5 and 6 brightening injections out of six. The full stress gate admitted 4, 5 and 5 dimmings and 4, 4 and 6 brightenings. This small selected exercise used a single geometry per system at all three sizes. It is not a completeness measurement at the smaller size inferred for the Kepler-560 trial.

The [prospective protocol](PROTOCOL.md) records the competing hypotheses, prior checks, detection gates, control outcomes and projected low power. The timing template required a nearly three-hour perturbation every 426.67 days, while the known planet showed no clear corresponding variation. Short integrations allowed a small number of unusual high-eccentricity or high-mass examples. The [first numerical summaries](dynamics560.json) and [alternative eccentric solutions](eccentric560.csv) describe synthetic possibilities only. A 22 arcsec bright neighbor could generate the discovery depth in an eclipse. Pixel and PRF localization were outside this allocation.

## Prospective outcome

**The 30.3578 day prediction failed. No new planet was recovered.** The test registration contained 309 dependencies. It was independently verified against the private remote at 11:00:19 UTC. The four exact light curves from Q6, Q9, Q12 and Q15 were requested between 11:00:32 and 11:00:35 UTC. All passed the three mission checksum tests and source identity checks. The other 20 test assignments, all pixels and all other archives remain closed for this experiment.

| Frozen hypothesis | Usable events | PDC z | SAP z | PDC log predictive ratio | SAP log predictive ratio |
|---|---:|---:|---:|---:|---:|
| Dimming | 10 | −0.588 | −0.291 | −3.022 | −2.100 |
| Matched brightening | 10 | +0.588 | +0.291 | −0.425 | −2.391 |
| Established Kepler-560 b | 16 | +30.645 | +34.336 | +518.743 | +448.155 |

The trial's signed depth was −60 ± 102 ppm in PDC, with four of ten events favoring a dimming. Its fixed clock scored −0.516. The qualifying translated-phase tail ranks were 0.735 and 0.711. The PDC predictive ratios remained negative after every single-event omission, from −3.86 to −1.58 in natural logarithms. The real inner planet passed all checks. [The original machine-readable scores](tests/results.json) and [execution log](test.log) retain both signs and all three hypotheses.

Approximate matching into previously observed discovery quarters put the fraction of dimmings above the primary threshold at 25/768 for 270 ppm and 2/768 for 197 ppm. This experiment had limited power. The specific forecast did not earn follow-up. Smaller signals, different clocks and the possible presence of a real planet are not excluded. No retuning was performed. No mass, statistical validation or discovery priority is claimed.

## Offline verification

The released package includes the original discovery and verification receipt hashes, reduced time and flux arrays, catalog summaries, scripts, forecast draws, signed trial families and diagnostics. No network access is needed for the standard replay. Use CPython 3.12 and the numerical package versions in [requirements.txt](requirements.txt) with a C99 compiler named cc available.

```sh
python -BS reproduce.py integrity
python -B reproduce.py full
```

The full command copies the package to an isolated temporary directory and recomputes the complete signed period searches, 36 injection searches, clock estimates and prospective verification. A faster check uses `python -B reproduce.py diagnostics` to reuse search grids. Exact floating-point byte matching can depend on compiler and platform. The separate synthetic orbit audit needs ttvfast 0.3.0 and runs with `python -B dynamics_verify.py`. This optional check recomputes all example and rejected cases, independent of the light-curve test.

The archive contains the accepted observations in losslessly compressed arrays. Upstream source keys and checksums remain available for independent audit. The optional `python -B restore.py curves` verifies the original 126 discovery FITS packages anew. The optional `python -B restore.py scored` compares the four publicly archived test files and their extracted arrays against the recorded digests. The catalog check `python -B restore.py catalogs` requires live files to be identical to the historical receipts. Several services are mutable and may change without warning. No new observation allocation is implemented by those commands.
