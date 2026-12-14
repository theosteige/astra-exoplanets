# A search for temperate transits in ten Kepler systems with wider neighbors

**No new planet survived the discovery search.** We did not use any of the 40 reserved science quarters. No independent validation or false-positive probability follows from this result.

## Scope

The signed plan in [PLAN.md](PLAN.md) records the target selection, exclusions, known aliases, statistical gates and caveats. The allocation SHA-256 was 589257cdca0509d8841c5355f6f84c932891f47dd3622cbc18fe52017318fb9f. A relocated check passed before release on 14 December 2026 at 10:20:19 UTC. The 130 science and 48 positive-control Kepler DR25 light curves were already discovery observations in earlier studies here. Only those original quarter assignments were reused. All 178 FITS hashes agreed with the original receipts. The compressed discovery arrays contain 591,463 accepted cadences. The public Kepler source keys and digests appear in roles.csv.gz and recovery.jsonl.gz.

The comparison used identical positive and negative searches. It tested about 3.76 billion linear clocks and 1.13 billion clocks with periodic timing offsets. These templates overlap heavily. The raw scores have substantial selection bias and are not independent Gaussian detections. Of 384 retained groups, five dimmings and eight brightenings reached the detailed gates. All five dimmings failed. One brightening passed, at 129.3830 days on Kepler-1074. See rejected.csv, evidence_stress.csv and external.csv.

## Why the 73.91-day pattern was rejected

The strongest remaining Kepler-138 dimming relied on sinusoidal timing offsets of amplitude 216.09 min. It missed the predeclared projected test score threshold of 4. The following diagnostics were exploratory and had no role in adjusting that gate.

* Across 12 discovery windows the selected timing template had 130.26 min RMS about a straight line. These are template offsets, not individually measured transit times. The detrended photometry score was 7.95 and the simple-aperture score 5.49. Keeping the straight-line component while shrinking the oscillation to 21.61 min reduced those scores to 0.94 and −0.72. See phase_check.csv.
* A [first-order resonance estimate](https://doi.org/10.1088/0004-637X/761/2/122) using deliberately generous coefficients predicts at most about 25 min for the nominal 0.43 Earth-mass perturber at 38.23 days under the stated scenarios. See timing_check.json.
* We generated 128 initial phase combinations for each of four illustrative mass assumptions with [TTVFast](https://doi.org/10.1088/0004-637X/787/2/132). The nominal scenario uses the [published masses](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-138) of the four previously modeled planets and a hypothetical fifth planet. It gives a fitted oscillation amplitude of 7.58 min at the median and 11.21 min at the sampled maximum. The enlarged-mass case with 1.06 Earth masses for planet e reaches 81.59 min. Artificial cases with 4 and 10 Earth masses can give larger values. The 48 half-step checks changed the measured simulation amplitudes by under 0.002 min. See synthetic_report.json.
* These simulations use synthetic geometries and approximate starting elements. They do not sample a posterior, establish stability or exclude unseen planets. The [published timing alternatives](https://arxiv.org/abs/2604.16297) and other solutions further complicate any discovery interpretation.

## Calibration

The linear search ranked the known planets Kepler-1126 c, Kepler-1362 b, Kepler-888 b and Kepler-1454 b first in their respective retrospective controls. All 21 published inner planets with periods of at least 1.5 days reached score 5 at fixed ephemerides in the science discovery data.

| Injected radius in Earth radii | Rank one among dimmings | Rank one among brightenings | Final dimming gate | Final brightening gate |
| --- | --- | --- | --- | --- |
| 1.3 | 9/10 | 9/10 | 7/10 | 7/10 |
| 1.6 | 10/10 | 10/10 | 9/10 | 8/10 |
| 2.3 | 10/10 | 10/10 | 9/10 | 8/10 |

These are 30 synthetic cases repeated at both signs in the same ten discovery stars. They cannot measure occurrence, completeness across the full HZ, or archival validation reliability. The timing-offset branch did not add a recovery in this experiment.

## Reproduction

Use the pinned environment in requirements.txt, CPython 3.12 and a C compiler. Keep assertions enabled. From this folder, run the following commands.

```sh
python -BS reproduce.py integrity
python -B reproduce.py full
```

The full offline replay copies the package into a temporary directory, reruns the grid searches, injections and diagnostics including timing and phase checks, and compares the outputs with the archived data. The diagnostics mode skips the grid searches and uses their retained products. Compressed tables are compared after decompression. Identical floating-point results may require the original platform and compiler. The synthetic dynamics check is optional. Install ttvfast==0.3.0 in the same environment and run the command below.

```sh
python -B synthetic_verify.py
```

An optional online check, `python -B restore.py curves`, verifies the public discovery files against existing hashes without retaining new light curves. The catalogs option rechecks metadata digests against changing services and can report differences as archives evolve. The raw community pages are represented by source receipts and screened metadata. No uploaded scientific files were used. The offline workflow does not need a network connection, any earlier working tree or any held-out product.
