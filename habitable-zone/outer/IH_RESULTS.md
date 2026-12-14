# Five M-dwarf hosts with known RV planets

**No new transit prediction qualified.** The search recovered all three historical controls, but no dimming passed the signed discovery screen. No held-out data were requested. The result does not rule out smaller, nontransiting or sparsely sampled planets.

## Authorization and coverage

The analysis used the protocol in [IH_PLAN.md](IH_PLAN.md) and [the exact discovery allocation](innerhosts/allocation.json). Its SHA-256 was `23e414b869ac16aaeecceeeaa6e2ecdaad4919e5eb7db1f9bc22863a06f41946`. The private remote revision `aede583192bddb96843cefb24c60f6620ef1a549` was verified on 14 December 2026 by 07:55:36 UTC before retrieval. All 17 archival control light curves matched their previous raw FITS hashes before scoring. All 45 registered discovery products passed header and integrity tests. They yielded 710,946 finite quality-zero time and PDCSAP measurements and 358,633 complete-case four-minute bins. The 24 reserved two-minute visits, seven possible geometric visits, all pixels, additional cadences, ground observations and velocities remain outside this experiment.

Independent SciX system-name audits made concurrently with registration are preserved under `innerhosts/supplement`. The preliminary literature screen flagged the established planets and stellar literature. No additional transiting claim emerged. The absence of a promoted signal leaves period-specific novelty and false-positive validation untested.

The [GJ 625 Robo-AO summary](https://exofop.ipac.caltech.edu/tess/get_file.php?id=46490) identifies Gaia DR2 1428427236986209024 and reports no companion on 28 June 2016. Its [contrast curve](https://exofop.ipac.caltech.edu/tess/get_file.php?id=40677) peaks at 6.533 magnitudes at 1.652 arcsec. The [GJ 685 curve](https://exofop.ipac.caltech.edu/tess/get_file.php?id=43099) peaks at only 1.873 magnitudes at 1.336 arcsec and falls thereafter. These do not exclude unresolved contamination, and the imaging passband differs from TESS.

## Signal checks

| Historical control | Fixed-phase z | Blind-search matched z | Best matched rank |
|---|---:|---:|---:|
| TOI-6478 b | 36.94 | 23.25 | 1 |
| TOI-6981 b | 18.92 | 14.15 | 1 |
| LHS 1140 b | 25.38 | 24.34 | 12 |

The matched rank counts both signs and all repeated templates retained, so aliases can rank above a known period. The control criterion concerns recovery and timing. Some known planets fail the stricter discovery criteria. In particular, TOI-6478 b is too large for this survey and its fixed-phase local refit shows both auxiliary and parity flags. The synthetic 1.6 Earth-radius example recovered 14.372229 days from an injected 14.371900 days. The inverted test returned the mirrored sequence.

| Host | D sectors | White-noise proxy per hour, ppm | Strongest dimming period, days | Weaker of the two z scores | Leading gate failures |
|---|---:|---:|---:|---:|---|
| GJ 685 | 27 | 86 | 104.44093 | 9.319 | Odd/even, secondary, sky |
| GJ 625 | 8 | 78 | 59.98240 | 6.865 | Two-event support |
| G 264-012 | 5 | 255 | 66.18352 | 5.498 | Support, auxiliary |
| GJ 4274 | 2 | 513 | 13.07719 | 7.201 | Sector support, SAP, weight, parity, duration |
| GJ 4276 | 3 | 274 | 34.02455 | 5.392 | Support, auxiliary |

The noise proxy is the median across visits of robust white scatter scaled to one hour. It ignores red noise. These periods are extrema of a search, unsuitable as planet ephemerides. The two channels derive from shared photons.

The search evaluated 3,518,116 signed templates. The conservative pre-pruning template bound was 370,837,218,624 for these five science targets. There were 858 retained template scores and 22 eligible brightenings, including aliases, against zero eligible dimmings. The strongest eligible brightening was at 14.56678 days on GJ 4274 with z = 8.30. This excess of brightening excursions demonstrates the limitations of a Gaussian screening statistic. For the GJ 685 104.44-day maximum the local successive covered depths were 82, 714, −55, 591 and 219 ppm, with odd/even discrepancy z = 11.11, half-period secondary z = 3.64 and combined sky-background z = 21.06. Its two largest events have inconsistent raw-aperture support.

At phases selected for good sample coverage, 15 of 20 injected clocks per size and sign had at least three measurable transits. Of those, fixed-period local z ≥ 7.5 was attained for 12/15 dimmings at 1 Earth radius, 15/15 at 1.6 and 15/15 at 2.35. The corresponding brightening counts were 12/15, 14/15 and 15/15. The injections add equal fractional signal to both channels. These optimistic, fixed-time numbers omit discovery selection, real geometric probability and all other vetoes. They do not measure end-to-end completeness.

## Reproduction

The public replication uses only the exact 62 original light curves and three ExoFOP files. It recreates temporary arrays inside this directory, checks the original SHA-256 values, IDs, timescale headers and retained field bytes, then reruns both controls and searches and compares the nine result files byte-for-byte. No separate test allocation is needed for a repeat of those same discovery inputs. The offline command verifies the signed dependencies, product receipts, imaging files and analysis outputs without retrieving measurements. Raw FITS files and extracted arrays are omitted. The default mode requires a local measurement cache.

```sh
python -B ih_replay.py --receipts
python -B ih_replay.py --public
```

Use the recorded Python scientific environment with NumPy, SciPy, Astropy and requests. Reproducing the preliminary census from scratch also requires the historical catalog cache and frozen inventory snapshots outside this compact release. Archive changes, unavailable public data or numerical library differences can prevent exact reproduction and should be recorded.
