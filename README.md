# Astra exoplanet search

A private research archive for searching public light curves, rejecting false positives and testing transit candidates. The scripts and notes were produced with an AI research assistant. Scientific interpretations require independent review.

## Current lead

**TIC 425561347 · TOI-2215** has an additional 14.245-day transit signal. Nine useful events appear in five TESS sectors. The first seven used in the search were in Sectors 27, 67, 92 and 94. Two earlier events in Sector 13 were tested at a frozen prediction. The radius estimate of about 2.6 Earth radii assumes the bright target is the host. The 5.777-day and 2.216-day signals on this star were already reported.

There is no measured mass or official planet designation for the new signal here. Interpret the false-positive probabilities together with the sensitivity tests, the source localization, the prior-search record and the stellar variability. Multiple reductions of one exposure share the same photons.

* Read the [search record](reports/2215_log.md), [original follow-up plan](reports/2215_plan.md), [control design](reports/2215_controls.md), [independent image check](reports/2215_skymapper.md) and [validation protocol](reports/2215_validation2.md).
* Download and open [the interactive transit views](figures/toi2215/visits.html) locally. The [three-period joint fit](results/tic425561347/joint/summary.csv), [statistical tests](results/tic425561347/validation_summary.csv), [phase tests](results/tic425561347/phase/) and [follow-up windows](results/tic425561347/followup/) contain the numerical results.
* [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=425561347), [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/) and [MAST](https://archive.stsci.edu/missions-and-data/tess) provide observing records. The [H Company deposit](https://doi.org/10.5281/zenodo.24033274) matters for determining priority on the shorter signal.

## Finding a previous analysis

| Location | Contents |
| --- | --- |
| [Search design](reports/design.md) and [wide search](reports/wide_search.md) | Survey strategy, detection rules and limitations |
| [Working notes](reports/) | Time-ordered plans, failures, candidate-specific decisions, and earlier reports |
| [Source](src/) | Python analyses, C++ kernels built by the calling code, templates and figure generators |
| [Survey ranking](results/visits_rank.csv) and [catalogue cross-checks](results/visits_catalog.csv) | Screening outputs, including many false positives |
| [Target analyses](results/) | Derived results grouped by target or experiment |
| [Release packages](release/) | Selected measurements and offline checks |
| [Environment records](provenance/) | Recorded package versions and a snapshot of excluded local caches |

Treat each historical rank and plan as a snapshot. HIP 37171 is a useful example of a rejected target. An eclipse on a faint star about 33 arcsec away can reproduce a planet-like signal in the bright star's aperture. See the [difference images and positions](results/hip37171/location/) and [Gaia check](results/tic425561347/scene/gaia.csv). [HIP 8152](reports/HIP8152.pdf) is an earlier research case with separate priority considerations.

## Reuse

Run analysis scripts from the repository root with Python 3.12. Code under `src/` imports sibling modules. Numerical accelerators use a C++17 compiler via `CXX`. The validation environment uses a separate interpreter for TRICERATOPS 1.1.0. The two version snapshots record the research machine and are not universal lock files.

```sh
python3 tools/check_archive.py
```

This checks the tracked file set for common archive mistakes. For a new search, review the original selection and input paths before running a survey stage. Some scripts are exploratory and expect intermediate products on disk. Raw FITS files, telescope catalog caches, large sampler chains, individual period scans, bootstrap shards, binaries and virtual environments stay out of Git. The archive preserves the derived science tables and method code. The data providers retain their own attribution and usage terms. No results have been submitted to an observatory, journal or planet catalog.
