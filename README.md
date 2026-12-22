# Astra exoplanet search

A private research archive for searching public light curves, rejecting false positives and testing transit candidates. The scripts and notes were produced with an AI research assistant. Scientific interpretations require independent review.

## Fly to TOI-2215

The [interactive flight](site/README.md) starts on Earth and ends at an artist’s rendering of the candidate. Explore its proposed orbit, compare it with Earth and move the shadow across the star to see the measured TESS dimming. From the repository root, run `python3 site/build.py assets site/dist/index.html` and open the generated file in a browser. The site also builds separately for static hosting.

## TOI-2215 at 14.245 days

**[Read the discovery note](release/TOI-2215/TOI-2215.pdf)** · [Reproduce the analysis](release/TOI-2215/README.md) · [Verification record](reports/TOI-2215-verification.md) · [Inspect the public-record review](release/TOI-2215/checks/priority/README.md)

TIC 425561347 shows an additional transit signal at **14.24516767 ± 0.000025 days**. Seven events in TESS Sectors 27, 67, 92 and 94 predict two more in the earlier Sector 13 data. One of those overlaps another transit. The radius is about **2.62 Earth radii** if the bright K dwarf hosts it. The 5.777-day and 2.216-day signals on this star were already reported. We found no public match to the 14.245-day ephemeris in the records checked on 13 December 2026.

The evidence supports a **candidate for independent review**. The two custom apertures with SOAR imaging pass the project's statistical thresholds. They share data. Two stress tests on the wider pipeline aperture exceed the nearby-source limit and removing the imaging constraint can exceed the overall false-positive limit. An extreme test of the close neighbors also crosses the nearby-source limit. The [interactive sensitivity chart](release/TOI-2215/figures/sensitivity.html), [full table](release/TOI-2215/validation/summary.csv), [individual stars](release/TOI-2215/validation/nearby.csv) and [image constraints](release/TOI-2215/checks/lco/METHOD.md) explain why the distinction matters. Some automated tests flag variability and noise. The mass remains unknown. No official planet designation or submission is claimed.

* For the evidence in time order, read the [search record](reports/2215_log.md), [follow-up plan](reports/2215_plan.md), [control design](reports/2215_controls.md), [SkyMapper test](reports/2215_skymapper.md) and [first](reports/2215_validation2.md) and [combined](reports/2215_validation3.md) aperture tests.
* Open the [interactive transit views](release/TOI-2215/figures/visits.html) and [64 control stars](release/TOI-2215/figures/archive-controls.html) locally. See the [three-period joint fit](results/tic425561347/joint/summary.csv), [phase tests](results/tic425561347/phase/) and [follow-up windows](results/tic425561347/followup/).
* The [ExoFOP note](release/TOI-2215/community/ExoFOP-summary.md) and [Skydex finding](release/TOI-2215/community/skydex/findings/tic-425561347-14d245.md) are private drafts. ExoFOP requires a publication link for the proposed new community candidate. The [live ExoFOP record](https://exofop.ipac.caltech.edu/tess/target.php?id=425561347) and [H Company deposit](https://doi.org/10.5281/zenodo.24033274) identify the earlier signals.
* The [comparison checkpoint](reports/comparison-control-checkpoint.md) describes two incomplete control experiments for other searches and their recovery commands.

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
| [Initial search chat log](provenance/chat-logs/initial-search.md) | Message-level transcript ([JSONL](provenance/chat-logs/initial-search.jsonl)) of the initial discovery session through `MISSION COMPLETE — STOPPING` |

Treat each historical rank and plan as a snapshot. HIP 37171 is a useful example of a rejected target. An eclipse on a faint star about 33 arcsec away can reproduce a planet-like signal in the bright star's aperture. See the [difference images and positions](results/hip37171/location/) and [Gaia field](results/hip37171/field.csv). [HIP 8152](reports/HIP8152.pdf) is an earlier research case with separate priority considerations.

## Export the candidate

Use an unmodified checkout. Git creates a standalone ZIP with the PDF, inputs, scripts, drafts, diagnostic tables, checksums and plots. The time is fixed for repeatable ZIP metadata. The checker uses the standard Python library and Poppler’s `pdfinfo` and `pdftotext`.

```sh
TZ=UTC git archive --format=zip --mtime=2026-12-13T00:00:00Z --output=TOI-2215-reproduction.zip HEAD:release/TOI-2215
python3 tools/check_toi2215.py TOI-2215-reproduction.zip --reference release/TOI-2215
```

This checks the export, every probability shown in the sensitivity chart and the PDF tables. The [numerical replay](release/TOI-2215/README.md) separately checks the underlying measurements.

## Reuse

Run analysis scripts from the repository root with Python 3.12. Code under `src/` imports sibling modules. Numerical accelerators use a C++17 compiler via `CXX`. The validation environment uses a separate interpreter for TRICERATOPS 1.1.0. The two version snapshots record the research machine and are not universal lock files.

```sh
python3 tools/check_archive.py
```

This checks the tracked file set for common archive mistakes. For a new search, review the original selection and input paths before running a survey stage. Some scripts are exploratory and expect intermediate products on disk. Raw FITS files, telescope catalog caches, large sampler chains, individual period scans, bootstrap shards, binaries and virtual environments stay out of Git. The archive preserves the derived science tables and method code. The data providers retain their own attribution and usage terms. No results have been submitted to an observatory, journal or planet catalog.
