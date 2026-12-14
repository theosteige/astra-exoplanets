# Reproducing the Opal Kepler checks

Use Python 3.12.13, the versions in requirements.txt and a C compiler named cc for the matched search. The source snapshot includes the previously spent control data, discovery and verification reductions, hashes and outcome ledgers. Run the commands in the same directory as opal_manifest.json on an unchanged copy. Numerical replay is tested on Apple Silicon. Bitwise identity can depend on compiler, library and platform versions.

```sh
python -BS reproduce.py integrity
python -B reproduce.py tests
python -B reproduce.py compact
python -B reproduce.py full
```

The first level verifies the release manifest, header walk, frozen calendars, source receipts, timing commitments and data access chronology with the standard library. The second rebuilds the signed held-quarter results from the included arrays and independently reconstructs the summary. Compact mode additionally reconstructs the projected detector geometry and discovery scans on all five targets, recalculates a representative control and two signed injection pairs, regenerates the rankings and recomputes all eleven forecasts. Full mode also regenerates the complete positive, inverted and synthetic controls, 120 injection searches, the exploratory alternate models and single-quarter calibrations. The replay uses temporary copies and has no network steps. Identical outputs are required for regenerated search products. Test scores allow numerical differences up to 1e-8 times the larger of one and the reference magnitude.

To compare the stored measurements to the public archive separately, check_sources.py accepts --download-spent train, --download-spent tests or --download-spent all. This optional routine only permits the exact previously spent prefixes under their original hashes, ETags, range, FITS and calendar constraints. It compares all selected times and fluxes numerically. No unopened Kepler visits, TESS or other observations can enter that comparison. The archive must still serve identical objects. No fresh remote access is needed to reproduce the analysis with the stored reductions.

The static catalog planning scripts and earlier roster crossmatches are retained for provenance. Repeating the full original star census would require the original public catalog snapshots and the named earlier guard lists. The relocatable replay begins with the signed selections and structural header receipts. The public ExoFOP pages are referenced by digest and inspection summary rather than redistributed. If original pages are available, inspect_prior.py --artifacts PATH compares an input tree of KIC subdirectories containing target.html and target.json with those digests.
