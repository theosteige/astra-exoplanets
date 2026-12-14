# Kepler search for close secondary sources

**No signal qualified for a new forecast.** An already reported 13.769465-day signal on KIC 5689121 ranked first. All 59 designated reserve tables stayed unopened.

## Selection and exposure audit

The frozen list contains 11 science stars and one previously reported signal in [KBonus-BKG](https://archive.stsci.edu/hlsp/kbonus-bkg). It targets moderate dilution in fields also containing the brighter target whose mask provided the recorded pixels. Geometry, catalog aliases and proper motion were checked across six epochs. The list and guards use catalog metadata, prior schedules, mission summaries and published claims. The nominal sensitivity estimates in PLAN.md give only about 0.006 to 0.010 expected HZ detections in this cohort, before applying novelty or validation criteria. Stellar parameters, dilution and Kopparapu zone placement remain provisional.

The split SHA-256 is `d2192b4b92e3677f3e3d8e2555385e52cc4a47ca2a1c71370e9fc5da9b1b7654`. An independent private timestamp verified the 26 dependencies in commit `cdf6a1c1bdd9af2ce92d156f6874bb6c369450ad` at 03:57:39 UTC on 2026-12-14. The first ledger record began at 03:57:53 UTC. Of the 160 assigned tables, 93 science and eight control tables were read. Navigation used FITS header geometry and explicit HTTP 206 ranges for 641 responses totaling 37,632,960 bytes. The reductions retained 343,478 cadences. The ledger certifies offsets, ETags, payload receipts and reduced array hashes. All 12 stitched tables and all 54 science and five control test tables were skipped. Shared upstream fits and processing can still correlate quarters.

## Results

The detector treated transits and brightenings symmetrically. It used local baseline fits and finite integration. The second scan applied robust weights and a field artifact mask. Each mask excluded the star being tested, removing 1,904 of 720,161 grid centers. No candidate pairs met the coincident-clock rule. The robust balanced diagnostic reached 5.5 or higher on six science stars for dimmings and six for brightenings. One dimming and two brightenings reached 5.8. None reached 6.0. The science maxima are consistent with substantial interference from chance peaks. These ranking statistics are exploratory, without a calibrated global significance.

KIC 11390946's 41.65-day signal remained near the top with a nominal size near 1.65 Earth radii. Its 1.68-hour duration was short, and the single-template score fell from about 6.58 to 5.53 after noise adjustment. The balanced score of 5.76 was below the strongest brightening of 5.96. No additional prior clearance, hold-out release, localization, mass detection or validation is claimed.

The [previous candidate on KIC 5689121](https://doi.org/10.5281/zenodo.23325261), also [independently rechecked](https://doi.org/10.5281/zenodo.25166568), was the leading peak of both searches. Its primary period was 13.769475 days, with an estimated 2,106 ppm depth and a nominal score of 16.33 across 40 usable events. It was a recovery control, with no independent confirmation here. Local indices and the 24 target-specific DataCite and Zenodo responses identified this prior signal. They do not prove that every other source is novel.

Discovery-only injections spanned 1.4 to 2.5 Earth radii on each science direction in both signs. The primary scan matched 10 of 22 within its candidate list, including seven at rank one. The second matched 11 of 22, including ten at rank one. It recovered seven of the eleven dimmings and four of the eleven brightenings. Real stars, measurement noise and blends differ across the sample. Neither incomplete recovery nor absence of a clean new signal constrains occurrence tightly.

## Replay

Use Python 3.12 or later with a C compiler and POSIX shell. From this directory run

```sh
python3 -m pip install -r requirements.txt
python3 -B replay.py --ledger-only
python3 -B replay.py
python3 -B replay.py --download-train
```

The ledger option verifies the allocation, exposure records, profiles and injected-control counts. The default offline replay also recompiles the detector and regenerates the real control from the included reduced discovery array. The optional download command recreates the entire discovery search, injection checks, common-mode mask and candidate tables from exact authorized archive ranges. It requires unchanged ETags and byte-range support. The original training downloader also enforces 13.25 GiB free disk. For an existing local acquisition use `python3 -B replay.py --cache /path/to/derived` instead. Optional `--tolerant` permits an absolute or relative difference of 3 × 10⁻⁸ in recalculated results. All original input hashes remain required.

Reproduction begins at the signed target list. Selection scripts and source digests document the parent metadata inventory. Full external catalogs, earlier survey folders, live pages and raw FITS files are excluded. The replay has no path to acquire reserve measurements.
