# Replaying the full-frame image trials

These are selected recovery tests. No new planet has been confirmed or statistically validated by these data. The published TOI-715 b control also misses the strict cutoff despite a recovered dip.

## Run from public data

Use Python 3.12 and a C++17 compiler on macOS or Linux. Run from a writable directory. `CXX` may name the compiler. The script fetches only public TGLC and TESSCut data, uses one CPU thread, and removes temporary binaries and photometry on exit. Internet access is required unless you already have the original extraction cache.

```sh
python -m pip install -r requirements.txt
python retrieve_selected.py
python retrieve_selected.py 220524192
python retrieve_selected.py all
```

The default is TOI-715 b. A requested TIC number chooses one of the locked trials in [targets.json](targets.json). The optional switch `--cache /path/to/ffi` reads the original `train` and `heldout` directories instead. Run the command with assertions enabled. The all-target replay downloads several hundred MB of science data and can take several minutes.

## Scope

* The selected targets are fixed. This compact run omits the full survey population, initial catalog exclusions, exploratory vetoes and literature searches.
* The training data consist solely of sectors 1 through 55 from [TGLC](https://archive.stsci.edu/hlsp/tglc). All original FITS SHA-256 values must match. The script recomputes both signs of the paired-event search and refits the previously selected peak with an exposure-integrated trapezoid. It then compares the recovered parameters to the archived predictions. Some stars have other higher-scoring or opposite-sign peaks. The recorded selection is exploratory.
* Each forecast in [predictions](predictions/) is tied to its original reserve-sector receipt times. Those times are local UTC records, without a third-party timestamp guarantee. The replay verifies the shipped prediction files against the manifest. The full original input sets named inside the forecasts reside in the research workspace. This small distribution contains the data necessary to reproduce the displayed metrics.
* The later input is from [TESSCut](https://mast.stsci.edu/tesscut/). A fresh ZIP may contain a different generation date. The replay verifies the archived bytes of the science flux and quality arrays, the cutout position, and the start and end times after correcting to the star. The time correction uses Earth's barycentric position and omits TESS's geocentric displacement.
* The test takes all finite, quality-zero, 9 × 9 frames. A sector with no such frame is listed as empty. Fixed Gaussian pixel weights and a sky annulus yield the light curve. The template has fixed period, epoch and duration with 10% ingress, and each event has an affine local baseline. The original point test uses a separate set of 1,024 phase shifts. Where predeclared, the replay also verifies the brightening score, shorter-period all-cycle and additional-cycle scores, and the score integrated over the frozen period–epoch distribution. No optimization of the reserved photons occurs.
* A reported `REPRODUCED` line means that the numerical metrics agree with the archived trial. A `passed False` value means that the primary recovery test failed. The off-phase rank is a correlated diagnostic. It is not a survey false-alarm probability or an astrophysical false-positive probability.

The [manifest](SHA256SUMS) covers the Python sources, native kernels, archive metadata and prediction files. All outputs are photometric diagnostics. The compact replay does not infer a dynamical mass, rule out nearby-star contamination, run TRICERATOPS or establish novelty.

## Aperture exceptions and secondary measurements

The original fixed and integrated tests for TIC 272316378 and TIC 284891295 were unevaluable. In the first trial, sector 69 had a median weighted, sky-subtracted baseline of about −0.03, compared with +263 to +293 in the other 15 sectors. In the second, sector 74 had a median of −9.28 compared with +6 to +50 in the other 18. Both failures occurred before event scores were calculated. The decision to omit each invalid sector was taken after retrieval. The replay first verifies the original failure, then reproduces the diagnostics without those sectors. Neither diagnostic is a predeclared recovery.

For TIC 350743717 and later trials that declare a normalization rule, a nonpositive median or no finite quality-zero frames makes a sector unusable. This rule was entered in the forecast before data retrieval. At least two usable sectors with event coverage are required. A separate measurement uses a fixed Gaussian of width 0.78 pixels plus an affine sky fit on the same 81 pixels. The replay checks its median normalizations and fixed-template score. This is an ancillary diagnostic on the same exposures and cannot rescue a failed primary. The Gaussian comparisons on TOI-715 b and TIC 260162781 are retrospective calibrations. The same diagnostic on TIC 272316378 and TIC 284891295 is also retrospective. A missing usable Gaussian baseline provides no measurement.
