# Search for temperate small planets

This branch contains an archival search in progress. A ranked dimming, including a correctly predicted dip, is insufficient to establish a planet. There is no claim of discovery here.

## Search inputs

The [protocol](notes/protocol.md) and [sample lock](survey/sample.lock.json) record the initial discovery split. The main list contains 16,461 nearby dwarf targets and seven positive controls. Of the science sample, 8,794 have one or more complete two-minute sectors reserved and 7,667 have two discovery visits only. Selection used public Gaia, MIT and MAST metadata and an exclusion list from the previous survey. See the [provenance notes](provenance/README.md). The mass, radius, temperature and flux estimates here are screening approximations. The period windows include margins outside the [Kopparapu et al. (2014) limits](https://arxiv.org/abs/1404.5292).

## Run a small search

From this folder, use Python 3.12 with the versions in requirements.txt and a C++17 compiler. Allow enough free space for compact light curves. Public FITS files are verified in memory. The discovery loader checks the frozen split and will refuse a reserved visit.

```sh
python -m pip install -r requirements.txt
python src/get_lc.py 0 7 3 efficient
python src/survey_scan.py 1 7 1
```

The first line of each output in scan/ names the columns. The sign is +1 for flux loss and −1 for brightening. Each score is a heuristic for ranking among millions of correlated period and epoch trials. The two-event and multi-event searches have separate ranks. To extend the sample, increase the second argument of get_lc.py and repeat survey_scan.py with a larger batch. The compact input files are restartable. No upload, catalogue submission or messaging is part of the analysis.
