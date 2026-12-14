# Ridge reproducibility guide

Read [the outcome report](STATUS.md), [initial allocation](PLAN.md), [test rule](trial/RULE.md), [results](results.json) and [test ledger](trial/lock.json) together. No figures from these experiments establish statistical validation. The package contains two separate preregistrations, the original remote acknowledgments, and measurements from the precise later test sectors that passed the input rules.

## Verification

Run commands from this folder. Use a Python environment matching [requirements.txt](requirements.txt) and a C/C++17 compiler with a C++ standard library. No login is required. The script uses a temporary directory and one thread per numerical library. It excludes precompiled objects and verifies the manifest before running any of the enclosed analysis.

```sh
python3 -BS replay_ridge.py --integrity
python3 -B replay_ridge.py
```

The first command uses the standard library to verify the package, both seals, sector permissions, all 200 source histories and result digests, all signed control inputs, results summaries and the extraction disposition of the 69 later visits. The second command additionally recalculates the blind discovery searches on all six fully retained directions, checks their baseline stress statistics, reruns the joint timing calculation, climate and blend checks, named positive controls and all registered tests using accepted reduced measurements. It compares the numerical outputs with the original values. Exact byte and floating-point comparisons may depend on library, compressor, compiler and hardware versions.

## Full replay

```sh
python3 -B replay_ridge.py --cache /path/to/local/discovery
python3 -B replay_ridge.py --public /path/to/writable/cache
```

Use one option. A local cache consists of the 200 compressed discovery vectors named by Gaia DR3 source number with the NPZ extension. Public mode obtains missing cache files exclusively from the accepted discovery products and checks file, record and reconstructed array digests against the original receipts. It also checks the scientific arrays and reduced photometry of the accepted later TESSCut visits, after the fixed timing test has already concluded. Do not use public mode to query a failed or excluded visit. Dynamic ZIP container metadata need not be identical. Where checks fail, report a reproducibility failure and preserve the archived observations. No new forecast or re-ranking of the held-out stars is allowed. The inherited discovery transport has a 12 GiB free-space check. Use an empty cache for a fresh public refetch.

Both full options redo all 200 discovery searches, blind historical recovery controls in both directions, all 96 signed injections, detector comparisons with other authorized directions, robust stress tests and conditional simulations. Public service availability, coverage of literature indexes and the status of other active searches are external dependencies. The earlier catalog inputs are frozen snapshots. Reconstructing the original sky selection and checking for more recent literature are separate tasks.

## Layout

* The 200-star roster and 3,454-row role list separate all sectors. The original 420 TIC cone-query receipts are bundled in the signed alias archive. The associated exclusions, ranking and prior metadata come from the pre-survey catalog snapshot.
* The discovery evidence archive holds the remaining retrieval receipts, matched-filter results, same-camera comparisons and signed injection outputs. The timing ledger fixes the full set of 200 discovery reductions and receipts even where a reduction is omitted for storage. Raw FITS and pixel stamps are not distributed.
* Inputs archived under controls were already inspected in earlier discovery work. The six complete science reductions contain the five test directions and one excluded climate-edge star. The latter was never queried in the later sectors.
* The two photometric extractions for later sectors share pixels. The accompanying code applies the same fixed Gaussian-profile and aperture calculations during a public verification. It only reports a registration pass when the positive and negative controls and timing gates permit one.
* The literature directory records static catalog, repository, ExoFOP and publication-index checks. Literature scans rely on public sources that change over time. The records do not certify exhaustive novelty.

## Data provenance

This study uses [TESS photometry from MAST](https://archive.stsci.edu/missions-and-data/tess), [TESS–Gaia light curves](https://archive.stsci.edu/hlsp/tglc) and [TESSCut](https://mast.stsci.edu/tesscut/). TESS is funded by NASA's Science Mission Directorate. The stellar and prior-work checks use the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), [ExoFOP](https://exofop.ipac.caltech.edu/tess/), [Gaia archive](https://gea.esac.esa.int/archive/), [DataCite](https://commons.datacite.org/) and [Zenodo](https://zenodo.org/). Exact requested locations and survey input digests appear in the accompanying receipts.
