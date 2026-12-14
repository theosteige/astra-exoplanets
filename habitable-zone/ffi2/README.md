# Public reproduction of the second FFI survey trials

This directory reproduces the selected light-curve clocks and later tests. A reproduced negative test is still negative. None of the included scores establishes a new planet.

## Run

Use a scientific Python environment with the versions listed in requirements.txt and a C++17 compiler accessible as c++. An absolute path in PY selects a particular Python executable. All commands below run from this directory.

```sh
python3 -m venv .venv
export PY="$PWD/.venv/bin/python"
"$PY" -m pip install -r requirements.txt
sh run.sh
```

To reproduce just one completed direction use the long Gaia DR3 source ID.

```sh
sh run.sh 6571438024605739392
```

The runner verifies all packaged digests, compiles numerical kernels, downloads the discovery target products and independently reruns the two signed searches. It checks the selected seed, fitted period and epoch, joint timing weights and predicted transit centers against the sealed prediction. The numerical optimizer has small explicit cross-platform tolerances. Every test uses the original sealed values.

Next the runner queries TESSCut for each previously examined sector, checks identity and scientific byte digests, re-extracts photometry and compares the complete score tree to the recorded results. ZIP timestamps, filenames and dynamic FITS headers are excluded from the scientific digest. The first and last words of an output line such as `REPRODUCED … passed False` have different meanings. The calculation agrees and the prospect failed the test.

## Offline checks

The signed discovery product, role and forecast ledgers can be audited without network access after installing the requirements.

```sh
"$PY" release_audit.py
"$PY" public_audit.py
"$PY" advanced_proof.py
```

The first audit verifies every discovery visit, duplicate exposure and test sector against the original role table and checks the forecast chronologies. It also checks the original ExoFOP target JSON and local identifier receipt for each entry in the [catalog screen](prior_ledger.csv). The compact [metadata records](prior_inputs.csv.gz) retain the fetched URLs, timestamps and digests. Blank cells in the catalog ledger mean no usable result was recorded for that field. The second compares the product identities and hashes in [public replay receipts](public_receipts.log) with all closed tests in [the ledger](tables/trials.csv). The third checks the exact aliases and search operators in the arXiv advanced-form receipts and verifies a successful control retrieval of the TOI-715 paper, arXiv 2305.06206. The signed camera checks are [summarized separately](signed_detector.csv). Their common-exposure controls operate on the original discovery cohort. Generating them from scratch requires the full local survey cache.

## Scope and assumptions

* The original signed search considered many stars. This portable replay reproduces the **selected trials**, with no repeated all-sky download. The original split, roster, exclusion summary, calibration evidence and numerical code are included. The detector basis arrays shipped here are the original fixed, independent training inputs. Their construction and ancillary source-by-source vetoes are documented, but the runner does not repeat the catalog search or rebuild those basis arrays.
* The scientific score is defined in [TEST_RULE.md](TEST_RULE.md). The forecasts, append-only attempt records and results are in the forecasts and reserve folders. The clock quadrature is conditional on the chosen discovery mode. The injection tests are independent of the later-sector retrieval. Previously observed controls are retrospective calibration.
* No alternative time series is used to repair an unsuccessful reserved test. A network outage or archive revision can prevent a byte-level replay. Review the diagnostic and preserve any changed data product under a distinct identifier before drawing conclusions.
* The earlier cache restoration index and standalone script are in [cache_inventory](cache_inventory/README.md). They support an optional historical audit and are separate from the new validation tests.

The [TARS](https://doi.org/10.17909/2sff-fn29) light curves are by Boyle, Bouma and Mann (2026), distributed under CC BY 4.0. [TGLC](https://archive.stsci.edu/hlsp/tglc) and [TESSCut](https://mast.stsci.edu/tesscut/) provide the other science products. See [STATUS.md](STATUS.md) for campaign caveats and links.

## Paths in the archived records

Unsigned identifier receipts use the token `{ARCHIVE_ROOT}` for the directory containing the earlier survey’s reference tables. The original split and forecast digests bind 12 files containing the initial workstation path. These files remain byte-for-byte unchanged. This package therefore still contains identifying path information. Keep it private. The selected trial replay uses the packaged records and public archive URLs.
