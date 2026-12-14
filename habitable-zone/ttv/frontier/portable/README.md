# Kepler independent-quarter replay

Read [the results](STATUS.md), [the pre-observation allocation](PLAN.md) and [the fixed test rule](PROTOCOL.md). All six tests failed to recover the proposed dimmings. The archive includes the observation split, source digests, search outputs, signed forecasts, six sets of reduced discovery arrays and all 28 released test products. It contains no still-hidden reserve photometry.

## Repeat the analysis

Use Python 3.12 with [these dependencies](requirements.txt). Python 3.12.13 on Apple silicon was used for this run. Run commands from the directory containing this file. Write any logs elsewhere so the tree continues to match its manifest.

```sh
python3 -m pip install -r requirements.txt
python3 -B reproduce.py --audit
python3 -B reproduce.py --exact
```

The default replay blocks network use, checks the full SHA-256 manifest, allocation, timestamps, separate signed sources, seven positive-control ranks, injected-signal reports and aggregate outcomes. It extracts the released arrays to a temporary directory, recomputes each posterior grid, ephemeris, synthetic sign check, discovery calibration, stellar variability and neighbor stress check, then repeats each independent score from the fixed prediction. Use `--audit` to skip numerical re-execution. With `--exact`, numerical outputs must match exactly, apart from gzip wrappers. Omit it for small floating-point differences on other systems. The scripts require assertions enabled.

The following two alternatives also rerun both searches over the original 220 stars, their follow-up profiles and the same 36 signed injection trials in both passes. A C compiler is needed. The first uses an existing complete directory of derived discovery products. The second streams about 1.03 GB of original public data from [MAST](https://archive.stsci.edu/missions/kepler/). It verifies every raw file digest before fitting anything and never requests a test file. Neither option writes to the original data directory. Temporary products are disposed of on exit. To choose a scratch disk append `--scratch DIR`. The original acquisition code requires more than 13.4 GiB free during a network rebuild.

```sh
python3 -B reproduce.py --full --disk /path/to/derived --exact
python3 -B reproduce.py --full --fetch --exact
```

The [release verifier](reproduce.py) is the entry point. The immutable acquisition and scoring modules retain the original registration machinery for audit. Do not execute a new registration or release. A candidate in the calibration folder with the label “recovered for follow-up” is a measurement on discovery data only. Only the [test results](outcomes.csv) address independent recovery.

## Scope and provenance

The portable replay starts from the original selected stars and exposure assignments. Selection scripts are preserved as provenance. Rebuilding upstream matching against all earlier projects requires their external catalogs and guards, identified by hashes in [sources.json](sources.json) and [guards.json](guards.json). The original community-page bodies and public source repositories are excluded. [inspect_prior.py](inspect_prior.py) accepts the exact original ExoFOP cache via `--artifacts`. The [query summaries](community.json) and per-target receipt files remain available. The default offline audit verifies their links to the signed body hashes. It cannot independently retrieve a historical web snapshot or prove a private repository's remote timestamp.

| Stage | Independent private commit | Verified by UTC, 14 December 2026 |
|---|---|---|
| Allocation | `6a847fef299b9f3b6730e4581b9831d49dc6750e` | 02:42:07 |
| Discovery receipts | `f7128d63623e48af295305b70331fdfa07a3ade4` | Before first forecast |
| KIC 3545104 and 9666798 | `d161fe127bc1d521520a85a5975fe9ee46e284e4` | 03:00:54 |
| KIC 4471819 and 12201933 | `41c2b64d7e0f6c8d5b1b492f53bb7fce049d855b` | 03:04:00 |
| KIC 5693289 and 8191404 | `1e55cac9838f035add1756c27a23fa2fd2c29e2f` | 03:08:49 |

Each lock references 40 input files plus four forecast products. The lock digest and the recorded start time for each test appear in [outcomes.csv](outcomes.csv). Individual request and receipt times are in the corresponding quarter metadata. [receipt_summary.json](receipt_summary.json) identifies the 2,442 individual discovery file digests. [discovery_results.jsonl.gz](discovery_results.jsonl.gz) stores 512 path and JSON-text pairs, covering both search runs and their injected-signal results. The signed subset also appears in individual files. The overall manifest excludes itself.
