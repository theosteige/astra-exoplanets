# Replay instructions

Use CPython 3.12 with the packages in [requirements.txt](requirements.txt) and a C99 compiler available as `cc`. The calculations used a single numerical thread. Keep assertions enabled. A full replay needs a writable temporary directory. All experiment files can remain read-only.

The following checks require no network.

```sh
python -BS freeze.py
python -BS test_lock.py
python -B reproduce.py integrity
python -B reproduce.py test
python -B reproduce.py full
```

The first two commands independently validate discovery and test allocations with the standard library. Integrity checks the portable file manifest and its source history. The test mode reconstructs all 18 clocks from 42 new and 15 retrospective whole-quarter entries, reproducing the scores and every phase draw. Full mode starts in a fresh temporary copy, rebuilds the search grids from all 413 archived discovery visits, then re-runs the injections, sign controls, manual diagnostic algorithms, both D timing forecasts, synthetic power tests and all held-out scores. The intermediate `diagnostics` mode uses the preserved discovery peaks and skips the long discovery searches and rehearsal simulations. The checks require byte agreement for fixed artifacts or identical decompressed values when a lossless container changes. Use the recorded versions for exact numerical comparisons.

[recovery.jsonl.gz](recovery.jsonl.gz) and [ledger.json.gz](ledger.json.gz) describe the original Kepler LC file digests and array products. The discovery arrays preserve source quantization. Science H receipts are under the respective KIC in `tests/science` and include original SHA-256, full FITS length, ETag, FITS checksums, valid row count, time of request, reduced-array digest and NPZ digest. The older control metadata is in [spent.json](spent.json), with before-open byte hashes in [spent_before.json](tests/spent_before.json). The rehearsal inputs all derive from the original discovery data.

For an optional independent public reconstruction of a subset of the historical discovery files, `python -B public_replay.py --first 1 --last 1 --workers 1` uses the original archive keys and checksums. Observe archive limits. Public reconstruction needs at least 11.5 GiB free because the original D script preserves its initial disk guard. The offline reproduction is sufficient to verify scientific outputs. No public download is needed to replay the independent test and the acquisition scripts should not be re-run over the recorded test.

## Verification erratum

The initial convenience command `reserve.py repeat` compared in-memory Python tuples for 118 planned event identifiers against lists decoded from the serialized JSON. The two Python container types compare unequal. The preliminary manifest, original wrappers and failure trace are preserved under `initial/`. The original registered analysis, acquisition and scoring code remains unchanged. The corrected offline wrapper calls the identical registered evaluate function and then checks that re-serialization produces the original score file byte for byte and that all phase arrays are identical. Run `python -B reproduce.py test` to perform that check. Only verification changed.
