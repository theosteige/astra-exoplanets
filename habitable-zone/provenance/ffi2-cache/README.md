# FFI2 only — read-only recovery audit

No files were transferred or removed. No archive photometry was requested during this audit. All paths in the two candidate manifests are relative to the original survey directory. Only the **derived** per-star NPZ files under `discovery/` are in scope. All other files stay in place, including every metadata JSON, discovery pixel cutout, duplicate, detector basis, control result, timing model, prior result, prediction, reserve, checksum and source-recovery record. The earlier FFI survey is separate.

| Classification | Derived NPZ files | Logical bytes | Allocated bytes here | Recorded public inputs |
| --- | ---: | ---: | ---: | ---: |
| No additional reference use | 372 | 33,581,035 | 34,304,000 | 1,086 |
| Reference use in unsealed diagnostics only | 4,490 | 731,087,874 | 740,253,696 | 18,555 |
| Both possible offload groups | 4,862 | 764,668,909 | 774,557,696 | 19,641 |
| Protected and retained | 1,923 | 405,222,694 | 409,247,744 | 10,563 |

[Counts and hashes](counts.json) record the source digests. The [full inventory](all.csv.gz) lists every file, size, SHA-256, digest of its companion JSON, repacked digest, overlapping protection reasons and auxiliary uses. The [public input ledger](inputs.csv.gz) gives the full URL, byte count, SHA-256 and visit identity for all 19,641 inputs in the two potential offload groups. Their total source size is 1,924,044,480 bytes. Allocated sizes use the local filesystem’s block counts and are only an estimate of space recoverable after movement.

The lower-risk list is [unreferenced.sha256](unreferenced.sha256). The separate [unsealed_reference.sha256](unsealed_reference.sha256) identifies source arrays used to construct unsealed detector controls or reference bases. Retaining the precomputed bases allows the selected trials to replay without these arrays. Recreating all exploratory diagnostics would require restoring any archived arrays first. The [protected set](keep.csv.gz) includes every directly signed target or control, every source in a basis directly used for a sealed trial, all priority and targeted diagnostic directions, injection controls, cutout directions and all skipped or incomplete products. Counts of reasons overlap.

## Verification and recovery

[The offline check](repack_check.py) matched each of 6,785 source and metadata digests to the campaign ledger, checked its role and sector, loaded its existing derived arrays and reserialized them in their original order. All 6,785 recompressed byte streams matched the recorded SHA-256. [The classification](inventory.py) then verified the bindings to every signed file in the original workspace. Those generation scripts are evidence of how this inventory was made and need the original local workspace. They are not needed for verifying a copy.

Before relying on an offloaded copy, keep the directory layout, use a separate destination and verify all staged bytes there. The following read-only verifier takes a root containing a `discovery` subdirectory. Run from the original survey directory, setting `ROOT_TO_VERIFY` to that root. The original local tree passed both checks, as recorded in [verified.log](verified.log).

```sh
python3 offload/verify.py "$ROOT_TO_VERIFY" unreferenced
python3 offload/verify.py "$ROOT_TO_VERIFY" unsealed_reference
```

[reconstruct.py](reconstruct.py) accepts an individual Gaia identifier in either potential offload group and a local directory containing its original FITS files named by the public input SHA-256 followed by `.fits`. It has no network operations and writes nothing by default. It requires the exact original file digests, target identity, detector and row counts and verifies the reconstructed NPZ bytes. An optional `--output` accepts a new staging file outside the original discovery folder. The tested compression environment was Python 3.12.13, NumPy 2.5.5 and zlib 1.2.12 with Astropy 8.0.3. [Synthetic tests](selftest.log) confirmed that both FITS parsers return the same arrays as the original campaign code and reject mismatched detector, row count, digest and role.

The local repack checks and synthetic FITS tests do not establish that the remote products remain available or immutable. The original archive **was not refetched** for this audit. If a byte-identical copy cannot be verified, preserve the local source. Nothing in this inventory authorizes deletion.

## Path correction

[The receipt map](receipt_paths.csv) documents 165 path references in 55 unsigned records changed to `{ARCHIVE_ROOT}` in the portable copy. The corresponding 55 hashes in its derivative catalog ledger, its path warning and its external checksum manifest were updated. The remaining 40 path references in 12 sealed records were left unchanged. The split seals `geography.py` and `metadata/geometry.json`. Each forecast also seals `geography.py` and its own `local_text.json` record. TIC 71274837 also binds `local_extra.json`. The complete binding list and both old and new SHA-256s are in the map. Keep the package private. [The one-time migration](normalize_receipts.py) refuses to run against the revised manifest and is retained for provenance only.

The revised portable manifest has SHA-256 `fbe56e32799c2b4985f8cf8b6ac0c7591d1f054df4a441613e74d2c524f89799`. All 599 distinct signed inputs present in the package kept their bytes. Offline audits verified the split, 6,785 directions, 30,204 products, 84 missing assignments, all nine tests, and all previous independent public replay receipts.
