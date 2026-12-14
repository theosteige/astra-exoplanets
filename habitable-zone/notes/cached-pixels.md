# Restoring cached pixel files

The original K2 and TESS prediction records stay unchanged. Two sets of previously downloaded TESSCut files in the working cache can be stored as losslessly compressed Zstandard streams. The paired JSON records contain the original hashes. Both tools use the retained release records, verify each file and check the SHA-256 of the decompressed bytes before replacing an uncompressed local copy. The compressed files are a local storage option and are not included in this repository.

| Command module | Files | Original bytes | Packed bytes |
|---|---:|---:|---:|
| [revisit_pack.py](../src/revisit_pack.py) | 111 | 5,031,339,840 | 1,721,852,346 |
| [mixed_pack.py](../src/mixed_pack.py) | 42 | 1,651,282,560 | 575,500,057 |

Run with Python assertions enabled in the original cache root and the Zstandard command-line tool on the path. For example, to check and temporarily restore one sector of an existing cache, run the following commands.

```sh
python -B src/mixed_pack.py audit
python -B src/mixed_pack.py unpack 71012641 106
python -B src/mixed_pack.py pack 71012641 106
```

Omit the sector number to process the whole star. Omit both arguments for the entire set. The original photometry programs require the uncompressed file for an offline replay. Packing never changes a registration, a prediction, or a flux value. A clean installation must first retrieve original data using the matching registered plan.

## Discovery-only cache from the chronological TESS revisit and early FFI passes

The revisit source index retains the public URLs, source hashes, and reduced-array digests. The reproducible exploratory copies for 2,431 stars outside the release were retired after verifying independent restoration on TIC 72882364 and TIC 406344319. Rebuild with `python -B src/revisit_receipts.py restore TIC` from the working root. The reserved-test products and controls are separate.

The early TGLC index in `frontier/training.jsonl.gz` retains the original per-star download receipts for the 13,762 reconstructible cache entries removed after both scans. SHA-256 is `ef52aa2649a5746b7eb830a91f2da23eba25f185b29f6b67da9f902e73890a00`. Every NPZ digest was verified before eviction. Two passes each downloaded and identically rebuilt the first, middle and last indexed entries (Gaia 1504004917501461376, 4558808034644633216 and 3117016306839147520). Rebuild one or several with `python -B src/discovery_tglc_receipts.py restore GAIA_ID [GAIA_ID ...]`. Reconstruction verifies both original FITS and exact NPZ bytes, skips originally unavailable visits and forbids sectors later than 55. The first 820 ranks, controls, refined directions, selected stars and all late TESS cutouts were retained separately. A new archive revision can break exact reconstruction and is an error.

The initial hybrid survey has a separate early-only receipt index at `survey/hybrid/early_receipts.jsonl.gz` (SHA-256 `3d8dcb807e214592905bb287b1210c590d0a40102a87c8f9fab2eeda291b5734`). Its 2,091 entries cover unpromoted discovery products after excluding test subjects and controls. `python -B src/hybrid_receipts.py restore TIC [TIC ...]` refetches only the exact recorded discovery URLs that succeeded, subject to the original allocation and source and NPZ hash checks. An independent test before eviction recovered TIC 102887145 (TESS-SPOC), 100594051 (QLP), and 12421571 (TGLC) byte for byte. Preserve the index. The original split, failed requests, selection results and all test products remain separate.
## Additional lossless storage for the 153 TESSCut files

The working cache now uses [pixel_shuffle.py](../src/pixel_shuffle.py) on both sets above. The 153 archived streams shrank from 2,297,352,403 to 1,559,750,410 bytes. All 153 uncompressed SHA-256 digests matched after decoding. Differences operate on integer bit patterns, including nonfinite data. FITS headers, unused padding and other columns are preserved. This option applies to local cache recovery only.

When a file ends in `.fits.shuffle`, restore its ordinary compressed stream before invoking the original unpack command. The SHA-256 binds the original FITS bytes. The intermediate Zstandard stream can differ by a few bytes between compressors. Both of these full round trips passed from the working root.

```sh
python -B src/pixel_shuffle.py audit
python -B src/pixel_shuffle.py restore 270682916 34
python -B src/revisit_pack.py audit 270682916 34
python -B src/revisit_pack.py unpack 270682916 34
python -B src/revisit_pack.py pack 270682916 34
python -B src/pixel_shuffle.py pack 270682916 34
python -B src/pixel_shuffle.py restore 423840582 103
python -B src/mixed_pack.py audit 423840582 103
python -B src/mixed_pack.py unpack 423840582 103
python -B src/mixed_pack.py pack 423840582 103
python -B src/pixel_shuffle.py pack 423840582 103
```

An unfiltered audit using the first compression programs expects the entire corresponding set restored first. The shuffle audit runs with the uncompressed FITS files packed away.
