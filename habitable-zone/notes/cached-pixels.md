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
