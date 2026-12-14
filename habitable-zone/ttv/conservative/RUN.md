# Verification and reproduction

Use Python with assertions enabled. The integrity checks read the files in their own directory, so this directory can be relocated. The static verifier, geometry verifier and field catalog check use only the standard library.

```sh
python -BS freeze.py
python -BS spatial_verifier.py
python -BS fieldpack.py
```

[The allocation](allocation.json) lists every discovery dependency by its byte hash. It authorizes only the original training visits in [the role table](roles.csv.gz) after independent verification. The role table also lists archive keys for pixels and reserved dates as exclusions. [The geometry verifier](spatial_verifier.py) checks the compact copies against both earlier structural commitments and the storage-only amendment. The five larger astrometric scene tables are losslessly stored in [the field archive](fieldpack.zip). To inspect them, use `python -BS fieldpack.py unpack EMPTY_DIRECTORY`. The [catalog archive](catalogs.zip) contains the public catalog subsets, product-name listings and Gaia catalog receipts, with individual source hashes. The [community archive index](prior_sources.json) preserves the retrieval and status for both raw ExoFOP target representations. Those two large pages per star have hashes and derived checks only in the compact release.

## Numerical sequence

The numerical modules require Python 3.11 or later, NumPy, SciPy, Astropy, requests and a C99 compiler named `cc`. Run with one worker and one numerical thread. Use the Python interpreter recorded in the environment summary when available. The following commands describe the original sequence in a clean copy with the two role releases checked independently. Guarded acquisition requires the corresponding original authorizations. A final offline replay uses only the compact series in the preserved package, with no need for a live archive.

```sh
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -B verify_inputs.py
python -B scan.py search
python -B scan.py inject
python -B scan.py swap
python -B evidence.py
python -B checkpoint.py
python -B diagnostic.py
python -B recovery.py
python -B phase_uncertainty.py
python -B adaptive.py
```

The [discovery acquisition](discovery.py) precedes this sequence and requires the exact previously checked discovery commit as its `--release` argument. It refuses any row outside the train role or with a different original SHA-256. An earlier cache representing any excluded exposure may not be opened, even to filter out that exposure. The separate [catalog alias comparison](frequency_audit.py) takes the original survey workspace root as an argument and checks the static catalog digests before using ephemerides. Preserve that output as a catalog comparison. It is independent of the numerical score and requires no photometry. No claim of complete alias rejection follows from the absence of a match.

## Separate reservation

There is no test acquisition under the discovery release. Conditional only on genuine discovery survivors, prepare the exact prediction files, discovery-noise rehearsals and decision record. Run `registration.py`, `rehearsal.py`, `split_rehearsal.py` and the separate forecast commitment. The resulting pre-observation [lock verifier](test_lock.py) checks the entire selected family, including duplicate clocks and three retrospective controls. The prediction release is a second explicit, independently verified commitment. `reserve.py check` has no archive effects. No request for an additional science exposure, a past control copy or a detector mask follows from a diagnostic pass alone.

Each initial file acquisition is once only. Archive failures, storage interruptions, exclusion decisions and all earlier signed outcomes must be preserved. Each stored test is usable for one prospective observation, with identical replays permitted for reproducibility. Reanalyzing that same test under a changed decision rule would be exploratory.
