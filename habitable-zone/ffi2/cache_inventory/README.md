# Optional regeneration of earlier TGLC discovery photometry

This inventory is read-only. Its creation did not change any earlier light curves. The first 3,680 paired files were checked against all four original catalogs of NPZ and JSON digests. Every public sector product is identified in public.csv.gz. All 19 prospective clocks, held-out directions, all six controls, priority and neighbor records, plus sources used in both surveys' detector reference banks have role `preserve` in train.csv.gz. Roles overlap. Only the 1,223 rows labeled `past_extraction` are eligible for optional later cache management, and only their NPZ files. Leave every JSON file, inventory, receipt, reference curve, calibration, prediction, and test file in place. The index reports allocated disk blocks, which need not equal reclaimable bytes.

For an individual sampled source, run the following from the ffi2 directory using the same scientific Python environment as the reduction.

```sh
"$PY" cache_index.py 4895292127847885312
"$PY" cache_index.py 5478221616295204096
```

With no destination these reconstruct the exact extraction in memory. To restore a missing original NPZ, add `../ffi/train` as the second argument. The script refuses to overwrite an existing file. It checks the stored index digest, original metadata digest, every public FITS digest and final NPZ digest. Re-running the no-argument index creation requires the entire original cache. Use the saved index after any space recovery.

The two archived recovery receipts demonstrate exact live regeneration of 2 and 22 visits. The other URLs are indexed by original content hash and could experience outages or revisions. The receipts do not establish that all files remain online.

## Reclamation and standalone restore

Following the indexing step, the 1,223 old discovery-only NPZ cache entries were released. The file reclaimed.json lists every released ID. Audit records confirm all original digests prior to release, all 2,457 retained NPZ digests afterward, and all 3,680 unchanged JSON sidecars. The dated check is in reclaim.log. The initial steps above apply when working from the original research directory.

For a fresh environment install Python, NumPy, Astropy and requests. The standalone command below can be run from this directory without the older research tree or sidecars. Omit the optional destination directory to verify in memory. Never supply a destination containing that source's original file.

```sh
python3 restore.py 4895292127847885312 ./example-restore
```

Use the original NumPy and zlib versions from versions.txt if byte-identical compression is important. The standalone round-trip results are in public_replay.txt.
