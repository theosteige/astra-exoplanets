# Offline reproduction

Use the CPython release in requirements.txt and a C compiler available as cc. These commands require no access to MAST, to any private service or to earlier scratch projects. All checks and computations use the signed products copied to this folder. Numerical products are byte-compared in the pinned environment and the replay of the test measurements accepts a relative floating tolerance of 1e−8.

```sh
python -BS freeze.py
python -BS test_lock.py
python -BS reproduce.py integrity
python -B reproduce.py tests
python -B reproduce.py compact
python -B reproduce.py full
```

The integrity mode checks both earlier commitments, header and calendar boundaries, directions, source measurements and products, discovery and verification times and the signed family. The tests mode also checks all archived discovery arrays against their original ordered sample hashes and remeasures all signed verification clocks and controls. The compact mode adds all ten primary two-sign discovery searches, twenty signed injections, discovery phase and alias diagnostics, joint timing grids, the forecast builder, all six known-planet fits, a broad period sweep for Kepler-986 b and synthetic scoring controls. The remaining five broad calibration sweep records are checked by hash and their known-planet ranks and fits checked again in compact mode. Full mode repeats those extra period sweeps, including the particularly slow 1.56–5.37 day range for Kepler-1179 b. Timings depend on the machine. A clean temporary directory carries every rerun and is discarded automatically. Signed input files stay unchanged. The archive omits compiled binaries.

Broader metadata and literature discovery queries used external parent snapshots. Their hashes and queries are recorded where available. Those sources, all raw ExoFOP pages and the external archive files are outside the offline reproduction. The metadata-only preflight can be verified from the archived receipts and geometry. To independently retrieve exactly the already-spent Kepler raw prefixes for audit, run `python -B check_sources.py --download-spent all` separately. This verifies HTTP ranges, headers, integrity and reduced samples. Never rerun the release or register commands inside an assembled record. Changes to external services, host catalogs or previous publication status do not alter the registered time forecasts. None of these procedures constitutes an independent astrophysical validation.
