# Kepler companion-field search

**No dimming passed the discovery filters.** All 44 protected Kepler quarters, all target pixels and all external measurements remain unopened by this experiment. This is a reproducible negative search, with no claim that a planet was found or that none exists.

The roster includes Kepler-249, 737, 303, 395, 156, 533 and 866. Each has an imaged neighbor. Four additional known transiting systems were controls only. The team signed the observing split and procedures before this replay, which reused 143 earlier discovery files. The allocation digest is 2f2e1c8cb39ac5d2af20332b37908229ea8f0f6a8ea9042b7bade87c559b7061. The independent release corresponds to d135baafbe369977c327ed31ca69f6294744cc39 at 09:58:23 UTC on 14 December 2026. All 60,874,560 public FITS bytes matched the original file digests and yielded 465,233 accepted cadences.

## Findings

The full search retained 320 distinct trial clocks across both signs. Seven dimmings and 18 brightenings entered the stress tests. Two brightenings passed them. Neither is a planetary transit. The nearest dimming misses were Kepler-737 at 47.13543 days and Kepler-395 at 68.61310 days. Both failed the aperture consistency stress that removes each event's strongest supporting cadence. The latter also failed the same stress under PDC. The two timing amplitudes were 2.81 and 1.87 hours. These are empirical clocks with selection bias, no independent verification and no secure attribution to the primary. Every rejected clock and failing criterion is in rejected.csv.

Each published control was recovered at linear rank one. At the published ephemerides all twelve masked, confirmed planets in the seven science systems were detected above a nominal five standard errors on discovery visits. The table shows synthetic recoveries on discovery data only. Each cell has seven hosts. The same geometry was used at each of three radii per star. The two injected polarities share the same noise. The number of independent examples is small.

| Earth radii | Dimming recovered | Dimming passed all cuts | Brightening recovered | Brightening passed all cuts |
| --- | --- | --- | --- | --- |
| 1.3 | 4 | 4 | 4 | 4 |
| 1.6 | 5 | 4 | 6 | 4 |
| 2.3 | 7 | 7 | 7 | 7 |

For offset injections the resonant family recovered four additional cases per sign beyond the linear family. Removing the strongest-cadence stress would have rescued no injection. This diagnostic does not justify changing the discovery cuts. The negative search does not exclude rocky planets in the systems with poor power.

The exploratory timing check in anchor_test.py projects known-transit residuals on the derivative of a finite-cadence template. Each event's amplitude and local trend, and each anchor's constant and linear ephemeris offsets, are nuisance parameters. For 17 timing-variable proposals the fit tests an opposing sinusoidal phase on the known anchor. Flip residual signs by quarter and sum both tails, then apply a conservative 34-comparison factor across frequencies and flux types. The smallest adjusted tail was 0.191 for a brightening. All dimming values saturated at one. This is a correlated diagnostic on the discovery quarters. It gives neither an independent timing recovery nor a mass limit. Eccentricity, phase, waveform, sampling and the linearization can weaken this check. See [Deck and Agol 2016](https://doi.org/10.3847/0004-637X/821/2/96) for relevant degeneracies.

## Replay

From this directory, use CPython 3.12 with requirements.txt and a C99 compiler. The main replay runs offline. It operates on a fresh temporary copy, reproducing the numerical outputs byte for byte after gzip decompression. The integrity check uses the standard library alone.

```sh
python -BS reproduce.py integrity
python -B reproduce.py diagnostics
python -B reproduce.py full
```

The full replay builds the search kernel, searches the discovery and injected series, and repeats the filtering, diagnostic and calibration stages. Diagnostics starts from the supplied discovery and injection peaks. The raw archive URLs, UTC access records and hashes are retained in recovery.jsonl.gz and the per-target metadata in derived. The original split and all input hashes can be verified separately with `python -BS freeze.py`. The optional `python -B restore.py curves` independently redownloads only the already spent discovery light curves into memory and verifies each FITS digest. The separate `catalogs` action checks live web metadata and fails on upstream changes. It does not retrieve any uploaded attachments. The historical optical survey references, query receipts, known-planet masks, public community tag audit and summary of all 145 listed uploads are archived. Dynamic web pages may have changed. PLAN.md states the scope of earlier stellar, HZ, published anchor and priority checks. No public uniqueness claim follows.
