# Early public-record check for the repeated K2 sample

The [discovery roster](../../k2/design/deep/clear.csv) contains 109 stars. None has a matching planet, TOI or community TOI entry in the indexed lists. This only screens the sample for known claims. It gives no statistical weight to any dip.

The [index search](catalogue.json) used 6,477 NASA planet rows, 8,183 NASA TOI rows, the equivalent ExoFOP TOI list, 5,139 community TOIs, 4,086 K2 rows and the cached external candidate and trigger lists. It checked the recorded aliases against the [H Company deposit](https://doi.org/10.5281/zenodo.24033274), [Exofinder](https://github.com/colindm/exofinder) and [Skydex](https://github.com/macrogrants/skydex). The sole repository match for the roster is the decimal part of 303.772152 in a table associated with a different sky position. Searching whole numeric tokens leaves some formatted identifiers, nested archives and figures unchecked.

The [target records](fop.json) include archive response hashes and file metadata. All 109 exact TIC lookups returned zero planet and TOI rows at NASA. All 109 [ExoFOP](https://exofop.ipac.caltech.edu/tess/) records matched their EPIC identifier. No community note, planet parameter set or active time series was listed. Two targets have spectroscopy records, EPIC 212068332 and EPIC 212697835. File metadata were present for 108 targets, with 484 entries in total. They include routine reductions, images and diagnostic plots. File contents that might disclose reserved campaigns were deliberately left closed. A candidate would require a second review after the independent test.

## Literature follow-up

The [discovery scan](../../k2/findings/deep/RESULTS.md) nominated no secure detection. For the three early leads, the arXiv identifier queries and the SciX full-text queries below returned no exact result. The checks used EPIC, TIC, Gaia and compact 2MASS names. A null index search cannot establish priority in unindexed or supplementary materials.

| EPIC | arXiv record | SciX record |
|---|---|---|
| 211401870 | [Abstract search](../../provenance/abstracts/epic211401870.json) | [Full text](../../provenance/scix/epic211401870_pre.json) |
| 212005981 | [Abstract search](../../provenance/abstracts/epic212005981.json) | [Full text](../../provenance/scix/epic212005981_pre.json) |
| 211735779 | [Abstract search](../../provenance/abstracts/epic211735779.json) | [Full text](../../provenance/scix/epic211735779_pre.json) |

[Search code](../../src/candidate_catalog.py) uses the modes `deep bytes` and `deep summary`. It checks local input digests before reading the survey caches. The per-target fetcher is [public_records.py](../../src/public_records.py). Archive snapshots can change. The commit preserves the evidence for this run.
