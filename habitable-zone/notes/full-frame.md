# Full-frame extension · December 13, 2026

This extension uses the same TESS footprint model for the original search and an additional sample with only one two-minute visit. It includes projected S1–111 camera positions. Camera geometry predicts opportunities, and actual measurements may be missing, low quality or unavailable. A predicted pixel position can differ slightly from the recorded position. Two detectors at one crossing count as one epoch. The extended sample excludes camera overlaps and stars within four pixels of an edge at the estimated pointing.

* Two original discovery sectors stay in discovery. For these stars at least one additional FFI visit is reserved.
* In the original split sample every reserved two-minute sector stays sealed. The additional FFI visits add both discovery and test opportunities.
* For previously unused targets with a single two-minute sector, that entire sector is reserved and discovery uses other FFI visits. All extractions of one visit have the same role.

A missing reservation field in the first draft dropped the two-visit sample. The previous manifest is retained under provenance. This was fixed before FFI photometry retrieval. All 103,693 earlier target-sector roles are unchanged, with 24,382 additional assignments. The [current manifest](../survey/hybrid/split.json) includes the code and catalogue digests. TCE overlaps or any earlier access must be checked before claiming independence. The number of genuinely new test events can be zero.

Supply the intermediate index via PREV only to regenerate the sample. Use the committed split to retrieve discovery data without the prior index. The geometry is generated using tess-point and a proper-motion propagation from the Gaia epoch. The local selection run used the existing single-sector projections on its second pass. On a fresh run, src/footprint.py and src/hybrid_design.py regenerate the projections from the parent index. Loader commands run from the habitable-zone folder.

```sh
python src/hybrid_ffi.py 0 10 2
```

The public sources are [QLP](https://archive.stsci.edu/hlsp/qlp), [TGLC](https://archive.stsci.edu/hlsp/tglc) and [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc). Archive availability is assessed separately per sector and target. A failed or untried download has zero evidentiary weight.
