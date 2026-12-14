# Two-campaign K2 discovery study

## Study design and audit

[Design](design/coherent/PROTOCOL.md) | [Frozen inputs](design/coherent/split.json) | [Eligible visits](design/coherent/products.csv) | [Diagnostic digests](findings/coherent/sha256.json)

This is another exploratory pass over the original Campaign 5 and 18 discovery observations. Campaign 16 was reserved for testing. Eight of the original 664 triple-campaign stars appear directly in the Campaign 16 or prior-work inventory. The [overlap check](design/coherent/checks.csv) treats a match within 105 arcsec or by identifier as a conflict for science. It keeps a separate external-overlap flag for reporting. The eligible science group has 300 stars. Sixty-seven have an external overlap and external use is forbidden for the entire group. The two extra stars with spent Campaign 16 checks are positive controls only.

The split with 79 input digests was created at 03:03:54.921 UTC on 14 December 2026, SHA-256 `00b9884c0bf4d488ccb1fcb1f78c91e6f0a55f142da01df6133db67493e829b3`. The offline run started at 03:04:04 UTC, and the private remote confirmed commit `f129a7845cc8d40e8bd05e8f1506f8bf7c1390ca` by 03:04:21 UTC. This sequence applies to a new algorithm on previously studied observations. No new visit was released. A separate confirmed forecast is required before any C16 test.

The [kernel](coherent.cpp) forms a continuous series of local, finite-exposure transit estimates. It folds all covered events in each of two campaigns on a coarse period grid. Each pair of local phase maxima yields a potential period through its elapsed time and integer cycle count. A finer phase search and [local checks](coherent_search.py) test the agreement of events and the impact of spacecraft pointing corrections. This differs from requiring individually significant events before considering a period. The primary series is a weighted mix of two reductions of the same photons. The later comparison between those reductions measures sensitivity only.

Development on four [synthetic paired visits](design/coherent/synthetic.csv) preceded the data replay. After a narrow baseline missed the weakest example, a wider baseline with weaker curvature fitting recovered all four under both signs. The real-data injections below are a separate sensitivity check. Neither experiment measures upstream attenuation in EVEREST or K2SFF.

## Reproduction

Run in the K2 directory using the project Python dependencies, a C++17 compiler and one CPU thread.

```sh
python coherent_replay.py
python coherent_replay.py --reproduce --supplement
```

The default command verifies digests and the 604 discovery campaign assignments. The second command allows the public archive readers to restore missing inputs listed in the manifest, recomputes in temporary storage and compares all numerical tables. With a populated input cache, use `--offline` instead of `--reproduce` to block networking. Omit `--supplement` to rerun only the registered search. The replay must be run with Python assertions enabled. Public catalog and forum lookups are retained by digest and can change independently of the K2 measurements.

Time is BKJD, BJD TDB minus 2454833. Periods and durations are in days. Depth and its error are in ppm. The sign is +1 for dimming and −1 for brightening. All local z values are conditional on the selected phase, period, template width, continuum and quality mask. They are inappropriate as a probability of planetary origin.

## Discovery results

The grid yielded 23,846 trial records. Of the [3,835 clocks receiving local checks](findings/coherent/tests.csv.gz), 35 dimming clocks on 30 stars passed, as did 157 brightening clocks on 74 stars. Retaining one passing clock per sign, host and event-count group yielded [30 dimming and 86 brightening records](findings/coherent/leaders.csv). The abundance of brightenings argues for caution. Stellar flares, imperfect pointing corrections and selection can produce strong coincidences. The two signs need not share a common false-alarm distribution.

All three [published signals](findings/coherent/controls.csv) in K2-343 and K2-124 passed their dimming matching rule. Both K2-343 periods also produced brightening matches near a transit under the loose one-duration timing rule. Requiring both anchor offsets to be within 0.25 duration in the [additional diagnostic](findings/coherent/catalog_offsets.csv) retained all three dimming recoveries and zero brightening recoveries. Of 25 [injected dimming clocks](findings/coherent/injections.csv), the new method recovered 21 and the earlier peak-pair method recovered 13. Brightening recoveries were 11 and 9 respectively. These are selected-template recovery rates before the survey's full disposition steps. The sign difference, small sample and imperfect multiplicity control preclude a population-level yield estimate.

## Follow-up selection

The post-selection [stress table](findings/coherent/stress.csv) includes alternate quality cuts, continuum models and sign tests. The [anchor checks](findings/coherent/anchor_aliases.csv) fit integer aliases of the strongest selected pairs. The [repository](findings/coherent/repository_ids.json), [discussion](findings/coherent/discussions.json) and [forum](findings/coherent/forum_links.json) searches were initial identifier checks. They cannot exclude reports under other identifiers, unpublished signals or archives outside the search. Any candidate-specific prior work must be assessed separately.

The leading dimming clock on EPIC 211718187 has four main windows over 26 cycles at 43.87805 days. A half-period clock at 21.93902 days adds two discovery windows. One has a strong brightening. In the other, estimates depend on the reduction after a pointing correction. This is an exploratory signal with a serious period ambiguity and a previously reported shorter-period candidate on the same star. Both proposed periods require explicit tests before assigning an orbit or habitable-zone status. We did not open Campaign 16 for this survey.
