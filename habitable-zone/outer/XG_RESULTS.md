# Search for additional transits in six nearby planetary systems

**No dimming qualified for an independent test.** All three previously observed controls were recovered. No new follow-up sector, pixel data, ground photometry or radial velocity entered the search. The null cannot exclude small planets, nontransiting planets or signals missed by the selected periods and observing windows.

## Evidence boundary

The [plan](XG_PLAN.md) and [discovery allocation](outerrv/allocation.json), SHA-256 `0008db3702d87fd44c8d9a1fca64d5b243d17c43baab729f19bbc3366f3112de`, were verified in private remote revision `7a5e6dc7ef0520eea45f82f36073f5b471a4542e` by 08:11:14 UTC on 14 December 2026 before acquisition. The 42 discovery sectors yielded 681,395 finite, quality-zero PDCSAP samples and 343,154 four-minute bins with complete data. The other 17 retrospective control products all matched their older FITS digests before scoring. All 23 reserved two-minute visits and 20 possible visits inferred from geometry remained sealed.

A [supplementary period list](outerrv/supplement/precheck.json) was recorded at 08:12:15 UTC after retrieval began and before scoring. The check was archived separately in revision `4bec240b33febd8690cef4f9d4c3b49192ab9adf` by 08:14:17 UTC. Its only purpose was to veto any further aliases before handing off a forecast. The primary screen ran unchanged. Of 261 retained extrema for GJ 687 and GJ 229, [five matched](outerrv/supplement/aliases.csv) twice the earlier GJ 687 b period under the adopted tolerances. None qualified in the original screen. The catalog audit in the plan is preliminary. No trial reached comprehensive period-specific prior-art or false-positive validation.

## Discovery results

| Host | Sectors | Median white scatter per hour, ppm | Peak dimming period, d | Lower of two z scores | Selected reasons for rejection |
|---|---:|---:|---:|---:|---|
| GJ 687 | 22 | 58 | 67.10521 | 6.973 | Bank score, multiplicity |
| GJ 317 | 4 | 166 | 96.67505 | 7.705 | Two-event threshold, SAP, auxiliary |
| Kapteyn | 4 | 51 | 45.77061 | 6.036 | Bank score, SAP, orbital spacing |
| GJ 229 | 3 | 40 | 111.80734 | 7.158 | Two-event threshold, SAP, auxiliary, spacing |
| GJ 463 | 5 | 145 | 86.55320 | 6.281 | Two-event threshold, SAP, duration |
| Wolf 1069 | 4 | 374 | 8.41177 | 6.070 | Bank score, secondary |

The search evaluated 3,516,403 signed templates. The pre-pruning bound was 449,802,240,456, or 820,639,459,080 when combined with the earlier five-host survey. Of 805 retained extrema, 400 were dimmings and 405 were brightenings. One brightening at 30.68001 d on GJ 317 passed all eligibility gates at z = 8.450. No dimming did. The table reports extrema before orbital-spacing and other vetoes, so some lie outside the final admissible ranges. The scatter estimate ignores time-correlated noise. The two photometric channels use the same photons. Their z scores cannot be added as independent evidence.

GJ 687 has nine measurable events at the quoted period. The local fit gives 173 ± 22 ppm in PDCSAP, but the strongest individual dip in sector 25 has opposite sign in SAP. A fit including centroid, sky and quadratic baseline terms returns 146 ppm with z = 5.34. The primary bank score is below 7.5, the Gaussian family bound saturates at 1, and the strongest eligible brightening has a higher score. This remains a rejected search maximum. Any subsequent investigation of existing data is retrospective.

## Recovery checks

| Planet | Fixed-phase PDCSAP z | Best blind match z | Rank among retained templates |
|---|---:|---:|---:|
| TOI-6478 b | 36.94 | 23.25 | 1 |
| TOI-6981 b | 18.92 | 14.15 | 1 |
| LHS 1140 b | 25.38 | 22.17 | 12 |

The [control table](outerrv/screen/controls.csv) tests timing and signal recovery. TOI-6478 b is too large for this survey and also shows auxiliary and odd/even flags under the local fit. Earlier report correction for IH_RESULTS.md — LHS 1140 b has blind z = 22.17 in both machine-readable control tables. The value 24.34 quoted there was its fixed-phase SAP score. The rank, recovery criterion and conclusions are unchanged.

For each sign and size, 20 of the 24 synthetic clocks chosen for good temporal coverage had at least three measurable events. Fixed-time local z ≥ 7.5 was reached by 14 of those 20 at one Earth radius, and all 20 at both 1.6 and 2.35 Earth radii. Dimmings and brightenings gave identical counts. These injections assume equal fractional depth in both channels. They omit geometry, the period search and vetoes and cannot be interpreted as completeness.

## Archived images

The [GJ 463 Robo-AO report](https://exofop.ipac.caltech.edu/tess/get_file.php?id=45467) identifies Gaia DR2 1584088431025057792 and reports no detected companion on 16 June 2016. The [contrast curve](https://exofop.ipac.caltech.edu/tess/get_file.php?id=38421) peaks at 6.016 mag at 1.529 arcsec. The [Wolf 1069 report](https://exofop.ipac.caltech.edu/tess/get_file.php?id=48174) for Gaia DR2 2188318517720321664 reports no detected companion in its field on 17 October 2016. Its [curve](https://exofop.ipac.caltech.edu/tess/get_file.php?id=42947) peaks at 4.687 mag at 1.688 arcsec. These observations cannot rule out unresolved companions. The [catalog neighbor list](outerrv/neighbors.csv.gz) includes a source about 23.3 arcsec from Wolf 1069 and just 0.26 mag fainter in G. The close-field report cannot clear this wider blend.

## Reproduction

The offline check verifies signed inputs and retained receipts. The public check downloads the registered 59 products and four public ExoFOP reports, verifies identities, timescale and hashes, and reproduces ten result files and the supplementary alias table. Raw measurements are omitted from the compact archive. Use the recorded Python scientific environment with NumPy, SciPy, Astropy and requests. A rebuild of the preliminary census would additionally require the historical catalog snapshots. Library or archive changes can prevent exact reproduction.

```sh
python -B xg_replay.py --receipts
python -B xg_replay.py --public
```
