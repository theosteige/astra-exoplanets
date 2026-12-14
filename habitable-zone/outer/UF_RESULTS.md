# Faint-star TGLC search outcome

**No eligible new dimming. The full real-data control check failed.** Sectors reserved for confirmation remain unopened for all ten stars.

The external verifier confirmed the allocation and 113 dependent files at private remote revision aa2c00d7d53c816ebbb2e5ddf02a31368ae96b08 by 07:41:07 UTC on 14 December 2026. The allocation SHA-256 is `14606bb6e5d5ed74108b673a33a63f9829b739312efa6fc2ad39d4e170fea913`. All 20 new TGLC discovery products and six historical control products were obtained, all within the signed scope.

## Controls and sensitivity

The known planet TOI-4336 A b scored 11.74 in aperture flux and 5.32 in PSF flux at the published ephemeris across three supported events. Its blind match reached 11.90. LP 890-9 c was unavailable under the complete-visit rule because the calibrated PSF series in sector 32 contained zero finite values among 3,600 records. The archival file and all measurements in the other three authorized sectors were preserved. A separate retrospective check on the three usable sectors gave seven windows, z=3.87 in aperture and z=1.55 in PSF. This diagnostic leaves the formal calibration failure in place.

A low-noise synthetic example at 1.6 Earth radii was the strongest period match and reversing its sign reproduced all signed scores. Performance was worse on the actual faint stars. None of the 60 fixed-phase injections across their measured baselines passed the full set of cuts. In the two rows below, scores are aperture medians from dimming or brightening injections as indicated.

| Injected Earth radii | Each sign | Dip score | Brightening score |
|---:|---:|---:|---:|
| 1.60 | 10 | 2.51 | 1.90 |
| 2.35 | 20 | 4.50 | 4.62 |

Even before opening the light curves, the final ten directions were projected to yield an expected count of only 0.040 at 2.5 Earth radii or 0.0084 at 2.3 Earth radii, assuming one planet of that radius per star with isotropic orientation and log-uniform habitable-zone periods. The observed sensitivity provides little basis for constraining the planet frequency.

## Observed trial results

There were 2,592,440 trial pairs with chosen peaks and explicit integer assignments, 239,313,934,076 possible combinations in the deliberately overcounted two-sign grid, and 1,211 retained rows. Several rows necessarily share the same measurements. Even setting aside the control failure, none of the dimmings passed the full screening criteria. The strongest one at TIC 411236885 scored 7.866 at 18.087 days. Its PSF score was only 1.830. That fluctuation failed the leave-one-out, parity, PSF, channel-agreement and size checks, with a radius proxy of 3.38 Earth radii. The strongest brightening scored 10.642, and a brightening consistent with the size cutoff scored 8.412. Such tails caution against interpreting the analytical Gaussian screen as a false-alarm probability. There are no promotions and no transit forecasts for reserve sectors.

## Replay

The receipt check uses only local projected records. The public replay downloads the 26 previously authorized files into temporary storage, matches each original file and each extracted field by SHA-256, repeats the discovery analysis and checks the six registered outputs plus the distinct post hoc control diagnostic. It needs Python, NumPy, Astropy, SciPy and requests. Run it from the package directory.

```sh
python -B uf_replay.py --receipts
python -B uf_replay.py --public
```

The public replay was run successfully. Local cached arrays can also be used by omitting both switches when available. The portable package excludes those arrays. Rebuilding the original population screen requires the referenced prior catalogue and guard inventories beyond this release. The retained observation receipts and calibration summaries suffice for the discovery replay. The survey cannot demonstrate an absence of temperate planets.
