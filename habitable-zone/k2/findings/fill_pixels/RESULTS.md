# C5 pixel localization of EPIC 211407372

The BKJD 2365.2214 dimming **passed all ten predefined eligibility checks** in the [C5-only image protocol](../../design/fill_pixels/PROTOCOL.md). It remains a single discovery event with no independent period or confirmation. Two known planets around a different star provided positive controls. The pixel observations share the discovery exposures, and no C18 data entered this result.

| Diagnostic | Result |
|---|---|
| K2-117 b and c stacks | 23.64 over 50 events and 12.82 over 11 events |
| Target response | 1,756 ± 280 ppm, score 6.28 |
| Measured stellar template | Score 6.43 |
| Event coverage | 0.870 under the integrated profile |
| Single-cadence deletions | 5.08–6.31 for the five non-negligible template samples |
| Four aperture depths | 2,059 ± 273, 2,317 ± 208, 2,157 ± 384, 2,183 ± 238 ppm |
| Raw displacement | (+0.01236, +0.03889) detector pixel |
| Median injection bias | (+0.00133, +0.00733) detector pixel |
| Bias-corrected position | (+0.01103, +0.03156) detector pixel |
| Empirical 95th-percentile radius | 0.972 pixel, close to the 1-pixel limit |
| Post-thruster comparisons | 125 blocks on both signs, one larger signed response |
| Recovery of 2,200 ppm stellar injections | 96.0 percent scored at least 4 |
| Recovery of 0.75-pixel offsets | 93.2 percent within 0.45 pixel |

The one stronger post-thruster case was a **brightening** at cadence 110000, BKJD 2356.6401, with sign-reversed score 9.97. Since opposite signs and shared windows are correlated, the descriptive rank 2/251 is not a population false-alarm probability. The control positions and comparison waveforms are preserved in the [null trials](null.csv), [on-star injections](injected.csv), and [displaced injections](displaced.csv.gz).

The stellar position is preferred over the two Gaia neighbors about 20.8 arcsec away by squared-score differences 39.43 and 38.43 under the primary model. A cubic roll model gives only 6.32 and 3.19. Forty percent covariance shrinkage reduces the second preference to 11.89. All [neighbor fits](neighbors.csv) remain available. The observed corrected offset of 0.033 pixel is a point estimate, much smaller than the calibration scatter. No tight exclusion of unresolved stars follows.

The six model scores range from 2.51 to 9.86, with the cubic variant lowest and the unshrunk covariance highest. Five variants pass the predefined score and offset cuts. The large span and one hard calibration boundary warrant caution even though the fixed conjunction passes. The fitted difference and residual covariance are in [image.csv](image.csv) and [cov.csv.gz](cov.csv.gz). See [the formal verdict](verdict.json) and [all variants](models.csv).

## Replay

The signed four-product receipts are indexed in [sources.json](sources.json). The raw observations remain out of version control. At the K2 project root, after reading the protocol, run the following.

```sh
R=58327e011fc7b98fd97ad71ddee6628fba1b839fd08df4d4a18352f7f5755d24
python fill_pixels_access.py "$R" --check
python fill_pixels_access.py "$R" --restore
python fill_pixels_access.py "$R" --offline
python fill_pixels_run.py "$R"
```

The release did not authorize any further exposures. An untouched return would require a separately verified forecast that accounts for the broad period ambiguity and trials across the campaign.
