# Stress checks on the selected clocks

These are exploratory checks after the first search on the same approved discovery campaign. None represents an independent epoch or establishes novelty or planetary status. The [original ranking](SEARCH.md) is unchanged.

The [consistency table](sensitivity.csv) and [individual events](variant_events.csv) cover all 256 leading clocks across both signs. The fit estimates a straight line or quadratic on clipped off-event wings. It propagates the fitted baseline uncertainty into the covariance of the core. FCOR additionally requires zero flags in one variant, then removes cadences close to a reset or gap in a second variant. The narrow linear fit uses a shorter baseline. Opposite and third-period checks evaluate only the extra windows at fixed timing.

For description after examining these diagnostics, require each of eight scores above four. These are the basic, narrow and quadratic measurements from each reduction plus both FCOR flag variants. In the two basic fits require above 2.25 after dropping the strongest event, no single core sample contributing 65% of the fitted signal, and each event's reduced residual chi square below three. The signed order below illustrates that even three brightenings pass all these checks ahead of every eligible dimming.

| EPIC | Sign | Rank score | Period (d) | Radius proxy | Flux proxy | FCOR | SFF | Buffer | Timing SD (h) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 211396420 | rise | 5.510 | 30.755 | 1.581 | 0.813 | 7.460 | 6.831 | 7.718 | 5.951 |
| 211993081 | rise | 5.088 | 34.275 | 1.324 | 0.856 | 6.488 | 4.809 | 6.463 | 4.214 |
| 212605484 | rise | 4.591 | 24.791 | 2.208 | 0.726 | 5.463 | 5.676 | 5.032 | 5.267 |
| 211894013 | dip | 4.477 | 24.106 | 1.613 | 1.276 | 5.032 | 4.259 | 4.942 | 7.337 |
| 211597295 | dip | 4.365 | 29.450 | 1.089 | 0.961 | 5.840 | 4.727 | 4.957 | 7.545 |
| 212694315 | dip | 4.346 | 36.504 | 1.288 | 0.728 | 4.989 | 4.661 | 4.300 | 6.612 |
| 212664696 | dip | 4.313 | 29.239 | 2.614 | 0.400 | 5.017 | 4.234 | 5.112 | 3.999 |
| 212583529 | dip | 4.267 | 35.675 | 1.656 | 0.262 | 4.755 | 4.192 | 4.962 | 4.753 |

The radius and flux proxies use Earth units under the on-target transit hypothesis, extended to the amplitudes of brightenings only to apply the same gate. The projected timing standard deviation evaluates the linearized period and epoch near the nominal midpoint of the later campaign. It assumes fixed transit shape, depth, white noise and no period changes. Even these optimistic uncertainties reach several hours. A useful future test would require a full discovery-only timing distribution, off-phase and injection calibration, public novelty review and a separately timestamped registration. No later measurements were used or released.

Run the following in the K2 directory with the externally verified split digest in `DIGEST`.

```sh
python restore_singlefold.py "$DIGEST"
python singlefold_search.py "$DIGEST"
python summarize_singlefold.py "$DIGEST"
python challenge_singlefold.py "$DIGEST"
```

For an empty cache only, restore the designated public discovery products with `python restore_singlefold.py "$DIGEST" --restore`. The verification command without that option has been exercised on all 643 local receipts. The optional cold download requires access to MAST.
