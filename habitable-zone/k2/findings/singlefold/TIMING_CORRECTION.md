# Correction and priority-check list

The approximate timing column in [the first diagnostic note](ROBUSTNESS.md) used nominal BKJD midpoints of 3405 for Campaign 17 and 3490 for Campaign 18. These estimates were too late. The [C17 grid](../../single588_test.py) and previously available [C18 control timestamps](../coherent/inventory.csv) place the centers near 3380 and 3444 respectively. Use [the recalculated table](corrected_scatter.csv) for all 256 diagnostic rows. The nearest cycle changes in 236 rows. The maximum relative change in estimated timing spread is 6.05 percent. The revised propagation uses the same information matrix, with no change to the discovery score, eligibility, event times, period or duration. No held-out measurement was used. This table is for planning only.

| EPIC | TIC | Gaia identifier | 2MASS | Discovery | Revised optimistic timing SD |
|---|---|---|---|---|---:|
| 211894013 | 178246688 | 662620102661084032 | J08314103+1838190 | C5 | 7.03 h |
| 211597295 | 21276947 | 609490360775971712 | J08384795+1430136 | C5 | 7.16 h |
| 212694315 | 2558005 | 3618970577828498048 | J13521709−0824026 | C6 | 6.37 h |

Times below are BKJD TDB. The rivals give the period and first fitted epoch of the next blind dip, next highest locally fitted dip and strongest locally ranked brightening. These are competitive choices in a discovery scan. They do not necessarily have a harmonic relation to the leading period.

| EPIC | Leading period (d) | Discovery events | Next blind dip | Next fitted dip | Leading fitted brightening |
|---|---:|---|---|---|---|
| 211894013 | 24.10626504 | 2318.993827, 2343.100092, 2367.206357 | 22.92786302 / 2307.469859 | 24.74630987 / 2307.875742 | 22.85280528 / 2324.076095 |
| 211597295 | 29.44992943 | 2322.002102, 2351.452031, 2380.901961 | 26.52648521 / 2307.498340 | 21.88892974 / 2307.479213 | 19.89023057 / 2314.519350 |
| 212694315 | 36.50392363 | 2389.913510, 2426.417434, 2462.921358 | 34.36322999 / 2394.203439 | 34.36322999 / 2394.203439 | 23.26300364 / 2389.730619 |

The three clocks are weak. In particular, a brightening outranks the selected EPIC 211597295 dimming in the local fit. The two C5 series also contain competitive dips near 2307.48, a reason to inspect contemporaneous instrumental behavior. None has an authorized test window in this note. The independent propagation is reproducible with `python offsets_singlefold.py "$DIGEST"` using the original singlefold design digest.
