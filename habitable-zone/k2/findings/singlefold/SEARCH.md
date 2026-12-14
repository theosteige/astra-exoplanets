# Signed one-campaign K2 results

This reuses selected discovery data. The two reductions share exposures. No C16, C17, C18 or other new observation enters the search.

The input digest is `6c6af145562b051d222380a2263905279aae1d8ad1d76eb4b7f65642ec3ed8c9`. All 643 assigned discovery pairs were checked against their campaign and product receipts. The search covers 640 stars and three control systems. It evaluated 15,995,977,986 coarse period and phase combinations, including 9,999,771,819 with at least three supported event centers. Adjacent trials, templates and the two signs are correlated.

## Published controls

| Planet | Dim rank | Bright rank | FCOR | K2SFF | FCOR with reset offsets |
|---|---:|---:|---:|---:|---:|
| K2-117 c | 2 | — | 31.67 | 22.57 | 24.00 |
| K2-117 b | 1 | — | 42.69 | 28.36 | 40.58 |
| K2-332 b | 1 | — | 11.97 | 9.36 | 11.06 |
| K2-95 b | 1 | — | 41.31 | 22.71 | 29.92 |

The rank is the first blind match among the top 16 for that sign. The three final columns are fixed-catalog ephemeris scores. Blank ranks indicate no qualifying match.

## Injection comparison

Both methods used the same paired injections into 61 discovery light curves. Ranks are evaluated before the local quality and HZ cuts. These counts do not measure end-to-end completeness. The two algorithms differ in detrending profiles, duration and period grids, seeding and ranking, even with identical input series and aligned period bounds.

| Sign | Nominal S/N | Trials | Dense fold top 16 | Peak pair top 16 | Dense fold top 5 | Peak pair top 5 | Wrong sign dense / pair |
|---|---:|---:|---:|---:|---:|---:|---:|
| Dip | 6.0 | 17 | 12 | 8 | 9 | 6 | 0 / 0 |
| Dip | 7.5 | 14 | 13 | 11 | 12 | 8 | 0 / 0 |
| Dip | 9.0 | 15 | 13 | 12 | 13 | 12 | 0 / 0 |
| Dip | 11.0 | 15 | 15 | 15 | 15 | 14 | 0 / 0 |
| Dip | All | 61 | 53 | 46 | 49 | 40 | 0 / 0 |
| Brightening | 6.0 | 17 | 5 | 4 | 3 | 3 | 0 / 0 |
| Brightening | 7.5 | 14 | 11 | 10 | 7 | 8 | 0 / 0 |
| Brightening | 9.0 | 15 | 11 | 11 | 11 | 10 | 0 / 0 |
| Brightening | 11.0 | 15 | 13 | 12 | 12 | 12 | 0 / 0 |
| Brightening | All | 61 | 40 | 37 | 33 | 33 | 0 / 0 |

## Exploratory selection

| Sign | Seeds | Local fits attempted | Accepted clocks | Stars | Highest rank score | At least 5 | At least 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Dip | 10014 | 2616 | 24 | 22 | 4.55 | 0 | 0 |
| Brightening | 10240 | 2878 | 337 | 234 | 10.35 | 76 | 15 |

The ranking uses the best passing clock per star per sign. Brightenings indicate the size of a search-selected noise tail, but stellar flares and pipeline artifacts can be asymmetric. A high score does not establish a new planet or a false-positive probability. All later visits remain reserved until an independent forecast is approved.
