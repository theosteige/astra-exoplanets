# Discovery scan outside the K2SFF time censor

The remote design acknowledgment at 05:48:38 UTC on 14 December 2026 preceded the first authorized local read. See authorized.json and the corresponding design/block19 lock. This scan adds no new K2 measurements, TESS pixels, ground observations or independent velocities.

## Data integrity

The program inspected all 245 assigned training products. One right-hand arm, EPIC 246245542 C12, lacked 100 positive finite fluxes and was omitted. This was eligible position 11, so its two diagnostic injections were omitted as well. The 244 remaining stars, 12 masked control hosts and 22 matched injection trials per sign used only data outside the prescribed gap.

| Quantity | Minimum | Median | Maximum |
|---|---:|---:|---:|
| Nearest archived center separation (days) | 19.00512 | 19.02187 | 19.06269 |
| Shutter-to-shutter separation after trimming (days) | 19.51601 | 19.53264 | 20.77896 |
| Margin at start of censor (days) | 0.25867 | 0.26366 | 1.51008 |
| Margin at end of censor (days) | 0.25730 | 0.26896 | 0.28974 |
| Previously removed rows per K2 target | 712 | 871 | 893 |

The 245 saved training copies contain 565,953 rows before the additional 6,008-row edge trim. The original censor excluded 210,169 rows before storage. The empirical gap and per-arm fits protect the new analysis from direct use of their fluxes. They cannot undo upstream K2SFF processing. Any block test would have lower evidential weight than a new observing campaign.

## Controls

All 18 published transiting planets with at least three sufficiently covered retained events matched the fading search. None matched a brightening. None of the six with fewer than three covered events was recovered at the exact period. The known planets use broader period limits, and the recovery label tests membership among retained clocks before further vetting. It is not an estimate of completeness for new small planets.

| Added signal | Fading recovered | Brightening recovered | Present before injection |
|---|---:|---:|---:|
| 1.60 Earth radii | 8 / 12 | 7 / 12 | 0 |
| 2.25 Earth radii | 9 / 10 | 8 / 10 | 0 |

## Search counts

Over 244 usable stars, 6,149,073,176 evaluated coarse phases admitted 1,825,596,469 folds with at least three supported centers. The pair search tested 234,906 integer cycle assignments. These trials are strongly dependent. Local scores cannot be interpreted as survey-wide detection significance.

| Discovery shortlist | Fading | Brightening |
|---|---:|---:|
| Three or more centers | 32 | 152 |
| Two centers | 120 | 318 |
| Stars contributing any selected clock | 52 | 136 |
| Clocks inside the nominal optimistic zone and at most 2.5 Earth radii | 131 | 353 |
| Distinct stars in that subset | 46 | 118 |
| Nominal conservative-zone clocks in that subset | 86 | 222 |
| Clocks with nominal size at most 1.6 Earth radii in that subset | 39 | 112 |

A large surplus of brightenings and multiple clocks sharing individual events make these unreliable as standalone detections. The sign comparison describes the data and does not furnish an exchangeable null because stellar flares have a preferred sign. One pair on EPIC 220510421 and another on 220600373 share a first center near BKJD 2566.561 within 0.00032 days. A signed, campaign-wide coincidence and rotational challenge follows in a separate supplement. No planet inference or independent forecast is made by this scan.

Run postblock.py after the locked primary search to verify numerical margins and create the eligibility, progression and gap audit tables. The full primary outputs are identified by results.json.
