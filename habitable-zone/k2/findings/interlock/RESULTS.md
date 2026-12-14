# K2 Interlock discovery results

**Disposition.** All 36 discovery stars were usable. Fourteen passing dimming clocks on 11 stars and 20 passing brightening clocks on 15 stars survive the registered shape and repeat checks. These represent screening outcomes in previously searched light curves. No signal from this analysis is validated or confirmed. No return archive is released. The excess of passing brightenings means the discovery count alone provides little evidence for a planetary population.

## Provenance and access

The private remote release was verified at UTC 2026-12-14 13:01:25. The [authorization](authorization.json) identifies its commit and registration. All 39 discovery pairs matched their prior hashes. Three previously used standard products and 33 additional same-visit status projections supplied 134,268 mission status samples, 134,052 with finite times. No mission flux column was interpreted in this step. The [storage guard](TRANSPORT.txt) stopped before the next request after 29 projections. Repeating the same command after recovery verified those 29 and finished the final seven, with zero failed HTTP attempts. The three positive systems used their previous status projections.

Across science targets, 120,314 paired cadences yielded 120,039 basic, 119,545 aperture-screened and 117,455 strict samples. The mission status indicated 495 aperture flags on paired samples missing from the FCOR flags. The full status timelines include 546 flags. A separately named [status inventory](status_inventory.csv) preserves transport receipts and the [search inventory](inventory.csv) preserves discovery noise and timing summaries. The first reporting attempt correctly refused to overwrite the existing search inventory. Only the supplemental output filename changed.

## Registered controls

K2-117 b, K2-332 b and K2-95 b each ranked first among dimmings at the matching clock. K2-117 c ranked eleventh, missing the eight-rank threshold. At the published clock all four passed both fixed profile and integrated gates. None of the four sign inversions passed either. The [control calibration](decision.json) therefore meets the registered prerequisite. The control period scan used the broader short-period bounds specified in the protocol.

Each of 36 science stars received three injected radii at both signs, with identical phase, period and impact parameter within a star. Twenty-three injection geometries had at least three cycles above the 0.42 squared-template energy diagnostic after cuts. All passing injections came from these 23. The denominator for each recovery fraction below remains 36.

| Radius in Earth radii | Matched eligible dimmings | End-to-end dimmings | Matched eligible brightenings | End-to-end brightenings |
|---|---:|---:|---:|---:|
| 1.0 | 14 | 12 | 12 | 10 |
| 1.6 | 21 | 19 | 23 | 20 |
| 2.5 | 23 | 20 | 22 | 19 |

The [full injection ledger](injections.csv) includes every miss. These are tests of downstream analysis and exposure gaps conditional on the chosen phase samples. Upstream processing losses, the small sample, stellar activity and the repeated geometry limit extrapolation.

## Trial accounting

The grid counted 606,435 period placements and 818,504,319 phase placements, of which 468,699,616 were eligible within the initial search. The counts include strongly overlapping trials. The retained 842 dimming and 864 brightening ranks yielded 258 and 280 profiled trials. The [local signed count table](signed_totals.csv) records 44,975 and 48,650 local cells, respectively. The discovery and testing rules are distinct from an estimate of the number of independent trials.

| Signed direction | Earlier screen | Fixed profile | Legacy joint | Earlier robust check | Integrated gate | Mode checks | Registered pass |
|---|---:|---:|---:|---:|---:|---:|---:|
| Dimmings | 2 | 192 | 1 | 25 | 98 | 17 | 14 |
| Brightenings | 46 | 127 | 29 | 57 | 40 | 25 | 20 |

Only the last column controls the registered discovery disposition. The other columns show diagnostic sensitivity, including different sign asymmetries at different stages. The retrospective earlier-clock search read 3,616 signed discovery rows after saving the scores. It found a direct match for 128 retained ranks, including 12 of the 258 profiled dimmings and 42 of the 280 profiled brightenings. These prior measurements are dependent. A clock missing from them is not necessarily novel.

## Timing feasibility

The [secondary analysis](CONTEXT.md) was fixed after 18 cumulative system summaries showed counts across both signs, before the per-clock and sign labels were written. Thirteen complete-link discovery groups represent the 14 passing dimming clocks. Their future predictions yield 14 distinct groups. Brightenings yield 20 and 20. All clocks remain in the trial budget.

Every passing dimming has at least two nominal centers in a return campaign. None reaches the rough timing-adjusted return S/N target under the equal-precision approximation. One brightening does. The maximum relative opportunity is 0.914 for a dimming on EPIC 211637449, whose gap-resistant stacked score falls to zero. The maximum lower envelope among dimmings is 4.535 for EPIC 211703196, with its weakest retained event score slightly negative. The highest brightening envelope reaches 6.691. These comparisons describe noise sensitivity. They do not estimate a formal false-alarm probability.

Two low-rotation-power dimming clocks of interest in the [secondary table](context/clocks.csv.gz) are EPIC 211636079 near 21.7957 days and EPIC 211604848 near 18.3554 days. Each of those stars also contributes two passing brightenings. The nominal C18 centers number three and two, with maximum timing uncertainties around 0.218 and 0.249 days under a simple linear proxy. Their proxy return scores divided by the timing penalty are 0.835 and 0.697. These are isolated discovery estimates. Any further test needs a separate registration.

## Reproduction

From the k2 package root, run `python run_interlock.py` for an offline checksum, allocation, signed decision and secondary-count replay. To recompute discovery measurements from restored K2SFF and EVEREST discovery caches, use `python run_interlock.py --reproduce`. Add `--restore` to retrieve the exact public discovery products. Keep the archived status projections and original receipt timestamps. No return or TESS file is required. The numerical search uses one CPU worker and a C++17 compiler. A different platform, dependency version or changed remote file can cause strict output checksums to differ. The default replay uses the frozen products.
