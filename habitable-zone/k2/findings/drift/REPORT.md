# A pointing-based search in 73 repeated K2 fields

**No return campaign was requested.** This is a negative result on previously examined C5 and C18 discovery measurements. No C16, TESS or other external data were opened for this analysis. The pre-run commitment is in `design/drift/`, and the remote receipt and clearance time in `authorized.json`. The surface regression uses only the signed discovery visits and excludes intervals near catalog and earlier screen ephemerides.

## Registered results

The quality and position cuts left 71 stars. EPIC 211400665 and 211401870 lack sufficient usable C18 data. The 23 default published ephemerides at 13 hosts, including the two known inner planets in the science sample, all produced positive fixed-template responses between 7.24 and 42.67 in the main reduction. These published ephemerides are controls at fixed timing. They do not measure the blind false-alarm rate.

| Search sign | Retained trial periods | Review passes | Stress passes | Stars with a stress pass | Event groups |
|---|---:|---:|---:|---:|---:|
| Dimming | 3,255 | 469 | 59 | 13 | 22 |
| Brightening | 3,370 | 707 | 204 | 29 | 82 |

The 6,625 retained periods include many aliases. The last column groups periods after selection by at least 75% overlap of observed events with a previously encountered group of compatible size. These are dependent groups. Even this coarse deduplication leaves many more apparent brightenings. The screen scores have no direct interpretation as detection probabilities.

A synthetic transit spanning real gaps at a random period and phase was injected into the original SAP before applying the position correction. The injected area was 1.6 Earth radii for the two stronger planning strata and 2.5 in the two others. Among the 71 eligible stars, 43 dimmings and 46 mirrored brightenings exceeded a fixed-clock response of 5. The 17 assigned blind comparisons include the same two unobservable stars. The period and endpoint criterion recovered eight dimmings and six brightenings. Six of each passed the initial review screen. These modest numbers caution against interpreting non-recovery as an astrophysical upper limit.

## Additional diagnostics after the registered search

The following comparisons use previous discovery products. They cannot be added to the original signal as independent evidence. The signed index records all 146 dispositions. `stress_flags.csv` counts diagnostic events with at least three same-sign peers and at least 10% of available peers above raw response 3, fewer than 25 peers, a pointing step above 0.30 pixels within 1.15 durations, a gap over 2.8 cadences or a local quadratic response under 1.25. The diagnostics are exploratory. No universal detection rule or population FPP was estimated from them.

* The additional K2-155 ephemerides had no catalog default in the input table. Their five timing variants for three published planets give positive checks. K2-155 d has only one usable event.
* K2-345 gives 13 stress-pass periods from one pair of events. For the strongest main clock the C18 response falls from 5.16 to 3.67 when all published b timing masks expand to a minimum five-hour half width. The standard PDC response is negative in both cases. At eight hours there is no usable C18 event. The C5 anchor lies close to a 0.82-pixel reset. Other strong aliases in the sample share anomalies across the field, including EPIC 211615700 at BKJD 2313.467 with 12 of 18 other usable stars having positive response above 3.
* EPIC 211879477 at 54.17526 days has main response 8.05, PDC 2.56, K2SFF 3.09 and EVEREST FCOR 0.54. At the three matched event times PDC gives quadratic-template depths of −24, 5154 and −14 ppm. FCOR gives −369, 947 and −382 ppm. The only common positive follows a 0.55-pixel reset. That period and nearby endpoint aliases are unsuitable for an independent prediction.
* EPIC 212021779 at 53.91101 days gives PDC 2.97 and K2SFF 2.52. No earlier FCOR receipt was available. At 2309.553, 15 of 36 comparison stars exceed positive response 3 and the field median is 1.79. A stronger brightening also occurs near 2309.456. The other events are close to pointing changes of 0.63 and 0.70 pixels, with negative PDC depth at the middle epoch.
* EPIC 211769146 at 61.78444 days has negligible response in its first window. The two other events lie at pointing extremes beyond the 99th percentile. One has a reset within the event, while the other coincides with four of 34 peers above response 3. Its three PDC local responses are −0.52, 6.78, 2.68. Only original position and PDC products were examined for this star.

## Reproduction

Reproduce the committed search first as described in `design/drift/PROTOCOL.md`. For the supplemental checks run the following from the K2 working directory with `DG` set to the registration digest.

```sh
python drift_audit.py "$DG" --extra --summary
python drift_inner.py "$DG"
python drift_checkpoints.py "$DG"
python drift_transfer.py "$DG"
python drift_close.py "$DG"
```

The transfer check requires the six earlier K2SFF or EVEREST discovery receipts in `extra_receipts.csv`. It rejects a missing or changed local product and disables network access. All six come from C5 or C18 of the same two selected stars. The supplemental alias table holds the duration fixed while dividing the nominal period by 2 to 4 or using all integer cycle counts between the first and last observed event in the nominal optimistic zone. Each variant is re-evaluated on the time grid. Slight differences from the blind search reflect grid alignment and rounded output ephemerides. `extra_aliases.csv` uses positive depth for dimming even for mirror trials. The event tables multiply by the search sign.
