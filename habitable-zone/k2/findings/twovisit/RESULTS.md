# TwoVisit found no lead eligible for the reserved campaign

The [registration](../../design/twovisit/PROTOCOL.md) was confirmed in private commit `835c09a95730491899efe6edaa20310f26e6ff34` before the [recorded start](authorization.json) at 12:09:13 UTC on 14 December 2026. The analysis was offline. The sixteen C5 and C18 discovery visits on eight stars and seven control visits had already been used. Every C16 visit, every TESS visit and every related direction outside this allocation remained closed.

## Sensitivity and trial counts

* All sixteen discovery visits were usable. Of 44,089 common timestamps, 43,834 survived the principal quality cut. The [search grid](grid.csv.gz) on the eight science stars accumulated 141,059 period and duration combinations, 78,777,785 phase or pair attempts and 2,554,123 eligible trials. Many have nearly identical event times. The [retained ranks](ranks.csv.gz) include 179 dips and 192 brightenings.
* Among [diagnosed trials](tests.csv.gz), three of 43 dips and ten of 41 brightenings passed the broad screen. The separate shape criterion at those same times passed 34 and 11 respectively. Their conjunction gave three dips and two brightenings. **No clock of either sign survived the prespecified additional triage.** No return data were requested.
* Six of seven [positive controls](controls.csv) ranked among the first six dips. These include all three planets with both campaigns. K2-117 c ranked eleventh. All seven passed the profile criterion at the published ephemeris and zero passed after inversion. These observations satisfy the positive-control requirement. That test addresses ranking and profile sensitivity only.
* All 48 [injections](injections.csv) included at least three opportunities on the cleaned timestamps with both campaigns represented. The [aggregate table](injection_totals.csv) records the fixed-clock and blind outcomes. At 1, 1.6 and 2.5 Earth radii respectively, the broad and profile tests together recovered 3/8, 5/8 and 4/8 injected dips and 3/8, 3/8 and 2/8 injected brightenings. No injection passed the additional triage. In particular, 8/8 of the largest dips were recovered in the blind ranks. The strict cuts performed much worse on real cadences than in the earlier single-period simulations. The null outcome therefore offers little evidence against planets on these stars. The injections also leave the archive pipeline's own signal attenuation unmeasured.

## Descriptive checks after ranking

The [projected timing and morphology](context/ephemerides.csv.gz), [coincident events](context/neighbors.csv.gz) and [nearest rivals](context/margin.csv) use the selected trial tables alone. They leave all decisions unchanged. Times are BKJD in days, BJD TDB minus 2,454,833. Neither the coincidence frequency nor any displayed score has a calibrated false-alarm interpretation.

| EPIC | Period in days | C5 trial center | Combined score | Area radius in Earth units | Conditional timing scatter in days at C16 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 211702697 | 40.250802 | 2358.25918 | 5.98 | 1.85 | 0.0086 |
| 211725796 | 38.010735 | 2358.25177 | 5.53 | 0.76 | 0.0069 |
| 211725796 | 42.057157 | 2362.32334 | 5.49 | 0.72 | 0.0090 |

The first two clocks use C5 events 10.7 minutes apart, less than one integration. The stars are 45.0 arcminutes apart on the same detector channel 24. A shared instrumental feature warrants concern, although this coincidence alone does not establish its cause. The two EPIC 211725796 clocks also use nearly the same early C5 event, at 2320.241 and 2320.266 respectively. EPIC 211725796 has a stronger brightening at 41.841 d with combined score 10.13. Six out of seven other stars have a higher maximum brightening score than the best dip on each of EPIC 211725796 and EPIC 211702697. The projected timing errors assume the selected cycle counts and uncorrelated event measurements. They ignore the risk of a wrong alias or a false detection. Each nominal ephemeris predicts two geometrically interior opportunities. No campaign 16 measurements went into those estimates.

The full offline science search, control and injection run was repeated using the same registration. Every numerical table matched the first run byte for byte.

## Reproduction

Run the discovery procedure in the [protocol](../../design/twovisit/PROTOCOL.md), followed by `python twovisit_context.py` and `python twovisit_report.py` from the K2 root. The first of these commands reads only earlier score and event tables, selection metadata and the calendar. The report checks the two-column status projections, discovery and control counts and signed decisions. The [result digests](sha256.json) also cover these two supplemental scripts.
