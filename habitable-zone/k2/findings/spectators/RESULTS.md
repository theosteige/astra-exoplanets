# Two weak K2 dimmings and five surviving brightenings

Five previous K2 discovery visits were eligible in this stratum. The [registered decision](decision.json) advanced two exploratory signals for further scrutiny. Five brightenings passed identical cuts. Neither the count imbalance nor the number of phase placements provides a calibrated false-alarm rate. Neither dimming establishes a candidate of astrophysical origin, a validated planet, or a new public discovery. All later campaigns remain closed.

## Provenance

The [protocol](../../design/spectators/PROTOCOL.md) was independently checked in private remote commit `2d023ddb3ed838c43f78adecc5447ea7db6aa05a` at 13:46:09 UTC on 14 December 2026. [Authorization](authorization.json) was recorded at 13:46:27.753669 UTC. The [inventory](status_inventory.csv) records five successful status extractions, one previously held mission file and four new projections of the same discovery campaign. Only TIME and SAP_QUALITY were decoded, with 18,915 rows and 18,885 finite times. No retry, later visit, new photometric series, external observation or companion stamp entered this release.

All earlier classifications stand. Two C5 and three C6 visits supplied 16,887 paired samples. The search retained 16,800 under the primary mask and 16,727 under the strict mask. It evaluated 101,545 trial periods with 146,092,722 phase placements, of which 80,552,359 were eligible. Trials and neighboring peaks are correlated. The [signed totals](signed_totals.csv) include 120 retained ranks per sign, 39 eligible dimmings, 40 eligible brightenings and 13,825 local cells. Two and five rows passed respectively. No dimming passed the older legacy decision. That diagnostic remains visible.

## Conditional results

The table gives modes from the finite-exposure fit, with epochs in BJD TDB minus 2454833 and uncorrected area radii. The weakest stack is the minimum of the six diagnostic scores described in the [clock supplement](CONTEXT.md). It serves only as a descriptive comparison.

| EPIC | Discovery campaign | Period, days | Epoch | Hours | Earth radii | Earth flux | Events | Weakest stack |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 212464711 | C6 | 11.913467 | 2393.049404 | 1.72 | 0.956 | 1.356 | 5 | 4.38 |
| 211840719 | C5 | 12.376451 | 2309.846933 | 1.21 | 1.074 | 1.477 | 6 | 3.85 |

The rank-one 212464711 dip overlaps two earlier discovery clock summaries. Its weakest measured event has a signed significance of 0.97. Two brightenings on this star pass at 33.640036 and 14.892585 days. The latter period divided by five agrees with the dip period divided by four to about 13 seconds, with almost opposite half-cycle phases. A fundamental near 2.9784 days warrants scrutiny. A strong brightening near BKJD 2418.4 is also within a cadence of a brightening on EPIC 212662489. The rank-one 211840719 dip has no same-clock overlap with earlier discovery summaries under the stated rule. Its weakest event is 0.51 and has 0.668 coverage. Its nominal irradiation is especially close to the optimistic inner edge. Neither star has an established physical radius for the signal. The [clock table](context/clocks.csv.gz) retains all ranks and signs including the earlier nominees and revised profiles. It distinguishes connected centers and divergent mathematical predictions without consulting any return schedule.

## Controls

Three of four known planets ranked in the first eight. K2-117 c ranked eleventh. All four passed at their published clocks and none passed in the mirrored test. These positive-control exposures were previously examined. The [injections](injection_totals.csv) include 30 attempts. Only two of five stars provided three or more clean events for the chosen injection at each size and sign. Dimmings passed in two of five trials at each of 1, 1.6 and 2.5 Earth radii. Brightenings passed in zero, two and two of five respectively. These are few paired trials injected into reduced data. They cannot characterize upstream attenuation or survey completeness.

## Verification

Run `python -B run_spectators.py` in the K2 directory with the signed packet installed. The default checks the release, inputs, negative-access cases, projected status hashes and every aggregate against immutable output hashes. To reproduce all numerical stages using the same already-restored discovery products, add `--reproduce`. On an independent installation lacking those products, `--reproduce --restore` uses the previously signed discovery receipts only. Neither path requires new status retrievals. The discovery and test assignments remain distinct.
