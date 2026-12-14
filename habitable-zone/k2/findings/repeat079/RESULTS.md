# EPIC 211636079 comparison calibration failed

No target campaign was opened. The [registered prerequisite](../../design/repeat079/PROTOCOL.md) required all 37 systems to be measured. Two previously used comparison systems yielded fewer than 350 paired measurements after the stated quality cuts. This stops the experiment before any other criterion can authorize further investigation. The [recorded decision](decision.json) stands without amendment. An independent second verification would be required for any different investigation.

## Access

The comparison-only seal was independently checked on private commit `4f0da0e5d21a43c7d7e6343d30a795eee7e8f73d` at 2026-12-14 13:37:20 UTC. The [receipt](authorization.json) and 37 [individual records](runs) account for every authorized system. These were previously exposed C18 discovery visits. The mission files supplied only TIME and SAP_QUALITY to the reader. No astronomical time series outside that list was used. The two failures in the [ledger](failures.json) received no scores.

## Diagnosis

The subsequent [cadence accounting](diagnostics/lost.csv) uses only the two failed comparison inputs, with the same hashes, original flags and sample cut. It neither reruns the scoring code nor changes the registration. Both had 2,489 FCOR cadences, 2,490 mission rows and 2,265 paired time stamps. The mission mask reduced EPIC 211900989 to 290 rows and EPIC 211410375 to 24. The FCOR flag union and positive-finite flux filters cost no additional rows.

| EPIC | Kepler magnitude | Detector channel | Full-mask rolling-band flag in 2,265 paired rows | Retained |
|---|---:|---:|---:|---:|
| 211900989 | 17.953 | 26 | 1,973 | 290 |
| 211410375 | 18.107 | 14 | 2,241 | 24 |

The [per-bit counts](diagnostics/flags.csv) overlap. The [K2 data handbook, page 37](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/KSCI-19116-002.pdf#page=37) identifies value 262144 with the full-mask rolling band and 131072 with the optimal aperture. EPIC 211410375 also had 2,022 optimal-aperture flags among paired rows. A full-mask warning alone does not demonstrate that the photometric aperture is affected. The frozen rule excluded both categories.

## What the available data show

The remaining measurements are descriptive. The formal gate evaluated only completeness. Its [aggregate placeholder](counts.csv.gz) is empty by design. The supplemental [separate group counts](diagnostics/descriptive.csv) show all denominators, including missing trials. The missing stars were outside the matched magnitude interval. They leave 66/70 unchanged signed checks and 396/420 signed injections. These two missing systems prevent a complete test of the registered vetoes.

All three known clocks passed at their fixed ephemerides. The [known scores](known.csv.gz) for K2-124 b and K2-343 b and c were 15.87, 12.38 and 12.08 respectively. No reversed known clock, [unchanged comparison](nulls.csv.gz) or recorded impulse triggered. The unchanged sample contains 33 stars. Two directions and repeated injections from each are correlated. No sub-percent false-alarm rate can be inferred.

| Matched population | Stars | Nominal dimming recovery | Nominal brightening recovery |
|---|---:|---:|---:|
| Strict guard | 5 | 4/10 | 4/10 |
| Additional same-role | 11 | 8/22 | 6/22 |
| Combined | 16 | 12/32 | 10/32 |

Fifteen of the sixteen matched stars reached the timing coverage floor. Seven distinct stars contributed the nominal recoveries in each direction. At 75% of the discovery amplitude, the matched recoveries were 7/32 and 4/32. Of all 132 observed impulse challenges, none triggered. The [individual injection records](injections.csv.gz) include misses. Sensitivity to reduced flux losses is limited and contributes to the uncertainty surrounding further observations. No positive result for the target follows.

For a receipt and counter replay use `python -B repeat079_summary.py` from the package K2 directory after the original result and failed comparison caches are available. For a full comparison replay use the [original protocol](../../design/repeat079/PROTOCOL.md) in a fresh K2 directory with the signed source files, exact caches and recorded comparison authorization. The release did not include any new unobserved visit.
