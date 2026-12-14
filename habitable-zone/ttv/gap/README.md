# Kepler prime search with neighboring aperture checks

**No new signal passed the prospective test.** Four dimming clocks had enough events for comparison. None reached a signed score of one. The fifth lacked coverage. Kepler-986 b and Kepler-1537 b passed the predeclared positive-control tests. These data do not establish a new planet and do not exclude small planets elsewhere in the searched period ranges.

## Results

Depths are in parts per million with positive values indicating dimming. Scores use the discovery timing distribution without retuning. SAP and PDCSAP share the underlying observations. The two scores are diagnostic checks of processing sensitivity. Neither is a dynamical or statistical validation.

| KIC | Forecast days | Usable events / quarters | PDCSAP depth ± error | PDCSAP z | SAP z | Decision |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 8228998 | 159.274249 | 2 / 2 | 57 ± 69 | 0.833 | 0.771 | Failed |
| 8228998 | 148.184467 | 2 / 2 | −90 ± 99 | −0.912 | −1.468 | Failed |
| 8036287 | 155.602499 | 2 / 2 | −121 ± 122 | −0.990 | −0.656 | Failed |
| 2970670 | 216.595968 | 1 / 1 | 10 ± 130 | 0.077 | 0.192 | Insufficient coverage |
| 9508904 | 28.027422 | 6 / 2 | 28 ± 890 | 0.031 | −0.058 | Failed |
| 8036287 | 203.220738 | 1 / 1 | 143 ± 363 | 0.394 | 0.960 | Descriptive only |
| 7286173 | 56.434993 | 4 / 2 | 537 ± 35 | 15.389 | 15.591 | Kepler-986 b recovered |
| 8036287 | 1.444452 | 106 / 2 | 220 ± 24 | 9.206 | 9.434 | Kepler-1537 b recovered |

The strongest eligible dimming by its held-out PDCSAP statistic is the first row. Its two phase-tail fractions are 0.2161 and 0.2082, far above the 0.01/28 threshold. Of nine sign-reversed brightening controls eight had adequate coverage. None passed. The largest signed brightening z was 1.566. The 203.22-day additional forecast on KIC 8036287 allowed only one predicted window from the outset. Its edge-dominated duration posterior and discovery omissions are documented in PROTOCOL.md. It could never advance. The radius proxy for KIC 9508904 crosses 2.5 Earth radii between credible host models, which is a separate unresolved issue.

The discovery selection used 364 local fits to positive and negative trains on ten directions with archived prior and detector geometry exclusions. The same criteria selected five dimmings and nine brightenings. All six established control planets ranked first in the targeted dimming sweeps. Three also produced opposite-sign near-period responses offset by 116–267 minutes. Recovery of added physical transits was 0/3, 2/3 and 4/4 for 1.0, 1.6 and 2.4 Earth radii, with corresponding inverted recoveries of 1/3, 1/3 and 4/4. This is a limited sensitivity test and supplies no occurrence constraint. See positive.json and calibration_test.json.

## Chronology and access

The commitments preceded each stage of access. The header-only commitment was independently verified at 06:51:48 UTC on 2026-12-14, discovery at 07:01:40 UTC, and verification forecasts at 07:16:56 UTC. The corresponding signed material is in mask_lock.json, allocation.json and forecast/lock.json. The coordinator recorded the remote commits in mask_release.json, release.json and unlock.json. The two earlier plans and PROTOCOL.md specify the gates.

The discovery stage retained 367,736 good cadences from 113 LC prefixes. Requests for the 19 released test prefixes began at 07:17:11 UTC and ended at 07:17:15 UTC. All responses were HTTP 206 and totaled 8,789,760 bytes, yielding 71,398 cadences. The 164,160 remaining bytes across these 19 products were outside those prefix requests. The earlier structural metadata audit had already read the relevant APERTURE header cards. No image payloads were used. The 17 other test visits, TPF products and other instruments remain outside the experiment. Nearby directions were checked for matching calendars and physical aperture gaps. Residual scattered light, correlated stellar variability and common processing cannot be ruled out.

The full trial ledger is in summary.json and tests/results.json. See REPLAY.md for the offline replay, source digest audit, compact and full reruns. The remote verification steps recorded priority of forecasts over the subsequent measurement requests within this project. They do not establish scientific novelty. External literature coverage and unresolved imaging limitations are discussed in PROTOCOL.md.
