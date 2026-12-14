# Relay — six known Kepler hosts

**No new dimming passed either the original discovery requirements or the separately registered replication audit.** This is a negative study with one interesting but unsuccessful replication attempt. It reports no new planet. It gives no validation probability or dynamical mass.

## Scope and access record

[Discovery design](PLAN.md) fixes the six stellar systems, four positive controls, prior screening, HZ estimates, aperture warnings, disjoint calendars and the signed search. The original discovery allocation SHA-256 was bb399e8305b0f2be97e9e94c4175da53ec307d15f88fdbb631fab977bbf4b49d. The remote copy at 42cdc8cb2f25c9346594c107a6becaa888ac5583 was independently verified by 2026-12-14 11:16:51 UTC. The replay used 72 previously analyzed host light curves and 48 prior control light curves. Each matched its original DR25 file digest. The 120 files contributed 399,003 quality-zero cadences and 51,431,040 original bytes. Discovery extraction ran from 11:17:07 to 11:17:15 UTC.

[The separate protocol](PROTOCOL.md) specifies a later audit of all 192 trial periods with independent whole-quarter data and keeps all earlier gate failures. It records a local source filename collision caught before the affected run read measurements, exact restoration from the archive and successful full verification. The predictive seal SHA-256 was c42a743b2c08d1b2baa06e5a189f124bb8dc56303a4aad2d0afe8514b709c79f. The independent remote copy 1c068ca94025a39632c0d8a692f6699fe3dbafcb was confirmed by 11:31:25 UTC. All 23 assigned test files were obtained from 11:31:53 to 11:31:58 UTC. Every identity, exact size, MD5 ETag, timing system and three FITS checksums passed. These 10,843,200 bytes yielded 85,523 useful samples. Each acquisition record includes its own SHA-256. All dates here are December 14, 2026 UTC.

Only these 143 listed Kepler LC files are used. No other exposures, pixels, K2, TESS, ground photometry or external velocities were opened. Public catalog parameters, photometric summaries and approximate calendars may reflect all mission quarters. Priority searches are preliminary. ExoFOP tags and file listings were inspected and attachments were left unopened. Shared upstream pipeline corrections can correlate quarters.

## Discovery results

All four long-period known controls were the highest-ranked dimming on their stars. The six confirmed catalog anchors were evident in the previously seen host data. All 36 signed synthetic transits were recovered on the initial grids. The ordinary screening criteria retained 13 of 18 dimmings and 14 of 18 brightenings. The input signals span 1.3, 1.6 and 2.3 Earth radii. The sample is small and these injections do not establish completeness in a real survey.

Among the science trials, the second-stage checks included three dimmings and three brightenings. A single brightening at 140.79917 days on Kepler-960 passed. On Kepler-974 the 65.4383 and 113.4796 day dimmings were unstable under hard exclusion of a known ultra-short-period planet. Both comparison branches and the uncertainty in subtraction are preserved.

The 134.816294-day dimming on Kepler-992 reached 5.868 on the proposal map against a required 6.0. At its fixed discovery clock, seven consistently signed events gave 137.60 ± 20.45 ppm in PDCSAP and 122.99 ± 20.48 ppm in SAP, with an indicative on-host radius 0.94 Earth and flux 1.145 Earth. These are conditional values for a failed hypothesis. One additional Q7 event had a single in-transit point and no subsequent local baseline. That point was brighter than its local reference. It remains excluded from the fit. Additional cycle tests at P/2 through P/8 reached at most 1.87 in the discovery direction. The odd-even contrast was 1.61 standard errors. No useful event was within 12 hours of a two-cadence or longer gap. The 26-day activity peak, the high frequency of omitted individual cadences and global trial selection remain relevant. The sparse and diagnostic files contain these exploratory checks and do not alter the threshold.

## Verification results

The stricter planning simulation on shifted prior quarters put conditional recovery near 5.4% for Kepler-992 and 1.2% for the Kepler-960 comparison. Both slipped below 0.2% under stress. These planning values are approximate. The earlier normal-only estimate overstates the chance of passing the final test.

Of 436 predicted slots, 373 were geometrically clear and 306 had a supported profile, across 158 trial periods. There were 239 supported events among the 91 clocks represented in two or more quarters. All six known anchors passed, at PDCSAP scores 8.50–56.31. Of 192 signed hypotheses, 150 had limited sensitivity or coverage, 28 had no excess at useful coverage and 14 were disfavored under the conditional template checks. No clock passed the prespecified criteria. These are overlapping hypotheses on six stars, not 192 independent physical tests.

| Host | Trial period (days) | Usable events | PDCSAP z | SAP z | Outcome |
|---|---:|---:|---:|---:|---|
| Kepler-992 | 134.816294 | 2 | −1.458 | −1.494 | Low sensitivity. No positive dips in Q9 or Q12. Q14 failed common support. |
| Kepler-960 | 140.799167 | 3 | +0.042 | −0.348 | Discovery brightening did not repeat. |
| Kepler-1492 | 120.151942 | 3 | +3.706 | +3.261 | Below the 4.046 score cutoff. Both adjusted probabilities exceeded 0.01. |

Positive scores denote dimming. Kepler-992's conditional log predictive density ratios in the dimming direction were −7.10 nominal and −2.81 under stress. Its median expected nominal score on supported data was 2.90, below the predeclared 3.0 threshold, so the formal status remains weakly constrained.

Kepler-1492 (KIC 5780930) had a discovery clock of 120.1519416644 days with epoch 838.4261798 BKJD and duration 5.39 hours. All seven discovery events were positive, with nominal PDCSAP score 8.50, but only 4.45 in SAP against a 4.90 minimum. Its relative scatter was elevated. On the separately registered data, event scores 1.97, 3.44 and 0.64 in quarters 2, 9 and 11 gave the highest family score. Quarter-wide and local randomizations returned 2,285 and 1,993 exceedances in 131,071 trials apiece, for adjusted probabilities 0.01744 and 0.01521. The respective upper limits were 0.01829 and 0.01601. The nominal and stress conditional log predictive comparisons against zero at the selected clock were favorable at 6.49 and 5.92. Those descriptive values do not address selection among all trial hypotheses. **Both discovery and replication failed.** The held-out data are spent. Any later study would require fresh independent measurements, repeat priority review and source localization.

## Reproduce

Use Python 3.12 and the pinned analysis packages in [requirements.txt](requirements.txt), with a C compiler for full regeneration. The exact numerical and compiler environment matters for byte-level comparisons. Run from this folder.

- `python -BS freeze.py` verifies the original disclosure, archived survey identities and split.
- `python -BS test_lock.py` checks the calendar, 192 signed trial definitions, activation masks, controls, exact release list and both seals.
- `python -BS reproduce.py integrity` checks the entire package and receipt chains.
- `python -B reproduce.py diagnostics` reconstructs the signed diagnostics and scores from the saved search maps and compact arrays offline.
- `python -B reproduce.py full` also reruns the discovery scans, signed injections, uncertainty checks, 12 residual controls, exploratory checks, complete power simulations, joint timing draws and the held-out family audit in a temporary copy. No archive retrieval occurs.
- `python -B restore.py curves` optionally rechecks the exact 120 discovery sources against their digests. The separate `released` mode checks the registered test downloads. The optional `catalogs` check may flag changed responses from dynamic APIs. None are needed for offline replay.

The audit includes the full signed extrema, original and supplemental forecasts, timing draws, all activated-event statistics, per-quarter hashes of the supported grid, and SHA-256 digests of phase maxima regenerated in replay. The package omits bulk catalogs and raw upstream FITS bytes, keeping acquisition receipts, original hashes and compressed exact extracted arrays. Optional acquisition commands should be run only within the named scope. The one-time release code does not provide a new independent test.
