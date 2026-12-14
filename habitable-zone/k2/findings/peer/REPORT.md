# K2 C5 and C18 after a simultaneous-field correction

**No transit passed the review screen.** The reanalysis used the 146 discovery visits of 73 science stars and seven previous discovery visits of five control stars. The parent protocol, the earlier negative results, a 657-entry additional mask and the numerical code were registered before reprocessing. No C16 or other measurements were opened. The run is exploratory because its motivation and method reflect findings from the original search.

Of the 73 stars, 71 provided both reductions in both campaigns. EPIC 211400665 and 211401870 again had insufficient coverage. Every one of the nine published control planets gave a positive fixed-clock response of at least 5.14, up to 24.62. The control measurements include inner signals in two of the science stars, which were masked in the search.

| Sign | Retained periods | Review | Stress | Stars with stress passes |
|---|---:|---:|---:|---:|
| Dimming | 1,706 | 0 | 0 | 0 |
| Brightening | 3,055 | 30 | 27 | 6 |

The highest dimming response was 5.96 and 60 stars had at least one retained dimming period. Multiple periods share events. Neither the number of retained periods nor the threshold is an estimate of a planet's false-positive probability. The remaining excess of brightenings is a caution about non-Gaussian behavior. Observations of unrelated stars were used to downweight common features. This procedure does not guarantee the removal of all instrumental effects.

## Sensitivity and limitations

The paired artificial signals used the exact previously selected clocks, amplitudes and signs. They span all 73 stars with 71 evaluated for each sign. Of these 71, 65 still have fixed-clock support from both visits. The fixed-clock response reaches 5 on 35 dimming injections and 35 mirrors. The median depth throughput is approximately 0.973 in both directions. The period search, run without supplying the injected clock to its fold, matched 37 injections on each sign. Of those, 18 dimmings and 19 mirrors also passed review. The 17-star subset from the original blind search has 15 evaluable stars. In this subset, four signals per sign passed review against six previously. The calibration table's `blind`, `matched_old`, `review_old` columns refer to the earlier exercise. The present fold covered all available stars.

The two runs differ in both mask and score. Additional masks can invalidate an injection that had coverage earlier. The data contain the original stellar and instrumental residuals, and the trial periods were conditioned on earlier coverage. Injecting into the archived SAP and PDC arrays cannot model signal suppression in the upstream pipeline. Consequently these counts measure only this procedure on this sample, and they give no general completeness guarantee.

## Replay

Verify the discovery registration and follow the commands in `design/peer/PROTOCOL.md` with its recorded digest. The authorization receipt records the private remote commitment and the subsequent opening of the named reanalysis. Run `python peer_audit.py DIGEST --close` for the descriptive counts and release checksums. The signed index includes failures and insufficient-coverage cases. The measured event and diagnostic tables preserve both signs. Return dates in the diagnostic columns are calendar-only geometric projections and were never compared with withheld observations.
