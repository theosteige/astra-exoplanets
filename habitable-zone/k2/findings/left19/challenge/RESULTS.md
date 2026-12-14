# No C12 period warrants release of a later observation

These are exploratory diagnostics on existing Campaign 12 exposures. The signed discovery search retains every original score. All seven dimming and nineteen brightening fits were retained here, including dependent seeds. Local SHA-256 manifests fix two successive diagnostics. The first was checked before the 10:36:37 UTC rerun on 2026-12-14. An independently specified alias challenge followed at 10:39:26 UTC after the strong 0.386-day peak emerged. Both diagnostics reuse the discovery data and neither is a held-out test. Campaign 19 photometry and all external observations remain excluded.

## EPIC 246404954

A 3.8572954-day trial near BKJD 2907.500014 gave a geometric area radius near 1.26 Earth radii. Its ordinary aperture measurement alone was inconclusive. After fitting K2 position effects using other cadences, the local fit reached 6.94 in signal-to-noise across 11 events, 5.13 after dropping the two strongest, and 4.39 under an extended stellar activity mask. One off-phase dip and four brightenings exceeded the candidate on the corrected-aperture grid. No inference about a global false alarm probability follows from this same-data grid.

The dominant position-corrected oscillation is at ten times the trial frequency. Each of ten residue classes samples a distinct set of full cycles of that oscillation. **Every class** shows a dip against a local linear baseline. In the EVEREST product, the ten scores are 8.17, 6.85, 5.58, 5.45, 4.79, 5.10, 6.60, 5.99, 5.55 and 4.59. This behavior is consistent with a periodic stellar brightness minimum. The data do not require a separate 3.857-day transit train.

For each scored orbit a harmonic model was trained on the other orbits, excluding every proposed primary window. Upstream reductions are shared. Frequency was selected on the training data only, within 4% of each of five and ten times the trial frequency. The local fit downweights observations more than 12 days away. The table uses the separately fitted tenfold frequency and its second harmonic. Drift is the accumulated offset in rotation cycles over the training baseline, relative to an exact tenfold frequency. Entries are medians over fits where relevant.

| Reduction | Peak period, days | Drift | Fixed fivefold power | Fixed tenfold power | Original score | Residual score | Residual after dropping two |
|---|---:|---:|---:|---:|---:|---:|---:|
| EVEREST | 0.385731 | −0.0009 | .00108 | .244 | 8.17 | 1.13 | −0.02 |
| Position-corrected aperture | 0.385758 | −0.0146 | .00015 | .226 | 6.95 | 1.32 | 0.32 |
| PDC | 0.385651 | +0.0418 | .00027 | .129 | 7.62 | 1.92 | −0.16 |
| K2SFF | 0.385754 | −0.0129 | .00007 | .197 | 7.17 | 1.84 | 1.16 |

The fivefold-only free-frequency alternative has little support. Allowing its second harmonic to follow the tenfold oscillation also suppresses the apparent transit. Earlier and later original scores differ slightly because the alias comparison uses a common four-duration linear projection and recomputes cadence scatter after the matched-cadence gate. See `alias_effect.csv.gz` for every comparator. For injections applied after fitting the stellar model, recovered amplitudes were 96.3–104.0% of the input over 80 sign-paired tests. These measure the residual estimator's response. They cannot establish blind detection efficiency or rule out attenuation in upstream processing.

The target's median aperture rate is 599.1 electrons per second, or 802.1 after the archive's fractional-flux and crowding corrections. The count rate gives apparent Gaia G of 17.679 and 17.653 by linear color extrapolation from the other 30 stars and the six reddest peers, respectively. The catalog has G of 17.692. These comparisons end at BP−RP of 3.46, far bluer than the target's 4.45. Simple Kepler magnitude zero points imply that a source of catalog Kp 14.981 should give 6.8–16.9 times more light. The Kp value is suspect, and this is no substitute for a blend or centroid test. The nominal period is also near the optimistic inner edge, sensitive to late-dwarf mass and bolometric calibration.

## Other positive fits

* EPIC 246096843 falls from a local linear EVEREST score of 7.03 to 0.90 with the independently position-corrected aperture. Its 31.43-day clock is close to the 28.14-day EVEREST modulation. None of its local EVEREST events survives the gap/reset exclusion.
* EPIC 246179278 shows a 29.30-day EVEREST modulation near the 30.59-day trial. At BKJD 2948.44, 22 of 27 usable comparison stars have a same-direction corrected aperture score of at least 2.5. This timing and the activity risk are disqualifying.
* EPIC 246281094 has a 12.64-day score of 3.31 under position correction, falling to 1.66 after dropping two events. Its initial strongest epoch is weak in the independently corrected aperture, which gives 0.66 at BKJD 2910.15. A nearby star at 8.44 arcsec and low expected repeat sensitivity add risk.

## Files and replay

`event.csv.gz` retains individual event fits. `sensitivity.csv` summarizes each leading sign per star. `variant.csv.gz` includes all 2,288 variants. `trim` vetoes both signs of nearby excursions at 4.5 robust standard deviations, with an extended pre-event veto above 12. `tail` uses the separate 5.5 threshold with a 0.85-day pre-event span. Within the transit footprint `trim` and `tail` veto the opposite sign, while `clip` vetoes either sign. `reset` excludes windows touching a break. Scores for sets with no usable events are zero by convention. Event counts are necessary for interpretation. The comparisons share pixels, cadences, or selection in different combinations. No independence between reductions is assumed.

`campaign_metadata.csv` is a program-label subset of the [K2 Guest Observer catalog](https://keplergo.github.io/KeplerScienceWebsite/k2-approved-programs.html). Approval for a short-cadence program does not establish that a usable product exists. The metadata step opens no observations.

From the K2 directory, with the original discovery archives and dependencies in place, run

```sh
python left19_counts.py
python left19_stress.py 93d1108c9cd9eae6a1b023a9e39017dafa8ab10c3871a348976e5401a6d9b388
python left19_alias.py 123c2e5897538995bfb4a06a5c38ff45d5c27f3dc274e245ee2f4c09d07c717f
python left19_report.py --check
```

The last command alone checks the packaged evidence offline. To repeat the optional metadata extraction, run `python left19_programs.py` against the recorded public snapshot. A different catalog hash fails closed.
