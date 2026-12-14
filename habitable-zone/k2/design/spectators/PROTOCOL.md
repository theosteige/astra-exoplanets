# K2 discovery reanalysis in five fields with close neighbors

## Purpose and scope

This is a separate exploratory stratum. Interlock excluded the entire component if any two members approached within 150 arcsec. Here only the two unmeasured neighbors may be close. The selected primary must clear the 150 arcsec screen against every member. Never replace a failed primary with another member. Every earlier search and failure stands. The full Interlock signed science, calibration and failure rules in [the original protocol](../interlock/PROTOCOL.md) apply unchanged to these five science visits, with the exposure counts and authorization below. A different reduction of an exposure provides no independent test.

Only the first campaign of EPIC 211836339 and 211840719 (C5), 212464711, 212572350 and 212662489 (C6) enters discovery. C18 for each C5 star, C17 for each C6 star, and all other K2 visits remain closed. All TESS and other external visits are forbidden. No monitoring, status checks or inferred window reconstruction on returns. No spectator measurements or new pixel tables, including those in a common component. No automatic follow-up.

## Geometry and chronology

* The signed audit reconstructs 2,363 components from 5,156 positions with a 405 arcsec linking distance. The screening considered 401 power-qualified rows. Among 30 components comprising 37 choices removed by the earlier 150 arcsec rule, nine original primaries clear the primary-only restriction over all cross pairs of eight propagated epochs and the catalog position. Keep every actual and hypothetical trial separate in the record.
* Screen all 54 members, including prior discovery and protected visits, against 135 program masks plus the later high-declination Cascade sample. Keep seven entire same-role components with 37 members, requiring no prior TESS history in this stratum, at least 400 arcsec plus the motion margins against other programs and over 405 arcsec from the extra used return set. Audit 55 earlier product receipts on these same discovery visits. Exclude EPIC 211892050 and 212504930 under the existing Gaia DR3 and VSX field rule, including the pre-existing narrow interpretation of ambiguous amplitude entries. Retain the older interpretation in the audit too. The field catalogs are static. They cannot establish nominal single-star photometry.
* The local bounded header plan in footprints/plan.json predates this search. Exactly 21 compressed prefixes of 24,576 bytes were read on previously spent discovery visits, yielding only two FITS headers each, 665,280 inflated bytes in total. No pixel table byte was decoded. A disk guard pause was respected. Check all 100 within-field pairs, using detector channel and stamp geometry. Require at least 12 exterior pixels from each primary to all spectators. The minimum is 29.0172. Two spectator pairs miss the clearance, including overlap. Neither member can be used. Stamp separation cannot rule out flux contamination by optical wings.

## Exposure safeguards

Use products.csv and the original SHA-256 for every FCOR and K2SFF discovery reduction. The three spent C5 control hosts contribute four published clocks. Use their original status projections. Of five science visits, four require new mission status projections and EPIC 211836339 reuses its previous mission file. Decode only TIME and SAP_QUALITY with the strided reader. No new flux. Verify unique matches within 0.0001 day. Use one worker and wait at least 2.5 seconds before requests, with more than 10 GiB plus 5 MiB free. New work should use less than 100 MB. Four failed transfers leave the star unusable and its six simulations in the denominator. Never substitute products.

Combine mission and FCOR flags. Baseline exclusions are 1130799, 8192 and 2048 combined bitwise. Exclude the optimal aperture rolling-band flag 131072 from the search and veto conflicting centers. Repeat the stress including 262144. Count missing cadences and empty windows. Retain failed measurements and diagnostics.

## Search and decision

Use deep_kernel.py on both signs. Search between the larger of 2.55 days and 90% of Recent Venus and the smaller of 49.7% of the visit span and 105% of Early Mars. Positive controls allow the original two extra widths and 1.24 day floor. Keep signed trial counts and all stored peaks. Refit ranks 1 through 8 with rating at least 4, initial z at least 4.45, and area radius strictly between 0.19 and 3.6 Earth radii except for known controls.

Use finite_pass in interlock_shape.py as the sole discovery gate. Its 175 duration, shift and drift cells compare integrated transits with impulses and twelve one-sided pulses under the same baseline and depth prior. Require three events with at least 63% integrated coverage, two nontrivial temporal weights and no aperture conflict. Include every earlier fixed evidence, duration, depth, odd/even, secondary, rotation, paired-reduction and event-consistency condition. Keep legacy_pass and robust diagnostic only. Freeze the score before interpreting prior clocks. After scoring, annotate matches at the same sign within one mean duration of both phase and accumulated slip. Preserve duplicate and distinct predictions. No match in these summaries establishes public priority.

Require at least three of K2-117 b and c, K2-332 b and K2-95 b in positive ranks 1 through 8, at least three positive fixed profile passes, at least two positive integrated gates, and no fixed mirror passing either gate. These clocks have been examined previously. Calibration failure blocks promotion. Make 30 signed injections at actual discovery timestamps before this detrending, at 1, 1.6 and 2.5 Earth radii for each star with both signs. Use the earlier deterministic seeds, finite cadence treatment, 0.89 K2SFF scaling, fractional period match within 0.003 and first and last centers within 0.65 duration. Only finite_pass counts for full recovery. Report uncovered and partial cases. No inference about losses in the earlier reduction.

Preserve the original synthetic 52-minute first-rank miss and the six failed end-to-end dry injections. The earlier fixed-clock software exercise passed 11 of 16 injected transits in each sign and zero of eight impulse and blank cases in each sign. Do not count earlier controls as fresh tests. Report all signed tails even if null or poorly calibrated. No occurrence, false-alarm or validation claim follows from this exercise. Any future return test requires an independent fixed forecast and new authorization.

## Replay

Use one CPU worker with Python assertions enabled, from the K2 package. The offline checker uses SHA from seal.json. It excludes all unassigned product branches, checks the static hashes and does not open observations.

```
python -B spectators_freeze.py --check "$SHA"
```

After remote verification and explicit discovery authorization only, use the exact verified commit.

```
python -B spectators_status.py --authorized "$SHA" "$COMMIT"
python -B spectators_run.py "$SHA"
python -B spectators_decide.py "$SHA"
```

For separate replay, restore the discovery reductions via spectators_restore.py --restore with the digest. Reuse archived status projections, exact receipts and authorization for offline replay. Live projection needs the original prior mission file. Compare hashes and preserve original dates.
