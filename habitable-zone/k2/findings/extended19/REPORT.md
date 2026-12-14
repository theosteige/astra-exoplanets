# Additional cool stars with a censored K2 visit

No independent observations were used or released. Two periodic dimmings merit an explicit negative record. Neither is proposed for an archival validation test.

## Coverage and calibration

The registered search was restricted to 828 previously searched K2SFF discovery products and 19 existing positive controls. The stored discovery files omit 710,662 rows from the original 19-day intervals and retain 2,005,909 elsewhere. Additional edge trimming placed the last included exposure at least six hours away from either shutter boundary. The minimum separation between the included exposure edges was 19.51596 d. EPIC 246297641 lacked a usable pair of arms. The other 827 searches evaluated 9,495,675,834 heavily dependent phase hypotheses, of which 1,802,419,083 met coverage requirements. Those counts are computational diagnostics. The public K2SFF reduction was made upstream and can couple the intervals. Even a successful future internal recovery would still warrant a genuinely independent observation.

The calendar allowed at least three predicted events with adequate area split across both arms for 24 of 31 in-grid control clocks. The search recovered 22 of those 24 with the correct sign and zero with the opposite sign. It missed K2-316 c and EPIC 206032309 b. Removing 424 further control cadences by applying same-campaign discovery gaps yielded the same outcomes. The other seven clocks lacked support, and K2-316 b was below the period floor. The two control versions reuse observations.

All 67 synthetic pairs had usable injection calendars and zero preexisting signed matches. Among adequately covered random-phase cases the recovery was 9/13 fading and 6/13 brightening, including 4/7 and 3/7 for the 1.60 Earth-radius subset. Centering one synthetic event on a real missing cadence gave 6/14 and 7/14, including 2/9 and 3/9 at 1.60 Earth radii. None of the remaining 40 pairs without three visible events was recovered. See sensitivity.csv. These small conditioned counts cannot estimate survey completeness or a false-positive probability.

## Signed screening

The first challenge included 170 dimming and 1,655 brightening ephemerides. Ten and 75 respectively survived the three fitted models. The registered review flag retained two fading and 35 brightening ephemerides, with two and 22 respectively meeting nominal size and HZ cuts. Brightenings can include flares and correlated residuals. The strong sign imbalance cautions against interpreting an individual fitted score as a Gaussian significance. Neither star with prior imaging metadata had a qualifying dimming.

The post-selection stress calculations used only these same discovery arms and the previous blockchallenge and blockedge recipes. They masked the predicted centers when fitting short-period and drifting stellar variation, compared half- and third-cycle phases, and deleted samples immediately adjacent to cadence gaps. The adverse_clear column in stress_combined.csv covers those two stress tests and the initial eligibility cuts only. It does not include the extra visible-event consistency check in edge.csv.gz. Nine nominal brightenings and one nominal dimming retained that limited flag. Exposure times below are BKJD. Radius estimates assume an undiluted central source using the survey stellar radius.

* EPIC 212310858, TIC 287344769, 10.97615191 d, reference 2403.98640422, area radius 1.43 Earth radii. This short clock is near the optimistic hot edge. All six visible-event diagnostics find the opposite sign at 2393.01025231, from −2.71 to −0.93 in signed score. The three events in the original challenge alone had a corrected score of 6.61. Using every estimable visible center yields only 2.42–4.88 across the raw and corrected baselines. Its apparent survival in stress_combined.csv hence fails to establish a robust repeat. Two predicted centers inside the omitted block stay closed.
* EPIC 215916485, TIC 126672325, 22.36531581 d, reference 2473.97086927, area radius 1.41 Earth radii. The three visible centers give 6.25–6.94 together. The middle one at 2518.70150089 contributes only 1.49–2.35 and loses support after deleting gap-adjacent cadences. This leaves two usable centers with a combined raw score of 4.92 compared with 6.38 before deletion. The next center after the reference, 2496.33618508, falls in the extra trimming margin about 0.151 d before the original omission begins. That margin was available to earlier discovery work and cannot provide a fresh test. The original omission contains no forecast. The only geometric TESS sector has an approximate survey score of 1.37 for the fitted size before timing loss and other systematics.

The community archive screen in the design record checked identifiers and used a prior public detection as a positive control. The early follow-up search found no matching planet parameter or TOI. This is an incomplete priority check. No claim of novelty or planethood follows.

## Replay

Replay the locked program in design/extended19/PROTOCOL.md with the independent digest stated in authorized.json. Then run the following from the K2 project root with the same environment.

    python postextended.py
    python extended19_stress.py
    python postextended.py --release

The audit recomputes the recorded counts and verifies the products against results.json. The stress code uses the same offline authorization and masked loader. The exact release hashes include the two analysis scripts, all tables and this report.
