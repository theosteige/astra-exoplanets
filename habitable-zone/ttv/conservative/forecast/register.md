# Independent Kepler quarter replication with both signs

Registered on 2026-12-14 before retrieval of any science H or reuse of any H calibration product. The earlier discovery commitment is 621f99ccdb50c421046ba768c044336ca1a09e0feaa3880da0286993ac648e8a, independently verified at remote 147f3eac6438d8b56196544dbd1168dcbc47679b. This registration applies only to this Kepler experiment. The selection, posterior approximation and recovery requirements were specified in PLAN.md and PROTOCOL.md before this reanalysis of the previously spent D files. Previous less successful controls and the reasons for changing thresholds are recorded in previous_run.json and PROTOCOL.md. The earlier failures remain failures.

## Selection and release

All 249 prior D visits matched their archived fingerprints. Exactly 18 search stars, 3 retrospective calibration stars and 1,152 possible signed discovery slots were counted. The initial 52 surviving science rows contained 20 dips and 32 brightenings. The robustness and calendar checks retained all five clocks below. Include both directions of each row. Count both KIC 5941362 rows even though they refer to the same three files. No ties, low power, aliases or unpleasant outcomes allow removal. Positive control clocks came from a blind linear search of only their previously used D data with other published planets masked. All three recovered the intended periods at rank one. Their reserved products have already been used by a separate study and will be replayed only for retrospective calibration.

|KIC|D period in days|Selected template|H quarters|Approximate score-only power|Full-depth signed recovery in 12 trials|
|---|---|---|---|---|---|
|10118339|55.20556474|Smooth brightening|3, 6, 13, 16|10%|1|
|5941362|97.80747249|Smooth dip|3, 10, 12|18%|1|
|5941362|86.85497710|Smooth dip|3, 10, 12|9%|0|
|6669028|92.70985094|Smooth brightening|4, 11, 14|19%|3|
|7917325|48.98641759|Smooth dip|3, 6, 9, 16|25%|2|
|4138008|112.30280219|Kepler-442 b|6, 9, 12, 16|74%|7|
|9002278|122.38571926|Kepler-62 e|3, 11, 14, 16|91%|10|
|10604335|92.75048390|Kepler-283 c|4, 9, 11, 14|96%|10|

Follow predictions.json and draws.f64 exactly, including 2,048 draws per clock for each of two D-based forecasts. Include the fixed D timing as well. Authorize just 14 specified unique whole-quarter science LC files and the 12 exact prior calibration files after a new independent archive confirmation. Keep the other 52 science test quarters, all pixel data, other cadences, TESS and other instruments closed. The target-pixel names are identifiers only. Header-only geometry does not provide photometric confirmation. Earlier survey overlap on TESS never supplies a new test in this study.

## Decision fixed before scoring

* Enforce replication.py as signed in the discovery commitment. Both preferred and opposite tails for eight forecasts enter the family, 16 tails total. The primary floor is 3.5 with Gaussian Bonferroni probability at most 0.01. Require both 131,071-draw phase nulls, using common-calendar and local 12-day rotations and their two-sided family maxima under the same opportunity mask. The upper endpoint of the two-sided 99 percent exact binomial interval must be below 0.01 in each. These are conditional calibration checks. Shared astrophysical or instrumental structure may violate phase exchangeability.
* At least two usable events in two different quarters must contribute. No event or quarter can supply 75 percent or more of positive evidence. Minimum signed scores after removing each event and each quarter are 1.5 and 1.2, respectively. Require the alternate ensemble and SAP scores each at least 2.5, the fixed D timing score at least 2, and log predictive density gain relative to zero depth at least ln(100). A failed gate stands. Report signed outcomes, sensitivity, and strong negative outcomes even when unfavorable.
* Enforce the same full rule on the identified controls. Require at least one full control success and at least two identified and active controls with primary and SAP scores each at least 3. Any passed opposite tail or selected brightening vetoes the whole family. Also retain stress results with at least three events, 2,310 tails for this complete roster and 3,720 under the earlier penalty. Neither can rescue a failed primary decision. A primary-only success must be reported as dependent on the revised procedure.
* A calibrated recurring dip justifies further independent review of position, shape, binaries, systematics, clocks, stellar models and published work. No score from this trial validates or confirms a planet. Weak or missed coverage cannot establish absence. No alternative rephasing, manual event editing or refit is part of the test.

## Scope of the evidence before H

The nominal score-only power in the table uses D fits and a public calendar. Full-depth counts use separate signed injection rehearsals on shifted discovery noise with one injected clock per star and 4,095 phase draws. They describe individual recovery before the whole-family control veto. Both signs, weak injections, null trials, simultaneous and separated trials, and high negative scores are archived. In the high-amplitude simulation both signs recovered all eight. Recovery under realistic amplitudes was weak. The clock distributions are local approximations after selection and cannot rule out aliases or establish a perturbing mass.

The five selected clocks all used sinusoidal timing offsets. KIC 7917325 had a D score of 8.71 after one common-date exclusion and 7.02 when offsets were set to zero at the same period and epoch. Its static Gaia crossmatch includes a 1,914.79-day non-single star about 26 arcseconds away and a 0.23833-day eclipsing source about 47 arcseconds away. A period comparison does not localize this signal. KIC 5941362 has non-overlapping local windows for its two D clocks, which fell to 5.17 and 3.69 with zero timing offsets. Its periodic variability and coincident harmonics need review. The saved run_context.log contains the exploratory diagnostics for every selected clock. These have no selection or decision role. They were produced by context_d.py with SHA-256 bf38103bb286d1882abb124118a47b0e1aaf4d60e1201487f604eb12e2c74796.

No direct planet priority match was identified for the dimmings in the preliminary archive review, including raw ExoFOP community records, NASA archive, H Company, Skydex, Exofinder, indexed public pages and SciX searches performed with the independent coordinator. A direct arXiv API cooldown and alias sensitivity limit that screening. This is not a uniqueness determination.
