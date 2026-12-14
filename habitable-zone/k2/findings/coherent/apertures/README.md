# K2 aperture and rotation challenges

This is an exploratory reanalysis of all 116 [retained survey clocks](../leaders.csv), using only the already opened Campaign 5 and 18 observations. The parent survey comprised 300 science stars. Its discovery search retained 30 dimmings and 86 brightenings on 99 distinct stars. These clocks were already selected for repeatability on some of the same photons. Each reduction is a check on sensitivity to the analysis choices.

## Measurement and version history

The [initial screening method](initial/method.json) was hashed before the exploratory aperture run. The [initial code](initial/fold_aperture.py) stopped before producing any result when there were no zero-quality positions to form a covariance matrix. The [failure log](initial/error.log) omits local paths. The [current method](method.json) requires 100 good positions to use the custom aperture models, and checks for sufficient usable flux before estimating scatter. This change applies to EPIC 211400665 and 211412221 in Campaign 18. Their intersected zero-quality samples number 77 and zero respectively. Position telemetry may exist even when all corresponding samples carry quality flags. The latter star also gives an empty-median warning when normalizing the archived light curve. It has no usable common-quality Campaign 18 measurements. Neither host advanced. The clock list, thresholds and decision function were unchanged. This study was conducted entirely on discovery data and carries no independent test interpretation.

The [input receipts](inputs.csv) cover 198 visits. The [aperture code](../../../fold_aperture.py) aligns K2SFF, FCOR and PDC to the MAST times and requires zero SAP and FCOR flags. It uses the same common-quality mask for two additional fits to SAP. One uses robust local quadratic regression against time and spacecraft position among up to 80 nearby samples. The other uses a local time spline and a spline in the principal roll coordinate with time and cross-roll terms. Exclude at least 0.17 d on either side of every selected half-cycle for that star from training. The local solver additionally excludes ±0.20 d around each predicted sample. Both models use only previously opened visits. Local transit fits use a line and an exposure-integrated trapezoid. Their noise floor for custom extractions is the FCOR noise, so any apparent precision gain must be treated cautiously.

## Selection

The [screen](screen.csv) reports every criterion failure. Require at least three fitted windows in five reductions. The minimum local scores are 5.2 in FCOR, 3.7 in K2SFF, 1.5 in PDC and 3.4 each in the two custom extractions. All except PDC have additional leave-strongest-out and weakest-event cuts. Require tentative radius no larger than 2.5 Earth radii and period between the nominal optimistic boundaries. Require at least two geometric forecasts between 3261 and 3338 BKJD. This interval is a broad campaign approximation, without inspection of the target's actual data coverage. The two hosts already registered separately were retained as reference cases and excluded from new selection.

The procedure retained eight more dimmings and ten brightenings. Flares and other transient brightenings need not share a noise distribution with dips. These counts do not provide a false-alarm probability. All events and signs remain in the [individual](events.csv.gz) and [combined](source_summary.csv) records.

## Additional checks

The [rotation code](../../../fold_rotation.py) compares a broad spline, harmonics of the strongest 0.2 to 12 d residual peak and a shorter spline with amplitudes allowed to vary. It excludes the nominated and intermediate windows. Its [event table](rotation_events.csv.gz) also tests each condition after removing the sample whose loss most weakens each event, as well as the half and two third phases. The [table of fitted periods](rotation.csv) gives a diagnostic frequency in each reduction and visit. The peak need not be the stellar rotation period.

The [conditional study](../../../fold_stability.py) fits a joint trapezoid model in the two discovery campaigns. Its rotation-control variant predicts additional repeatable residual structure from other stellar rotations in a time and phase neighborhood. [Window scores](conditional_events.csv.gz) are measured both at the shared clock and at the extra phases implied by halving the period. We retain [both signs](conditional_scores.csv), with the nominated sign counted as positive. The additional half-period log ratio uses the forecast depth under a common-depth hypothesis relative to a flat baseline, averaged over the discovery draws. It is conditional on these same selected data. It is inappropriate as an independent model probability.

The [geometry diagnostic](geometry.csv) uses the fixed stellar catalog mass and radius. It compares duration to the central circular duration, assuming radius ratio equal to the square root of fractional depth. For valid circular chords it estimates the impact parameter and contact-time fraction. For longer durations it records a small-angle lower bound on required eccentricity at fixed density. The procedure omits dilution, limb darkening, period selection and stellar uncertainty. Grazing cases in particular violate the simple depth formula. The resulting fractions are stress diagnostics only. The timing model uses a scrambled 16,384-point grid with 768 resampled draws. Effective sample counts for the strongest brightenings can be small. Higher resolution is used in the separately registered family.

## Follow-up priorities

| EPIC | Period in days | Nominal Earth radii | Main concern |
|---|---:|---:|---|
| 211423671 | 35.589 | 1.49 | The duration spans about 2.4 samples and a grazing chord is plausible. |
| 211642289 | 27.173 | 1.25 | PDC supports activity at half period. The shorter clock may be too hot. |
| 211835494 | 31.493 | 2.28 | Stellar radius and short-duration uncertainties affect the upper size limit. |
| 211908826 | 49.268 | 2.03 | Three shared events, short duration and pronounced stellar modulation. |
| 211927803 | 35.415 | 2.36 | Many geometric draws imply grazing, and only about two samples span the event. |
| 211934092 | 35.509 | 2.26 | Nearly all draws exceed the catalog-based maximum circular duration. Strong 1.03 d modulation. |
| 211829936 | 25.335 | 1.69 | The signed score is sensitive to the rotation model and the duration is long. |
| 212000966 | 34.396 | 1.87 | Three events with weaker consistency across alternate reductions. |

The [new registration](family/c16/protocol.md) advances only three of these. Selection was motivated by conditional size, individual consistency and retention under rotation challenges. The hypotheses remain uncertain. There is no claim of novelty, validation or confirmed habitable-zone classification here.
