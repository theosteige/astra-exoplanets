# Frozen K2 Campaign 16 recurrence test

## Purpose and history

This is a prospective test of two already selected clocks on two stars. Discovery includes K2 Campaigns 5 and 18, which bracket the reserved Campaign 16. All photometry from the discovery campaigns remains spent. Earlier screening includes the original survey, alternate reductions, [Deep](../../findings/deep/RESULTS.md) and [fixed-clock diagnostic](../../findings/anchored/RESULTS.md). The latter two decisions were respectively recorded with registration digests beginning `b8e80c37` and `0b7d6cd9`. The [earlier C5 and C18 analysis](../../findings/multi_checks/README.md) also found a different 46.62494-day K2SFF signal on EPIC 211401870 which failed to reproduce in FCOR. The [prior position-based study](../../findings/reseed/quality.csv) reports its severe detector flags.

The selection history matters. Deep considered 109 stars with 2,417 dimming and 2,616 brightening entries. It diagnosed 581 and 638, respectively. Fourteen dimming periods on ten stars and 160 brightening periods on 73 stars survived the broad initial screen. The two chosen dimming clocks were each challenged alongside five dimming and six brightening competitors. Both stars have other plausible local fits. These discovery statistics are not likelihood factors for this independent test.

The [prior access list](chronology.json) records filenames before release. The original full guard used 118 catalogs. [Additional checks](supplement.csv) include ten proposed Kepler targets, eight RV directions and 600 earlier C16 directions. Closest earlier C16 separations are 1,540.0 and 879.7 arcseconds. No C16 exposure on either direction has been opened. All TESS, other instruments, pixels and other K2 targets and campaigns remain excluded. Only after independent verification of the seal can this test access both stars in C16.

## Absolute predictions

Times are BJD TDB minus 2454833, in days. No timing grid peak, posterior or alternate ephemeris can move an event to match a test dip. The two nominal centers are the original discovery fits.

| EPIC | TIC | Period | Reference time | Duration (days) | Discovery depth (ppm) | C16 centers |
|---|---:|---:|---:|---:|---:|---|
| 211401870 | 396847411 | 19.91412856 | 2350.58392 | 0.040027 | 2774 | 3266.63383, 3286.54796, 3306.46209, 3326.37622 |
| 212005981 | 197215399 | 19.20839720 | 2341.25613 | 0.085082 | 821 | 3263.25919, 3282.46759, 3301.67599, 3320.88438, 3340.09278 |

The exact [predictions](predictions.csv) and [clocks](alternatives.csv) take precedence over this rounded table. All 24 trial periods are listed, with 80 nominal C16 times within the externally published [campaign window](https://keplergo.github.io/KeplerScienceWebsite/data-products.html). Only the two marked primary can count as recoveries. The eight other clocks passing the exploratory local morphology gate enter as likelihood rivals. All 22 other clocks also enter an amplitude-free local score comparison. The previously rejected 46.62-day signal belongs to a different search and cannot create a recovery.

The [256 predictive draws per active clock](draws.csv.gz) contain epoch, period, first-to-fourth contact duration, ingress duration as a fraction of total duration and depth in ppm. The ephemeris is linear. The zero-centered timing covariance is obtained by weighting the prior event cycle numbers with individual timing errors estimated from exposure length, duration, measured noise and expected depth. Inflate the errors by 20% and add a shared three-minute timing term. Predicted standard deviations are 8.76–9.19 and 16.74–18.04 minutes for the primary clocks. Each duration has log scatter 0.17 and each expected depth has log scatter 0.29 with median 90% of discovery depth. These heuristic distributions capture selection and timing uncertainty. They are not derived from physical light-curve posteriors. Nominal area radii of 1.61 and 1.07 Earth radii and fluxes 1.03 and 1.42 Earth are only preliminary, with the latter near the optimistic hot limit.

## Data products and rolling-band vetoes

Limit access to the exact two stars and three products per target stated in the registration. The primary flux is the EVEREST 2 FCOR first table, with corroboration by the correlated K2SFF default aperture. The standard mission light curve is used only for TIME and SAP_QUALITY. The [binary status reader](../../returnpair_quality.py) reads only those two strided columns from the table bytes, hashes and discards the source buffer, and caches only two arrays. No PDCSAP or SAP flux is interpreted. The isolation test replaces unused columns with arbitrary constants, validates output identity and rejects wrong labels.

Rolling-band bits 131072 and 262144 designate optimal-aperture and full-mask detections, respectively, according to the [K2 instrument handbook, Appendix A](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/KSCI-19116-002.pdf#page=37). Some earlier FCOR releases omit these bits. Take the union of FCOR and mission quality. Match both flux channels and mission times within 0.0001 day, apply the fixed basic quality mask, and exclude bit 131072 before the primary analysis. Track all flagged timestamps, including times excluded from the flux intersection. Also evaluate the original basic set and the stricter set excluding both bands as vetoes only.

EPIC 211401870 is a **low-reliability case**. In C5 and C18, 893/3,335 and 1,640/2,248 paired samples had optimal-aperture flags. The earlier FCOR-only quality metadata missed all 893 in C5. The seven original nominal events drop to three usable C5 events with no usable event in C18. A direct linear FCOR profile estimate falls from 2,902 ppm at score 6.40 to 2,590 ppm at 3.54. The same-channel C18 peer also had 2,026/2,236 affected samples. EPIC 212005981 has only ten C5 and four C18 paired samples marked. All six protected events remain, with depth 845 ppm and score 5.99. Flagging need not imply an astrophysical event is spurious.

The [band audit](band/) retains original depths, signal signs, both campaigns, controls and three mask variants. `band/events.csv.gz` contains fixed-clock weights, overlaps and outcomes. `band/summaries.csv.gz` records the zero-offset fits and 32 displaced trials per primary or control. For a linear fit at each displacement the corresponding injected and sign-reversed estimates follow by adding the injected depth to each signed residual estimate. The median expected score drops from 5.21 to 3.31 for EPIC 211401870, with at least two covered events for 26/32 displacements compared to 32/32 before. EPIC 212005981 remains at 32/32. No phase shift is used in the absolute test.

## Family decision

The exact rules reside in [returnpair_score.py](../../returnpair_score.py) and [returnpair_clean.py](../../returnpair_clean.py). Both signs receive identical numerical cuts. A qualifying brightening yields a negative-control alert, never a recovered planet.

1. Evaluate the fixed aligned posterior-mean template against a full phase grid at eighth-cadence resolution or finer. Use identical phase-invariant preprocessing for all shifts. Count phases above 40% of maximum template information and require at least 400 usable phases, including zero. The one-sided tail fraction includes ties and the unshifted prediction. Multiply by four, for two directions and two signs. Require adjusted rank ≤0.01, FCOR robust score ≥3.5 and fitted/predicted depth ratio within 0.30–2.00. This is an empirical rank conditional on the selected forecasts, assuming exchangeability within a broad coverage class. It is not a global survey significance or validation statistic.
2. In original-flux prediction windows project local nuisance levels and slopes, using off-transit scatter and a nonnegative correlated-noise floor. The smoothed template must have at least two samples above 10% and at least 52% of the predicted integrated area. At least two events must each have predicted score ≥1.1 and measured score ≥1, both with no optimal-aperture band flag within half a duration plus half a cadence. Require no sensitive event below −1.5, reduced scatter statistic ≤5, score after any one event deletion ≥1.35, after any central exposure deletion ≥2, and total score ≥3.
3. Marginalize over a shared draw for all events, allowing 7% prior probability of missing an otherwise covered event. Require log likelihood ratio over null and improvement over the opposite sign both ≥ln(10). Require positive ratios under quadratic nuisance fits, reset-step projection and 1.7× timing error, and a positive buffer result if at least two events remain after removing reset neighborhoods. The uncut FCOR score must exceed 1 with at least two covered events, positive log ratio and positive SFF score. The full-mask stress must retain positive FCOR score and log ratio when at least two sensitive events remain.
4. K2SFF must have a usable phase grid, score ≥1.5, one-sided rank ≤0.12 and depth ratio 0.15–2.8, plus two covered events, positive log ratio and local score above 1.5. No likelihood multiplication between products.
5. A period-specific pass needs both even and odd informative primary events and at least one informative half-cycle site. Compare the full model with alternate parity-only trains for 2P and a tied-depth P/2 train at the same observed locations. Require at least ln(1.5) improvement over the best of these, ln(3) over any eligible active rival, and a higher same-sign local score than any other fixed clock with two covered sites. A competing clock cannot create a positive result.
6. With fewer than two clean informative sites report insufficient coverage. With consistent evidence but unresolved clock report uncertainty. Otherwise the outcome is a miss unless all cuts pass. Report both signed trials for both stars, including all failures. No later reprocessing can promote a miss under this design. An absolute recovery only supplies evidence of recurrence and cannot address novelty, stellar source or false-positive probability on its own.

## Sensitivity and rehearsal

The geometry model draws 8,192 hypothetical observations at the actual predictions using synthetic long-cadence phases, log noise uncertainty, assumed losses and the discovery parameter draws. The nominal predicted median signal-to-noise ratios are 3.44 and 4.12, with frequencies 0.484 and 0.659 of reaching 3.5 plus two informative events. Increasing the noise scale by 45%, reducing the signal to 78% and increasing data loss lowers these to 0.042 and 0.101. This [opportunity model](opportunity.csv) precedes all trial, model and detector cuts.

The full signed rehearsal uses 32 resampled pairs of 2.35-day C5 and C18 discovery blocks per target, including gaps, joint noise and the actual historical quality flags. Prior candidate windows are excluded from the source blocks. All four catalog clocks recover with their correct sign and none with reversed sign. High-significance synthetic transits recovered in both signs. Blanks, single events, half periods, double periods, a different predicted clock, one-clean-event, gap and fully flagged cases produced zero recoveries. The second run used integer status codes in resampling after a preflight type error. The earlier rehearsal without band cuts is retained separately.

| EPIC | Before band cuts, dips and rises | Final dip recovery | Final rise recovery | Clean coverage |
|---|---|---:|---:|---:|
| 211401870 | 9 and 6 of 32 | 1/32 | 1/32 | 16/32 |
| 212005981 | 15 and 10 of 32 | 15/32 | 10/32 | 32/32 |

These outcomes describe sensitivity to the assumed signal in resampled discovery noise. They are not expected C16 artifact frequencies. All pre-release work used previous campaign summaries, authorized discovery data, program dates, or synthetic data only.

## Reproducibility

Run from the K2 directory with one numerical thread. Verify the packet and synthetic isolation without archive access. The optional discovery calibration replay additionally needs the previously cached C5 and C18 paired inputs and uses the bundled compressed D flags in `band/paired_status.json.gz`. Each status array is keyed to an explicit EPIC and campaign and to the SHA-256 of the exact paired times. No standard-product flux is included. `returnpair_test.py` requires a separate authorized release receipt and checks all forecast files before a replay. An existing result package lacking local caches can be restored with `--restore` to require the original public-product digests. No other visit is authorized.

```sh
python returnpair_register.py --check "$SHA"
python returnpair_safety.py
python returnpair_predict.py
python returnpair_controls.py
python returnpair_band.py
python returnpair_masked.py
python returnpair_test.py "$SHA"
```
