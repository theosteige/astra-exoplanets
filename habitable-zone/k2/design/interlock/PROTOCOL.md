# Interlock, a K2 discovery reanalysis

## Scope

Estimate which short or barely sampled transits can be distinguished from a recurrent one-cadence excursion or an asymmetric pulse. This is an exploratory reuse of the original signed discovery products. The earlier searches and their failures stand. A second reduction of a K2 exposure and a second fit to it provide dependent checks. Neither provides independent confirmation.

The sealed allocation is 36 primaries, one per sky component, and three previously used positive controls. The science visits are 24 C5 and 12 C6 light curves. Leave the corresponding return campaigns unopened, C16 for two, C18 for 22 and C17 for 12. All TESS sectors, all external instruments, all unlisted products and all neighbor time series are prohibited. Control returns are prohibited. Any future test requires its own public-priority check, timed prediction, treatment of all alternative clocks, multiplicity correction and separately verified release.

## Static selection

The 5,156 original directions form 2,363 connected components under 405 arcsec for the union of catalog positions and propagated positions. The original assignments, identifiers and receipt times are preserved. Source snapshots record the original cross-program roster hashes and their derived separations. The offline audit rebuilds the graph and checks the stored separations, complete component membership, original roles and exclusion labels. It does not need raw observations from any other project.

* Require two discovery reductions, the original clean field and contamination cut below 0.09, and a Gaia identifier. In the original sensitivity simulation require q16 at least 0.035 or q25 at least 0.18. Select at most one primary per component by decreasing q16, then decreasing strong25, then EPIC. Exclude mixed discovery and test assignments, components over ten members, separations below 150 arcsec, earlier allocations, known signals, ambiguous identifiers and previous return footprints. All members must clear the identity, motion and angular guards. This rule precludes using a same-group neighbor as a new independent star.
* The q values are opportunity estimates conditional on the injected planet transiting. See the 4,096 draws in design/deep/provenance/power.py. Period is log uniform inside the clipped optimistic interval. Approximate whole-event retention is 84% in discovery and 80% in return. Count at least three discovery events and two return events, expected discovery S/N at least eight, S/N for one return transit at least 2.5 and total return S/N above a timing-window penalty. These estimates use campaign geometry and proxies for noise. They are neither measured completeness nor a yield forecast.
* Record all 151 screened directions, 86 admitted members and 56 nominated stars. Bypass only previous TESS exclusions, forbidding every TESS exposure. Overlap bookkeeping for 19 prior TESS identifiers preserves 58 discovery roles, ten reserved roles and six nontraining labels after deduplication. No TESS measurements or rankings enter this analysis. The supplemental static audit checks two newer RV positions.
* Use the archived 430 arcsec Gaia DR3 and VSX queries with recorded failures, mirrors and hashes. Require the same Gaia ID within 0.4 arcsec, G within 0.3 mag and motion components within 10 mas/yr. Require RUWE at most 1.4, IPD multiple peaks at most 3%, no NSS flag, positive parallax with fractional error below 10%, nearest source beyond 5 arcsec and total catalog flux ratios below 0.09, 1 and 8 within 13, 24 and 36 arcsec. Apply the bright, variable, eclipsing and component vetoes in interlock_field.py.
* A VSX minimum can be an amplitude. Use the brighter of Gaia G and VSX maximum only for a unique match inside 3 arcsec with both finite and agreeing within 3 mag and with the reported numeric minimum more than 5 mag brighter than both. Preserve the conservative brightest bound in all ambiguous cases. The field files retain both versions. Nine stars are admitted by this change. The additional stars identified in older program audits stay excluded.
* For 51 earlier discovery stamps read bounded 24,576-byte compressed prefixes and decode exactly two FITS headers each, zero table bytes. Require a 12-pixel gap. The minimum across 35 within-group pairs is 30.5941 pixels. The 15 neighbors remain spectators. Header geometry alone cannot exclude optical contamination or a hidden companion.

## Exposure access

Use products.csv only. Check the original EVEREST FCOR and K2SFF hashes and match unique samples to 0.0001 day. Combine EVEREST flags with mission status. From standard products take only TIME and SAP_QUALITY using the isolated byte reader. Reuse three previous mission products and 33 new status projections from the same discovery campaigns. Control masks are reused from the earlier acquisition. Retain failed requests, exact UTC receipts and raw and derived hashes. Four transport failures leave that star and its six injections in the denominator without a pass. No replacement products. One network worker, at least 2.3 seconds between requests, at least 10 GiB plus 5 MiB available before retrieval, under 100 MB of new work.

The baseline mask uses the union of 1130799, 8192 and 2048. Remove aperture rolling-band flag 131072 from the search and veto affected centers per compacts_profile.py. Also test a stricter mask adding 262144. Unavailable exposures and empty baselines contribute no score. Record empty-median warnings from the earlier local baseline code.

## Signed decision

Run both transit and brightening searches with identical cuts. Save the trial counts and retained ranks for both. Use the paired reduction and rotation profiles in deep_kernel.py, the signed single-visit grid and the exact published controls in findings/singlefold/controls.csv. The science lower period is the larger of 2.55 d and 0.9 times Recent Venus. The upper period is the smaller of 0.497 times the visit span and 1.05 times Early Mars. Controls start at 1.24 d and allow two extra widths. Retest ranks one through eight with rating at least 4, preliminary z at least 4.45 and preliminary area radius strictly between 0.19 and 3.6 Earth radii. Omit that radius cut only for the known controls.

The sole science decision is finite_pass in interlock_shape.py. Use a recurrent finite-exposure trapezoid, an impulse and twelve directional pulses sharing the same data, baseline, epoch, drift, duration and half-normal depth prior. Sum over 175 local cells, seven durations by five shifts by five timing drifts, including the normalized weights in grid(). Require three usable events. A recurrence needs at least 63% exposure-integrated coverage, two nontrivial cadence weights and no conflicting aperture flag. Partial windows can contribute to the shared likelihood but do not count toward the required three. Require nonnegative log contrast over the impulse and the mean pulse model, log transit evidence at least five, z at least 4.5, robust common log evidence at least five and leave-one-out log evidence over 0.6.

At the transit mode repeat the coverage, duration, area radius, nominal optimistic irradiation, event support, wing, odd/even, secondary, phase-residue, quiet-window, quadratic baseline, rotation and paired reduction checks. Use the published stellar proxies for screening and reserve physical classification for follow-up. The event consistency test mixes 94% Gaussian with 6% Student t with three degrees of freedom and scale 2.5. Allow 12% depth scatter. Compare one common depth with independent depths over 141 log-spaced area radii from 0.32 to 2.70 Earth radii. Require log common evidence at least six, positive common-versus-independent preference, weakest deletion above one, guard at least five and mirror at most one. The code freezes every inequality. Keep legacy_pass, robust and intermediate gates as sensitivity diagnostics only. These likelihoods condition on a period search and do not establish a false-alarm probability.

Save all outcomes before annotating prior clocks on these exact discovery pairs. Match the same sign, accumulated timing slip and initial phase difference each less than the mean duration. A missing match is descriptive. It cannot establish public novelty.

## Calibration and failure policy

* Known C5 controls are K2-117 b and c, K2-332 b and K2-95 b. Require at least three of four dimmings in ranks 1–8, at least three positive fixed-ephemeris profile_pass, at least two positive fixed dt_gate and no fixed mirror passing either check. Record every control including failures. No promotion if the calibration fails.
* For each science star inject transits and brightenings at 1, 1.6 and 2.5 Earth radii. Use the same seeded period, phase and impact parameter at each radius and sign. Inject into released corrected fluxes at their real timestamps before the new detrending, scaling the K2SFF injection by 0.89. This cannot assess losses in the upstream reductions. A matched eligible peak needs fractional period error below 0.003 and first and last centers within 0.65 input duration. Require finite_pass for end-to-end recovery. Keep all 216 injections and report coverage separately.
* Preserve the synthetic failures. The 52-minute control ranked first but the integrated score favored a pulse. The separately seeded fixed-clock transit challenge passed 11 of 16 in each sign versus seven for the earlier robust check, with zero of eight impulse and blank cases passing in each sign. This is a small software exercise. In dry_injections.csv five of six injections matched the period yet all six failed the end-to-end criterion. Report both sign tails in observed results. Do not add a second route if the primary criterion fails.
* Keep original discovery and test records intact. Only a new prediction can authorize any return measurement. A pass here alone does not establish a planet.

## Replay

Run from the K2 package with a single CPU worker and Python assertions enabled. Use the registration SHA-256 recorded in seal.json. The imports folder supplies the three historical catalog modules used for definitions by select_sample. The checker runs offline on the signed packet without opening any science visits.

```
python interlock_freeze.py --check "$SHA"
```

Only after the independent timestamp and explicit discovery release, the acquisition and search sequence is

```
python interlock_status.py --authorized "$SHA" "$COMMIT"
python interlock_run.py "$SHA"
python interlock_decide.py "$SHA"
```

For a separate installation, restore the FCOR and SFF discovery inputs with interlock_restore.py --restore and the same digest. Reuse the archived status projections and authorization receipt for offline replay. The live status step needs three prior FITS caches. Preserve the original registered UTC and product hashes when comparing results.
