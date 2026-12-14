# Direct repeats with a short final visit and two directed discovery systems

This is a discovery-only extension. The timestamps and SHA-256 values in the accompanying selection, retrieval receipts and test registrations distinguish each step. Nothing in this design releases any C19, TESS, ground, spectroscopic or high-resolution measurement.

## Selection

Starting from K2SFF product names in C3 and C12, intersect with C19 product names in the [MAST campaign scripts](https://archive.stsci.edu/missions-and-data/k2/k2-bulk-downloads). No download script is executed. The EPIC/TIC map yields 10,080 common EPICs and another 473 objects without compatible stellar identities, which are listed separately. The program also evaluates the existing imaging and planet-host inventory. Preserve all earlier assignments and reservations. Use the TIC stellar metadata, measured Kepler magnitude or color proxy, nominal optimistic-zone extent, approximate Earth-radius signal and spacecraft sector geometry recorded in the catalog tables. The planning estimates do not include realistic correlated noise. The geometric TESS footprints do not establish usable observations or measured duty cycle.

The field list uses the previous catalog masks plus 315 arcsec and an additional proper-motion allowance at each target. The same allowance applies to both stars in pairwise thinning. The two auxiliary searches checked the latest ground and RV directions independently. The frozen lists contain no exposures. The direct-repeat subset requires campaigns exactly 12 and 19, optimistic inner period up to 45 d, stellar radius up to 0.56 solar, Earth-radius signal proxy above 1.2 and no preliminary catalog flag. The 150 targets in the initial list remain guarded. For each direction identify the Gaia DR4 source against the TIC position propagated from J2000 to 2017.5. Require an unchanged Gaia ID within 1 arcsec or an unambiguous position within 0.5 arcsec with no other match within 1 arcsec and G consistent within 0.8 mag. Seven changed-ID close pairs fail this rule and remain unopened. The signed release covers only the 143 unambiguous C12 discovery visits plus the following two discovery visits, and four previously used published control stars.

* EPIC 205530323, C2. Mask both published clocks from the NASA K2 planets and candidates default table. The 4.270650 d clock has BKJD 2061.5860 and duration 1.392 h. The 7.643090 d clock has BKJD 2067.5155 and duration 1.296 h. Exclude a half-window of 0.84 times each full duration plus one long cadence, in both reductions, before any search. Gaia resolves a background source that gets substantially closer after K2. An outside recovery would require a time-dependent source model.
* EPIC 204414551, C15. This imaging-catalog target has a Gaia DR4 ESP-UCD neighbor at about 32 arcsec with similar parallax and proper motion. Preserve both positions for any later localization and dilution test. No image or contrast-curve contents are used here.

The [C19 release notes](https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html) imply roughly one week of good return coverage. This is a weak recovery opportunity. Later test design must account for phase uncertainty, all aliases, depth, noise and available coverage before opening any return observation. No C19 or external data are assigned for the four controls.

## Detection and controls

For each authorized visit only, read EVEREST v2 FCOR through its first time-series HDU and K2SFF default-aperture text. Verify the hash of each receipt, time ordering, identity when present, expected campaign bounds and overlap. Use the same initial quality mask, 75/25 combination on matched exposures and independent fit of both reductions as the signed singlefold search. The reductions share photons and never count as independent experiments. Shared cadence IDs match to better than 0.0001 d. The computation saves all coverage counts. Reset diagnostics retain free offsets across discontinuities.

Apply the frozen periodic method in the adjoining singlefold protocol, including both signs, up to 16 distinct seeds and at most five eligible fits per sign. The cuts in singlefold_search.check and tail19_search.periodic are controlling. Report the best passing clock per star and sign, all fits and all passing events. Apply the frozen sparse-event method in the adjoining sparse_events protocol to the same visit, keeping all surviving one-event and paired-event alternatives. The duration and absent-event tests use the same orbital geometry and period support as that method. Rank the alternatives by those scores within each class. Inspect signed survivors ahead of lower-ranked alternatives, first checking reported clocks and aliases, source identity, instrumental coincidences and plausible radius and insolation. These rankings are exploratory and carry no population significance. Both known inner signals remain excluded from new-candidate claims.

Run both mock suites before retrieval. Positive controls use previously opened C3 K2-72 b/c/d/e and C5 K2-117 b/c, K2-332 b and K2-95 b. Report all eight fixed-ephemeris controls and blind signed ranks, including misses and known signals outside the nominal HZ. For discovery stars with EPIC divisible by five inject both signs at matched periods, durations and depths in both sparse classes, and compare periodic seeds when the injection period interval is nonempty. Retain unsupported trials explicitly where defined by those methods. Injections operate on reduced time series and cannot calibrate attenuation by the original image pipeline.

## Reproduction

Use the frozen catalog tables to reproduce the roster without any external project directories. The optional catalog-construction scripts record how the snapshots were obtained. Gaia and AllWISE query responses are cached outside the release, with requests, source URLs and hashes retained for the selection. From the K2 subdirectory run the following with a single BLAS thread and the independently archived SHA-256 of the split file.

```
python tail19_freeze.py
python tail19_data.py "$SHA256" --retrieve
python tail19_search.py "$SHA256"
```

The last step refuses network access. Replaying with another library or compiler version may change low-order numerical precision. Never substitute a different campaign for an unavailable measurement. Triage, recovery and formal statistical validation are separate requirements.
