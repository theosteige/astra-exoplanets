# Cool stars outside the operational TESS footprint

## Scope

A previous proximity guard rejected every row near any of the 57,771 positions considered during initial full-frame TESS geometry planning. The actual search had used or reserved only 3,680 of those targets and 24 additional comparison stars. This design revisits the censored K2 discovery arms of 550 stars outside the operational TESS footprint. It does not authorize any TESS access, any retained K2 omission, or any new campaign, image, photometry, RV or alternate K2 reduction. Findings on these arms remain exploratory. The same K2SFF discovery products have already been searched. Any future independent test requires a separate target-specific forecast and a separate release.

## Eligibility and disjointness

Use the earlier radius-reach approximations, static host filters and corrected sector geometry from design/block19 and design/extended19. Among the first 883 nominees and the additional 1,232, 732 stars were inside the original FFIinitial guard. Exactly 560 had no additional original veto. Recompute the masks on the 732 as a single group, retain every old exclusion except FFIinitial, then require no forbidden identity or direction using every guard listed in provenance.json. This includes both runs already analyzed, all previous candidate and comparison allocations, the full current 2,457-star TESS revisit roster, 100 resolved prime-Kepler directions, 36 UVES positions and earlier external work. The screening uses 315 arcsec plus target motion allowance and a 400 arcsec limit for designated RV lists. Both the four separate FFI inventory digests and the original geometry catalog digest appear in footprint.json. The compressed position table decompresses to the exact signed FFI survey footprint, with all comparison identities and alternate TICs. The minimum measured distance to those 3,704 directions is 545.492 arcsec. The nearest active exclusion across all tables is 317.512 arcsec.

The separate audit of ten proposed HIRES hosts in hires.json found no hit and a minimum separation of 12,139.587 arcsec.

The resulting 550 stars span 14 campaign codes. There are 432 from the first sensitivity selection and 118 from the supplementary selection. All have at least three geometric TESS sectors, 269 have four or more, 134 have an estimated joint radius threshold at or below 1.6 Earth radii, and 376 have a nominal Recent Venus period of no more than 18 days. The geometry and threshold are planning estimates only. Imaging metadata exists on EPIC 220436251. No image is authorized. Public identifier checking uses full raw bytes and member names from the same three public archive snapshots as design/extended19. EPIC 247458708 is a positive prior-art control. The only hit was the positive control. Its matched record is in identifiers.json. A byte screen cannot demonstrate novelty or rule out a signal under other labels.

## Registered discovery procedure

For each science star require its original discovery campaign receipt, original aperture-product digest and discovery-side digest. The 550 preexisting reduced files include 1,383,574 rows and omit 470,056 rows in their respective intervals from first plus 28 days inclusive through first plus 47 days exclusive. Require an additional 0.25-day separation between each boundary and the nearest included exposure edge. No new download is needed for this experiment. For external replay a missing discovery file must be reconstructed through the original censor, which tests timestamp membership before parsing the associated flux. The upstream K2SFF correction can depend on the full campaign, so a later internal test alone could not establish independent validation.

The implementation uses the same balanced three-event procedure, signed matching, cuts and explicit adverse edge checks as design/extended19/PROTOCOL.md. Use the same 19 previously spent masked positive controls and 32 published ephemerides from that protocol. Fit native gaps and the intersection with the median-coverage simultaneous science donor. Absence of a qualifying donor remains a missing comparison. Use zero-based roster order. For positions divisible by 19 inject a matched pair with opposite signs at the old randomized calendar, for positions divisible by 37 inject an additional pair with a center in a genuine one-cadence hole if available. This gives 29 and 15 attempted pairs. The synthetic depth alternates between 1.60 and 2.25 Earth radii. Add signals to visible timestamps only. Record preexisting matches, losses to coverage, and both signs.

Evaluate apparent candidates and brightenings with the same post-selection rotation, neighboring-gap and event consistency diagnostics as findings/extended19. Record existing flag definitions unchanged. Treat fewer than five contemporaneous comparison stars or fewer than 30 usable off-times as missing evidence. In particular the small C2 and C15 groups cannot support the ensemble diagnostic. Neither the review flag nor an individual significance is a validation result. The timing guards remain in force for every outcome.

## Reproduction

Use the same K2 environment and a single numerical thread. From the K2 project root check the pinned tables and registration, then replay the discovery program. DIGEST is the independently published plan SHA-256. The restore line is only for a missing local discovery cache.

    python unused19_footprint.py
    python unused19_guard.py
    python unused19_plan.py
    python unused19_search.py "$DIGEST" --metadata
    python unused19_search.py "$DIGEST" --restore
    python unused19_search.py "$DIGEST" --offline

The original project allocation inputs behind the optional regeneration of the guard matrices are unnecessary for verifying the fixed roster and running this search.
