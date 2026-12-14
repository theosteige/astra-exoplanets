# Censored K2 survey emphasizing short habitable-zone periods

## Motivation and source selection

Late M dwarfs can host large fractional Earth-size transits even when their TESS-band magnitudes are faint. These stars and some brighter targets with weaker TESS coverage have promising sensitivity in the original K2 observations. This study considers the strength of the internal K2 test separately from external prospects. K2SFF may couple exposures through upstream correction and aperture selection. An internal success alone cannot establish independence of those reductions.

Only old discovery files from the original 8,000-star blocked K2 design are eligible. No new measurement, reduction, TESS data, external epoch photometry, high-resolution imaging or RVs are permitted. The original omissions remain closed. A possible later independent test needs a separately frozen ephemeris, controls, adjudication plan and approval. Results from discovery here are exploratory.

Retain the block19 static cuts on duration, depth, contamination, identity, stellar parameters and discovery receipts while extending the TESS magnitude range to values greater than 15.5. Of 504 additional directions, 502 pass stellar checks. Merge with the previously considered brighter parent, excluding every star considered by any of the three previous masked training-arm analyses. Use only the corrected projection from TIC J2000 through the 2022.5 reference epoch for S1–110. Projected sectors alone do not imply actual availability or sensitivity.

Apply one or both of these criteria before checking overlap.

* A faint star meets the same nominal 2.50 Earth-radius joint threshold as Extended19, using an 8-score discovery proxy and a 3.5-score external proxy.
* The internally sensitive subset has runaway-greenhouse period below 27 d and probability proxy above 0.68 for a full event between the internal margins. The effective test length for this screen is 18.5 d minus one fitted nominal transit duration. The limiting radius from the 48 d training signal proxy at score 9 and a 19 d test proxy at score 5 is at most 1.60 Earth radii. This rule does not require a predicted TESS sector.

For these planning approximations use the discovery catalog white-noise proxy accumulated over 68 d. For the internal sensitivity cut scale it by the square root of the duration fraction. For the more conservative diagnostic below use actual integer event counts on an idealized calendar. No measured scatter from a hidden interval contributes to either estimate.

The proposed pool consists of 562 targets. Retain the full operational masks of unused19 including the exact 3,704-position FFI table. The initial larger 57,771-position list remains recorded as a geometry indicator. Also exclude all 550 unused19 science directions and the current RV guard lists including ten HIRES labels. Check direct IDs, peer separations, earlier receipts, stellar identity and public planet-index matches. Use 315 arcsec plus motion allowance and 400 arcsec for designated velocity programs. This leaves 441 directions, 135 meeting the joint criterion and 306 admitted solely by the internal rule. Of these 253 have multiple expected sectors, 41 have none, and 69 have estimated Recent Venus periods below ten days. The minimum active separation is 319.245 arcsec and the closest FFI source is 690.565 arcsec. The full ID byte search across three public archive snapshots uses EPIC 247458708 as a known positive, with the checks and any false matches preserved in id_review.json. The TIC number 716486 for EPIC 212760386 appeared only as fractional digits of 0.716486 in unrelated period and color fields. This remains a partial priority screen.

## Coverage and power

The roster and phase diagnostics are part of the frozen selection. For planning only, integrate over an exactly uniform epoch modulo period. The model uses days 0 to 68, a first discovery arm ending at 27.75 d, a second arm starting at 47.25 d, and a hypothetical interior test segment from 28.25 through 46.75 d. Require the full nominal transit to fall within a segment. Endpoints reduced modulo period partition phase into cells of constant event counts. Weight each by its exact width divided by the trial period. No observed cadence times are needed.

Use three periods per star, 1.08 times Recent Venus, the runaway-greenhouse period and the geometric mean of runaway-greenhouse and maximum-greenhouse periods. Scale the catalog nominal central duration as period to the one-third power. Count discovery coverage only if each arm has at least one event and they have at least three in total. The test requires at least one full event. Compute combined phase fractions for discovery score at least 9 and test score at least 5 at 1.25, 1.60 and 2.25 Earth radii. Scale the per-event white-noise proxy as squared planet radius times square root of duration. The adverse case also divides by 1.5 times one plus the TIC contamination ratio. This is an illustrative sensitivity check. The actual K2 aperture, observing gaps, timing uncertainty and stellar noise are unknown here.

Across hosts, the phase-averaged discovery and test coverage fractions are 83.16%, 47.71% and 6.03% for the three periods in order. Requiring at least two test centers gives 31.22%, 10.13% and 0.73%. At 1.60 Earth radii the adverse joint score requirements give 30.35%, 17.70% and 5.53%. These fractions condition on a transiting planet at the chosen period. They do not establish survey completeness or predicted yield.

## Signed analysis

Use only the designated discovery files with 1,073,575 previously retained rows and 376,367 excluded rows, checking the parent receipts and the exact masked hashes. The inherited omission is first plus 28 through first plus 47 days, left inclusive and right exclusive. Remove an additional 0.25 d between the edge of every observation and the nearest shutter. Use the same balanced three-event two-arm search and frozen inspection gates as design/extended19/PROTOCOL.md with the same positive controls as design/unused19. Record both signs, cadence-adjacent losses, competing half- and third-cycle phases, changing stellar baselines and all visible-event consistency. A flag only queues review. Five or more contemporaneous comparison stars and thirty usable shifted times are required for the ensemble check. Missing comparisons, including likely cases in campaign 5, remain unresolved.

Preserve 19 known positive stars with 32 catalog clocks, including the same one below the period grid. Compare both native masks and extra gaps from a median-coverage same-campaign donor. Record missing donors and unable-to-repeat cases. For zero-based rows divisible by 19 attempt 24 signed synthetic pairs on the standard randomized near-central schedule. For rows divisible by 37 attempt 12 more pairs aligned with a genuine one-cadence gap as in Extended19. Use identical visible sampling for both signs at 1.60 or 2.25 Earth radii. Neither control program is an independent survey.

## Verification and replay

Run these commands from the K2 project root with the same single-thread environment as the earlier discovery assessments. Supply the independently recorded plan digest as DIGEST. The restore option is for missing external replay caches only. It retains the censored subset via the original reader. All earlier allocations, both record hashes and the calendar calculations remain fixed.

    python unused19_footprint.py
    python faint19_schedule.py
    python faint19_guard.py
    python faint19_plan.py
    python faint19_search.py "$DIGEST" --metadata
    python faint19_search.py "$DIGEST" --restore
    python faint19_search.py "$DIGEST" --offline
