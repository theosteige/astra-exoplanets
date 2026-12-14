# Simultaneous-field correction of earlier K2 discovery measurements

This exploratory analysis follows the negative Drift results. In that analysis the position correction produced 22 apparent transit groups and 82 apparent brightening groups. Different stars often had large excursions within the same hours. The new rule estimates that background directly from the other science stars. It uses the same discovery photons. No independent evidence or validation can arise simply by reprocessing them.

## Boundaries

Use exactly 73 C5+C18 discovery pairs and the seven previously used C5 or C18 control visits of five separate hosts. No C16 is permitted, including for controls. No new campaign, no substitute reduction, no pixels, no external observation. Two known-inner hosts are permitted only on their existing K2 discovery pairs. The earlier selection, exposure identity and sky guards remain in effect. The complete input manifest includes the signed upstream protocol and outcomes, even when a file is used only for provenance.

Reapply the earlier catalog and previous-screen masks. Expand every K2-345 b ephemeris to a minimum five-hour half width. Mask each additional Drift stress-pass event in each science star at 0.70 duration plus half a cadence on each side. Include both signs, every retained alias and all covered or missed windows in the event table. The 657 additional entries (140 dimming, 517 brightening) include overlaps. They exclude earlier peaks from both fitting and scoring. Known control measurements open the published ephemeris masks only while evaluating positive controls. The same observations stay masked when estimating the peer statistics.

## Matched event scores

Use the Drift two-pass position model and the standard PDC reduction separately. Project an exposure-integrated template at widths 0.043, 0.060, 0.084, 0.117, 0.164, 0.229 and 0.320 days on a shared time grid with four samples per long cadence. Require the earlier profile support and scatter cuts. The C5 grid spans BKJD 2305.5 to 2383.5, the C18 grid 3417 to 3471. Both are padded beyond the expected observed runs.

For each time, duration and reduction collect the number of usable stars, sum and sum of squares of signed scores clipped at ±3, and count above 2.75 in absolute value. Always subtract the original science star's own contribution before using these quantities, including for an injection or a known-inner check. A separate control never contributes to the reference. Require at least 24 remaining usable stars in each reduction. Let m be the comparison mean, s the sample standard deviation floored at one, and t the comparison fraction outside ±2.75. Subtract m from the original score. Divide this residual and its inverse depth error by the same factor

    s × sqrt(1 + 9 max(0, t − 0.04) + 0.30 m²).

Combine the two corrected scores and inverse errors by the same arithmetic weighting, proportional to inverse error with weight ratio capped at two. Assume fully correlated errors to avoid counting the same photons twice. Downweight disagreement by dividing both results by the maximum of one and the absolute depth difference in quadrature errors divided by 1.5. This is a robust ranking rule, with no probability interpretation. A joint score is unavailable where either input fails.

## Signed search and controls

The existing coherent two-visit fold examines signs symmetrically, keeps two-event and longer sequences separate and resolves integer-cycle aliases. Retain the top 24 per sign and count class after deduplication across durations. Explore 0.94 to 1.06 times the respective optimistic-zone endpoints, truncated to 4–105 days, and duration ratios 0.32–1.40 relative to a central circular transit. Apply the previous 0.05 contamination placeholder to missing planning estimates.

Flag for review at total score at least 7.25 for two events or 6.75 for three or more, each visit at least 2.35, strongest-event deletion at least 3.0, dispersion at most 2.10, absolute odd-even below or equal to 2.90 and weakest event at least −1.30. Require duration ratio 0.34–1.33, period within a 4% outer buffer and area-radius estimate at most 2.70 Earth radii. Inspect every review flag and the three leading trials per class. A stress pass further requires at least 4.7 from each corrected reduction and at least 1.35 per reduction and campaign, area radius at most 2.60 Earth radii and at least 5.65 combined score supported by both campaigns after dropping events with field inflation above 1.7 in either reduction or disagreement above 2.5. Save all dispositions and the calendar-only C16 prediction counts. No threshold alone triggers a C16 request. A later test requires a new forecast, independent verification and explicit release.

Run both signs on nine default published planetary clocks, using the nearest duration on the fixed grid. Reuse both signed injections from Drift at their exact amplitudes, periods, durations and phases in SAP and PDC prior to reduction. Rebuild position regression. Recompute each target against the same unperturbed leave-one-out field. In contrast to the smaller original blind subset, search all usable injected targets without using their timings in the fold. Preserve uncovered or failed cases, require 0.3% period agreement and 0.65-duration endpoint agreement for a match, and report initial review passes separately. The injection dates are previously known and conditional on earlier coverage. Any resulting rate is descriptive only.

A numerical development check found that a half-grid-boundary score could use the neighboring cell when a folded epoch was reconstructed with different operation ordering or a fused multiply-add. Reconstruct the midpoint arithmetic in the same order and build the fold with floating-point contraction disabled. Assert agreement between reconstructed event and fold totals to 0.000001 on all detailed records. The final synthetic test checks both injected signs and the effect of a simulated field anomaly. No measured fluxes enter that test.

## Replay

Run `python peer_access.py DIGEST` to verify the plan, then, after recorded permission, `python -W ignore -u peer_search.py DIGEST`. Use the previously recorded 153 local products. The numerical job prohibits network access. The older Drift restoration procedure can recover the named bytes independently. The diagnostic is reproducible with `python peer_mock.py`.
