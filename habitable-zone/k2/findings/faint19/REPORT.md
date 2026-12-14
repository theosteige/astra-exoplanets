# Short-period K2 discovery census and internal-test opportunities

The 441 preassigned masked K2SFF training products all supplied two usable arms. The minimum separation between included exposure edges was 19.5160 d. No withheld dates, alternate reduction, TESS exposures or other observation were opened. This is a discovery reanalysis. None of the signals is validated.

## Recovery and signed tests

The initial coverage projection in design/faint19/phase_mean.csv assumed a continuous ideal calendar. In the actual training data 2,482,413,772 of 8,204,886,252 dependent phase hypotheses met the folding coverage requirement. Among 32 published clocks, 24 were both in the search range and adequately covered. Native masks recovered 21 and missed K2-117 c, K2-316 c and EPIC 206032309 b. Removing 394 additional samples using same-campaign matched gaps lost K2-72 d as well. No control matched in the wrong sign.

All 36 scheduled paired injections were generated and none matched a preexisting candidate. Of 18 adequately covered random-phase clocks, nine matched in fading and eight in brightening. Of ten adequately covered gap-centered clocks, five and four respectively were recovered. Of the 1.60 Earth-radius cases the two schedules recovered two of eight and two of four fades. The modest samples, shared objects and conditioning on available events preclude a survey completeness estimate.

The discovery challenge considered 171 fading and 1,648 brightening ephemerides. Five and 51 met support requirements, of which two and 42 passed the review criterion. Nominal HZ and radius criteria reduced these to one and 32. Neither fading clock cleared the combined rotation and aggressive gap test, while 15 nominal brightenings did. The same gap diagnostic retained 17 of 21 native and 17 of 20 matched known recoveries. After such losses the original test cannot be interpreted without the cadence and baseline checks.

* EPIC 220591432, TIC 257804507. A 17.62961 d clock with reference BKJD 2573.24596 lies in the nominal conservative HZ. Its area radius is 1.64 Earth radii and its nominal duration is 1.03 h. The three visible centers give combined scores of 6.06–6.74. Each has only two or three core samples, and the strongest event is next to a gap. The aggressive cut retained two events at 4.35. The secondary fixed-window deletion diagnostic retained scores of 4.98–5.51, with contributions from both arms. The nominal interior forecast is near 2590.87557.
* EPIC 203735292, TIC 204798005. The 16.96762 d clock with reference BKJD 2075.05835 is shorter than the nominal 17.36 d Recent Venus limit and has an area radius of 2.29 Earth radii. Its neighboring-gap deletion preserved a 6.22–7.03 score only with the secondary fixed-window method. The first two strong events are separated by about 33.94 d. An alternative longer period would need independent discrimination and different forecasts.

The post-selection sensitivity method is described in findings/unused19/CONDITIONAL.md. It cannot supersede the original negative checks. The timing and signal proxies are approximate and do not measure the withheld data. The public screen recovered its prior-art control and identified two unrelated decimal fragments of a six-digit TIC. No novel public priority or validation is claimed.

## Reproduction

Run the signed discovery procedure from design/faint19/PROTOCOL.md using the digest in authorized.json. From the same K2 root and environment run the following.

    python postfaint.py --stress
    python masked_review.py faint19
    python gap_projection.py faint19
    python visible_review.py faint19
    python postfaint.py --release

Use the released products only for discovery modeling. Control stars and post-selection diagnostics overlap earlier work.
