# Discovery records for 550 additional K2 hosts

The operational TESS footprint audit admitted 550 historical discovery products that had been excluded by a broader geometry list. This study used the existing masked K2SFF arms and 19 previously spent controls. No omitted K2 observation or external time series was accessed. The evidence is exploratory and none of these signals is validated.

## Signed outcomes

All 550 masks had two usable arms. The minimum separation between included exposure edges was 19.51596 d. The search evaluated 8,126,802,857 dependent phase hypotheses. Of these 1,788,174,354 had the required support. The local challenge considered 108 fading and 1,695 brightening clocks. Six and 52 respectively met the three-model support rules, with four and 27 passing the inspection gate. Four and 19 also met the nominal HZ and area-radius criteria. Brightenings can include stellar flares and instrumental disturbances, so their rate cannot be equated with the rate of spurious dimmings. This imbalance and the number of trials preclude a discovery significance from an individual fitted score. No dimming met the inspection criterion on the previously imaged star.

The 32 published controls included one below the period grid and seven without the required event support. Of the 24 eligible clocks the native masks recovered 21 with the correct sign and none inverted. Applying extra real calendar gaps removed 421 samples without changing these counts. Both versions missed K2-9 b, K2-316 c and EPIC 206032309 b. Reusing the same stars across studies and masks does not create independent controls.

There were 29 matched sign pairs on the randomized calendar and 15 on calendar holes. None had a prior match. Among the 17 and 14 pairs respectively with three supported events, the searches recovered 13 and six fades and 11 and six brightenings. At 1.60 Earth radii alone they recovered six of ten and two of eight fades. The other 13 pairs had insufficient support. These are small challenge samples conditioned on timing and noise.

## Adverse evidence

All four review dimmings failed the combined post-selection rotation and gap challenge. Fourteen nominal brightenings passed it. Preserve this outcome. The gap test discards the samples on both sides of every cadence hole and refits eligibility, sometimes rejecting an entire baseline. It retained only 17 of the 21 recovered native known controls, 18 of 21 calendar-matched recoveries, four of six recovered synthetic gap-centered fades, and three of six recovered gap-centered brightenings. A conditional diagnostic, specified after that failure in CONDITIONAL.md, removes the same suspect points while preserving the original windows and noise model. It does not change the original verdict. Positive values indicate a loss of light, and BKJD is BJD minus 2,454,833.

| EPIC | Period in d | Area radius in Earth units | Original core-deletion windows remaining | Fixed-window deletion scores across three baselines | Interpretation |
| --- | ---: | ---: | ---: | ---: | --- |
| 245940514 | 15.72118 | 1.80 | 1 | 5.87–6.48 | Two strong events and one weaker one. The fourth visible-arm prediction falls in a natural 5.27 d data gap. |
| 205961768 | 8.29269 | 2.32 | 1 | 5.39–7.10 | Near the hot HZ edge. Strong 0.768 d modulation and sensitivity to baseline order. |
| 213844354 | 10.44359 | 1.51 | 1 | 4.24–5.15 | Losing adjacent samples is particularly adverse. The first event carries considerable weight. |
| 220348689 | 23.99952 | 1.19 | 3 | 4.99–5.55 | The middle visible event has elevated contemporaneous peer losses and a nearby brightening. No original interior forecast. |

For EPIC 245940514 the nominal centers with data are 2910.16772, 2925.88890 and 2973.05244. There are no samples around 2957.33126, with a 4.23 d separation to the preceding and a 1.05 d separation to the following cadence. This gap is distinct from the hidden interval. A 31.44236 d ephemeris fitted through the two strong events would predict the same interior event as the initial period. A recovery there could not by itself distinguish these alternatives. Other integer cycle counts, neighboring stellar light, and instrument effects remain open questions. The 8.29 d and 10.44 d clocks predict three and two full centers inside their respective omitted intervals. The geometric planning proxies in review_diagnostics.csv use survey noise assumptions and can be substantially too optimistic for individual stars.

The archival byte screen recovered its published positive control and yielded no matching science identifier. Preliminary catalog and raw ExoFOP metadata screens identified no matching claim. Priority checks remain incomplete. The period alternatives and conditional diagnostics do not constitute independently tested planets.

## Reproduction

Run the registered search per design/unused19/PROTOCOL.md with the digest in authorized.json. Then use the same environment and one numerical thread.

    python postunused.py --stress
    python masked_review.py unused19
    python gap_projection.py unused19
    python visible_review.py unused19
    python postunused.py --release

The last command verifies recorded product hashes and creates the release digest. The cadence table and narrow flux snippets in this release draw only on already authorized arms. The conditional audit retains the original failed test columns alongside the post-selection diagnostics.
