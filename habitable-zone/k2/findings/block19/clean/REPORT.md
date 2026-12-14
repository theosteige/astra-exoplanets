# Three-event search result

The second exploratory analysis leaves no candidate with sufficient support to spend the hidden dates. The sole positive inspection flag is an approximately Earth-sized nominal optimistic-zone clock on EPIC 211696213. Its expected partial transit in the already visible data fails a series of baseline tests, and the periodicity is close to a harmonic of stellar variability. No independent photometry has been examined here.

## Reproducibility and effects of the changed selection

The private design acknowledgment at 06:03:49 UTC, 14 December 2026, preceded the first use of the new algorithm on the 244 complete discovery records. See authorized.json and plan.json. The previous scans are discovery material. The changed mask, duration gate, requirement of three supported epochs and new weights are jointly responsible for changed results.

* The search evaluated 3,999,714,507 coarse phases. A total of 990,560,827 supported three or more events. Nearby templates are strongly correlated.
* All 12 published hosts were tested under the original censor and again with an additional timestamp intersection using a preregistered choice of donor from the same campaign. This removed another 268 of 29,917 samples. Of 18 published planets with at least three nominally covered transits, 16 were recovered as dimmings and none as brightenings under both masks. K2-72 d and K2-117 c were missed both times. None of the six less covered periods was recovered.
* Under the same 22 real-data injection pairs used before, each sign recovered only 3/12 at 1.6 Earth radii and 4/10 at 2.25 Earth radii. The preceding search, which allowed pairs of events, recovered 8/12 and 9/10 as dimmings and 7/12 and 8/10 as brightenings. This loss of sensitivity matters. The mock calibration in DESIGN.md does not predict completeness in these heterogeneous real light curves.

| Signed clocks | Fading | Brightening |
|---|---:|---:|
| Retained in science search | 1,821 | 2,280 |
| Forwarded to raw challenge | 45 | 906 |
| Distinct challenge stars | 29 | 175 |
| Passed support thresholds | 3 | 41 |
| Retained for inspection | 1 | 27 |
| Inspected with nominal optimistic-zone period and size at most 2.5 Earth radii | 1 | 24 |

The much larger number of retained brightenings illustrates the role of flares and other non-Gaussian excursions. The two signs are not exchangeable as a formal false-alarm null.

## EPIC 211696213

The masked C16 discovery fit produced an exploratory period of 16.128997 d, epoch BKJD 3275.71631, duration 0.10436 d and nominal radius 1.16 Earth radii. The duration is 1.32 times the circular central estimate. The stellar proxy places the optimistic inner boundary at 13.37 d and the conservative one at 19.06 d. These are screening quantities.

Three well-bracketed windows produce positive residual scores of 2.37, 5.61 and 3.71 at BKJD 3275.71631, 3324.10330 and 3340.23230. The middle event has a 4.003 same-sign peer on EPIC 211675114, below the fixed severe-peer threshold of five. This coincidence alone cannot identify the source. On removing the trial windows and half-phase epochs the leading stellar modulations are 3.215 and 6.487 d. Their period ratios to the putative orbit are 5.017 and 2.486, respectively.

A fourth predicted event at BKJD 3291.84531 lies near the end of the visible left arm. No observation after the original guard limit of 3291.87387 was reintroduced into this arm. Its visible samples cover about 70.2 percent of the template area, yet none are available in the post-transit baseline. This event was not counted in the three-window screen. The subsequent sensitivity test within the already visible data fits an exposure-integrated trapezoid through covariance-projected lines or quadratics, with windows extending 3.6, 5 and 7 durations, on each of three flux treatments. The partial window favors a brightening in 17/18 fits. For example the five-duration linear fit after drifting-harmonic removal gives a dimming amplitude of −1,356 ± 580 ppm, opposite in sign to the other epochs. The six other-epoch scores per flux treatment and their combined scores are retained in edge_stats.csv. The model-dependent contrast between this partial event and the others spans about 1.9–5.2 nominal noise units.

One-sided estimates are uncertain. Applying the identical left-edge truncation at 242 off-epoch locations in the drifting model gives robust scale 1.02 and sample scatter 1.72 for the formal score. These windows overlap, and the tail is broad. The negative edge estimate cannot rule out a true planet by itself. The accumulated risks and absence of an independent detection leave this as an unpromoted signal.

## Other supported rows

EPIC 201696652 at 16.2687 d has a nominal 2.56 Earth radii and a strong opposing excursion. EPIC 248437796 at 10.7883 d has a nominal 1.28 Earth radii but strong opposing structure in its wings. It has a 0.4777 d photometric modulation and a large flare near the final predicted event. Both fail the fixed inspection gate. No new exposures were opened for either.

## Replay

Follow DESIGN.md, then run postclean.py, cleanedge.py and postclean.py --release from the K2 root. The edge audit is exploratory. All inputs retain their original capture limits. No forecasts of independent data are released.
