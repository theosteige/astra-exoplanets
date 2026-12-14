# Period ambiguity after the two censored K2 searches

No new measurements enter this comparison. All six objects were chosen following inspection of the discovery results. The posterior weights answer a restricted question about the cycle count if the selected event pair reflects a transiting source with a constant period. Artifacts, eclipsing stars and incidental dips remain possible. All epochs are in BKJD.

## EPIC 245940514

The initial 15.72118 d clock has strong events at 2910.16772 and 2973.05244, a weaker event at 2925.88890 and two unmeasured predictions. The event at 2957.33126 falls in a natural sampling gap with the nearest observed points 4.226 days earlier and 1.046 days later. It contributes zero information. The near-midpoint prediction at 2941.607 lies in the deliberately withheld interval. It has never contributed to a discovery score. Gap adjacency affects all three sampled events. In the earlier challenge, dropping gap-edge points and refitting from scratch lost two windows. A conditional deletion that keeps the estimated noise model retained about two thirds of the template information. This discrepancy is an unresolved reliability risk.

| Cycle count | Period in days | Preferred weight | Equal-count weight | Predicted central time in the gap |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 62.88266 | 0.0490 | 0.3635 | None |
| 2 | 31.44115 | 0.2746 | 0.3830 | 2941.60496 |
| 3 | 20.96367 | 0.0023 | 0.0014 | 2952.08382 |
| 4 | 15.72085 | 0.6732 | 0.2520 | 2941.60879 |

All eight counts enter the registered likelihood. The single-cycle case is particularly important because it predicts no event. The two highest-weight clocks predict essentially the same mid-transit time within one long cadence. Detection there would leave the period ambiguous. In planning.csv, coarse times were obtained by adding integer multiples of the fitted median period to the original seed epoch. The registration instead propagates each joint posterior draw. The t50 field in models.csv is a nearest nominal event even if outside the gap. The any_forecast field marks whether any prediction actually falls inside.

Independent static color and extinction scenarios put the shorter of the two leading periods at about 1.35–1.39 Earth fluxes and the longer at 0.54–0.55. The area-based radius estimates are approximately 1.85 and 1.96 Earth radii respectively without added light. These are geometric estimates without a limb-darkened fit, contamination model or validation. The color table is a snapshot supplied by the host calibration analysis. See size_sensitivity.csv for individual scenarios. The 62.88 d interpretation is close to the outer optimistic edge.

The arm-based simulations in planning.csv put the median projected signal at 3.74 for four cycles and 4.47 for two cycles. Only 24% and 38% respectively reached a score of five. Insufficient power remains plausible even at the correct period.

## Deferred objects

* EPIC 205961768 favors about 8.29 d. The updated inner optimistic limit of about 8.49 d disfavors it. There is a nearby source at 5.83 arcsec.
* EPIC 213844354 is sensitive to gap handling and its trial follow-up has weak expected power.
* EPIC 220591432 has substantial weight on 17.63, 8.81 and 35.26 d. Its strongest case has limited recovery power and remains ambiguous.
* EPIC 203735292 has an unfavorable flux budget and a pronounced opposite-sign feature at half phase.
* EPIC 220348689 lacks a forecast in the withheld window at the initial period.

No measurements were released for these objects by this analysis. The original K2SFF extraction and correction used a full campaign. Even a successful internal test would require genuinely independent observations, localization and false-positive checks.
