# Kepler cool-star search with disjoint quarterly checks

**No signal passed the prospective test.** One of six dimming hypotheses had adequate coverage under the registered method. Its observed change in flux had the opposite sign from the forecast. Five had too little information to judge, including both hypotheses on the M6 photometric target KIC 12784248. No new planet is established or excluded.

## Prospective result

Positive trial numbers indicate a predicted dimming. Negative numbers are independently selected brightening controls. Scores follow the predicted polarity and use timing uncertainty from the discovery data. The number of events counts accepted windows, not individual detections. Scores outside the coverage gate are descriptive.

| KIC | Trial | Period in days | Held quarter | Events / required | Integrated score | Fixed clock | Outcome |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 5855479 | +1 | 13.23254 | 8 | 5 / 3 | −1.24 | −0.85 | Failed |
| 5855479 | +2 | 18.95286 | 8 | 2 / 3 | −0.41 | −0.63 | Insufficient |
| 8611599 | +7 | 19.69866 | 9 | 2 / 3 | −0.80 | −1.21 | Insufficient |
| 8611599 | +15 | 24.44406 | 9 | 1 / 3 | 0.46 | 0.50 | Insufficient |
| 12784248 | +1 | 11.20585 | 9 | 2 / 5 | −0.84 | −0.86 | Insufficient |
| 12784248 | +2 | 16.45483 | 9 | 1 / 3 | 1.17 | 1.12 | Insufficient |
| 5855479 | −7 | 13.95227 | 8 | 4 / 3 | 0.01 | −0.30 | Failed |
| 5855479 | −3 | 13.02411 | 8 | 3 / 3 | 0.87 | 0.73 | Failed |
| 8611599 | −14 | 13.57547 | 9 | 2 / 4 | −0.46 | 0.23 | Insufficient |
| 12784248 | −6 | 25.89846 | 9 | 0 / 3 | — | 0.14 | Insufficient |
| 12784248 | −3 | 7.97162 | 9 | 8 / 7 | 0.74 | 0.38 | Failed |

All three allocated verification prefixes arrived by HTTP 206 with valid DR25 and FITS checksums and 11,325 retained cadences. The count of accepted windows depends on temporal coverage, baseline sampling and the information remaining after projecting out the local trend. Integrating over uncertain epochs can broaden a short transit enough that a scheduled event is unusable even when some timestamps fall in the window. The verification CROWDSAP values are 0.0502 for KIC 12784248 in Q9, 0.0709 for KIC 5855479 in Q8 and 1.0 for KIC 8611599 in Q9. The low fractions and large season-to-season changes make absolute depths and host attribution unreliable. The fixed test remains unchanged.

## Search sensitivity and controls

The discovery search covered five KICs and 11 Kepler quarter prefixes. Both signs were tested in the common model interval and the neighboring period ranges. A separate exploration of stellar parameters and aperture scaling stayed within the discovery observations. KIC 10273058 Q3 and all TESS data for this program remain sealed. The two visits with insufficient physical column clearance on 5615394, all of 9581740 and all earlier guard directions remained unavailable for this search.

| Injected radius in Earth units | Dimming ranked first / 20 | Brightening ranked first / 20 |
| --- | ---: | ---: |
| 1.0 | 4 | 5 |
| 1.6 | 13 | 12 |
| 2.4 | 17 | 15 |

Each star contributes one event train in each of four period strata at each radius. These are post-conditioning, within-sample tests. They do not estimate occurrence rates, pipeline completeness or astrophysical false-positive probabilities. Among five previously spent known-planet controls, four ranked first in both the original and inverted discovery data. Only Kepler-1805 b passed the stricter single-quarter catalog prediction check. Low empirical power is a substantial limitation.

The signed calendar, forecast, checks and complete recovery results are retained in MASK_PLAN.md, PLAN.md, PROTOCOL.md, forecast/family.json and tests/results.json. REPLAY.md explains the independent verification steps and the original data dependencies.
