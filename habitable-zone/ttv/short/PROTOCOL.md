# Independent short-season tests

Discovery used 290 separately allocated quarter files under SHA-256 5c378040db6611126d4d86060bb1621a9d7cdc1093aea2d12aeb7d50f412a899. The exact private timestamp was verified at 05:42:41 UTC on 14 December 2026. The first request began at 05:42:56 UTC. The 113 discovery products contain 1,017,554 quality-zero samples. All recovered phase ranks used to choose these hypotheses are exploratory. Do not treat them as detection probabilities.

## Exact assignment

Open only the six listed quarter files after this forecast's remote digest has been verified. Each quarter is retrieved once and scored under every applicable predeclared clock in the same evaluation. The other 141 files in the original 147-file reserve remain sealed. All periods are in days. Times are BKJD, equal to BJD TDB minus 2454833. Every mask, posterior, ephemeris, depth forecast, public file key, event count cut and alternative clock is specified in forecast/family.json.

| KIC | Period near | Quarter files | Minimum usable events | Purpose |
| --- | ---: | --- | ---: | --- |
| 9396972 | 23.78592 | Q7, Q8 | 4 | Primary, both parities must contribute |
| 9396972 | 47.57233 | Same Q7, Q8 | 2 | Competing double period |
| 9475080 | 29.04729 | Q7 | 2 | Primary |
| 1293177 | 60.16674 | Q7 | 2 | Primary |
| 5868793 | 4.83809469 | Q7, Q8 | 9 | Known Kepler-1582 b only |

In each two-quarter test at least one usable event in each quarter is mandatory. Both periods for 9396972 share the same exposure set. They count as two hypotheses and can never constitute independent recoveries of one another. For any recurrence at half or double period, resolve the unique extra events, parity and secondary eclipses before interpreting the period. Two predicted opportunities for the longer clock occur at the same parity, leaving a further harmonic unresolved. A failure of the positive control weakens the interpretation of sensitivity. It never authorizes changing the cut or reevaluating the data under a different forecast.

## Reasons to test and limitations

KIC 9396972 has eight positive event-depth estimates in Q6 and Q9, with strong alternating events. The shorter and longer modes both fit within the five catalog-based optimistic period ranges, but the longer is very near the outer edge in one model. The depth differences, a bright star about 10 arcseconds away, and one strong event with an adjacent catalog flare in its trend window matter. The nearest [Yang and Liu](https://doi.org/10.26093/cds/vizier.22410029) flare interval is 134 minutes from the initial discovery center. Omitting the affected window leaves seven events with fitted score 5.90 at the shorter period. This is a fragile discovery trial with an independent opportunity to check the exact ephemeris. The local-oscillation fit in each discovery quarter shows a period near 3.0 days. It does not reproduce the train as cleanly as the rotations identified in other fields.

KIC 9475080 shows seven on-clock discovery events across Q6, Q8, Q9. Its Q8 contribution is weak. KIC 1293177 has only four in Q6, Q8, Q9. Both have one interior test quarter, and their scores are comparable to the largest noise trials in other stars. Neither has a listed Yang–Liu flare in the discovery quarters. The flare archive was queried by KIC and both time bounds, excluding dates outside their allocated discovery files. KIC 8869922 was removed after [Martín et al.](https://www.aanda.org/articles/aa/pdf/2013/07/aa21186-13.pdf) and the 36 restricted Yang–Liu rows highlighted activity. Two events immediately before flares, including the strongest event, lower its initial score from 6.89 to 4.62 when omitted. That star retains both reserved quarters. Strong rank peaks on KIC 12644136, 5175854 and 11597669 recur between nominal events at their rotation harmonics.

All science forecasts had no matching KOI, TOI or confirmed planet in targeted NASA queries, no community candidate, listed file or populated tag in the ExoFOP JSON or embedded page grids, no hit in the local identifier screens and no DataCite or Zenodo record in the saved queries. The upper-level literature search returned no immediate priority conflict. These limited checks do not prove novelty. An additional Gaia DR4 screen across all 29 listed neighboring sources and hosts around the four forecast and one rejected field returned no candidate, listed planetary transit or eclipsing-binary solution. This cannot exclude faint or unresolved eclipses. Direct comparison with 39–76 other discovery apertures per event showed no universal common variation. None of these comparison targets shares the same channel at the corresponding event, so correlated detector artifacts remain possible.

## Fixed algorithm and gates

The exploratory paired-event bank models finite 29.42-minute integrations and projects each trial against a local quadratic. Each trial clock is then integrated over a local 41 × 33 × 13 period, epoch and duration grid with a positive-depth integral, a power tempering factor 1.5, and 513 deterministic equal-mass samples. The empirical distribution is conditional on the selected basin, local polynomial and error model. Selection and model uncertainty are not fully represented. For the positive control use the published single clock with a 35 percent depth tolerance. For every release use only quality-zero rows with finite SAP, PDCSAP and time. Process each quarter separately. Clip isolated excursions symmetrically at 6.5 times the robust first-difference noise about a three-point median. Fit the ephemeris-averaged template together with a local quadratic on both flux series, allowing increased variance on noisier events. Repeat with the mode clock only, a wider quadratic baseline and a linear trend. No fitting of epoch or period is permitted in the reserve.

For the on-clock score and its mirror compare 8192 evenly spaced off-phase trials, excluding locations within 5.5 nominal durations of the primary. The secondary is scored separately. Require 1150 usable phase samples and the table's event and quarter coverage, otherwise report insufficient coverage. Samples at nearby phases overlap. Fractions are empirical diagnostics, not independent false-alarm probabilities. All of these gates must pass together.

* Integrated PDCSAP score at least 4.2. The same-sign and opposite-sign empirical upper-tail fractions must each be at most 0.002. The nominal phase budget conservatively retains five trial slots for four science hypotheses. The separate positive control uses the same numerical gates.
* Integrated SAP at least 2.5, mode-only PDCSAP at least 3, broader PDCSAP at least 2.5, and linear-trend PDCSAP at least 1.5. All variants require adequate coverage.
* Depth compatible within three combined formal standard errors. At least half the fitted events must have positive depth.
* Each leave-one-event score at least 1.8. Each leave-one-quarter score at least 1.2 where two quarters are assigned.
* Absolute odd/even difference below 3.5 standard errors when both have two or more events. For the 23.78592-day hypothesis each parity subset must contribute at least 1.8 in its own score. Absolute secondary score below 3.5 if at least two secondary events are available.

A covered trial failing a gate is recorded as unrecovered. A passage would justify investigation only. No measurement or calibration here establishes pixel localization, a host-specific transit, a mass, a low false-positive probability, or validation. Missing parity or secondary coverage remains a limitation for any passing trial. Do not revise the score after the test.
