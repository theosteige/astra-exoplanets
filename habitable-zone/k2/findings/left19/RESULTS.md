# Four provisional K2 periods require discovery-side checks

The discovery registration and its 179 inputs were independently checked at private commit `feeb46fad0c21d398ddbea619cbbc242e451cb77` by 2026-12-14 10:26:27 UTC. The 96 new requests began after 10:27:00 UTC and finished by 10:30:10 UTC. The 32 first visits and 15 previously measured control products passed the recorded digests, identity and time checks. The separate two-product C12 control passed its spent-file digest. No C19, TESS, pixel or other new data were requested.

## Signed comparison

The strict discovery screens admitted seven dimming fits on four stars and 19 brightening fits on nine stars. Related fits from multiple starting seeds and refinements are dependent. They are retained to disclose the trials. The larger number of brightening crossings and the reductions sharing the same photons preclude assigning a simple Gaussian tail probability to the selected fits.

| EPIC | Period in days | Center in BKJD | Radius proxy in Earth units | Weakest corrected S/N | Offset adjustment S/N | Aperture S/N |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 246404954 | 3.857295 | 2907.500014 | 1.26 | 8.09 | 6.13 | 1.42 |
| 246096843 | 31.425638 | 2908.960878 | 1.20 | 5.68 | 7.85 | 3.56 |
| 246281094 | 12.642289 | 2910.147065 | 0.60 | 4.85 | 3.55 | 1.27 |
| 246179278 | 30.593529 | 2917.845159 | 0.75 | 5.63 | 3.65 | 4.34 |

Each row is the highest scored passing dimming fit for that target. The smallest star, EPIC 246404954, has a marginally too-hot nominal period even at the cooler of two current scales. Exterior-excursion removal leaves the weakest corrected S/N at 7.80 but reduces aperture support to 0.38. Brightening fits cluster around 5.55 days. EPIC 246096843 crosses the inner boundary between the two temperature scales and has a maximum odd-even discrepancy of 3.10. EPIC 246281094 has a G-band neighbor at 8.44 arcsec. Its first event is about one cadence from an earlier discovery-only dip in the discarded EPIC 245940514 hypothesis. Their later epochs disagree. EPIC 246179278 has a stronger brightening solution, loses offset support when nearby excursions are masked, and has no nominal C19 return in the stable window.

## Calibration

Four of six literature clocks were first-ranked dimmings in the initial blind period list. K2-117 c became first-ranked only after the prescribed masking of b. K2-288 B b was missed by the rank criterion despite a weakest corrected S/N of 7.30 at its supplied clock. The C12 thesis candidate was first-ranked in the separate two-reduction check. These controls are selected examples of previously reported stars.

Of 32 injected dimming clocks at each size, strict period recovery was 1, 6 and 8 at 1.0, 1.6 and 2.5 Earth radii. Inverted recovery was 2, 4 and 6 respectively. Each size used the same time draw for a given star. Null coverage counts as a miss. See calibration.csv for the separate exposure, signal-to-noise, single-event and period outcomes. One trial per star per radius is insufficient for precise star-specific power estimates.

These are discovery-side results only. No independent recovery, period publication priority, host, radius or planet status has been established. Preserve all four and their signed controls if further discovery-only diagnostics are performed.
