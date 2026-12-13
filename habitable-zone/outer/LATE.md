# Bright hosts with longer habitable-zone periods

## Selection and discovery

The roster was frozen at 23:01:34.097353 UTC on 13 December 2026. Eighty-seven bright hosts from the original sector split met the TESS magnitude limit of 12, source and visit requirements. The catalog sample was checked against 16,468 parallel survey stars, 27,089 hybrid targets, 57,771 FFI targets, 997 earlier light-curve directions and the other stars in the original roster. The exclusion radius was 105 arcseconds plus 27 years of catalogued proper motion when available. Three target directions were removed, leaving 25 planet hosts and 59 TOI hosts with nominal optimistic-zone inner edges ranging from 40.60 to 124.38 days. Test visits flagged by the prior-access audit were unavailable for this experiment.

The 84 retained stars provided 973 usable discovery visits, with 854 two-minute visits, 117 QLP visits and two TESS-SPOC FFI visits. They include 541 new native-cadence downloads on the discovery side of the original split. Four planned QLP files were absent with no substitute in the discovery cache. These were TOI-7155 S78 and S79, TOI-7378 S76 and TOI-7103 S77. A gap has no evidentiary force. As in the other host searches, discovery observations are shared with the exploratory campaign. The newly reserved tests are disjoint.

The search covered the nominal optimistic habitable zone through a maximum period of 220 days, testing dimmings and brightenings symmetrically. Two-event seeds generated additional clocks by changing the integer cycle count. From 7,963 ranked peaks, 2,306 seeds yielded 8,465 distinct proposals at the search grid precision. We compared covariance models for 4,399 of these, leaving 193 after the first consistency and aperture checks. There were 101 dip and 92 reversed trials. Only the TOI-6699 dimming and the TOI-5711 brightening passed all discovery cuts. Repeated periods and aliases are correlated. Discovery scores cannot be interpreted as statistical validation.

## Timing ambiguity

[TOI-6699 in the NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-6699) has an established 5.32-day planet. The exploratory 121.871074-day model predicts a 533 ppm, 4.85-hour dimming corresponding to a nominal radius of 1.90 Earth radii and an incident flux of 1.31 Earth units under the catalog host assumptions. Its three discovery events in S13, S94 and S101 are at least 33 hours away from the catalogued inner transits. Their fitted single-event likelihood scores are 2.54, 3.47 and 3.56. The common score is 5.56 in the primary measurement and 4.67 in the paired aperture.

Those events occupy cycles 0, 18 and 20. At fixed duration, their recorded times and coverage also match the two other clocks below. The HZ labels describe only the nominal host model. An observation resolving the cycle count would be required to claim a habitable-zone orbit.

| Period in days | Incident flux in Earth units | Nominal location | Gain in log likelihood |
| ---: | ---: | --- | ---: |
| 60.935537 | 3.30 | Hotter than the optimistic inner edge | 15.45 |
| 121.871074 | 1.31 | Within the optimistic zone | 15.45 |
| 243.742148 | 0.52 | Within the conservative zone | 15.45 |

The longest period arose as an exact integer alias in a separate discovery-only sensitivity comparison outside the primary 220-day grid. The entire comparison is in late/alias_diagnostic.csv. The reserved S67 crossing at 2460128.14622222 BJD TDB is shared by all three clocks. Its timing uncertainty of 22.66 minutes is a linear-model approximation conditional on the selected geometry.

We checked public records before opening the test. The [raw ExoFOP target record for TIC 341405597](https://exofop.ipac.caltech.edu/tess/target.php?id=341405597&json) lists only periods near 5.32 days in its planet parameters. The TOI-5711 record lists a period near 16.30 days. The identifier checks used the [H Company deposit](https://zenodo.org/records/24033274), the Skydex TESS reports available to the campaign and the matched repository paths for Skydex and Exofinder. The target and report digests are in late/records.csv and late/public_matches.json. These checks do not exhaust the content of all uploads or the astronomical literature. No comprehensive novelty claim follows.

## Registered observations

The independent test, signed opposite, four controls, conditional alternative forecasts, and injection diagnostic were frozen at 23:14:00.868478 UTC. The SHA-256 of late/prospective/freeze.json is 2c1863879512a4546bd8a05c92816af0dd2118d50cb8b1b5ede110891cc82d94. The protocol specifies the measurement model, sign handling, selection cuts and sensitivity experiment. The primary decisions cannot be changed by a later timing adjustment or by the injection results.

Requests began at 23:15:15.963390 UTC, after the dated lock was verified. All seven registered visits were available, yielding six QLP light curves and one TESSCut extraction. The data include 29,469 quality-zero measurements across those visits. The two reductions for a given visit share the same underlying photons.

| Test | Sector | Measured events | Fixed log gain | Comparison log gain | Primary score | Passed |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| TOI-6699 additional dimming | 67 | 1 | −3.90 | −3.43 | 0.22 | No |
| TOI-5711 brightening | 26 and 40 | 1 | +0.003 | +0.001 | 0.08 | No |
| TOI-712 c | 88 | 1 | −0.20 | +3.32 | 0.59 | No |
| TOI-1105 b | 12 | 3 | +18.95 | +18.62 | 6.22 | Yes |
| TOI-4567 b | 5 | 1 | +2.03 | +1.71 | 2.14 | No |
| TOI-783 b | 111 | 1 | +6.48 | +4.76 | 3.61 | No |

One of four controls reached the predeclared threshold. TOI-783 b had positive fixed support and zero exceedances at 255 alternate phases of either sign, but its primary score fell below 4. TOI-712 c had only 69.98 percent coverage and discrepant traces. TOI-4567 b had one weak crossing. Other catalog ephemerides were examined after the test and are reported in late/control_diagnostic.csv without revising the decisions.

The S67 trial on TOI-6699 had 99.66 percent nominal coverage and both flanks. The fitted depth was 40 ppm with a model-grid standard deviation of 183 ppm. The predeclared 533 ppm dimming failed to repeat at the shared crossing. The TOI-5711 brightening had one evaluable crossing from S40, with a noise estimate above 51,000 ppm per measurement. S26 did not supply an evaluable crossing.

## Conditional sensitivity

At each alternate timing, we evaluated the same rule on both apertures before and after injecting the signed model. The data had already passed the cleaning and masking stages. For TOI-6699 only 3 of 168 covered offsets among 238 attempted positions passed with the injected signal. No unmodified offset passed. For TOI-5711, none of 223 covered offsets among 244 attempted passed in either version. These are correlated positions inside the same visits. They show weak sensitivity to signals at these depths. The observations give no strong independent corroboration, and low measurement sensitivity prevents interpreting the failed tests as general exclusions of planets.

## Post-test checks on S67

Two diagnostic comparisons used the S67 file already scored. Both are exploratory. They do not alter the registered decision. First, moving the proposed TOI-6699 event over 25 positions within ±3 conditional timing uncertainties never yielded a positive fixed-depth gain. The largest primary and comparison gains were −1.79 and −1.63. Second, after excluding the proposed outer event and its local fitting window, we checked the known 5.320059-day planet at its published period and epoch. Both useful inner transits favored the expected depth. The primary depth was 842 ppm with a model-grid standard deviation of 189 ppm, against 802 ppm predicted. The likelihood scores were 3.92 and 3.89, both below 4. This diagnostic supports the timing of the known planet and supplies no evidence for the proposed outer companion.

## Reproduction

The compact release includes per-visit source digests, the compressed signed search summaries and every declared test. Add these files alongside both other host-search packages. Use the Python dependencies in REPRODUCTION.md and a C++17 compiler. Run inside the combined evidence directory.

```sh
python -B late_replay.py
python -B late_replay.py --fetch-tests --fetch-discovery
```

The default command verifies the evidence digests and independently reconstructs the discovery selection and forecasts. The second command re-downloads the public visits for the seven tests and the discovery visits of the two selected exploratory targets, repeats the decisions, checks the alternate timings and injections, and regenerates the discovery fits. The optional --all-stars broadens the discovery replay to 84 stars. The optional --local-root points to an existing downloaded cache using the original relative layout. All measurement replays use a temporary directory beneath this release.

No signal from this experiment supports a claim of a newly validated or dynamically confirmed habitable-zone planet.
