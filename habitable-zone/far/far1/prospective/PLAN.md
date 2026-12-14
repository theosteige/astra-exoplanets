# Later visits to 21 TESS fields

## Independence and scope

The registered discovery allocation fixed 197 eligible stars and blocked seven. Discovery ended before any measurement retrieval from this allocation's reserved sectors. The 26 propagated hypotheses on 21 stars are the entire test family. They include 12 dips on 10 stars and 14 brightenings. All 276 later target-sector pairs in access.json are included, even if the expected event falls in a gap. An outage is missing information. Retries use exactly the same product and coordinates. No other data may be opened under this lock.

Discovery is exploratory. The far_shape.select thresholds were settled after reviewing 182 short fits of both signs. We retained at most two predictions per sign and star for full fitting, with one common filter for both signs. Some objects were kept for diagnostic value outside the size cut. Stellar rotation is a special concern for TIC 306508608, where a 0.554-day waveform accounts for much of the nominal 39.93-day signal. Do not change the selection or adjust the period, epoch, duration or signs after any new data arrive.

## Observables and controls

Each forecast row selects one file in samples, with 2,048 joint draws in BTJD, days, hours, ingress fraction and signed ppm. Dimming is positive. cycles.csv describes scheduled opportunities only. The test uses all actual quality-zero epochs and their exposure intervals. discovery.json records the 549 paired early inputs. Three hundred fifteen arcseconds was the input minimum separation from protected sightlines. The static 13 by 13 pixel geometry, comparison sources, and instrument response are frozen. Reuse the original Frontier extraction and score including its fixed calibration, independent aperture checks, phase controls and event rejection rules.

Controls comprise the earlier six actual planetary TESSCut benchmarks on other targets in both directions, a signed throughput rehearsal using real noise, and the 14 prospectively scored opposite-sign predictions. Two real benchmarks exceeded a primary score of five. The other four must remain visible. Injections test measurement gain, while each trial's phase comparison estimates threshold sensitivity. Test coverage and full decision power can be lower.

## Precommitted decision

Use the unchanged frontier_release.decisions function. Require at least two contributing events and two with the expected sign, no event above 80 percent of information, calibrated z at least 5 and deletion z at least 2. For promising signals draw 65,536 phase controls. The upper tail fraction on comparable controls times **232** must be below 0.05. This keeps the earlier, stricter cutoff even though this cohort has only 26 signed predictions. Draws share samples and are not independent real events. Require small aperture z at least 2.5, static extraction at least 3 and quadratic baseline at least 2.5. Demand integrated log likelihood gain of at least 5 against no transit and a negative gain with inverted sign. Require event consistency above 0.001, amplitude between 0.35 and 1.80 times predicted and agreement within 3.5 calibrated errors. No time search is allowed.

Passing would trigger a separate localization, false-positive, prior art and validation analysis. The priority checks are incomplete wherever a bibliographic service has not responded. The absence of a catalogue entry alone carries no evidentiary weight for the transit.

## Execution

From a clean working directory with the private source root available, verify the separately recorded lock digest with `python -B src/far_release.py verify DIGEST`. Only after remote verification use the same command with `fetch` and then `score`. Use `fetch` again on any transient failures before scoring. The light curves are reduced in memory. Every successful retrieval records raw arrays, geometry and compressed cache digests. A rerun against the same reduced inputs checks exact results.
