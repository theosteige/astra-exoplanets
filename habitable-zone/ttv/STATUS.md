# Kepler timing search outcome

**No new planet was recovered.** The strongest two-clock trial on Kepler-296 failed its one prospective comparison. Several other single-clock signals admitted competing periods or stellar hosts, or depended on a single event. The remaining timing observations stayed sealed. The released observations cannot support a second independent test.

## What was screened

The multi-planet discovery allocation contained 43 science hosts and 11 controls. Seven science stars had nominal temperatures below 4000 K. Across 113 clocks the 14 filtered responses supplied 6060 individual transit times. The discovery criterion was expected center before 1090 days in BJD minus 2454900. The signed split had been verified remotely at commit c7991ea0ac431fb13468420227c335e251a746d0 on 14 December 2026 at 01:40:42 UTC. The independent single-clock allocation added 31 science hosts and one control with 586 times under the same chronological rule. See singles/README.md.

Joint analysis compared 44 science and 18 control clock pairs. Familiar timing interactions in Kepler-9, Kepler-18 and Kepler-36 supplied positive examples. Repeated signs and grouped sign changes, off-grid injections, known systems and alternative mass limits demonstrated model ambiguity. Only 151 of 2064 simulated 3-Earth-mass and 301 of 2052 simulated 10-Earth-mass perturbations were recovered within 5% of the injected period at gain above 25. These cadence-specific injection results do not set a population occurrence limit. A search of 211544 single-clock templates produced plausible aliases even for established perturbers. Kepler-46 illustrates this effect. A low-mass restriction preferred a 47.596-day alias while the unrestricted fit favored 57.102 days near the known 57.011-day orbit, with a mass far above the search limit.

## Kepler-296

A model using five known planets around the primary was compared with trial sixth bodies between e and f. The nominal one-Earth-mass Kopparapu optimistic interval is 34.46–141.49 days. The circular-orbit model gives 49.12–130.62 days for the conservative interval. Two local quality-screened fits near 44.62 and 48.90 days yielded nominal masses around 7.5 and 4.7 Earth masses. Their gains of 32.04 and 29.90 fell to 13.99 and 9.79 when a single +136-minute timing residual on f was removed. Analytical conjunction terms and short dynamical integrations could not identify a unique period or mass. The phase forecasts included both models, rivals and sign-reversed controls.

The forecast digest was 6b36fe5976f861fa5445601cd06b069ae9bfb846b30b704c498456b3b68293e7. Remote verification at commit 2ebcd70951bbd3edbf8d42f340e9cd2b96047b73 on 14 December 2026 at 02:12:01 UTC preceded authorization and the first retrieval at 02:24:59 UTC. Two filtered queries returned precisely 14 new event rows, of which the fixed primary mask admitted six on e and four on f. These events are disjoint in time from discovery, but they were fitted with the same public pipeline.

| Frozen model | Predictive log likelihood in nats |
| --- | ---: |
| Linear ephemerides | −54.047 |
| Five known planets | −54.365 |
| 44-day trial | −59.053 |
| 49-day trial | −60.059 |
| 55-day rival | −57.110 |
| 44-day mirror | −56.782 |
| 49-day mirror | −59.050 |

The best designated trial lost by 5.006 nats to the strongest null and by 2.271 nats to the strongest mirror. The two simulated null tail fractions were 0.753 and 0.698. Every single-event omission retained negative gain, as did the stricter and wider masks, increased error assumption and omission of the discovery outlier. The smaller curvature diagnostic did not change the decision. The failure is recorded in test296/result.json. Subsequent sensitivity work in post296.json compared split-host assignments and activity timescales of 25.07, 35.60 and 35.856 days using the same released events. These small differences do not identify activity or either stellar component. The post-test checks have no independent evidentiary standing.

## Rejected discovery alternatives

* **Kepler-436.** A 91.35-day, 8.96-Earth-mass interpretation competed with almost equally good solutions near 101.75 and 33.79 days above the mass cap. Its optimistic status changed with the stellar model. Outlier selection and the mass bound were influential. The corrected numerical fit predicted poor separation in later measurements.
* **KOI-3444.** A putative 49.43-day, 0.76-Earth-mass perturbation lost nearly all support when two timings carrying duration warnings were omitted. Fit gain fell from about 37 to 2.33.
* **Kepler-1410.** A 69.03-day trial fell from a gain of 24.33 to 3.73 after removing a single −101-minute flagged event. A much larger mass at a different period fit the same clock well.
* **Kepler-1512.** The large Gaia residual is consistent with the known stellar triple. A 29.46-day solution lost to large-mass and short-period alternatives. [Evans et al. (2024)](https://arxiv.org/abs/2409.02223) favor A as the host of the known transiter in their conditional density comparison. At fixed fitted mass ratio the primary implies about 16.3 Earth masses and 8.5 times Earth's flux at the trial period. The nominal hot edges for A, B and C are 103.69, 44.66 and 31.83 days. Even the tertiary is marginally too hot in the nominal model. These rescalings cannot substitute for a resolved orbital fit.

## Independence and public priority

No new TESS, Kepler pixel data, K2, MEarth, spectroscopic observations or ground photometry were used in this timing analysis. Observatory and file-key inventories were used for feasibility only. The ExoFOP target records, community and public archive searches, bibliographic lookups and independent Kepler-296 literature review were screening steps. They establish neither exhaustive absence of prior art nor a novelty claim. No surviving signal warranted statistical validation or a planetary discovery report.
