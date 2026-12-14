# Prospective checks for three cool Kepler targets

The 11 new discovery prefixes were released under allocation 28b6c7b3b2e23423d72983f9be1d8f8dcca9c9120c26c89382f9b5581579fe51 at commit e144b71c6159a91190aee012b637a254ac494495, verified at 07:37:21 UTC on 2026-12-14. Requests began at 07:37:39 UTC and finished at 07:37:43 UTC, yielding 39,504 cadences with both fluxes and quality zero. Header-only receipts, geometric exclusions and full calendars are preserved. No new test flux was retrieved before this forecast.

## Assignment and limits

Only the three literal keys in forecast/lock.json may be acquired after independent verification of all inputs, the remote commitment and a separate release. Use the same 206-only, size, ETag, checksum, identity, time system and header hash requirements as the discovery release. Never request APERTURE, pixel arrays, a neighboring object, an alternate product or a different date. Record an unavailable prefix if all four attempts fail. KIC 10273058 Q3 and all TESS, especially KIC 5615394, stay closed. Nothing in this plan affects any other allocation.

KIC 5615394 has an especially clean discovery aperture, but the strongest main fit gives only about 0.63 Earth radii at 16.31 days. TESS is unlikely to detect that depth. No event train at 10273058 met the uniform follow-up screen. The three other fields have marginal signals and substantial brightening competition. None is a credible detection based on discovery alone.

The exploratory triage in promote.py applies identically to both signs of 373 evaluated peaks. Require at least three events, at least two discovery quarters except for 10273058, three forecast opportunities and positive median signed depth. Require the common period interval from the initial stellar estimates, depth radius ≤2.5 Earth radii, duration divided by estimated central duration strictly between 0.3 and 1.5, PDCSAP score ≥5.5, SAP score ≥5, weakest event-omission score ≥4.1, approximate projected score ≥3.35, event scatter statistic ≤2 and absolute parity discrepancy ≤2.5. Retain at most the top two per star and polarity using the discovery ranking in evidence.py. The chosen screening values depend on discovery results. They provide no unbiased significance estimate.

Two discovery CROWDSAP values in Q8 are 0.0581 for 12784248 and 0.1676 for 8611599, down from unity in Q6 and Q7. Conditioned relative scatter consequently increases. The selected clocks use the originally assigned series. A separate exploratory test in alternative.py repeats the search on normalized uncorrected SAP and using only Q6 and Q7. For 12784248, the 16.45-day clock ranks first in the former and the 11.21-day clock ranks first in the latter. The latter has a negative nominal Q8 contribution. Assess source attribution separately if any signal recurs. The brighter stars identified in PLAN.md remain important contamination alternatives. VizieR [Hardegree-Ullman et al. 2019, table 2](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J/AJ/158/75/table2) and one prior FFI stellar estimate motivate an additional descriptive search closer to the stars. That search does not provide tests. Nominal durations shorter than a cadence rely on exposure integration and have limited shape information.

## Frozen predictions

Positive trial numbers denote dimming hypotheses and negative ones denote brightening controls. The table gives rounded values for reading. Use the precise point and 513 joint period, epoch and duration samples in forecast/family.json. Epochs are BKJD in TDB. The samples approximate one local mode using the discovery-only grid and tempered likelihood in clock.py. They do not include all aliases or uncertain systematic errors. No refitting, window changes or alternate hypotheses may improve the outcome.

| KIC | Trial | Period in days | Epoch | Duration in h | Quarter | Minimum events |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5855479 | -7 | 13.9522698 | 635.004939 | 1.723 | 8 | 3 |
| 5855479 | -3 | 13.0241075 | 633.480044 | 0.660 | 8 | 3 |
| 5855479 | 1 | 13.2325395 | 625.306713 | 1.297 | 8 | 3 |
| 5855479 | 2 | 18.9528574 | 632.881960 | 0.342 | 8 | 3 |
| 8611599 | -14 | 13.5754715 | 665.609815 | 2.290 | 9 | 4 |
| 8611599 | 7 | 19.6986630 | 677.989367 | 1.421 | 9 | 3 |
| 8611599 | 15 | 24.4440627 | 662.754925 | 1.173 | 9 | 3 |
| 12784248 | -6 | 25.8984599 | 683.149696 | 0.342 | 9 | 3 |
| 12784248 | -3 | 7.9716248 | 673.779235 | 1.165 | 9 | 7 |
| 12784248 | 1 | 11.2058505 | 667.803779 | 0.808 | 9 | 5 |
| 12784248 | 2 | 16.4548313 | 679.138677 | 1.056 | 9 | 3 |

## Required recovery tests

Apply the score in verify_score.py and test_score.py on exactly one quarter per target. Phase averaging integrates the common timing distribution separately at each event, with no fitting to test epochs. Brightening hypotheses reflect both fluxes about their respective medians. The primary fit jointly removes a local quadratic and estimates the integrated profile amplitude. Require the event count in the table, at least 15 days between earliest and latest event, score ≥4.2 in PDCSAP, ≥2.5 in SAP, ≥3 for the point forecast, ≥2.5 for the broader baseline and ≥1.5 for a local linear baseline. Require depth consistency within three combined errors, at least half of fitted signed depths positive and minimum event-omission score ≥1.8. Require parity and secondary absolute scores below 3.5 whenever estimable. Unavailable checks remain inconclusive for astrophysical validation. A repeated event on a single detector orientation cannot establish source identity.

Of 8,192 uniform phase shifts excluding offsets within 5.5 nominal widths, at least 2,300 must have coverage at the same minimum event count. Each of the two empirical tail fractions uses the add-one convention and must be at most 0.01/22, correcting for both directions on all eleven clocks. Nearby shifts are correlated. These ranks are stress tests under approximate phase exchangeability. They are not calibrated planet probabilities. Preserve insufficient coverage as a separate outcome and never replace a failed hypothesis.

## Calibration and prior coverage

Four of five old known controls rank first on both the correct signs and their reflected data. One of five catalog ephemerides passes this stricter prospective statistic on a previously spent fourth quarter. Kepler-1805 b scores 7.89 and passes. Kepler-1009 b scores 4.01 and misses the gate. Synthetic direct and reversed trains pass, while the wrong signs and single-event case fail. Injection ranks are given in the final replay. These probes quantify limited sensitivity on faint stars and are retrospective.

Raw ExoFOP JSON and HTML grid parsing yielded no candidate, populated tag or attached file for the five stars. Local catalogs, including NASA snapshots, Exofinder, Skydex, H Company and the ULTRASAT search, and live NASA, Zenodo and DataCite queries provided no conflicting direct report. One Zenodo timeout was retried successfully. The target pages themselves are omitted from the compact archive. Their digests and inspection receipts are preserved. These checks are preliminary and do not establish novelty. A passing result merits follow-up only. Independent pixel localization, background and binary rejection, complete novelty work and statistical validation or a dynamical detection are still required.
