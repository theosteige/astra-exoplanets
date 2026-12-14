# Five Kepler stars with previously unused follow-up quarters

## Outcome

**No new planet recovered.** Three dimmings and three brightenings met the first discovery cut. All failed the original robust selection. A separate prospective check of all 160 retained clocks in both directions then yielded no replication excess. All 19 reserved Kepler DR25 long-cadence visits returned the exact signed lengths, ETags and FITS checksums. The two required known planets recovered on these independent observations.

| Control | Usable events | Corrected-flux z | Aperture-flux z |
| --- | ---: | ---: | ---: |
| Kepler-1096 b | 114 | 10.34 | 9.95 |
| Kepler-1136 b | 125 | 13.26 | 13.48 |

The three supplementary, unconfirmed anchors have only 0, 1 and 149 events for KIC 6036286, 9114614 and 9458266. The last scores 3.62 and 3.55, short of the control rule. A 0 or 1 event comparison has no reported aggregate z and cannot support an anchor.

After whole-quarter and common-duration coverage cuts, 96 clocks had events in at least two quarters. The largest eligible absolute statistic was 2.2174. The empirical family probabilities were 0.88364 for quarter rotations and 0.88333 for local rotations. The two mandatory confirmed anchors passed. Neither sign produced an excess. Of the 160 original proposals, 121 had low sensitivity or coverage, 26 remained unresolved with useful coverage and 13 conditional templates were disfavored. No physical exclusion of all planets on any target follows.

| Original dimming | Period in days | Active events | Expected median z | Corrected-flux z | Aperture-flux z | Interpretation |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| KIC 9114614 | 117.680224 | 4 | 4.65 | −0.06 | −0.01 | Template disfavored |
| KIC 8282651 | 104.539043 | 3 | 3.02 | 1.87 | 1.93 | No significant excess |
| KIC 6036286 | 72.178628 | 2 | 2.30 | −1.03 | −1.07 | Low sensitivity |

KIC 9114614 had four measurements in four distinct held-out quarters. In its discovery direction, the log predictive ratios relative to zero were −7.29 nominally and −2.87 under the stress model. The result disfavors that particular timing and depth solution. All three brightenings also failed. For the full signed diagnostics use [outcomes.csv](outcomes.csv) and [tests/results.json](tests/results.json).

## Replay

The scientific replay starts with the exact signed discovery and replication extracts and fixed catalog inputs. It is offline and uses one numerical thread. The host was CPython 3.12 on Apple silicon with a C compiler and the versions in [requirements.txt](requirements.txt). Tiny floating-point or binary differences on a different architecture can fail a byte-exact audit. No data retrieval is required.

```sh
python -m pip install -r requirements.txt
python -BS freeze.py
python -BS test_lock.py
python -B reproduce.py integrity
python -B reproduce.py full
```

The integrity mode verifies the nested manifests, chronology, star and quarter identities, original receipts and disjoint roles. The full mode uses a temporary copy, rebuilds both signs of the search, known controls, all 30 injections, 16 sign-randomized controls per star, discovery stresses, posterior clocks, artificial and shifted-discovery calibration, power approximations and held-out tests. The diagnostics mode skips the expensive proposal, Monte Carlo power and sign-randomized calibration runs and still checks the final held-out decision. Never rerun acquisition to reproduce the report. Optional restoration for external auditors uses the separate digest-verifying script restore.py with an explicit selection of curves, released or catalogs. It only checks the already-used public products. Live catalog payloads can change. The signed catalog extracts and static file lists are authoritative for the historical replay.

## Provenance and limits

The earlier Kepler survey's original discovery and test quarter assignments are retained. KIC 9458266 Q6 and Q11 were excluded to avoid a conflict with a faint neighbor. Neither appears in any of the science arrays. The four positive controls in the discovery set are retrospective. The two confirmed anchors in replication use distinct, held-out epochs.

- [PLAN.md](PLAN.md), [allocation.json](allocation.json) and [release.json](release.json) establish the discovery protocol, SHA-256 a9301280b18c816853fea1d6a00ead06a9604b83b0dfcbc0ddb2793fc6e0b3ff. All 112 prior hashes matched, representing 375,527 samples.
- [PROTOCOL.md](PROTOCOL.md), [forecast/lock.json](forecast/lock.json) and [unlock.json](unlock.json) establish the separate replication protocol, SHA-256 27ec53e01f93f206ea5a5705b91df3aeac77d0e2d55241c54af2e0c9873ff62d. The original failed gates remain in [stress_review.csv](stress_review.csv). The inherited injection summary console label says six per radius and sign. The actual number was five, as recorded in [efficiency.csv](efficiency.csv).
- The [catalog audit](prior_review.json) checks the five target records and their metadata. [Ofir and Dreizler](https://doi.org/10.1051/0004-6361/201219877) reported the two short periods tabulated under KOI-2193, both already masked. Attachments were inventoried without opening them for analysis. Other early priority checks were preliminary. Unresolved blends, shared calibration and activity remain possible.

No localization, independent mass, false-positive probability or novelty claim was attempted for these failed clocks. The study does not establish a candidate, and no data were submitted.
