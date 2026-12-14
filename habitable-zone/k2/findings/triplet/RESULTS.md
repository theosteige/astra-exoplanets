# No qualifying discovery clock in the two K2 visits

The private branch checkpoint 6f0face4461bdc8f9823f2e04e6233bd9db177bf was independently verified at 2026-12-14 10:02:12 UTC. The first new request began at 10:02:47 UTC. All six new reductions and 15 spent control reductions passed the identity, date, and receipt checks. We never requested either Campaign 18 test, any measurement for EPIC 212107264, or any non-K2 epoch. The discovery registration SHA-256 was 766ee644f5f6582987f4a0b24135ab7dad3deb5736b24f5a87af92a71ca6dfa2.

The study examined 13 dimming and 18 brightening clocks past the seed thresholds on the two science stars. None passed the full screen. The three corrected light curves share photons. The weakest of the three fitted signed scores is listed below for the top-ranked trial in each direction. Values are ranking diagnostics and have no calibrated false-alarm interpretation.

| EPIC | Visit | Top dimming period (d) | Weakest score | Raw SAP score | Top brightening period (d) | Weakest score |
|---|---|---:|---:|---:|---:|---:|
| 211332457 | C5 | 7.12095 | 3.56 | 1.31 | 15.47310 | 7.71 |
| 211966106 | C16 | 36.58290 | 3.95 | −0.32 | 35.73340 | 6.45 |

The FCOR difference-noise scale of the M7 dwarf was 5,393 ppm, 2.07 times the pre-discovery estimate of 2,610 ppm. Its SFF and PDC values were 7,174 and 10,272 ppm. EPIC 211966106 measured 1,578 ppm in FCOR versus 1,858 expected. The signed excursion audit found 43 and 24 bright samples above 4.5 noise units, respectively, and zero dimming samples above that limit. A sample is a cadence and a single flare can contribute many. Removing all affected events reduced the brightest trial's offset statistic from 7.67 to 1.20 and from 9.44 to no usable events, respectively. As this severe stress removes same-sign cores, it is descriptive. Retaining same-sign cores preserved both high brightening scores. The signed dimming scores remained below threshold. See summit.csv and the full activity and excursion tables.

## Recovery checks

| Stellar case | Radius (Earth) | Periodic dimming | Periodic brightening | Multi-event clocks at raw score ≥8 |
|---|---:|---:|---:|---:|
| M7 | 1.0 | 0/5 | 0/5 | 0 |
| M7 | 1.6 | 0/5 | 0/5 | 2 |
| M7 | 2.5 | 4/5 | 4/5 | 5 |
| Mid-M | 1.0 | 0/5 | 0/5 | 0 |
| Mid-M | 1.6 | 1/5 | 0/5 | 0 |
| Mid-M | 2.5 | 2/5 | 2/5 | 4 |

One mid-M 2.5 Earth-radius dimming case also matched the single-event path. No wrong-sign periodic matches occurred. The clocks and chords were shared across sizes and signs. This small exercise exposes limited sensitivity, especially to Earth-size planets. It cannot exclude a planet around either star.

Five of six known planets were recovered at blind dense rank one. The exception was K2-117 c, despite an FCOR score of 28.44 at its published period. The 16 retained dimming seeds were all near K2-117 b or its integer multiples. In a separate retrospective check using only that same C5 control time series, removing the known b windows dropped 275 cadences and yielded c at rank one, 5.44380 d. The original blind count remains five of six. The challenge used no science or reserve flux. Empty windows in some simulated gap tests generate a NumPy median warning in joint.win before the two-sided baseline test discards them.

## Replay

From the K2 package directory use the registration digest above in place of SHA. The retrieval wrapper adds a 1.6 second pause before archive sessions to reduce shared service load. It leaves the registered search unchanged. Archived timestamps are provenance rather than deterministic simulation outputs. Existing discovery files and the five earlier campaign controls can be replayed without network by omitting the retrieval flag.

```sh
python triplet_freeze.py --check SHA
python triplet_paced.py SHA --retrieve
python triplet_challenge.py SHA
python triplet_release.py SHA
```
