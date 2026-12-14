# K2 single-visit sensitivity follow-up

**Outcome.** The strongest qualifying multi-event dimming sequence occurs on EPIC 212513299. Five weak dips recur about every 16 days in one campaign. The search also produced strong spurious peaks, and no independent measurement establishes this clock. No target advanced to a test. All external observations and every previously reserved K2 visit remain untouched by this pass.

## Reproduction and data boundary

Run in the K2 package directory with the project Python dependencies and a C++17 compiler. Do not use Python optimization, which disables assertions.

```sh
python precision_replay.py
python precision_replay.py --reproduce --supplement
```

The first command verifies the [62-input split](design/precision/split.json), reruns the cohort assignment from its fixed metadata and checks the [release digests](findings/precision/sha256.json). The second retrieves missing discovery inputs only and compares regeneration in temporary storage to the reference tables. Use `--offline` in place of `--reproduce` to forbid networking on a populated cache. Omit `--supplement` for the seven registered outputs only. The offline replay regenerated all 21 CSVs byte for byte, including every exploratory numerical test. Public repository and discussion receipts are checked by digest and can be refreshed separately.

* The [protocol](design/precision/PROTOCOL.md) and split SHA-256 `bafdd5f11b634ccf276b5a03d8fe1afd4636fa582396b7f30aab4d464e9d4811` were recorded on the private remote at commit `6a847fef299b9f3b6730e4581b9831d49dc6750e` by 2026-12-14 02:42:07 UTC. New acquisition of the [219 selected science targets](design/precision/sample.csv) began at 02:42:14 UTC. Of these, 118 had at least two indexed TESS sectors and 181 had at least two geometrically plausible sectors. The [12 control systems](design/precision/controls.csv) use one pre-existing discovery visit each.
* The [EVEREST v2](https://archive.stsci.edu/hlsp/everest) [receipts](design/precision/receipts.csv) give URLs, UTC times and digests through the FITS long-cadence light-curve HDU including block padding. Science prefixes total 88,096,320 bytes. Files contain 796,643 rows with positive finite FCOR and finite time. EPIC 211007016 and 211073598 had only 11 and 224 such rows. They were logged and excluded. The [original K2SFF science hashes](design/external/inputs.csv) and [control hashes](design/inputs.csv) check the other [reduction](https://archive.stsci.edu/hlsp/k2sff). Both and their common-time blend use the same photons.
* Only the preassigned visits were eligible, including C102 where specified. No C101 or C111, later K2 visits, TESS flux, ground photometry, images or velocities enter this analysis. The time coordinate is BKJD, BJD TDB minus 2454833. Depth is in ppm. Positive sign denotes dimming and negative sign denotes brightening. Scores described as z are local depth divided by its conditional error. None account for selection unless explicitly stated.

## Registered discovery pass

The [inventory](findings/precision/inventory.csv) records 217 usable science targets and 12 controls. Local [trial fits](findings/precision/trials.csv) numbered 5,842. There were 5,304 joint [tests](findings/precision/tests.csv) with adequate coverage, including 16 qualifying dimming fits on 11 stars and 294 qualifying brightening fits on 115 stars. Counting a star once per two-event or multi-event group yielded 12 dimming rows in the [ranked list](findings/precision/leaders.csv). Brightening rows hit the cap of 15 in each group. [Event fits](findings/precision/events.csv) retain passing trials across seeds. The large sign asymmetry is consistent with activity and artifacts. Brightenings cannot provide an exact dimming false-alarm rate.

The [catalog checks](findings/precision/controls.csv) used the frozen period and phase tolerances. There were 25 default confirmed planet entries, four with missing epochs including a non-transiting companion. A period-only match is especially weak evidence. The tighter epoch comparison below is exploratory and uses [trial offsets](findings/precision/control_clocks.csv) divided by trial duration. No close brightening matches survived that comparison, consistent with the loose window including adjacent baseline features. Each stream also produced seven positive direct fits above z = 5 on the seven entries with both epoch and catalog duration.

| Seed | Dim / bright under original tolerance, 25 entries | Dim / bright within 0.25 duration, 21 timed entries |
| --- | --- | --- |
| FCOR | 21 / 16 | 19 / 0 |
| K2SFF | 21 / 10 | 18 / 0 |
| Blend | 21 / 14 | 18 / 0 |

[Injections](findings/precision/injections.csv) at 1.45 or 2.15 Earth radii used the same synthetic clock in both signs on 28 eligible science stars. FCOR recovered 16 dim and 13 bright trial clocks, 13 and 10 of which reached local refitting. The blend recovered 15 and 12, with 13 and 9 refitted. These trials probe downstream sensitivity only. They do not quantify attenuation in either pipeline or full survey completeness.

## Exploratory diagnostics on the same exposures

The [baseline tests](findings/precision/stress.csv) compare local linear and quadratic continua, widths, a buffer near resets or gaps, the opposite phase and shorter-period aliases. The [mask tests](findings/precision/interventions.csv) include dropping 8192 ([cosmic ray in collateral data](https://lightkurve.github.io/lightkurve/_modules/lightkurve/utils.html)), dropping 4194304 and requiring all quality bits zero. The last restriction may censor genuine deep events. The baseline mask here adds bit 2048 to the search mask. [Fixed-period phase controls](findings/precision/phase_controls.csv) are correlated and conditional on a period already selected.

* **EPIC 212513299, C6.** The selected epoch is 2394.666555 BKJD, period 16.00282042 d and trial duration 1.972 h. These digits specify a trial grid point. The local FCOR result is 310 ± 49 ppm, with odd–even difference −0.34 standard errors and opposite-phase z = 1.44. With quality zero the result falls to 296 ± 50 ppm, z = 5.87. K2SFF gives 329 ± 58 ppm. The stellar proxy yields an apparent radius of 0.49 Earth radii and flux of 1.38 Earth units. The 47.821 d two-dip alternative shares a dip with this train. Of [four other assigned C6 targets](findings/precision/C6_peers.csv), one shows a 3.65-standard-error dip in the third window, dropping to a combined z = 0.75 without that event. The others have absolute combined z below 1. These stars sample widely separated positions and cannot exclude a local detector effect. The quality-zero peer analysis re-estimates noise after masking, explaining its slightly higher target z. The single indexed TESS sector is expected to have little sensitivity to a dip this shallow.
* **EPIC 211958142, C16.** A single cadence with quality 4,202,496 dominates the middle event at the 27.448975 d trial. Removing bit 8192 reduces that event's depth from 762 to 147 ppm. Requiring quality zero weakens the three-event score from 7.94 to 4.50. There is no independent recovery in this analysis.
* **EPIC 248722431, C14.** The two apparent events 34.948062 d apart span 64.972 cycles of a 0.5378975 d modulation. At the same modulation phase in 143 other cycles the median local z was 2.88. A [three-harmonic model](findings/precision/rotation_model.csv) trained on eight neighboring cycles on each side, excluding the evaluated cycle and both candidate windows, cuts the quality-zero depth from 13,289 to 4,288 ppm. In K2SFF the first residual dip scores only 1.40. The full table includes other choices of harmonic order and window width. Stellar variability is a serious alternative.

### Selection cost for EPIC 212513299

The initial FCOR score was 6.0946. Across [217 science stars](findings/precision/C6_population.csv), nine dimming maxima and 107 brightening maxima reached this score among trials with at least three sampled epochs. For the post hoc minimum of five, two dimming and 17 brightening maxima did. This uses the retained top FCOR seeds before joint fitting. A sampled epoch need not carry a strong signal.

[Block reordering](precision_null.py) held the local filter profiles, original peaks, coverage, scales and signs together while permuting their times. In each draw the original periodic search ran over all scales. [Results](findings/precision/C6_scrambles.csv) for 1,024 permutations at each scale are below. The unpermuted row has draw zero and reproduced the observed score. Some original features may be astrophysical. Block dependence, the target-specific noise, the choice of threshold and extensive prior scouting preclude interpreting these counts as a calibrated survey false-alarm probability.

| Mean block width | Dimming ≥3 / ≥5 | Brightening ≥3 / ≥5 |
| --- | --- | --- |
| 1.096 d | 24 / 3 | 83 / 2 |
| 3.288 d | 23 / 0 | 102 / 2 |

### Public records

[Exact identifier screening](findings/precision/repository_ids.json) used frozen H Company, Skydex and Exofinder ZIP files, with the previously disclosed EPIC 247458708 as a positive control. Run `python precision_aliases.py H.zip Exofinder.zip Skydex.zip` using the revisions and hashes in that record. [Discussion checks](findings/precision/discussions.json) include public Exoplanet Explorers metadata and selected Planet Hunters threads, with EPIC 212563850 as a positive control. The [lookup script](precision_citizen.py) can refresh accessible metadata. Discussion contents can change. These limited exact-name checks cannot establish novelty. No signal in this supplement is validated or confirmed.
