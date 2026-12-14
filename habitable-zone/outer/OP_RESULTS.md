# GJ 411 multi-instrument search

**No new orbit passed the discovery tests. All 70 reserved NEID nights remain closed.** This analysis extends an earlier negative search using additional already published velocities. The controls demonstrate recovery of known planets. A 55.28-day signal consistent with the published stellar rotation is present in several spectrographs. These observations cannot establish its origin uniquely.

## Evidence and access chronology

The [date lock](ohp/time_lock.json) preceded release at private commit 5b173904, the [discovery allocation](ohp/allocation.json) preceded the identity preflight at 961b7ccd, and all 593 selected records matched the expected timestamps and IDs. The [resulting authorization](ohp/confirm.json) at ebc91a3e preceded the science retrieval. The [plan](OP_PLAN.md) specifies both discovery fits and the [earlier experiment](ND_RESULTS.md) records the original control shortfalls. No access to older protected spectra, the raw HWO compilation or the 70 test measurements was needed. All times of prior exclusions are preserved. The [observing-night audit](ohp/audit/bins.csv) explains the local noon convention. The 940 assigned discovery exposures on 709 initial nights produced 701 [retained nightly values](ohp/results/nightly.csv.gz) across SOPHIE, upgraded HIRES, APF, CARMENES VIS and early NEID. The eight lost nights came from the earlier ND quality cuts. The [quality report](ohp/results/quality.csv) shows no new primary removal among the 593 additional exposures.

This is analysis after selecting an extensively studied star. The three added facilities have published observations and the California Legacy Survey previously tested 52.66 and 79.80 days unsuccessfully. No cross-instrument comparison in this report is a blinded prediction. Any public novelty check would have to inspect the actual surviving frequency and related harmonics in all relevant public records, including uploaded ExoFOP material.

## Recovery checks

The primary [signed control](ohp/results/planet_b.csv) uses [Hurt et al.](https://doi.org/10.3847/1538-3881/ac5c47) at 12.9394 days. Its joint projected semi-amplitude is 1.291 ± 0.113 m/s with z = +11.47. The reversed waveform gives −11.47. The new facilities alone yield +8.78, the earlier discovery set +7.45. Independent fits on each facility at that published phase give +4.19 for SOPHIE, +4.86 for HIRES, +6.33 for APF, +6.19 for VIS and +5.39 for NEID. Different nuisance and jitter terms account for differences from the earlier ND scores. The reused [GJ 687 b transfer](ohp/results/control_g687.csv) gives +9.79 from CARMENES to SPIRou and +4.29 in reverse. Opposite-sign projections give the exact negatives.

## Results

The [peak list](ohp/results/peaks.csv) and [full decision table](ohp/results/verdict.csv) contain both fits. The [paired null simulations](ohp/results/nulls.csv.gz) cover both discovery frequency grids before timing vetoes, with 4,095 draws under each of five noise models. The final adjusted values include the predeclared factor of four for the earlier inventory. They do not measure the probability that any period in the entire archival mission is a planet.

| Discovery set | Peak | Period, d | Q | Worst two-grid p | Adjusted p |
|---|---|---:|---:|---:|---:|
| All five | Largest | 55.27608 | 6.228 | 0.02173 | 0.08691 |
| All five | Largest outside hard timing vetoes | 91.51003 | 3.420 | 1.00000 | 1.00000 |
| Three additions | Largest | 51.42116 | 5.064 | 0.42993 | 1.00000 |
| Three additions | Largest outside hard timing vetoes | 57.87513 | 4.669 | 0.74268 | 1.00000 |

At the strongest 55.27608-day frequency the fitted sinusoidal semi-amplitude is 0.906 ± 0.145 m/s. A purely circular orbital interpretation would correspond to a minimum mass of 2.88 Earth masses. The frequency is [indistinguishable on this baseline](ohp/results/aliases.csv.gz) from the annual sampling alias of the 48 d activity prior at 55.26225 d. It is also close to the 55.32 d signal attributed to stellar rotation in [Harada et al.](https://doi.org/10.3847/1538-3881/ae0b62). Fitting this latter rotation period in the [stress analysis](ohp/results/stress.csv.gz) reduces the 55.276-day signed statistic from 6.23 to 1.99 and greatly increases its uncertainty. Independent facilities show some [phase agreement](ohp/results/transfer.csv.gz), and no individual measured [line indicator](ohp/results/indicators.csv.gz) exceeds Q = 2.73 at this period. Neither feature distinguishes a common stellar signal from a dynamical companion. The nominal white-noise grid tail of 0.00024 becomes 0.02173 under 56-day block signs before the fourfold factor. The [projected test geometry](ohp/results/verdict.csv) has negligible sensitivity to distinguish the fitted period from the rotation family. No actual reserved velocity contributed to that geometry.

The 51.42 and 59.27 d peaks overlap conservatively blocked third-harmonic and annual-offset regions of the earlier 214–216 d signal. Those masks are model exclusions and do not identify a physical alias. Even without the masks, neither peak passes the noise test. Zero of eleven assessed clocks met every criterion. The observational duty cycle and stellar activity prevent a general exclusion of small planets.

## Reproduction

Run `python -B op_replay.py --verify` for byte and identity checks and `python -B op_replay.py --local` for the full in-memory replay in the release directory. No login, archive requests or external cache are required. The runner verifies the manifests, recomputes the date matches and sensitivity projections, checks the synthetic rehearsal, then reconstructs all 13 science tables and the 20,475 paired maxima. The Python environment used NumPy, SciPy, pyarrow, requests and the astronomy dependencies imported by the included project helpers. Archived bytes require exact matches, with a small numerical tolerance on recomputation. The archived acquisition code documents the historical release order. It is not a route to opening further epochs.
