# Timing survey of community transit candidates

No previously unreported planet was identified. No held-out measurement was opened. The best recurring variations were in the already known control system TOI-270. Two unflagged community candidates yielded six or more stringent timings after a period search. Neither had a convincing periodic residual.

## Allocation

Commit `81ded0396a0b25ef469d127f8d0bf88bf64bbe96` was verified on the private remote by 02:55:30 UTC on 2026-12-14. The allocation in `community/allocation.json` has SHA-256 `e994faa4de485890e03b8403dc5c5c6b633a1d3dad08dc52b27fda50e55f64a6`. Its 42 dependencies include public-metadata snapshots, the original interval allocations and the fixed-clock measurement procedure. This is an exploratory reanalysis, including a bounded correction to uncertain community periods specified in outline before access and implemented in `ct_local.py`.

Of 503 community-host directions outside the formal timing sample, 450 cleared prior direction and active-sample guards. The minimum separation among selected stars from other catalogued directions in this guard is 360.41 arcsec. Thirty-six transit signals had an opportunity near a low-order period ratio to a hypothetical HZ companion under the period and coverage screen. Thirty-one had enough nominal events, baseline and estimated precision to try timing. These are [ExoFOP](https://exofop.ipac.caltech.edu/tess/) community TOIs on 28 hosts and three EUMEMIC ephemerides. The latter and the original CTOI snapshot are identified by hashes in `community/guards.json`. Of the 31 depths, 20 came from the catalogue as entered, ten used radius-ratio proxies and one was inferred to be a fractional depth. The reported and analysis durations and depth assumptions are in `community/objects.csv`.

The 164 two-minute sectors on these 31 hosts were already opened for discovery. A separate seven-sector retrospective control uses TOI-270 b, c and d from the original timing survey. Verification checks all 171 against the earlier sector metadata and the 68 expressly excluded keys. It requires the original discovery classification and digest of each exposure. A later set of 49 provisional directions was also clear before reanalysis, with no shared identifier and minimum separation 6,881 arcsec. The compact receipt is `community/m10.json`. Together the products contain 2,689,216 quality-selected cadences.

Public ExoFOP claims were projected without fetching observations. One earlier source identifier appeared in the checked Exofinder files and none in the other two community indexes. These comparisons alone never establish public novelty. The [TESS eclipsing-binary catalogue](https://tessebs.villanova.edu/) contained nine directions. Two other systems showed static Gaia astrometry warnings. Eleven stars thus serve as stress cases and 20 have no warnings in these specific comparisons. The initial Gaia eclipsing-binary queries returned HTTP 503. The successful supplemental coverage is recorded in `community/gaia_extra.json`. DR4 identifiers in that check use the available aliases or the prior source identifier and a positional sanity check. The largest separation from input coordinates was 1.66 arcsec.

## Measurement and controls

At nominal periods we fit common transit shapes and timing residuals using corrected and raw light curves, together with an alternative baseline. Inverting all projected flux terms leaves coverage and noise estimates unchanged. The search recovered six of 31 nominal community clocks using the stated shape and depth cuts, with ten stringent times across them, and no inverted recovery. None produced at least six stringent timings individually. All three control planets were recovered, with seven, 32 and six stringent times for TOI-270 b, c and d.

Nine community periods had quoted uncertainties over 0.02 days. A second exploratory search used the 31 original signals, an additional 5.4913-day public alternative on TIC 55727842, and the three controls. The period half-range is three quoted standard errors, with a small resolution floor and a 5% cap. An unavailable period uncertainty defaults to 0.2% of the period. The epoch half-range is the greater of 2.8 quoted standard errors and 0.65 durations, limited to 23% of a period. An unavailable epoch uncertainty defaults to 0.025 days. Three trial durations are 69%, 91% and 108% of the input duration. At least three events must contribute, and no individual event can supply 68% or more of the signed numerator. Identical period and epoch grids evaluate both signs. The per-sign search volume was 20,271,357 correlated combinations, including controls. Counts and centers are preserved in `community/recentered/grid.csv`. The subsequent common-shape fits used the selected period and epoch with the original duration as the reference.

Across the 32 exploratory clocks, nine dip fits and three inverted fits passed the second search's screening thresholds. The individual timing filters retained 91 dip times and eight inverse times. False matches, aliases and distorted comparison windows can survive these cuts. The trial counts and the selection of phase from the same data prevent interpreting the table scores as validation probabilities. The three control clocks were again recovered. TOI-270 c showed a fitted timing amplitude of 10.03 minutes and a sector sign-flip probability of 0.0234.

The two unflagged series with at least six timings were CTOI 281461138.01 and 289772905.01, with 11 and six timings. Their uncorrected sector sign-flip probabilities were 0.494 and 0.512. The previously EB-listed CTOI 141708335.01 had 56 timings and a linear-fit chi-square of 90.02 for 54 degrees of freedom. Its best periodic extension gave a sector sign-flip probability of 0.355. These results do not warrant a claim or the use of a reserve.

## Reproduction

Replay uses Python, NumPy, SciPy, Astropy and requests. The static metadata construction additionally requires PyArrow. Run from the directory containing the package. The local mode uses hard links to read-only input products on the same filesystem.

```sh
python -B ct_replay.py --mode verify
HIST=/path/to/original/exoplanet python -B ct_replay.py --mode local --local /path/to/original/outer
```

The isolated local run reproduced all 16 output tables. Its log predates adding this document and the log itself to the checksum manifest. The alternative `python -B ct_replay.py --mode public` checks the archive and extracted-array digests of the same 171 public discovery products before refitting. This optional network path was not re-run end to end and assumes the products remain available and unchanged. Neither path refreshes mutable catalogues or retrieves a new observational sector.
