# NEID and visible CARMENES observations

## Archive and selection

The [timing audit](ND_TIME.md), [discovery plan](ND_PLAN.md) and [additional period test](ND_WINDOW.md) record the commitments. The four requested identity-only NEID checks matched all 134 products with no substitution before velocities could be released. Their groups contain 35 Barnard exposures, 36 and 35 on GJ 411 and 28 on GJ 3929. The [calendar](neid4/plan/schedule.csv.gz) accounts for all 544 NEID records and 1,049 prior CARMENES exposures including those deliberately excluded. Earlier ESO and SPIRou measurements never entered the fit. GJ 3378 remained outside the science retrieval. Solar-day observing cadence can still couple to stellar rotation or hardware drift despite disjoint product IDs. Publication and host selection limit discovery inferences.

The date-only and expanded two-screen plans were stored in the private history at e52bd1c7 and 3635d5d0 respectively. The first layout was locally hashed and then expanded before exposure preflight to compare both prior aliases and least-correlated alternatives. Both tracks apply the eightfold correction. The older stricter algorithm's intermediate multiplicity factor of four never governs a result.

## How to read the trial

The first screen excludes old internal frequency coincidences regardless of the aliases' strength. The second [calculates](nd_window.py) the phase degeneracy from the actual window function, allowing only internal aliases which are distinguishable in both arms. Direct old peaks, literature clocks and known rotation intervals remain blocked in both. A pass would only be a prediction target. The [earlier exposures](neid4/plan/eligible.csv), [time-only control sensitivity](neid4/plan/controls.csv) and [signed software exercise](neid4/plan/demo.csv) describe sample choice and power. The two nominal HZ intervals come from catalog stellar parameters. Radial velocities would measure projected minimum mass. They cannot establish a rocky composition.

## Original failure

The remote identifier check at 3e1e67cc preceded retrieval of 134 NEID and 692 visible CARMENES discovery and control records. Every retrieved NEID CCFNOISE was zero at the reported precision. The original method left no usable NEID nights. The [first](neid4/results/screen.csv) and [second](neid4/results/window_screen.csv) screen therefore both failed for both hosts. In the [first controls](neid4/results/controls.csv) the rows marked combined contain VIS alone and are ineligible. The initial periastron-based GJ 411 b control was oppositely signed at z = −5.73. The choice of marginal orbital summaries can give an unreliable phase for a nearly circular orbit.

## Exploratory reanalysis of the same records

The [amendment](ND_ADAPTER.md) was recorded remotely at 5c2d57e6 after the initial failure and before running the alternate diagnostic. This analysis was informed by the discovery archive. Its sixteenfold adjustment covers both procedures and both screens across the four originally considered stars. Post-selection effects could remain. No further observations were requested. The matched CCFRVSUM and DVRMS fields were converted from km/s to m/s. All 130 products clear under the explicit archive quality flags also share L2INFOBITS 2. This is an empirical check. The analysis makes no inference about its equivalence with pipeline bitfields.

The [quality table](neid4/adapter/quality.csv) gives the following median formal nightly uncertainties using the alternate procedure, including the nightly floor. The NEID measurements provide limited sensitivity to a 0.5 m/s signal.

| Star | NEID retained nights | NEID uncertainty (m/s) | CARMENES retained nights | CARMENES uncertainty (m/s) |
|---|---:|---:|---:|---:|
| Barnard’s star | 22 | 1.84 | 356 | 1.44 |
| GJ 411 | 30 | 1.17 | 252 | 1.45 |
| GJ 3929 | 21 | 9.31 | 39 | 1.92 |

The [published conjunction controls](neid4/adapter/published.csv) recover GJ 411 b for all three published ephemerides, with the same velocity sign across instruments. Their joint directional scores are 6.57–6.81 and their NEID-only scores are 3.43–3.54. For the Hurt epoch the fitted signed amplitude is 1.16 ± 0.17 m/s, with −6.81 for the reversed phase. The GJ 3929 b transiting clock gives a positive combined projection of 2.54. GJ 3929 c gives 3.23 ± 0.95 m/s, yet its joint Q of 3.405 misses the 3.5 minimum and its NEID signed score is −0.41. The control requirement fails. The strict signal-to-noise cut removes every NEID GJ 3929 product. Barnard b has joint directional z = 0.68 in the [original phase model](neid4/adapter/controls.csv). These tests do not support automatic acceptance of any discovery clock.

| Policy | Star | Best eligible period (d) | Q | Correlated-noise peak (d) | Q under correlated noise | Largest adjusted null p |
|---|---|---:|---:|---:|---:|---:|
| Strict | Barnard’s star | 16.3595 | 4.265 | 15.2679 | 3.707 | 1.00 |
| Strict | GJ 411 | 26.8638 | 3.317 | 26.8810 | 2.643 | 1.00 |
| Additional window check | Barnard’s star | 13.5470 | 3.489 | 16.3660 | 4.000 | 1.00 |
| Additional window check | GJ 411 | 36.3359 | 2.263 | 40.6203 | 2.352 | 1.00 |

The two [strict maxima](neid4/adapter/screen.csv) and two [additional maxima](neid4/adapter/window_screen.csv) fail even if the control issue is set aside. For Barnard’s strongest feature, the [weekly null](neid4/adapter/calibration.csv) gives unadjusted p = 0.673 over 4,095 simulations. Projecting that VIS fit into NEID gives signed z = 0.83, which is a discovery-only [consistency check](neid4/adapter/transfer.csv). No new independent test was warranted. All 68 reserved Barnard exposures and 70 reserved GJ 411 exposures remain closed, as do GJ 3378 and earlier reserves. These results do not rule out rocky planets.

## Reproduction

From this directory run `python -B nd_replay.py --verify` and `python -B nd_replay.py --local` with NumPy, SciPy and the scientific Python dependencies listed in the source imports. No archive login is needed. The checker blocks network access and verifies the entire local manifest, including prior locks and exposure selectors, before reconstructing the timing, power, software controls, null simulations, two primary screens and post-retrieval diagnostic. Numerical results allow small floating point differences across platforms. Input identities and archived bytes require exact agreement. This release includes the disjoint discovery extraction and control measurements only. The historical network commands describe acquisition and should not be run during local replay.
