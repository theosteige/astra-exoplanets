# ESO infrared velocity search

**No new planet and no independent recovery test.** The three science targets failed both the registered significance test and the mass screen. Large line-profile and velocity scatter also invalidates strong mass inferences. All 254 test products and all 275 complementary SPIRou observations remain closed.

## Observations and checks

The [static and timing protocol](NR_TIME.md) and 160 dependencies were verified on the private remote at `7a48be6f6543f3cada8f456014e631abd6f09180`, 05:20:10 UTC on 14 December 2026. The first historical product check encountered nested dictionaries in the southern study's list. The reviewed [format adapter](nr_adapter.py) extracts only the authorized product identifier from those records. The [discovery allocation](nirps/allocation.json), including this adapter and 194 input files, was verified at `698546651e2a098db0ae5b1ce28254e763c26b31` at 05:26:44 UTC. The [analysis protocol](NR_PLAN.md) excludes any new product, replacement exposure, additional measurement field or reserved arm.

The [retrieval log](nirps/acquisition.csv.gz) accounts for the exact 614 authorized ESO identifiers. Bounded read requests returned 209,203,200 bytes from 05:30:48 through 05:42:43 UTC. The uncompressed header projection SHA-256 is `38c7838837fc3fda63dae136425060b7e1942eec54216f6d9af940a7de9c92ab`. All product identifiers matched. Time estimates for NIRPS were within one second of reported BJD. HARPS differences reached 334 seconds on longer exposures. No HARPS measurements entered the search.

* The [147 HARPS primary headers](nirps/pipelines.csv) supplied no usable velocity in the designated CCF fields. This prevents an optical comparison. The result applies to the authorized S1D header fields only.
* All 467 NIRPS products were HE-mode S1D_FINAL_A, with 3.2.6 reductions of 2023–24 observations. They predate the interval of the [ESO precision warning](https://archive.eso.org/cms/eso-archive-news/issue-on-reduced-nirps-data.html). Truncated-wave solutions and 2025 observations were excluded at selection. These filters do not guarantee useful precision.
* Archive, reduction, mode, quality, name, location and timestamp checks were applied before forming instrument-night means. Two NIRPS formal errors exceeded 100 m/s and a symmetric wide velocity filter rejected seven more exposures. Of 458 retained exposures, 200 cover 98 science star-nights and 258 cover 104 control star-nights. Each sight line was fitted separately. All observatory visits from a given run had the same [role across targets](nirps/groups.csv).

## Discovery results

Reported scatter is the median absolute deviation scaled by 1.4826, in m/s. Formal errors are median nightly errors with floors and within-night scatter. The amplitude and period columns give the largest in-band sinusoid. The adjusted probability is from weekly sign blocks, 8,191 draws maximizing over all trial frequencies and multiplying by three targets.

| Star | Nights | Scatter | Formal error | Trial frequencies | Period, days | Amplitude, m/s | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GJ 3379 | 32 | 97.2 | 4.49 | 524 | 27.685 | 167 | 1.000 |
| GJ 9066 / TZ Ari | 30 | 54.0 | 4.52 | 875 | 27.772 | 68 | 0.234 |
| LP 938-71 / LHS 132 | 36 | 720 | 34.4 | 2634 | 6.393 | 927 | 1.000 |

The [peak fits](nirps/peaks.csv.gz) would imply projected masses of roughly 299, 91 and 546 Earth masses under a literal circular interpretation. Those values illustrate the mismatch to the required mass range. The two similar periods near 27.7 days in different targets are a warning about the sampling and noise. TZ Ari has only 11 weekly groups. Its [adjusted probability](nirps/null.csv.gz) rose from 0.0275 for independent night signs to 0.234 for weekly blocks and 0.647 for 28-day blocks. Its known long eccentric orbit and [rapid rotation](https://doi.org/10.1051/0004-6361/202142915) were incorporated, with [alternative nuisance fits](nirps/stress.csv.gz). The data do not identify the origin of the residuals. The inferred temperature of LHS 132 is close to the empirical lower limit of the stellar calibration.

Line profiles help explain the sensitivity problem. GJ 3379 has residual correlations of −0.82 with CCF width and +0.74 with bisector span. TOI-210's correlation with projected Earth velocity is +0.69. The [diagnostics](nirps/profile_corr.csv.gz) are descriptive. In a post-inspection [quality check](nirps/selection.csv.gz) requiring 1–25 km/s widths, contrast above 0 and at most 100 percent, and absolute bisector span within 5 km/s, large scatter persists. Restricting the two brighter science targets further to reported S/N at least 50 provides no substantial improvement. TOI-756 and LHS 132 hit the numerical jitter ceiling of about 1,097 m/s in the main simultaneous residual fit. The resulting amplitudes and nominal scores cannot validate orbital signals.

## Controls

Directed velocities use published epochs, with inverted templates returning equal and opposite scores. The [full control table](nirps/controls.csv.gz) includes the residual and calibration variants. The quoted errors describe fixed-period and fixed-phase projections under these imperfect noise models.

| Reference | Expected amplitude, m/s | Directed estimate, m/s | Signed score |
| --- | ---: | ---: | ---: |
| [TOI-210 b](https://doi.org/10.48550/arXiv.2609.35747) | 4.53 | −110 ± 82 | −1.35 |
| [TOI-756 b](https://ui.adsabs.harvard.edu/abs/2025A%26A...702A.138P/abstract) | 9.20 | 157 ± 447 | 0.35 |
| TOI-756 c | 273.3 | 3422 ± 686 | 4.99 |
| [GJ 9066 c](https://science.nasa.gov/exoplanet-catalog/gj-9066-c/) | 18.84 | 142 ± 44 | 3.24 |

Neither small-planet control was recovered. The two large signals have positive nominal scores and implausibly inflated amplitudes. TOI-756 has absolute first-to-last differences greater than three formal combined errors on 33 of 47 paired nights. The [injection trial](nirps/recovery.csv.gz) recovered zero of 216 signals within half an independent frequency interval, combining three stars, two masses, nine periods, two phases and both signs. The optimistic conditional median S/N for ten Earth masses reached only 0.61 on the best of these three stars. [Synthetic low-noise tests](nirps/synthetic.csv) on the assigned dates recovered all five imposed signals. The observations cannot support small-planet sensitivity claims or exclude habitable-zone planets. No candidate reached the stage of full public novelty review.

## Reproduction

Run `python -B nr_replay.py` inside this release to verify integrity. Add `--local` to reproduce the tables from the signed date records, static inputs and compressed primary-header projections with network accesses blocked. This requires Python with NumPy, SciPy, Astropy, Pandas, PyArrow and Requests. [The replay record](nirps/replay.log) lists the regenerated outputs. Original spectra are excluded. No further ESO product is requested by the reproduction script.
