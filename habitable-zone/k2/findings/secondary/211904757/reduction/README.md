# EPIC 211904757 photometric reliability

## Scope and timing

The [registered C16 outcome](../c16/outcome.md) remains fixed. This supplement asks how much the reduction and flagged cadences affect the apparent 26.6715-day event depth and odd/even test. Its three K2 campaigns had already been examined. Neither new exposures nor an additional independent test enter this analysis. The [experiment plan](DESIGN.md), [choice](CHOICE.md) and [control lock](CONTROL_LOCK.json) document the prescription. The control lock was confirmed externally at 02:12:01 UTC on 14 December 2026 before exporting candidate measurements under this prescription. Previously observed fluxes and the original clock were already known.

The primary retrospective estimate is **960 ± 85 ppm** at fixed shape. Excluding both flagged events gives **973 ± 96 ppm**. Similar depths at the two parities leave equal-depth eclipses at twice the period plausible. Measurements under the different reductions use the same photons. Their likelihoods must never be multiplied.

## What was measured

[Archive inventory](archive_inventory.json) lists the mission program IDs, MAST results and POLAR catalog checks. Only long-cadence programs appeared for this target. Additional C5 products K2SC v2 and [POLAR](https://archive.stsci.edu/prepds/polar/) were identified from metadata and remain unused. The two POLAR candidate lists contained no matching EPIC. The available K2phot light curves are described in the [ExoFOP attachment log](../exofop/attachments.csv).

The [control code](../../../../cadence_211904757.py) compares EVEREST FCOR, K2SFF, PDCSAP and K2phot (C5 and C16) with two custom approaches. Both custom fits predict log aperture counts with a robust ridge regression using up to 13 days of data. They omit ±0.36 day around each prediction window. They also mask ±0.40 day around all eight original candidate times and the older C5 dip. ROLL uses cubic time and position terms and time-position cross terms. PLD additionally uses normalized pixel series and quadratic products of their three leading principal components. Suffix m denotes the mission aperture and w the union with valid pixels inside 2.7 pixels of the target. These sums cover 6/7/6 and 22/24/24 pixels for C5/C16/C18. These are internal tests of sensitivity to aperture and systematics.

A [fixed timing template](../joint/summary.csv) uses epoch 2308.504583 BKJD, period 26.67152436 d, total duration 0.062358 d and ingress fraction 0.20648 per side, integrated over a long cadence. BKJD here means BJD TDB minus 2454833. All signs use the same bit mask `1130799 | 2048` and finite-data rules. Consult the [K2 Archive Manual](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/KSCI-19116-002.pdf#page=37) and [quality flag definitions](https://lightkurve.github.io/lightkurve/_modules/lightkurve/utils.html). A line is fit over ±0.248 d with ±0.057 d protected and symmetric 5-scale clipping on the wings only. The robust scale has a 120 ppm floor.

Nominal control centers are spaced by 0.56 d with jitter of at most 0.017 d and exclude ±0.8 d around protected times. Alternating four-day blocks calibrate and test the empirical errors. Additional windows reproduce the timing of a reset or impulsive flag relative to the first two predicted events. Many of those windows overlap. Pixel regressions can share training data across blocks. These counts describe conditional performance on the observed K2 series.

## Control results

The [window-level file](window_controls.csv.gz) and [performance summary](window_performance.csv) distinguish nominal training, nominal evaluation and flag-matched controls. Here the scale is 1.4826 times the median absolute deviation about the median. Q95 denotes the 95th percentile of absolute fitted depth. The entries use equal weights within each campaign.

| Reduction | Evaluation windows | Scale (ppm) | Q95 (ppm) |
|---|---:|---:|---:|
| FCOR | 160 | 225 | 423 |
| K2SFF | 155 | 261 | 483 |
| PLD wide | 160 | 321 | 660 |
| PLD mission | 160 | 325 | 946 |
| ROLL mission | 160 | 369 | 936 |
| ROLL wide | 160 | 393 | 932 |
| PDCSAP | 160 | 490 | 1571 |
| K2phot | 115 | 582 | 1363 |

FCOR had one nominal evaluation depth above +3σ and none below −3σ. Injecting signed 1,000 ppm profiles **after** reduction yielded 145/160 dimmings and 137/160 brightenings beyond the matching 3σ thresholds. The conditional depth statistic is linear, with numerical verification on a subset. This experiment cannot detect attenuation upstream in the archive reduction. The evaluation mean was +43.5 ± 17.8 ppm with 94/160 positive. Training yielded +1.6 ± 25.5 ppm and reset-matched windows +17.0 ± 32.9 ppm. The quoted mean errors assume independent windows. A +44 ppm depth bias is a useful stress case.

Reset-distance weighting changed the FCOR scale to 224.6 ppm and Q95 to 419.6 ppm. A retrospective [seven-series mixture](mixture_controls.csv) reduced the scale from 220 to 202 ppm on 155 common evaluation windows. Several coefficients were negative and the archive transfer functions are uncertain. The [locked choice](CHOICE.md) retains FCOR with equal weights in each campaign.

## Flagged events and parity

At cycle 0, quality 1081376 removes an exposure 0.15 h from mid-event. Only two measurements exceed 20% profile height. The event gives 682 ± 316 ppm. Seven of 441 reset-matched windows, including 2/169 in C5, have an equally positive or larger standardized depth. Sixteen of 441 are at least as extreme in either direction. The event has little independent weight. At cycle 1 a flagged impulsive excursion occurs about 1.92 h after the center. Depth is 1033 ± 233 ppm or 1024 ± 234 ppm after removing adjacent samples. No equally positive impulse analog appears, but only 13 controls were available, three in C5. [Flag analogs](event_analogs.csv) provide descriptive ranks only. They cannot establish either event's astrophysical probability.

| FCOR subset | Depth (ppm) | Even minus odd (σ) | 95% lower depth ratio |
|---|---:|---:|---:|
| All eight | 960 ± 85 | 1.03 | 0.542 |
| Drop cycle 0 | 981 ± 89 | 1.27 | 0.517 |
| Drop cycles 0 and 1 | 973 ± 96 | 1.58 | 0.383 |

The lower bound on weaker/stronger depth profiles a common shape and either parity at Δχ² = 3.841. It assumes independent event errors. K2SFF, PDCSAP and wide PLD yield parity contrasts of 2.32, 0.28 and 0.48σ. See the [individual fits](event_depths.csv) and [stress results](event_stress.csv). Alternating-depth tests constrain only part of the eclipsing-binary parameter space.

## Likelihood and replay

Training wing residuals are corrected for leverage. Errors are scaled by the maximum of unity, robust standardized-depth dispersion and the 68.27th percentile of absolute standardized depth. Explicit local line uncertainty has already been used in that calibration. [Noise model](noise_model.csv) gives factors 1.158/1.104/1.222 and per-exposure errors 307.969/303.153/330.905 ppm. The inflation accounts for residual underdispersion. It does not add a second line-fit covariance.

Use **one** of these equivalent likelihoods for the fixed template.

1. Fit [all 182 retained samples](FCOR_cadences.csv) in `raw_ppm` with `error_ppm` and an independent intercept and slope in `xline = dt_d / 0.248` per event. Positive depth subtracts the supplied profile. Use this form when allowing the signal to extend into the wings.
2. Fit only the 44 protected rows with `wing = 0` in `residual_ppm`. Index the [244 covariance entries](FCOR_covariance.csv) by campaign, cycle and ordered cadence pair. Each block is diagonal measurement variance plus X Cov(line coefficients) Xᵀ from the wings. Do not refit the same baseline. Units are ppm².

From the K2 package root, run `python run_211_diagnostics.py` to verify digests, matrix positivity and the two depth calculations to 0.00001 ppm. On a fresh machine, first run the [main K2 workflow](../../../../run_211904757.py) with `--reproduce` in a working copy to populate the cache. Then run `python run_211_diagnostics.py --fetch-k2phot --reproduce`. That optional fetch is restricted to the two documented K2phot CSVs and requires their original SHA-256 digests. With the cache populated, `python run_211_diagnostics.py --reproduce` recalculates the calibration and both supplements offline in temporary directories. The [software and output manifest](../diagnostics_sha256.json) preserves the original files. The [older single-event study](../old_dip/README.md) uses the same calibrations and carries separate selection caveats.
