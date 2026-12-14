# A single-pixel stress test of the C16 image

This follow-up uses the same K2 exposures and the [exploratory three-dip fit](../README.md). The anomaly was identified during inspection. This exercise measures its effects on source localization. The original photometric posterior, registered tests and raw data remain unchanged.

## Does the anomaly exist in the detector input?

At cadence 156263 the [pixel at stamp column 3, row 4](pixel_3_4.csv) has a positive residual of 55.50 electrons per second before restoring the fitted dimming. Indices start at zero. Quality is zero, the pixel lies outside the mission aperture and its cosmic-ray field is missing. Its physical cause is undetermined.

The [comparison of 41 pixels](spike_input.csv) subtracts the mean of the immediately preceding and following exposures from each sample. The anomalous pixel has a raw excess of 768 counts. The C16 target-pixel-file header gives 112.82 electrons per count, 270 frames and 6.01980290327 s integration per frame. Multiplication by gain and division by total photon integration time predicts an excess of 53.31 electrons per second. The actual calibrated flux contrast is 54.10, with an additional 0.12 in estimated sky. On 1,113 quality-zero off-event triplets in this pixel with at least 3 electrons per second predicted contrast in absolute value, the median ratio of calibrated flux plus sky contrast to predicted contrast is 1.014. The spike is already present in the raw stream.

## Single-cell versus whole-cadence omission

Each pixel gets its own temporal contrast. The weights project out a constant and linear trend and have unit response to the integrated profile on retained times. If a sample is dropped for pixel a, its weight is zero there and the other weights for a are recalculated. For spatial residual covariance C and pixel weights w, the difference-image covariance between a and b is C[a,b] times the inner product of w[a] and w[b]. This approximation assumes temporally independent noise after the local regression. Reference images are recalculated with the new contrasts. We use the same official PRF, pointing and empirical target template as the [main image tests](localization.csv).

| Omission | C16 offset (arcsec) | C16 Δχ² from target | Joint offset (arcsec) | Joint Δχ² |
|---|---:|---:|---:|---:|
| None | 5.033 | 59.05 | 0.617 | 1.91 |
| Only this pixel at 156263 | 1.402 | 5.21 | 0.768 | 2.91 |
| Entire exposure | 1.346 | 4.89 | 1.118 | 6.17 |
| Downweight this difference-image pixel throughout C16 | 1.368 | 5.26 | 0.897 | 3.07 |

The single-cell fit retains the other 40 pixels of the same exposure. C16 moves from (−1.56, +4.79) to (+0.47, −1.32) arcsec east and north. Its target-template depth estimate increases from 892 to 1164 ppm. The joint result moves to (+0.66, +0.39) arcsec and 1350 ppm. Δχ² compares the best location with the target within the nonlinear PRF grid model. The model's formal errors underestimate some of the empirical tails.

The [sensitivity suite](pixel_omissions.csv) also considers sign-symmetric outlier rules applied uniformly to all three events. Each pixel's residual after fitting its own intercept, slope and signed profile coefficient is standardized by its off-event scatter and corrected for leverage. Thresholds of 8, 12 and 16 select exactly the same one cell at +25.37 standard deviations. Thresholds of 5 and 6 omit six and three cells, respectively. The [rejection ledger](pixel_rejections.csv) includes every omission. All thresholds were examined after seeing the anomalous data.

## Reproducing the effect with signed injections

The [simulation table](spike_controls.csv) uses 96 previously analyzed C16 windows, excluding the real event from their inputs. Each simulated source scales the template at the measured pointing by ±1306.49 ppm with the same integrated profile. An artificial positive residual of 55.5 electrons per second is added at the closest available mid-event cadence on the same detector pixel, independent of signal sign. The analysis repeats with no added spike, a known masked spike and a uniform symmetric 8σ rejection rule. These injections test image localization after detrending. They cannot calibrate signal loss in the public light-curve reductions.

| Dimming simulation | Median depth (ppm) | Median offset (arcsec) | At least 5 arcsec | Δχ² at least 59 |
|---|---:|---:|---:|---:|
| Clean | 1311 | 1.60 | 7/96 | 4/96 |
| Added spike, retained | 1014 | 4.68 | 39/96 | 37/96 |
| Added spike, known omission | 1303 | 1.64 | 8/96 | 4/96 |
| Added spike, 8σ rule | 1269 | 1.64 | 6/96 | 4/96 |

The [summary](spike_summary.csv) also includes brightenings. The same spike increases their median recovered magnitude from 1302 to 1599 ppm. The symmetric threshold flags the injected cell in 87/96 windows for each sign and occasionally masks unrelated cells. Both directions show sensitivity to a positive single-pixel error. The large nonlinear C16 offset therefore has a plausible instrumental explanation. Removing it cannot establish the host uniquely or prove that the remaining dips are planetary.

Use `python run_spike_controls.py` from the K2 package root to verify the [supplement digests](spike_sha256.json) and earlier lock. With the [original local cache](../../reduction/README.md#likelihood-and-replay), append `--reproduce` to reconstruct all six tables offline in a temporary directory.
