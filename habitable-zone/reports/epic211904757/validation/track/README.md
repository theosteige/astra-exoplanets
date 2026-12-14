# Is the dimming on an unresolved cool star?

**Host assignment remains sensitive to the assumed planet sizes and to the astrometric response.** These tests replace only the odds of a planet transiting a 0.060–0.100 solar-mass secondary. All other terms come from the preceding integrated TRICERATOPS calculation. Read the [direct package tests](../INTERPRETATION.md) alongside these conditional results. None provides an independent observation or a mass detection.

## What the eight K2 images add

The [location experiment](../../../../loc211/REPORT.md) tested its pixel response on separate out-of-transit injections. The fitted missing light is 0.14 arcsec from the target. A 95% localization radius of 1.31 arcsec still permits an unresolved second star. Each trial orbit here is propagated to all eight event times. We refit the common dimming amplitude from the eight spatial kernels and use the calibrated geometry-only likelihood relative to a transit on the primary. We also test free campaign amplitudes, a broader error scale and a fixed primary photocenter. If any event falls outside the calibrated square of ±3 arcsec, the trajectory receives no spatial penalty. The K2 depth and location estimates use the same exposures. Conditioning on the fitted amplitude limits reuse of the depth, but residual covariance remains possible. The omission tests show its leverage.

The [Gaia residuals](../../../../astrom211/results/target_transits.csv) constrain the same orbit after fitting six nuisance parameters at the 47 observed scan angles. The forward model allows a gradual loss of the companion's contribution to the optical photocenter as it leaves the window. Two limiting treatments assign all the light to the primary or keep the full unresolved photocenter. Each treatment uses the corresponding absorbed orbit in predicting the infrared offset. The position transfer matrix reproduces exactly a linear track, including its parallax projection. The astrometric response near partial resolution has model uncertainty.

The K-band observation contributes once. From 0.15 through 0.70 arcsec and within the injection range of 2 through 5.5 magnitudes we use the [signed centroid displacement](../../../../irpos211/REPORT.md) with the primary quadratic plate, its measured covariance and a finite-sample predictive distribution. Starting at 0.75 arcsec we use the [signed companion-flux response](../../../../wfcam211/REPORT.md) or a missed-detection alternative. Neither contributes in the gap. Beyond 2 arcsec the previous UKIRT contrast treatment allows 10% missed detections. The older CFHT i image is evaluated at its actual epoch. Sources projected outside 15 arcsec at CFHT are outside this population calculation. Small changes in absolute K-band magnitude, composition and age can move orbits between the measured regimes.

## Independent numerical checks

The [first comparison](conditional.csv.gz) keeps the same 20 banks of 16,384 orbits used in the [focal-plane audit](../focal/README.md). It verifies both previous perspectives before substituting individual K2 and UKIRT positions. Sparse surviving draws for some mass ranges motivated a higher-density test.

The [larger ensemble](ensemble/scores.csv.gz) uses 12 independent scrambled Sobol sets of 131,072 orbits for each of five luminosity prescriptions. Prescriptions share coordinates for paired comparisons. This calculation omits both Gaia image-shape vetoes. It keeps Gaia positions and the static spectrophotometric likelihood in the reference case. It reproduces the three corresponding smaller-bank omissions in all 40 mass intervals. The 12 photometric scrambles and 12 orbit scrambles are crossed. Reported integration errors concern only those sampled terms, separately, in units of secondary-host odds. They do not quantify population or calibration uncertainty.

| Five-billion-year model | Conditional FPP | Conditional FPP with flat planet-radius prior |
|---|---:|---:|
| EVEREST FCOR | 0.100% | 0.742% |
| Independent Horne pixels | 0.139% | 1.389% |
| K2SFF | 0.149% | — |
| PDC | 0.300% | — |

For the flat Horne stress test the low-mass odds are 0.00720 relative to a target planet. The estimated orbit integration error is 0.000055. About 58% of that term comes from radii of at least 12 Earth radii. The corresponding FPP without any low-mass term is 0.689%. Omitting K2 spatial information shifts the full conditional FPP to 1.993%, omitting UKIRT to 1.781%, and omitting Gaia positional information to 9.54%. The broadening and best-sign stress treatment gives 4.25%. These estimates use different treatments of the same physical signal.

With the package's standard radius prior, the largest reference value across the five luminosity models and nonflat reductions is 0.334%. The warmest, brightest alternative and flat Horne prior reach 3.295%. The [population alternatives](../../../../rates211/REPORT.md) reduce the largest reference value to 0.802% for the wide envelope including brown dwarfs, rising to 1.540% in the relaxed case. The population of large cold bodies around ultracool dwarfs is poorly measured. No assumption about that population by itself establishes validation.

## Replay

From the habitable-zone directory in the science environment, run the following in order.

```sh
python -B src/epic211_track_bank.py
python -B src/epic211_track.py
python -B src/epic211_track_scores.py
python -B src/epic211_track_ensemble.py
```

The first check verifies the frozen kernels against the 3,721 individual reference points and 500 independent sub-grid evaluations. An optional `--build --workspace PATH` regenerates them using the input hierarchy described in [the localization receipts](../../../../loc211/INPUT_SHA256.txt). The remaining programs check existing serialized results and refuse to silently replace them. To check the larger ensemble against the original 120 rates without repeating the full simulation, add `--mode verify` to the last command. The name `no_images` drops the CFHT and Gaia image masks while retaining the single K-band observable. The name `no_gaia_images` also keeps CFHT. The `al_gap` stress omits the optical astrometric penalty between 0.04 and 1 arcsec at the infrared epoch.
