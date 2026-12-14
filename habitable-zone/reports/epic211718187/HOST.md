# Two orbital periods for EPIC 211718187

The four discovery dips are compatible with a 43.877733 day orbit and an orbit of exactly half that duration. Only the long period puts the nominal planet comfortably inside a habitable zone. This screening calculation was prepared before examining Campaign 16. No period assignment or validation follows from the irradiation estimate.

| Period in days | Orbital radius in au | Irradiation relative to Earth | Conservative zone | Optimistic zone |
| ---: | ---: | ---: | ---: | ---: |
| 43.877733 | 0.1769 | 0.602 (0.580–0.626) | 100,000 of 100,000 | 100,000 of 100,000 |
| 21.938867 | 0.1114 | 1.517 (1.460–1.577) | 0 of 100,000 | 32,551 of 100,000 |

The intervals show model percentiles 16 to 84. The frequencies describe the supplied stellar and extinction model, conditional on the central star and a circular orbit. They give no probability for either period. A planet, a correct stellar association and any actual habitability remain unestablished.

## Inputs and scope

The [field extracts and provenance](../../provenance/fields/epic211718187/) give Gaia source 610656186698542336, TIC 437043712 and 2MASS J08565583+1609374. The star has a Gaia DR4 parallax of 6.275 ± 0.036 mas, an archive tentative bias of −0.067 mas, J = 13.200 ± 0.021, Kₛ = 12.348 ± 0.023 and r = 16.471. Use the bias-corrected parallax with an additional 0.035 mas in quadrature. Use an r uncertainty floor of 0.04 mag and bracket extinction uniformly between zero and the mean full dust column, Aᵥ = 0.077 mag. Stellar mass and radius follow the [Mann mass relation](https://doi.org/10.3847/1538-4357/aaf3bc) and [Mann radius and bolometric corrections](https://arxiv.org/abs/1501.01635) with 2.2%, 2.9%, 0.030 mag in J and 0.045 mag in K model scatter. Draw common input magnitudes and parallax across outputs. The approximation treats additional calibration errors independently. Both corrections use the same color.

For the J correction the median parameters are 0.384 solar masses, 0.393 solar radii, 0.01884 solar luminosity and 3412 K. The [Kopparapu et al. 2014](https://arxiv.org/abs/1404.5292) 1 Earth-mass runaway to maximum greenhouse interval spans 31.68–86.30 days. Recent Venus to early Mars spans 22.22–93.49 days. The short-period optimistic fraction ranges from 13.5% to 43.8% across raw parallax, dust, and alternate bolometric correction choices. None of those cases moves the short period into the conservative interval.

The central depth proxy of 1396 ppm with a lower error of 210 ppm and an upper error of 227 ppm gives 1.60 Earth radii (1.47–1.74) if the depth is directly equal to area ratio. Limb darkening, impact parameter, cadence integration, blending and the true light source require a separate fit. The proxy alone cannot establish size or composition. The prior inner 5.516 day signal is distinct.

Rerun `python src/epic211718187_stellar.py` from the project directory to verify the extracts and regenerate [the full sensitivity table](host_forecast.csv). The calculation uses no time series.

