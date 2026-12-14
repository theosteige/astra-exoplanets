# Kepler-1792 host sensitivity before any verification observations

KIC 3967326, TIC 138805992, Gaia 2052211416440880384 and 2MASS J19392161+3905095 coincide within 0.09 arcsec. K02084.01 is the previously confirmed Kepler-1792 b at 4.19577 days. None of the results below establishes an outer planet.

The [NASA Exoplanet Archive overview](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-1792) foregrounds the same temperature, radius and mass as the Q1–Q8 KOI stellar column, data index 8. The radius is 1.12 ± 0.30 solar, the mass 0.99 ± 0.30 solar and the temperature 5029 ± 200 K. Latham's column also gives 1.119 solar radii. The later DR25 stellar estimates are 1.005 solar radii, 0.878 solar masses and 5229 K. The TIC8 entries are 0.746776 solar radii, 0.825 solar masses and 4985 K. Transit-fit densities in the NASA tables include 2.46 and 3.70 g/cm³. These do not represent independent stellar-model mass and radius pairs. The site response hash is supplied in stellar/nea.html.meta.json.

The [DR3 cross-match](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/696/A243) gives a corrected parallax of 1.7068 ± 0.0219 mas, about 586 pc by inversion, extinction A0 of 0.1735 mag, intrinsic absolute G magnitude 6.175 and a 0.994 dwarf probability. The [Gaia archive](https://gea.esac.esa.int/archive/) DR4 source has 1.6401 ± 0.0137 mas, about 610 pc, RUWE 0.983 and a solar-like variability flag. The XP GSP-Phot model has a fitted distance 593.66 pc, G-band extinction 0.1977 mag, temperature 4940 K and radius 0.744 solar. A0 and G-band extinction have different definitions. An extrapolation at fixed distance and bolometric correction from that model to the old Q1–Q8 luminosity would require about 0.97 mag additional extinction. Differences in bolometric correction, source blending and catalog systematics limit this approximation. The survey inputs and these supplemental queries have recorded hashes and query strings. Catalog fits share data.

The independent calculation in inner_density.py uses only the 126 known-b events with adequate discovery coverage, Q4,5,8,11,12,13,15. In each event it fits a local quadratic using points outside ±0.09 d, then combines residual depths in one-minute phase bins with inverse local scatter weights. It fits a circular, quadratic limb-darkened small opaque disc with a straight-edge approximation at the stellar limb and 15 substeps per 29.4-minute exposure. It marginalizes over depth, an epoch shift of up to 12 minutes, a uniform impact parameter and a log-uniform density prior. Nominal PDC density is 2.72 g/cm³ with central 68% interval 1.14–3.75. SAP gives 2.78 with interval 1.13–3.84. The profile Δχ² for the low-density legacy model remains below 1.25 under both limb-darkening choices, with or without likelihood tempering. The data allow a grazing chord and do not precisely establish the density. Eccentricity, timing scatter, residual activity and dilution add uncertainty.

For the exploratory clock mean P = 117.76649 d, depth 484 ppm, the [optimistic HZ polynomial](https://doi.org/10.1088/2041-8205/787/2/L29) gives the following conditional ratios. A value above one is hotter than Recent Venus.

| Stellar prescription | Inner period (days) | Relative to Recent Venus | Approximate radius (Earth) |
|---|---:|---:|---:|
| Berger | 111.57 | 0.931 | 1.72 |
| Gaia GSP-Phot | 114.39 | 0.962 | 1.79 |
| Gaia FLAME | 111.83 | 0.933 | 1.78 |
| TIC8 | 116.01 | 0.980 | 1.79 |
| DR25 | 198.95 | 2.012 | 2.41 |
| Q1–8 | 199.08 | 2.014 | 2.69 |

At fixed FLAME mass and GSP temperature the boundary is 0.315 solar luminosities. FLAME's interval of 0.275–0.327 spans this boundary. Its upper luminosity would put the signal at 1.038 times Recent Venus. Holding the model bolometric flux and mass fixed and replacing the GSP distance with inverse DR4 parallax gives 1.015. These are one-parameter sensitivity calculations. The nominal radii in the table neglect limb darkening, dilution and impact parameter. The alternative period of 58.88 d is too hot throughout. Further constraints would be needed even after recurrence. Other Gaia sources at 4.26, 5.48, 8.79 and 9.20 arcsec from the star make an unresolved eclipse plausible.
