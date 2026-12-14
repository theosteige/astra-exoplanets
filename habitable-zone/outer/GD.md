# Why the GJ 687 feature was not followed up

The six-star survey rejected a 67.105210079 d template, BTJD 1782.394341158 and 1.8 hours wide, on GJ 687. This diagnostic was requested after selection. It cannot promote the period, establish a new planet or count as an independent recovery. It uses only the same discovery sectors and three subsets of velocities already processed in earlier searches. The other TESS sectors, held-out spectra and all APF measurements remain sealed.

## Photometry

The [coverage ledger](g687/coverage.csv) records nine fitted events out of 19 cycles between the discovery endpoints. At the selected phase, a constant-depth weighted scatter test gives Q = 43.29 for eight degrees of freedom in locally detrended PDCSAP. The nominal tail is 7.8 × 10⁻⁷ under independent Gaussian errors. The same test in SAP gives Q = 18.19. These descriptive checks ignore data selection and red noise.

The early five events give local PDCSAP z = 6.85 and SAP z = 1.23. The late four give 4.26 and 4.33. The early and late combined depths are compatible, but individual events are uneven. Sector 25 has the strongest PDCSAP depth (435 ± 61 ppm) and an opposite SAP sign (−187 ± 122 ppm). The channels share photons. The [sky and centroid regression](g687/stability.csv) reduces the total PDCSAP score to 5.34. Omitting both sectors 25 and 47 leaves seven events and scores of 3.59 in PDCSAP and 2.59 in SAP. This omitted-event comparison is deliberately post hoc. A separate selection of five sky-quiet events at |z| < 3 retains z = 5.43 and 4.12 under the same regression. Thus sky alone does not explain all of the excursion.

At [offsets](g687/offsets.csv) between −30 and +30 hours in half-hour steps, all four channels or reductions peak at the original center. Offsets of at least three hours have absolute z ≤ 3.14. This is a center picked by the search. Neither the offset scan nor the [short-period aliases](g687/divisors.csv) are validation. The half-period adds six observed events at PDCSAP z = 1.35 and SAP z = 0.52. The additional events at one third, quarter and fifth of the period all have |z| < 1.7.

## Rotation and spent velocities

[Burt et al. (2014)](https://doi.org/10.1088/0004-637X/789/2/114) describe roughly 60-day rotation. [Fouqué et al. (2023)](https://doi.org/10.1051/0004-6361/202345839) obtained 56.5 ± 0.9 d for Gl 687 in their comparison table using circular polarization. Its minus-one-cycle-per-year frequency corresponds to 66.8393 d. Interpreting the selected 67.1052 d period as that alias gives rotation at 56.6899 d, a difference of just 0.21 of the quoted uncertainty. This is relevant to an RV sinusoid. It does not predict a narrow transit shape.

The [previous-use ledger](g687/scope.json) cites the earlier prong F first-epoch CLS selection (73 Keck exposures, labels k and j, BJD < 2454548.45), CARMENES DR1 J17364+683 (41 exposures) and the earlier SPIRou positive control (432 cached headers, 420 exposures after processing). No URLs are queried. The earlier nightly counts and time spans reproduce. Catalog BJD values are used as published. Analyses fit a separate constant per instrument or Keck configuration, a linear trend and free sine and cosine coefficients at the known 38.142 and 727.562 d periods. The target circular reflex signal uses −sin(2π(t−epoch)/P), positive for receding stellar motion after the negative half-cycle. The uncertainties are the maxima of scaled white, leverage-corrected sandwich and four shifted 28-day cluster estimates using robust excess scatter. They are model-dependent sensitivity diagnostics.

| Instrument | Nights | Known b amplitude, m/s | Fixed 67.105 d amplitude, m/s | z | z with 56.5 d terms |
|---|---:|---:|---:|---:|---:|
| Keck, first epoch | 63 | 5.09 | −0.35 ± 0.78 | −0.45 | 0.42 |
| CARMENES | 40 | 6.98 | 0.54 ± 0.78 | 0.69 | 0.61 |
| SPIRou | 205 | 6.43 | 0.62 ± 0.66 | 0.93 | 1.09 |

The descriptive inverse-variance average is 0.31 ± 0.42 m/s. The [full sensitivity table](g687/velocities.csv) includes sign reversal, quadrature, halves, alternate periods, the known b harmonic, rotation, its exact alias and activity or telemetry terms. Adding four SPIRou nuisance channels increases the score to 2.50, or 1.44 ± 0.58 m/s. For an edge-on circular orbit and 0.40 solar masses, 1 Earth mass gives approximately 0.29 m/s. Taking this largest selected amplitude literally would imply about 5 Earth masses at the nominal 0.60 Earth radius. The isolated, highly model-dependent value is unsuitable for a mass inference. Timing uncertainty and eccentricity can also weaken fixed-phase tests. No instrument establishes the required independent mass detection.

## Reproduction

Overlay this supplement in the verified XG directory. The compact nightly table comes only from earlier released measurements. Run the standalone velocity replay below. The second command additionally requires the 22 original discovery arrays from the XG cache. The first diagnostic run exposed a missing event-count argument in the auxiliary call. The supplied wrapper provides the event count without changing any input selection, score or threshold.

```sh
python -B gd_score.py
python -B gd_compat.py
```

In the original project, with HIST set to the earlier read-only cache root and the sibling RV studies present, `python -B gd_extract.py --extract` also verifies the exact nightly projection. No use of sealed data is necessary. The derived summaries and scripts are tracked by the supplement manifest.
