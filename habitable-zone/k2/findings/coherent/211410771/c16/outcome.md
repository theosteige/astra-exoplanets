# EPIC 211410771 failed the Campaign 16 recovery test

The C5+C18 search suggested a 35.215 d clock. After the [release](release.txt), the frozen analysis produced the [first verdict](verdict.json) at 03:47:51.544032 UTC on 14 December 2026. Its SHA-256 is `c26cf79c57214e89aa3972aec647e7cb1119e470f8fcd25ae5705a7518655df2`. The offline replay reproduced this digest.

| Reduction | Predicted signal score | Measured phase score | Phase rank fraction | Depth in ppm | Sensitive events |
|---|---:|---:|---:|---:|---:|
| FCOR | 3.76 | −0.115 | 0.545 | −17 ± 110 | 2 |
| K2SFF | 2.51 | −0.371 | 0.630 | −50 ± 156 | 2 |
| PDC | 1.46 | −1.181 | 0.876 | −677 ± 563 | 0 |

Positive depth denotes dimming. The phase scores use the off-phase median and spread. The two predicted events were covered, with local FCOR linear-baseline scores of 0.78 and −0.26. The registered log predictive density ratios of a dimming versus flat flux were −2.11 for FCOR and −1.64 for K2SFF. Neither reduction supports the predicted dips. These reductions share exposures, so the ratios should be interpreted separately. The result does not exclude all planets around the star. No timing search, external observations, or change of detection threshold was used to rescue this clock.
