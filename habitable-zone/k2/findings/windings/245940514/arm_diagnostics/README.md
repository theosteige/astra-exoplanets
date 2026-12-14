# Reliability of the EPIC 245940514 discovery events

These checks use only previously visible C12 arms and mission engineering metadata. The registration was already signed locally before this assessment. Neither the candidate forecast nor the recovery rule was changed. Every value below is exploratory.

## Apparent events near gaps

Scan each original arm in half-cadence steps, omitting points within half a day of the three selected centers. Score a mean predicted profile derived from the registered model with one eighth of its within-count draws, using 0.00005 d linear interpolation. Retain centers with at least three core points and 55% mean-profile area. Within each scoring method collapse nearby excursions by taking the strongest absolute score first and excluding other centers within 0.15 d of that maximum. The 4,773 retained positions are correlated, so counts below cannot be treated as independent statistics or used to assign planet probabilities.

| Core touches a gap | Trial centers | Robust scale, ordinary | Robust scale, penalized | Distinct fades and brightenings reaching four, penalized |
| --- | ---: | ---: | ---: | ---: |
| No | 2,959 | 0.989 | 0.988 | 2 and 6 |
| Yes | 1,814 | 1.136 | 1.062 | 2 and 2 |

The penalized scores for the selected events are 5.17, 1.67 and 4.42, falling to 5.03, 1.94 and 3.65 after removing all sampling-edge points with the noise model held fixed. The corresponding penalized depths are 3,872 ± 748, 2,081 ± 1,248, and 3,911 ± 886 ppm. The outer events agree, but a similar template can produce strong excursions elsewhere.

The strongest two off-peak losses in this scan occur near 2908.90185 and 2924.90127, with fitted depths 9,173 ± 727 and 7,190 ± 955 ppm. At the fourth cycle of that spacing, BKJD 2972.89951, the estimated depth is −69 ± 663 ppm. This comparison uses the exact selected centers. It does not rule out timing shifts or other aliases. The pair illustrates how unrelated events can appear coherent in a short and noisy light curve.

## Spacecraft operations

NASA's [C12 release notes](https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html#k2-campaign-12) put the expected event at BKJD 2957.331 in the spacecraft safe-mode gap. The earlier midpoint prediction precedes the engineering telemetry loss. Converting BKJD to approximate UTC MJD with a 0.1 d margin is sufficient for these comparisons. The public [calculated Mars track](https://keplergo.github.io/KeplerScienceWebsite/images/release-notes/c12/c12_mars_direct.txt) and [ghost track](https://keplergo.github.io/KeplerScienceWebsite/images/release-notes/c12/c12_mars_ghost.txt) lie at least 7.07 and 8.26 degrees respectively from this direction near the forecast time. This simple geometric check does not exclude diffuse scattered light or systematic effects shared across the focal plane.

From the K2 directory, run c12_hole_audit.py followed by c12_check_peaks.py, both with the registered masked discovery copy present. Then run c12_geometry.py for the static mission geometry. It requires the two public text tables to match the recorded hashes.
