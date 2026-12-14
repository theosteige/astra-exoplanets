# The independent pixel alternative has limited power

The [earlier calibration](../repeat079/RESULTS.md) failed on the prespecified cadence-count requirement. This independent [feasibility calculation](METHOD.md) uses static metadata, C5 forecast weights, and idealized detector noise. No EPIC 211636079 C18 header, status field, pixel, cadence or external measurement was accessed. No observational follow-up is authorized.

## Information ceiling

The nearest distinct Gaia DR3 source in the earlier [430 arcsec cone](../../design/interlock/audit/fields/gaia_211636079.tsv.gz) is approximately 39.92 arcsec away at 2018.5 with a 2.47 magnitude deficit in G. The nominal model assumes a circular Gaussian with a dispersion of 0.65 pixel and Kp 16.736. The conditional C5 posterior has a median depth of 1,683 ppm across 32,000 draws. Each draw assumes two or three possible transits. The [table](power.csv) includes the stronger 2,074 ppm case, 75% depth, no fitted background, different conceptual point responses, and correlated-noise sensitivity represented only by a white per-exposure noise floor.

| Nuisance variation | Single-exposure noise (ppm) | Median score for three events | Median score for two | Probability of exceeding 5.5 at the true clock with all three | Same threshold with 80% event duty |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sky plane and position | 1,242 | 3.82 | 3.12 | 13.4% | 8.4% |
| Also fit each row | 1,400 | 3.39 | 2.77 | 6.8% | 4.1% |

At 2,074 ppm fixed depth the corresponding three-event probabilities are 25.4% and 12.2%. The analyst would not know the true center in advance. Unknown timing, actual phase coverage, residual systematics and localization requirements make practical recovery less favorable. A sharper, brighter assumed profile would improve these estimates substantially. This is a conditional scenario analysis, not a measured sensitivity.

## Archival comparison census

The historical C5+C18 discovery cohort contains 664 stars. Of these, 68 passed a preliminary geographical screen on the original known labels. A chronology check flagged EPIC 211693763 and 211718187 for previous C16 use. Both are excluded. The final [141-list audit](audit/inputs.json) applied to 66 proposed directions leaves 16 possible comparison stars and two previously examined positive systems, K2-123 and K2-345. Seven comparisons are within 0.5 Kepler magnitudes of the prospect. Positive controls previously examined with TESS are labeled. No TESS observation is part of this assessment.

All 18 [provisional directions](possible.csv) pass a 405 arcsec separation from the entire earlier 166-star C18 comparison pool, all 277 previous Fill comparison stars, and every C18 test direction. The closest approach to one of the 37 earlier calibration stars is 679.53 arcsec. A future release would need fresh overlap checks and a physically separate method. The limited transfer power and the independent earlier failure favor leaving the campaign closed.

Run `python -B feasibility079.py` in the K2 package to replay the static membership decisions, count-rate scenarios and Gaia calculation and verify hashes. The [historical selection scripts](audit) are provided with the outputs of the live static guard census. They need no execution for replay. No fresh download is involved.
