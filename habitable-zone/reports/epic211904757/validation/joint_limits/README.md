# Which assumptions still change the host conclusion?

**EPIC 211904757 remains an unvalidated candidate.** The 26.67-day signal repeated in a held-out K2 campaign. Its period, radius estimate for a single primary and incident flux make it an attractive target. The distinction between a small planet on that star, a diluted transit on another star and a grazing stellar eclipse is the limiting measurement.

## Interpretation

The [unmodified package results](../INTERPRETATION.md) and this calculation address different questions. The public TRICERATOPS configuration gives 19.58% total false positives. Its companion-input interface with empirical constraints gives 0.707% on the principal EVEREST reduction, 1.44% on K2SFF, 4.27% on PDC and 1.56% on the independent Horne extraction. These runs themselves fail robustness. The adopted aperture gives zero modeled probability on **cataloged** neighbors, which says little about unresolved sources.

Here we ask what happens when several astrophysical alternatives are replaced with more detailed models **after** those runs. The fractions are conditional diagnostics. They use the same K2 data, model assumptions and in part the same Gaia visits. They carry no new independent recovery credit. The grid searches for failure modes. Selecting one cell because it crosses the threshold would bias the result.

| Conditional calculation | EVEREST | PDC | Horne | Horne, flat priors |
|---|---:|---:|---:|---:|
| Reference with a constant star formation rate | 0.089% | 0.333% | 0.111% | 0.878% |
| Same, without testing secondary eclipses | 0.122% | 1.060% | 0.182% | 1.325% | |
| Same, with half of each Gaia log likelihood | 0.089% | 0.297% | 0.109% | 0.870% | |
| Same, with photometry alone for one-period binaries | 0.188% | 1.039% | 0.353% | 2.386% | |
| Same, with reduced spectral and eclipse sensitivity | 0.103% | 0.725% | 0.141% | 1.088% | |

The last column is the largest fraction among the 15 independently calculated reductions in the reference grid. The age sensitivity in that column is 0.905% for the vertical-motion estimate with a flat age prior, 1.055% with that estimate and a prior proportional to inverse age, and 1.511% at age 1 Gyr alone. Removing WISE gives 1.021%, dropping the optical imaging of bound secondaries 1.297%, and relaxing both the astrometric and imaging calibrations 2.965%. A circular twin alternative gives 1.058%. Some assumptions, such as very large radii under flat priors for old, cold planets, are physically difficult. Restricting their prior support lowers the risk. The stronger exclusion cannot be inferred from these observations alone.

## Accounting and limitations

1. [Inputs](input_odds.csv) treat the target-planet term as one. The numerator for false positives includes the six unmodified hierarchical and background-diluted binary terms, the three updated background terms, bound secondary hosts above and below the native companion grid, and the one- and two-period binaries. Divide by their sum plus all target-hosted planet terms to obtain the diagnostic fraction. The denominator is shared within each reduction. Never multiply or average alternative reductions. The two cases marked `transfer` use another case's binary simulation and are excluded from maxima.
2. For [field stars](../field_motion/two_band_components.csv.gz), integrate the calibrated [K2 displacement response](../../../../loc211/REPORT.md), the 2007 CFHT optical data and 2016 UKIRT infrared data over sky position and motion. The main model uses six scrambled sets of 16,384 sky samples, extending to 2.2 arcsec in radius. The geometric area includes π. The stellar sample supplying motions and the TRILEGAL field remain imperfect proxies for the relevant population. The paired two-band projection holds each configuration's light ratios together. Outside calibrated contrast bins it gives no image credit. Each seed must reproduce its original native marginal likelihood before any replacement.
3. For bound hosts, compute displacement and orientation at each date on the same simulated orbit. Use one CFHT measurement per position, with its signed response at 0.35–2.35 arcsec and the original sensitivity limits farther out to 15 arcsec. Use one UKIRT constraint. The [WISE position](../../../../wise211/REPORT.md) averages 233 measurements in 21 passes using both scan directions. Recomputing the input plane with the Julian-year reference corrected by 0.75 d changes its offset from (−1.99, −2.21) to (−1.86, −2.37) mas. Predict both the absorbed Gaia motion and the WISE offset for each trajectory. Use no additional CatWISE or unTimely factor, and give no optical epoch-image, XP or SPHEREx multiplier for the faintest hosts. The [WISE-free row](../neowise/scores.csv.gz), labeled `check`, tests sensitivity to residual overlap with catalog fluxes. The separate time-domain [WISE feasibility test](../../external/infrared/RESULT.md) contributes nothing.
4. For the [one-period binary](../alternating/paired/orbital_ratios.csv.gz), match 267,022 samples by group, seed and index across K2, the weaker Gaia astrometric response and the [cool spectral model](../../../../rvsgrid211/REPORT.md). Keep only velocity modulation from the spectral calculation. Vary the influence of correlated Gaia visits with single-modality and half-log alternatives. The [secondary test](../alternating/paired/SECONDARY.md) asks whether enough flux should have vanished in **two campaigns** even with a 30-minute timing displacement. The reference uses factor 0.30 for brightness and aperture transfer, with 10% of otherwise vetoed probability allowed through. The 10% is an illustrative failure allowance, not a measured failure rate. The [monotone-core version](../alternating/paired/monotonic/survival.csv.gz) requires a geometrically guaranteed core overlap for nonincreasing radial surface brightness. The weaker row uses the cooler template, double allowances, the monotone-core variant, one hour of timing displacement and a missed-field allowance. For [twice-period twins](../alternating/README.md), compare both successive eclipse times and depths. Keep the all-circular alternative visible.
5. For each [age law](age_weights.csv), linearly interpolate the low-mass contribution at 0.5, 1, 2, 3, 5, 8 and 10 Gyr and hold the endpoints constant outside that range. Integrate on the [independent age grid](../../../../age211/REPORT.md). E1 uses three velocity components and heavy tails, E2 uses vertical motion and a permissive young population, and E3 tests the effect of disk resonances. Other terms stay fixed across the interpolation. These are age-averaged odds under a fixed target likelihood. The assumptions about metallicity and luminosity overlap the stellar constraints. Summing component errors conservatively avoids a false precision gain from reusing the same seeds. The ranges do not include all model uncertainties.
6. The inferred occulting population around the faintest stars is especially uncertain. The reference keeps the original radius prior. [Independent rate scenarios](../../../../rates211/REPORT.md) alter that population only. Three unit-density tests are stress envelopes with different maximum radii. The [maxima](worst.csv.gz) and the [selected binary and field stresses](stress.csv.gz) show how much the reference changes. A 1% fraction corresponds to total false odds below the target-hosted odds divided by 99. The code checks that equivalence on every row and recovers the incoming fractions in all 22,440 cells before displaying the replacements.

## Replay

From the habitable-zone directory with the main numerical environment, run the following to recompute from the stored intermediate tables. Existing scientific tables must agree before a replay is accepted.

```sh
python -B src/epic211_agegrid.py combine
python -B src/epic211_host_sensitivity.py
```

The [full paired grid](grid.csv.gz) has 34,680 rows. Other combinations are in the 28,560-row stress table. Neither row count is the number of independent trials. Rebuilding the intermediate products requires the original pixel and simulation caches and the [base instructions](../INTERPRETATION.md). The CFHT and UKIRT observations, K2 localization kernels, reconstructed 1P binary samples and the externally calibrated WISE pass weights must already be present. The binary occultation budget reads the already-seen campaign stamps from the working directory. Set `TRIC_PYTHON` to the interpreter with TRICERATOPS 1.1.0 for both commands using its native likelihood.

```sh
python -B src/epic211_cfht_signed.py
python -B src/epic211_field_motion.py
python -B src/epic211_field_scores.py --optical
"$TRIC_PYTHON" -B src/epic211_field_colour.py all
python -B src/epic211_field_scores.py
python -B src/epic211_bound_colour.py all
python -B src/epic211_neowise.py all
python -B src/epic211_sb_combined.py
python -B src/epic211_secondaries.py budget
python -B src/epic211_secondaries.py all
python -B src/epic211_secondary_core.py
"$TRIC_PYTHON" -B src/epic211_pixel_spectra.py late a2,a3,a10,young,bright,faint
python -B src/epic211_agegrid.py a2 a3 a10 young bright faint
```

The [transit and follow-up replay](../../sources/README.md) covers the K2 detection and external tests. The model comparison above is a separate retrospective analysis.
