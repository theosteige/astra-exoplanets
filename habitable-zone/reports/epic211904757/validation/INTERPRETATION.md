# Which star is dimming?

**EPIC 211904757 remains a candidate.** K2 records a recurring dip. The statistical evidence for assigning the dip to a planet in front of the catalog star depends materially on the reduction and adopted population. The eligibility test for this search requires FPP below 1% and NFPP below 0.1% with stability under stress tests. Selecting the smallest entry in these tables would give the wrong classification.

## What the archive measures

The K2 Campaign 16 test and geometric source limits appear in the [target assessment](../ASSESSMENT.md). Different reductions and the three alternative pixel apertures share observations. The measurements at the new 26.6715-day period are separate from the [three-event investigation](../../../k2/findings/secondary/211904757/old_dip/three) that includes a publicly discussed Campaign 5 dip. We use no multiplicity factor.

The [K2-only run](../../../fpp211/ASSESSMENT_REPORT.md) assigns about 19.58% false-positive probability. Nearly all of it is a planet on another unresolved bound star, called STP in this package. A real planet on a fainter companion could have a substantially different size and irradiation. The projected Gaia contrast shortcut in the [static trial](gaia) provided an overconfident result. See the [independent review](../../../review211/REVIEW_REPORT.md) for the aperture boundary, orbital projection and prior discontinuities. Do not use the shortcut for validation.

## What changes when external companions are modeled

We propagate a population of bound stars through the observing epochs. For each orbit we evaluate astrometric motion and the image constraints using the same position and luminosity. We include the empirical composite spectral likelihood once. We pass weighted samples through the package's external companion interface. The population files follow the MOLUSC input convention, with a separately implemented sampler. This is a conditional use of TRICERATOPS. It is distinct from the unconstrained run. The field-source calculation here uses the UKIRT K curve.

The [direct estimates](direct/summary.csv) use 40 seeds of 200,000 draws each for the ordinary reductions and [20 seeds](horne/summary.csv) per alternate pixel reduction. We pool marginal likelihoods before forming ratios. The FPP for FCOR is 0.707% with a jackknife standard error of 0.122 percentage points. Changing the reduction to K2SFF gives 1.44%, PDC gives 4.27%, and the independent pixel extraction gives 1.56%. The last value reaches 3.39% with 50% higher noise and 14.26% with flat priors. These estimates share the same star, many nuisance estimates and the same observations.

Two caveats affect the interpretation. First, the external interface discards tight binaries and has very few accepted bound-star samples. Its near-zero STP estimates have inadequate Monte Carlo precision. Second, the public companion model ends at 0.10 solar masses. A fainter eclipsed host can mimic a small transit until its total contribution becomes smaller than the measured dip. A nearby-star probability of zero for the adopted aperture does not resolve either issue. The finite population [input check](direct/rates_200000.csv) and [per-seed results](direct) expose both the normalization and draw count.

## Independent tests of omissions

The [field calculation](field-design.md) applies the measured K2 displacement uncertainty to a field-density integral. The [integrated scenarios](integrated/scenarios.csv) keep alternative choices of motion, image calibration, stellar luminosity, blend spectrum, field density and EB priors visible. The [two-eclipse diagnostics](twins) measure how often the simulated eccentric twins put a second eclipse close to half an orbit. A timing match or mismatch alone does not exclude circular twins.

The [low-mass grids](ultracool) extend the companion model from 0.10 to 0.060 solar masses. They include [empirical optical and infrared contrasts](../../../ultra211/REPORT.md) and the radius bins in the [occurrence study](../../../rates211/REPORT.md). The grid stores log-weight sums and second moments by mass, radius and realization so the population weights can change without rerunning the shape fits. Model age affects the flux ceiling strongly. At 5 Gyr the nominal Kepler contrasts are 8.19 mag at 0.075 solar masses and 6.57 mag at 0.080 solar masses. The first has insufficient light for a 1,000 ppm central estimate, while the second can still contribute a deep diluted eclipse. A sharp mass cutoff would be unsafe.

The [joint 5 Gyr trial and alternatives](ultracool/scenarios.csv.gz) and [rate sensitivity](ultracool/rate_sensitivity.csv.gz) are extended probability calculations. They cannot replace direct package outputs. Some choices favor the target very strongly. Broader giant-planet and brown-dwarf rates allow the PDC case to exceed 1%. Direct surveys of such cool hosts have little power at this period. [Pixel fits](pixel_grid) keep correlated errors and the different reductions separate. No extra evidence comes from counting the same signal in several products.

## Reproduction pointers

The scripts are in [the source directory](../../../src). Run from the habitable-zone root using the scoped Python environments described in the project. The numerical sequence is

1. Build the orbital, spectral and field terms with `epic211_joint.py`, `epic211_odds.py`, `epic211_sed_test.py`, `epic211_spatial.py`, `epic211_sky_rates.py` and `epic211_faint_grid.py`. Use the TRICERATOPS environment for `epic211_marginals.py` and `epic211_eclipse.py`.
2. Direct sampling uses `epic211_molusc_input.py`, `epic211_direct.py prepare`, then `epic211_direct.py joint primary,sff,pdc,noise,flat,mild,empirical,dr4,quad,low,noclip 40 6401 200000` and `epic211_horne.py direct horne,sap8,pos,horne-no0,horne-no01,horne-no38,horne-flat,horne-125,horne-150,horne-dr4 20` in the TRICERATOPS environment. The summary modes read the stored likelihoods.
3. The shape integrals use `epic211_faint_likelihood.py` and `epic211_late_spectra.py`. The 40 low-mass intervals and nine radius intervals use 12 independent scrambles of 65,536 draws for each principal grid. The age-specific orbit table is produced by `epic211_late_orbits.py`. The default position run uses exponent 14 and seed 723817. The 1, 5 and 8 Gyr comparisons add seeds 217621, 374295 and 152116.
4. Derive the integrated tables using `epic211_integrated.py`, `epic211_late_odds.py` and `epic211_occurrence.py`. The alternate reductions use `epic211_pixel_marginals.py`, `epic211_pixel_spectra.py` and `epic211_pixel_odds.py`. These additional calculations are outside the original target replay.

The relative precision of the numbers above describes computation and sampling only. Uncertainty in the host and alternative populations dominates the scientific conclusion.
