# What an eclipsing binary must reproduce

EPIC 211904757 has eight apparent dimmings. A pair of stars orbiting every 53.343 days could mimic the 26.672-day period if both eclipses fell close to half a cycle apart and looked similar at K2's time resolution. A different binary orbiting every 26.672 days could present one detectable eclipse per orbit. These are separate hypotheses. The [design](DESIGN.md) specifies a retrospective diagnostic on previously used observations.

**A fit to the folded dip alone overstates the evidence for a twin at twice the period.** Requiring both eclipses to match their respective K2 cycles strongly disfavors eccentric twins. A circular orbit satisfies the timing condition automatically, and the low-precision PDC extraction still permits a substantial circular contribution. In the other hypothesis, spectra constrain many configurations in which only one eclipse is visible. None of these tests establishes the nature of an eclipse on an unresolved fainter host.

## Results relative to a target-star transit

All entries below are **ratios of marginal likelihoods multiplied by 100** with the package's respective shape distributions and geometry factors. They are not normalized false-positive probabilities. Each row uses the K2 measurements once. The reductions reuse the same photons, so the rows cannot be combined as independent observations.

| Extraction or sensitivity test | Native 2P folded, resampled | 2P both eclipses | 2P forced circular | 1P no secondary veto | 1P plus Gaia, base |
|---|---:|---:|---:|---:|---:|
| EVEREST FCOR | 0.280 | 0.0000085 | 0.000204 | 0.342 | 0.0072 |
| K2SFF | 0.628 | 0.00335 | 0.00499 | 0.789 | 0.0238 |
| PDC | 1.690 | 0.01379 | 0.981 | 2.228 | 0.2678 |
| FCOR, 1.5 times error | 0.635 | 0.00166 | 0.102 | 0.863 | 0.0706 |
| Horne pixel extraction | 0.548 | 0.000967 | 0.0299 | 0.787 | 0.0185 |
| FCOR, flat radius prior | 1.843 | 0.0000559 | 0.00135 | 2.254 | 0.0477 |
| Horne, flat radius prior | 3.508 | 0.00619 | 0.191 | 5.032 | 0.1185 |

The [ordinary random draws](unaltered.csv) give different central values for the rare 2P channel. For example their primary ratio is 0.122 per 100 versus 0.280 in the concentrated integration. The original full-scenario results remain [available separately](../multifilter/summary.csv). A zero in a small Monte Carlo draw does not rule out the corresponding scenario.

## Calculation

The [photometric integrator](../../../../src/epic211_alternating.py) uses 8 scrambled Sobol sequences of 65,536 points per model. It samples narrow mass, eccentricity and inclination regions more densely where necessary and divides by the sampling density. The native check applies TRICERATOPS's inclination cut, orbit-angle conversion, stellar relations, K2 limb darkening and finite-exposure light-curve engine. A separate run uses consistent inclination and light-curve geometry. The two-eclipse model follows both conjunctions on one elliptical orbit, computes their time difference from mean anomaly, exchanges which star is occulted, and averages over the two parity assignments. It compares a centered pair of timing residuals to a first-eclipse anchor. A separate small-star test splits the observed luminosity between similar dwarfs. The circular rows put the entire allowed twin component at eccentricity zero, a limiting case.

The [photometry table](photometric.csv) gives the support, sampling errors and leave-one-batch-out range for all 17 cases. For FCOR the resampled 2P folded ratio per 100 has a jackknife error of 0.0044. The timed result has an effective sample size of 2,090. Its suppression concerns the assumed continuous eccentricity distribution. It must not be applied to a circular subpopulation. No secondary-eclipse timing summary, parity p-value or stellar single-star likelihood was multiplied into the photometric integrals.

The 1P stress calculation deliberately allows the full sampled mass-ratio range, including twins, and ignores any secondary at another phase. The [sample reconstruction](../../../../src/epic211_sb_sample.py) retained the union of draws covering at least 99.999% of each photometric integral per seed. The [Gaia evaluation](../../../../src/epic211_sb_physics.py) propagates each of 267,022 retained configurations through the 47 astrometry visits and the 24 radial-velocity spectra. Twenty-one field transits are shared. The relative times agree with a 45–65 s detector lag. Both calculations use the same orbit. Conditional independence of astrometric and spectroscopic residuals is an approximation.

The astrometric model projects out the six-parameter solution at every orientation, averages over 96 node angles and both senses of inclination, and varies the photocenter and noise model. The spectroscopic model fits line depth and marginalizes a shared velocity and a grid of instrumental widths and projected rotations. The two spectra use a common 3,500 K template, an approximation for unequal components. The split-luminosity alternative changes masses, flux weighting and metallicity. Its use of a static fit does not add a separate spectral-energy-distribution weight. The grid covers all selected velocities. See the [spectroscopic sensitivity tests](same_period.csv), [mass contributions](same_period_mass.csv), [highest-weight configurations](same_period_leaders.csv) and [cache checksums](local_cache.json).

Among all these 1P variants, some conditional effective sample sizes are as low as 43 and single draws carry up to 6.2% of a result. Photometric truncation is measured before reweighting and need not bound the omitted fraction afterward. The original 1P integral omits the planet's own small velocity signal from the spectral reference. Velocity and line-depth systematics, priors on rotation and binary frequencies, and the faint-companion model remain systematic uncertainties. A profile maximum over node or spectral parameters is a stress test, not a marginal likelihood.

## Repeat the calculation

Run from the analysis workspace using the dependencies of the [validation study](../INTERPRETATION.md). In the TRICERATOPS Python environment, recreate the sampled tables if absent and reconstruct the retained orbits.

```sh
for group in main pixels
do
  python -B src/epic211_alternating.py "$group" tp,tpflat,native,physical,circular,circularsmall,timed,timedsmall,singleall 16 8 5728 1
  python -B src/epic211_sb_sample.py "$group" 5728 5736
done
python -B src/epic211_tp_check.py
```

In the analysis environment with PyArrow, run the following commands.

```sh
for setname in al base blend band
do
  python -B src/epic211_sb_physics.py "$setname"
done
python -B src/epic211_sb_report.py
```

The files in this directory are diagnostics. The validation decision must still consider alternative hosts and instrumental false alarms.
## Independent denominator check

The paired [transit comparison](tp_summary.csv) tests a difference in argument conventions in the installed TRICERATOPS calculation. The package draws an orientation, uses its sine to compute the geometric transit cut, and passes the complementary angle to the light-curve model. The physical variant uses the sine of the model angle in both places while keeping the same randomized radii and orientations. Over the 17 reductions and variants, the physical target-planet marginal likelihood is 1.174 to 1.319 times the native importance estimate. For the primary series the ratio is 1.248 ± 0.013 from eight randomized batches. The [per-seed estimates](tp_convention.csv) retain both likelihoods. The table above keeps the original denominator. The check is a sensitivity test on a single scenario, and changing only that denominator would not give a consistently revised FPP.
