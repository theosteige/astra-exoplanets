# EPIC 211407372 remains a single-event lead

**The two independent comparison programmes failed different predeclared checks. The C18 target observations remain unopened.** This is a calibration failure, with no evidence for or against a recurrence on the actual target. The [C5 dip](../fill_pixels/RESULTS.md) lies immediately after a pointing reset. An unrelated comparison star has a high-significance brightening immediately after a reset. The new [within-segment filter](../../design/fill_track/PROTOCOL.md) excludes [both examples](../../design/fill_track/excluded_examples.csv) by design. Such a filter cannot certify the original C5 event.

## Locked comparison result

The [registered comparison](../../design/fill_track/registration.json) used only exact previous C18 receipts from 77 comparison stars and the previously examined K2-124 and K2-343 fields. Both samples are separate from the previous 200 comparison stars. No additional measurements were taken of the target. Its other TESS visits and all previously protected campaigns remain reserved.

- Of 77 comparison directions, 68 had sufficient stable windows. No such unmodified star passed the local signed conditions. The absence of an observed pass in a small sample cannot establish a very low false-alarm probability.
- Of 231 distinct simulated epochs per sign, 204 occurred on measurable stars. At the exact time of the simulated event, 48 had usable support. The mandatory cuts recovered 13 dips across ten stars and 14 brightenings across eleven stars. These correspond to 5.63% and 6.06% over all attempted epochs. Twelve and thirteen respectively were recovered among the 48 exactly covered epochs. A near-grid match displaced within 0.041 d was allowed and accounts for the extra recovery in each direction.
- The positive controls failed. K2-124 b produced one usable crossing at z 4.71. Six usable K2-343 b crossings yielded z at most 1.73. For three usable K2-343 c crossings the maximum was 1.23. The joint clipped sum divided by the square root of event count was 4.537, below the required 5. Only K2-124 produced a crossing above the required 2. Both named positive-control conditions failed, leaving the target closed. The formal [quality gate](quality.json), [control events](known_events.csv), [ledger](ledger.csv.gz), [exposure tails](tails.csv), [sensitivity by group](efficiency.csv) and [paired nulls](null_pairs.csv) retain these outcomes.

The [first method](../fill_return/external_comparison/RESULTS.md) remains failed independently. Rescaling entire light curves altered the amplitude of a real brightening relative to the forecast, so that the paired empirical threshold removed all correctly timed injections in that stress test. No result was dropped to obtain a more favorable threshold.

## What the C5-only orbit can and cannot establish

[The fits](../fill_return/rep_summary.csv) use long-cadence exposure integration, quadratic limb darkening and projected nuisance terms. The primary uses 75% EVEREST and 25% K2SFF where both exist. Alternative reductions share the same measurements. The provisional template and recurrence weights are [saved](../../design/fill_return/template.csv) with [all timing trials](../../design/fill_return/clock.csv). The [subset of forecast examples](../../design/fill_return/target/examples.csv) retains the penalty against the original 41.0005 d alias.

Conditional on a dark transiting body, [the C5-only proposal](../../fill_orbit.py) samples log duration and radius ratio with a uniform fractional impact parameter. The period prior is uniform in log period between 25 and 720 d. A constant-speed approximation inverts the stellar-density duration relation, with the projected-velocity multiplier g equal to (1 + e sin ω) divided by the square root of (1 − e²). With M and R in solar units, D in days, and k the radius ratio, the inferred period is the cube of π D A times M to the one-third power times g divided by R and the square root of ((1 + k)² − b²). The constant A is the one-day solar semimajor axis in units of solar radius.

Detection at a fixed observed epoch and geometric transit probability introduce the factor P to the minus five-thirds power times R (1 + k) g divided by M to the one-third power and the square root of (1 − e²). This follows the single-transit selection logic in [Sandford et al. 2019](https://academic.oup.com/mnras/article/489/3/3149/5553997). The primary eccentricity distribution is Rayleigh with scale 0.1 truncated at 0.45. The [host bracket](../../design/fill_return/host_forecast.csv) is represented by independent Gaussian approximations to mass, radius and luminosity, losing correlations. Earlier C5 opportunities downweight inconsistent periods, preserving missing windows and partial support. This is an approximate conditional distribution and carries no false-positive or multiplicity calculation.

The [forecast table](../fill_return/forecasts.csv) gives a median period of 73.38 d with 16th–84th percentiles 60.80–111.31, impact parameter 0.864 and radius 2.57 Earth radii with range 2.34–2.87. The [Kopparapu et al. 2014](https://doi.org/10.1088/2041-8205/787/2/L29) one-Earth-mass polynomials place 88.0% of these draws inside the optimistic limits and 81.4% inside the conservative limits. The joint fraction inside the optimistic limits and no larger than 2.5 Earth radii is 36.6%. A circular version gives 30.9%, a broad eccentricity model 55.6% and a separate SAP model 44.5%. A weak cubic SAP model allows much smaller radii. These estimates cannot demonstrate the required radius, orbit or planetary origin.

The [static S71 and S72 power calculation](../fill_return/external_power.csv) used only the [public engineering calendar](../../design/fill/schedule.json), 12,000 discovery-only orbit draws and noise estimates from the [four already spent discovery sectors](../fill/inventory.csv). It assumes geometric inclusion, white noise, and a box as deep as the inferred mid-transit depth for the entire duration. With 0.4 d padding inside calendar edges, 54.8% of draws place at least one complete crossing in the two sectors. At the previous median hourly scatter of 1685 ppm, estimated z reaches 3 on 0.63% and 4 on none of the draws. Even an optimistic 1050 ppm assumption gives z at least 4 on only 11.17%. This calculation neither measures actual coverage nor uses new TESS observations.

## Reproduction

Run the C5 preparation and [separate comparison protocol](../../design/fill_return/challenge/PROTOCOL.md) with their archived receipts. The commands below replay the additional C5 conditional analysis, the comparison failure diagnostics and the third control study from their exact cached discovery products. All scripts run offline and enforce their signed scope where photometry is used.

```sh
python fill_single_shape.py "$C5_PIXELS"
python fill_chaincheck.py "$C5_PIXELS"
python fill_orbit.py "$C5_PIXELS"
python fill_return_prior.py "$C5_PIXELS"
python fill_static_power.py
python fill_comparison_failure.py "$COMPARISON_SHA"
python fill_track_data.py --check "$TRACK_REGISTRATION"
python fill_track_mock.py
python fill_track_calibrate.py "$TRACK_REGISTRATION"
```

No target C18 recovery is claimed or needed for this replay.
