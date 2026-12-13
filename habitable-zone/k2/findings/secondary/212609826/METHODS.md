# EPIC 212609826 · TIC 178927572

**Status — candidate signal. The precommitted two-reduction test missed.** The conditional analyses below give no dynamical confirmation, astrophysical false-positive probability, or definitive source identification. Their purpose is to make predictions for an independent archive and expose sensitivity to spacecraft behavior, stellar variability and transit geometry.

The host identifiers are 2MASS J13184159−1022026 and Gaia DR3 3623596635563322112. The C6 pixel product was centered on RA 199.673325°, Dec −10.367399°. The star is faint and rotates in about 10.64 h. Orbital-phase and stellar-phase controls are important. No TESS light curves, TESS pixels, external photometry or radial velocities enter these K2 fits.

## Chronology

The original K2 split assigns discovery to campaign 6 and an independent test to campaign 17. The five-event C6 sequence appeared in a K2SFF search. C6 PDC, EVEREST and the target pixel file show it with differing amplitudes. Three reductions of one observation share photon noise. The conditional PDC forecast, input hashes and scoring program were frozen in [the C17 directory](c17/protocol.md). The registration was pushed at commit `381f6fa06c1eaa9512dd8113a8386e21b47c7374` before retrieval. See [the unchanged result](c17/result.json).

* C17 PDCSAP passed the primary test. All four dips occurred at times in one of the 1,024 forecast draws. Its log mean likelihood ratio was 13.16 and none of 832 shifted forecasts reached it. The depth was 4,210 ± 659 ppm, score 6.39 and score omitting the strongest event 4.61. The brightening failed.
* The same draw gave four positive depths on C17 K2SFF, 3,481 ± 1,407 ppm combined. The score 2.47 missed the required 3.50. That reduction was a required gate. Subsequent pixel and combined work cannot reverse the verdict.
* The sole [ExoFOP K2phot upload](https://exofop.ipac.caltech.edu/tess/get_file.php?id=811489) contains 3,276 C17 rows. Its one transit-related comment describes a mask. The upload is a further reduction of C17 and cannot be used as an independent recovery.

The combined K2 analysis deliberately resets the distinction between training and testing for subsequent work. Both K2 campaigns are now discovery data. Any other archive needs its own independently registered test.

## Timing and depth

The primary exploratory fit uses PDC alone. Each local stellar prediction includes five harmonics at the measured campaign rotation period and a straight line, with support over ±3 d and omitted event neighborhoods of ±0.16 d. The local fit clips large positive flares. A quadratic trend is marginalized within each event using a covariance with white and short-correlated terms. A finite-exposure trapezoid has a common depth, one ingress fraction and a single constant period. The model conditions on the cycle count. It uses uniform endpoint shifts up to ±0.036 d at cycles 0 and 57, a log-uniform first-to-fourth-contact duration of 0.017–0.11 d, uniform ingress fraction of 0.04–0.47 per side, and a half-normal depth scale of 10,000 ppm. A mixture of scrambled Sobol integration and an adaptive Gaussian proposal gives about 16,945 effective quadrature samples.

The [4,096-row joint table](combined/posterior.csv) retains correlations. Draw an entire row at a time. For integer j, midpoint BJD on the TDB scale is 2454833 + epoch_bkjd + j × period_d. Subtract 2457000 for BTJD. duration_d spans all four contacts. ingress_fraction is the duration of *each* edge divided by duration_d. depth_ppm represents the instantaneous, unintegrated flat depth. Integrate each row over the receiving instrument's actual exposure before computing a likelihood. Changing passbands, crowding, stellar jitter, flares and time-dependent orbital perturbations can affect external predictions. No such terms enter the conditional timing uncertainties.

| Parameter | Median | Standard deviation |
|---|---:|---:|
| T₀ in BKJD | 2387.4404881 | 0.0022060 d |
| Period | 17.9511608 d | 0.0000704 d |
| Duration | 1.126 h | 0.217 h |
| Ingress fraction per side | 0.280 | 0.123 |
| Depth | 5,776 ppm | 850 ppm |

The [nine individual event records](combined/training_events.csv) yield 5,854 ± 630 ppm at the componentwise medians, score 9.30, and score 8.06 omitting the strongest event. Even and odd depths are 5,293 ± 777 ppm and 6,926 ± 1,074 ppm, a 1.23σ difference. A phase-blind rotation filter and the same exposure-averaged shape give a phase-0.5 depth of −226 ± 494 ppm using eight events. No secondary tested at an integer fraction of the period through denominator 8 exceeds a combined score of 2.12. This does not exclude a grazing stellar eclipse or a secondary outside the tested phases.

With that same phase-blind filter, the signal scores 10.22 or 7.36 after accounting for the median and dispersion from 2,142 shifted phases. The strongest other dimming scores 4.32 and the strongest brightening 5.62. Displacements by integer and half-integer multiples through 38 measured rotation periods give no other combined dip above 2.22 with six or more supported events. The two stellar rotation estimates are near 0.44344 d and 0.44334 d. Twice the fitted orbital period lies close to 81 rotations. Evolving stellar activity remains a relevant risk. Ranks from overlapping phase shifts at a previously selected clock have no survey-wide false-alarm interpretation.

## Detector and source tests

The [control roster](combined/detector_controls.csv) is independent of the three science rosters. Stellar metadata and the detector WCS define the control field. We used 96 C6 channel 77 and 91 C17 channel 27 stars away from survey targets and cataloged planet hosts. Same-cadence comparisons reveal that C6 cycles 2 and 3 are affected by abrupt pointing resets. At C6 cadences 113265 and 113266 about 80% of the comparison stars show a raw SAP dip above three local noise scales. Simple raw aperture contrasts at those times cannot be interpreted as clean measurements. The issue is much weaker in the PDC series.

The first camera calibration exposed an unphysical finite correction near −911 and −593 pixels in C6 cadence 112303, outside the nine transits. Including it in pointing regressions made some off-phase injections unusable. The corrected [camera analysis](combined/camera/bad_housekeeping.csv) rejects position corrections of three pixels or more per axis. The initial raw local centroid (+0.266,+0.792) arcsec changed to (+0.277,+0.742) arcsec. Both coordinates are east and north relative to the observed reference light. No correction is applied for this difference.

Regress each pixel on stellar Fourier terms, archive position corrections, low-order interactions and drift over ±5.5 d. Mask the transit. Estimate the residual covariance including pointing noise from adjacent out-of-window measurements. The signed difference images use a local linear baseline. The [official Kepler PRFs](https://archive.stsci.edu/missions/kepler/fpc/prf/) are interpolated between the CCD corners and center. The [MAST manual](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/MAST_Kepler_Archive_Manual_2020.pdf) describes their 50-fold oversampling. They are commissioning measurements and have [3.5–21% fractional template mismatch](combined/camera/prf_templates.csv) for this source. The local position test uses the observed target template and derivatives from these PRFs. The broader search profiles a positive source amplitude and a separate uniform sky term per event.

At a fixed injected loss of 5,800 ppm, the measured offset is (+0.257,+0.690) arcsec. In 248 shifted trains injected at the observed stellar positions, the median apparent displacement is (−0.022,+0.037) arcsec. Subtracting that median gives (+0.280,+0.653) arcsec. The empirical 95th percentile radius about the median is 1.13 arcsec. The same simulated trains give apparent target-displacement Δχ² at least as large as observed 12.9% of the time using the plus-one convention. Correlated shifts are a sensitivity test. They do not provide a calibrated sky-position posterior. The unanchored official-template grid favors a larger offset near 1.2 arcsec north. The [jackknife](combined/camera/campaign_jackknife.csv) shows the C6 northward discrepancy is dominated by cycle 2. An independent projection using raw neighboring-star detector components gives smaller offsets on the full sample but retains an eastward residual. Source identification within roughly one to two arcseconds remains open.

| Reset exclusion | Remaining events | PDC score | Pixel-template score | East, north in arcsec |
|---|---:|---:|---:|---:|
| None | 9 | 9.30 | 13.28 | +0.277, +0.742 |
| Within 1 cadence | 6 | 8.00 | 10.22 | +0.444, +0.006 |
| Within 2 cadences | 5 | 7.58 | 8.86 | +0.474, −0.110 |

These are post-selection stress tests. The first guard excludes cycles 2, 3 and 54. The second also removes cycle 57. [Guard 1](combined/camera/guard1_posterior.csv) and [guard 2](combined/camera/guard2_posterior.csv) have the same units and per-row conventions as the primary forecast. Timing standard deviations at cycle 200 increase from 18.5 to 21.6 and 27.6 minutes. The campaign-specific errors, detector dispersion, odd-even comparison, alternate reductions and reset clocks should accompany any subsequent archival test.

## Radius and instellation

We condition on a dark body transiting a single star. This assumption cannot establish that the body is dark or planetary. The physical fit uses a quadratic limb law, 11 exposure subintervals and independently sampled Gaussian stellar mass 0.185942 ± 0.020166 M☉ and radius 0.21686 ± 0.00676 R☉. The limb coefficients have broad truncated Gaussian priors, centered on 0.45 and 0.25, each with scale 0.17. The impact parameter is uniform over the transiting interval. The primary radius-ratio prior is log-uniform from 0.01 to 0.8. Linear-radius sensitivities use importance reweighting. The velocity sensitivity multiplies the transit angular speed by a factor drawn from a log-normal prior of width 0.20, truncated to 0.45–2.2. It is a duration challenge, not a full eccentric-orbit fit. The [circular](combined/circular_run.json) and [velocity](combined/velocity_run.json) runs use 36 ensemble walkers and 2,400 steps, discard 800, and retain a random 4,096-state subset. Autocorrelation estimates indicate that the grazing tails are less precise than the central intervals.

* Circular, log-uniform radius gives 1.90 Earth radii with central 68% range 1.69–2.32. About 87% of the retained states are at or below 2.5 Earth radii, with about 7% at or below 1.6.
* A uniform radius prior reduces the ≤2.5 fraction to 77% in the circular case. Allowing velocity variation changes the log-uniform and uniform fractions to 71% and 42%. A larger grazing object is a live alternative.
* The semimajor axis is about 0.077 au. The [Kopparapu et al. 2014](https://arxiv.org/abs/1404.5292) one-Earth-mass boundaries are climate references. With the TIC 3158 ± 157 K temperature, the circular model gives 0.715 Earth fluxes with central range 0.570–0.892. Using 3435 ± 138 K instead gives 1.000 with range 0.826–1.210. The nominal orbit is well inside the optimistic zone for either temperature. The inference depends on the source star. No mass, surface composition or habitability is inferred.

## Replay

Run from the K2 directory in a Python 3.12 environment with the packages listed in [requirements_212609826.txt](../../../requirements_212609826.txt). The compact verifier reads only released products. The second invocation retrieves the named public K2 products, detector controls and PRFs and reruns the models. The last two commands add alternative detector components and the climate sensitivity.

```sh
python run_212609826.py
python run_212609826.py --reproduce
python detector_challenge.py
python climate_212609826.py
```

The forecasts, held-out verdict, target light curves, comparison-star products and instrumental PRFs have SHA-256 records beside the associated tables. The camera simulations store the differences for injected and unmodified off-phase measurements. The release contains derived data and code. Raw archive products are retrieved locally. The K2 signal alone does not satisfy the mission's validation criteria.
