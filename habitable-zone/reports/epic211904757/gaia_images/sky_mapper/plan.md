# Further imaging test using Gaia Sky Mapper windows

The public input is already cached. It was acquired for the registered Gaia experiment. Earlier work decoded the astrometric-field windows, catalog information and parallax solutions. The target is known to have 60 Sky Mapper samples per normal transit. No target Sky Mapper profile or residual was examined in designing this follow-up. Earlier processing read the parent rows. This is a diagnostic on the same star and visits with another detector. It cannot provide independent transit recovery.

## Purpose

The AF window is narrow along the scan and the most conservative ground-based curve can miss faint companions around 0.6–1.5 arcsec. The exploratory low-mass extension below the package cutoff of 0.1 solar masses reveals that this separation range matters for host identification. The wider, coarsely binned Sky Mapper windows can help. A large part of the K2 target's sky has poor orientation coverage. Do not assume a companion is visible simply because it lies in a nominal window.

## Design

Keep the original stellar split in the parent control catalog, SHA-256 5928813af204f8ddff418f2c7626d83ea777e2284ed2b1077a16d1336734152c. Use the training cohort to check sample order, AL and AC coordinates, flags, background, PSF and residual scatter. Use the original sky projection and the source position, motion and parallax. Check offset conventions on calibration sources without tuning on the target. Evaluate the allowed windows, avoiding nonfinite projections and damaged samples. Derive a model that can adjust the flux, local position and background of the primary. A suitable alternative is a linear projection of the secondary profile out of this nuisance subspace. A companion should have one consistent flux ratio across visits up to throughput uncertainty. Separate point-wise sensitivity from the look-elsewhere test. A secondary with genuine coherent evidence is an unresolved anomaly until diagnosed.

Freeze model, search grid, trial cuts, independent checks and primary acceptance rule before applying them to the target Sky Mapper data. Use independent reference stars or published pairs and both positive and negative artificial sources. Measure detection efficiency as a function of separation, orientation and brightness, including attenuation after nuisance fitting, scatter, color and changes of observing conditions. Retain false positives and failures. Use sign and temporal splits. The matched comparison sample is selected for single-star properties and cannot establish a field binary rate. Resolve the residual floor and orientation response with the actual data. Avoid untested extrapolation.

## Joint use

If qualified, propagate each orbital trajectory through the measured geometry at the actual times. Never multiply separate Gaia rejection fractions as if they involved different binaries. Preserve the null without these observations, allow failures, change the calibration and include the more permissive brightness assumptions. Propagate this study separately from the official TRICERATOPS runs. Do not select a measurement or a model by its effect on the validation threshold.
