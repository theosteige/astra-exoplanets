# Additional red-star controls for EPIC 211904757

This is a follow-up study of nuisance models after the existing target profiles, orbits and validation results were inspected. The expected signal is a deficit of about 0.1% every 26.67152436 d in K2 observations of EPIC 211904757. Prior Gaia image tests showed no robust companion and did show a dependence of the residuals on color. The new work tests sensitivity to faint cool companions. The independent transit recovery remains the previously locked Campaign 16 test.

## Allocation before new measurements

Use the existing static Gaia DR4 source table for region 1021. Select red stars with G from 13.4 through 15.95, BP minus RP from 1.98 through 3.30, a nearest neighbor more than four arcseconds away, and the same astrometric cuts as in the original field. Exclude the earlier field roster and a 300 arcsec radius around the listed K2 and TESS survey stars. Assign approximately one third by deterministic SHA-256 to audit and the rest to training. Keep all exposures of each star together. Store input hashes, acquisition counts, failures and upstream MD5s. If any file or row was seen earlier, it cannot serve as new independent transit evidence.

Extract astrometric-field and Sky Mapper samples under the existing quality rules. Use the same split for a feasibility study of the Gaia BP and RP epoch spectra. The first stage may recover all assigned external control files in bulk and separate them on write. Only the training rows may be used for model selection. Recovery of a dedicated test observation from a guard list is prohibited. For the XP extension any EPIC 211904757 rows are to stay unused until a quantitative test, including sensitivity and a control threshold, is locked. A complete file download containing unrelated rows confers no permission to analyze them.

## Criteria

Calibrate the score at a specified offset or orbital path relative to the single-star prediction, its scatter and its two tails. Predefine and compare the sensitivity of stellar-noise and between-star models, both perturbation signs, and unaltered images. Inspect both halves in time. Check detection of actual resolved binaries separately using the earlier independent imaging sample, including the two disputed entries. Freeze the algorithms and control tests before inspecting the audit set. Failed controls, color extrapolations and untested regimes remain visible. A modification after unblinding will be described as exploratory.

These experiments use many of the same photons and stellar priors as preceding analyses. Avoid multiplying marginal detection efficiencies. Propagate each hypothetical companion on its own trajectory. Retain the default TRICERATOPS results and report any conditional estimates separately. A weaker or absent control signal does not improve validation.
