# TIC 197642547 prospective TESS test

## Objective and limits

One conditional discovery mode near 4.73114 d advances from NGTS. The original signed target is NGTSJ215347.4−404401, Gaia 6572726549154291712, 2MASS J21534738−4043569. Only directly associated ground data were used for this star. The ground search included both signs, many periods, and two filters. Their discovery ranks are descriptive. Raw and alternate-trend event fits on seven covered or partially covered nights have modest support. The selected primary signal is near the upper size and inner climate boundary. The planning Recent Venus period is 4.682 d, while TIC inputs give 4.849 d. Its habitable-zone status is uncertain. A recurrence here would require a new round of physical characterization, full literature closure, source localization and statistical or dynamical validation. No claim of validation or discovery rests on this test alone.

The original roster was committed at b9db8d0892b95093da0d18450985fd7e8a84e630. Its 764 scheduled TESS visits remained closed during NGTS analysis. Authorization of this request would open precisely S28, S68, S95, S105 and S106 for this one target using the exact public TESSCut queries. The other directions remain sealed. Corrections on other NGTS rows do not alter these visits.

## Fixed predictions

Use the joint linear-baseline likelihood samples from posterior.json. The primary is the 4.73113591-day dimming mode. The separate independently selected empirical brightening mode near 5.02047843 d is the sign control. For each family use sample numbers 2, 6, …, 1022 with zero-based indexing. This gives 256 period, epoch and duration triples per family. Retain the full covariance and the calendar phase of every draw. Fit no alternate timing, offset or period on the reserved data. Durations are total hours with a trapezoidal 15 percent ingress and egress, integrated over the exposure by five subsamples. The scores are conditioned on one local mode from a much broader search. The quadratic timing posterior and planning simulation diagnose sensitivity only.

## Processing

Target ID, sectors, cameras, CCDs and coordinates are forced before reading measurements. Download 9×9 cutouts, one sector per request. Fit the Gaia direction with proper motion at the observation midyear. Replace the camera timing correction with the projected geocentric light time and keep the TDB midpoint. Use cadences with quality zero and all pixels and times finite. A circular Gaussian of standard deviation 0.78 detector pixel is fit against an intercept and both linear sky gradients at each sample. The corroborating extraction uses radial Gaussian weights with standard deviation 0.85 pixels truncated at radius 2.6, with sky from the median outside radius 3.6. Normalize by each visit's median. Use the median absolute adjacent increment divided by the normal-equivalent factor and square root of two for scatter, excluding gaps. Bound both signs at ten such deviations. Failure of coverage, identity, numeric checks or availability of any visit prevents a successful test. Transport failures may be retried only on the identical URL. No replacement visits, methods or cuts.

## Rule

Fit a separate weighted linear baseline within ±2.35 transit durations, requiring at least six samples, two in each shoulder beyond 0.55 duration, and summed in-transit template at least the greater of 0.85 and half the duration divided by exposure. For each visit, pool matched-filter scores at 255 nonzero, evenly spaced global phase shifts across all family members. Inflate its noise by the larger of one and 1.4826022 times the median absolute deviation of these scores. Sum signed numerators and information with this inflation absorbed into inverse variances. Eligible clocks must predict at least eight covered events in at least three visits. Among the 256 tested clocks maximize total signed numerator divided by the square root of total information. Retain the original finite list and optimum, without refitting.

For each family, independently shift the visit phases by uniformly sampled integers from 0 to 255, using the same shift for every clock within a visit. Use 4,095 joint trials drawn from NumPy's default generator initialized to 197642547 and the same visit order for both families. Maximize over that family's entire eligible list at every shift. The tail rank includes one plus the number of surrogate maxima at least as large as the measured maximum, divided by one plus the number of valid surrogate maxima. Require at least 4,000 valid surrogates. This rotation test preserves much of the instrumental pattern within visits. It cannot rule out all correlated errors. The nominal 256-fold Gaussian tail bound at 5.8 is about 8.49 × 10⁻⁷ for one direction and sign if standardized scores are normal. It is not an astrophysical false-positive probability.

A family passes its first gate only if all conditions hold.

* The adjusted maximum is at least 5.8 and exceeds the largest opposite-sign value at any eligible clock.
* Its empirical maximum-based tail rank is at most 0.002.
* At least three visits have positive signed depth. The smallest score after omitting any one full visit is at least 4.0. The smallest score after separately dropping each visit's largest numerator event is at least 4.3.

A successful primary recurrence additionally requires the 5.02047843-day brightening family to fail its first gate and the corroborating aperture on the **same winning primary clock** to reach positive signed score of 3.0. Aperture scale inflation uses the 255 nonzero shifts at that one model. No claim is promoted on the basis of a new period, a secondary extraction, the mirror or an unrelated maximum. A negative result spends exactly these visits.

## Calibration and provenance

TOI-715 b is a retrospective control using verified, previously analyzed TGLC and TESSCut data. The 256 clocks transfer the primary's relative timing width in units of duration to that control and retain its previous ephemeris as the center. The synthetic tests exercise the actual five-sector calendar approximation. These calibrations do not constitute independent occurrences. Public source screens included NASA, raw ExoFOP JSON, all ten tag grids and file metadata, the H Company, Exofinder and Skydex snapshots, DataCite, Zenodo, Planet Hunters NGTS and indexed searches. The Gaia public eclipsing-binary and planetary catalogs have no matching entries within 75 arcseconds. Dynamic SciX renders gave no interpretable counts and that screen remains incomplete.

Based on data collected under the NGTS Project at the ESO La Silla Paranal Observatory. This research has made use of the services of the ESO Science Archive Facility. This analysis also uses TESS data from MAST and the TGLC high-level products for the prior control. Funding for the TESS mission is provided by NASA's Science Mission Directorate.
