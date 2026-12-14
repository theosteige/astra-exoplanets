# How a putative second host moves through the images

A fainter star can host a larger transiting object and reproduce a shallow dip after dilution. For the 26.67-day candidate on EPIC 211904757 this alternative matters most near the lower end of the stellar mass range. This experiment asks how much the measured UKIRT image and the direction of the measured Gaia displacement change the estimated rate of those blends. The baseline calculations can be found in [the parent validation report](../INTERPRETATION.md).

## Main result

For five-billion-year-old companions the estimated risk falls in the signed calculation, although the result depends on how the imaging is modeled. Each entry below is a **conditional false-positive estimate in percent**, obtained by replacing only the contribution from transits on bound companions of 0.060 to 0.100 solar masses. Each light-curve choice is a separate reduction of the same events. These are sensitivity calculations outside the validation package.

| Inputs used for this term | Main photometry | PDC | Flat radius prior |
|---|---:|---:|---:|
| Earlier astrometric cut and K contrast | 0.118 | 0.340 | 2.316 |
| Signed Gaia displacement and UKIRT flux | 0.092 | 0.290 | 0.853 |
| Larger errors and favorable orbital node | 0.098 | 0.302 | 1.171 |
| Completeness curve in place of K flux | 0.095 | 0.301 | 1.465 |
| Ignore Gaia motion from 40 to 1,000 mas | 0.289 | 0.569 | 3.569 |

The 1% line is still crossed in plausible stress tests. Many large radii in the flat prior are physically implausible for these very cold orbits. The table deliberately retains that test. The [independent occurrence study](../../../../rates211/REPORT.md) gives separate rate scenarios. The size-dependent field-star and stellar-eclipse hypotheses and the larger bound hosts still depend on the earlier model. No inference here establishes the nature of the dimming or an independent detection.

## Calculation and replay

Run `python -B src/epic211_focal.py` from the habitable-zone folder. The script accepts existing byte-identical results and refuses to replace a different result. The original 20 orbit banks each contain 16,384 trial geometries. Their six binary flags are stored in the same order in [mask.npz](mask.npz). The [receipt](source_hashes.json) gives the digest for each input table, packed mask and reference summary. The optional `--bank` step requires the earlier local orbit tables. Regenerating the 327,680 orbits and comparing all 40 mass cells per bank with the three previous treatments tests the mask orientation and normalization. Multiple ages and brightness relations reuse the same trial coordinates. They are alternative models of the same observations.

At the actual UKIRT epoch, each trial uses its position angle, separation and K contrast. The K image supplies either the conditional missed-detection rate or a Student t density ratio based on the signed fitted flux and injection throughput. Each replaces the old K calculation. The measured cube covers 0.25 to 2 arcsec and 1.5 to 5 magnitudes. Outside it the new detector contributes nothing. Beyond 2 arcsec the older contrast test is retained, with a 10% missed-companion allowance. The eight comparison stars are the units of replication in [controls.csv](controls.csv). The 12 directions per star share noise.

The signed astrometric calculation uses all 47 along-scan measurements, projecting fitted position, proper motion, parallax and pseudocolour out of both orbit and data. The default uses the high-error calibration. An alternative broadens it by 50% and chooses the sign of the projected orbit that best fits the residual. The image screens use the same original flags. Binary exclusions and the signed astrometric ratio are combined conservatively by taking the smaller weight where the exclusion applies. The stress case with an image floor and the separate image omissions show the dependence on that choice. This is an approximation to the dependence between positions and image residuals. The column called `no_joint` is a minimum-weight diagnostic only and has no interpretation as a joint likelihood or statistical bound.

[Results](results.csv.gz) contain the 11 luminosity prescriptions and rate alternatives. The quoted numerical sampling errors reflect scramble-to-scramble changes only. A missing orbital error indicates that only one trial set was available. The [breakdown](leverage.csv.gz) identifies which masses, separations and planet sizes still contribute. These calculations omit spatial information from the eight K2 events for the bound-host branch. See the separate moving-source experiment for that test.

