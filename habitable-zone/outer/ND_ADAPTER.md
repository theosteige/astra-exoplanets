# Post-retrieval uncertainty and phase diagnostic

This is an amendment after opening the authorized discovery arms. It does not replace a failed primary run. No new retrieval, header or test measurement is permitted. The original selectors, reservation calendar, original outputs and this diagnostic are all frozen before evaluating the amended discovery periodograms. All 138 later NEID exposures stay closed.

## Recorded primary failure

All 134 authorized NEID CCFNOISE values are exactly 0.0000 at the precision supplied by the public table. The [original analysis](neid4/results/screen.csv) could use no positive primary NEID uncertainties. Both searches failed on missing data. The earlier VIS-only control on GJ 411 had Q 5.83 and signed z −5.73 under the initial periastron-phase convention. The GJ 3929 c control was positive and the Barnard b phase score was low. These facts prompted this diagnostic. No revised HZ periodogram had been computed when the amendment was written.

## Measurement definition and quality

The [NEID data format](https://neid.ipac.caltech.edu/docs/NEID-DRP/dataformat.html) distinguishes CCFRVSUM and DVRMS for all orders from CCFRVMOD and DVRMSMOD for reweighted orders. The archive [help](https://neid.ipac.caltech.edu/help.php) and [schema projection](neid4/plan/tap.csv) supply km/s velocities and uncertainties. The table has no DVRMSMOD. Use only the already retrieved CCFRVSUM and DVRMS, both multiplied by 1000, for the diagnostic. The earlier DVRMS stress mode retains MOD velocities with DVRMS as a deliberately approximate uncertainty. The alternate mode also compares MOD with plain VIS velocities. The difference indicator is always MOD minus SUM. Keep CCFJDSUM, duration, epoch and secular-drift checks and the six original reduction modes. The reported formal medians are 1.70, 1.10 and 10.25 m/s in the three NEID arms before further cleaning. This precision can be insufficient for the small controls.

The archive describes flagged and rejected as explicit quality columns. All 130 unflagged, unrejected discovery products have archive L2INFOBITS value 2, all three flagged products have value 6, and the one rejected product has value 3. The [pipeline bitfield documentation](https://neid.ipac.caltech.edu/docs/NEID-DRP/bitfields.html) documents FITS DQLEVEL2. No equivalence with the archive's L2INFOBITS was established. Do not interpret value 2 as the numerical FITS summary or infer which bits encode exposures from this empirical pattern. Require both explicit archive flags equal zero and the observed clean archive code 2. The additional strict signal-to-noise cut of 25 applies only in the stress mode. It rejects all 28 control exposures on GJ 3929, a documented limitation. Both actual HZ targets retain this stress requirement. The original code-0 result is preserved separately.

## Signed controls and trials

The [GJ 411 b publication table](https://exoplanetarchive.ipac.caltech.edu/overview/GJ-411) gives the argument of periastron as −30 degrees with upper and lower errors of 180 and 120 degrees. The periastron epoch uncertainties reach 4.8 days. Separate marginal medians do not uniquely define the joint phase of a nearly circular orbit. No velocities will be sign-flipped. Check all three independent published solutions for the conjunction phase using receding stellar velocity positive and the fixed circular waveform −sin(2π(t−Tc)/P). These are separate literature ephemerides with potentially overlapping source observations.

| Literature | Tc (JD scale as tabulated) | P (days) |
|---|---:|---:|
| Hurt et al. 2022 | 2456305.38 | 12.9394 |
| Harada et al. 2025 | 2457702.93 | 12.9381 |
| Rosenthal et al. 2021 | 2455205.20 | 12.9382 |

Use [GJ 3929 b and c](https://exoplanetarchive.ipac.caltech.edu/overview/GJ-3929) as additional sign controls using the Beard et al. 2022 conjunctions. For b, the transiting clock, fit c as nuisance instead. For c keep the existing fit. Demand the original combined control threshold separately for all three GJ 411 b conjunction solutions and GJ 3929 c. Require signed projection above zero for NEID-only GJ 411 b under Hurt, NEID-only GJ 3929 c, and combined GJ 3929 b. Retain original periastron scores and Barnard b for transparency. An independent synthetic sign test uses both GJ 3929 orbits and the Hurt circular signal in place of the original periastron model. It must pass all conjunction checks, and a global reversal must fail. The older periastron-based mock fails the new conjunction checks, as expected.

Keep both spectral-window screens and every other criterion. Charge sixteen trials in the family correction, allowing for four directions, two screens and two measurement choices. This treatment is conservative for a discarded first screen but does not repair the exploratory nature of an amendment written after the discovery data were seen. Preserve every failure. A result would require new verification of the uncertainty, archive flags, activity, ephemerides and exposure-level quality before an independent forecast was even considered.

After remote verification run `python -B nd_adjust.py verify ADAPTER_DIGEST` and `python -B nd_adjust.py report ADAPTER_DIGEST`. Only the registered already retrieved inputs can be read by this diagnostic. Its output directory is `neid4/adapter`.
