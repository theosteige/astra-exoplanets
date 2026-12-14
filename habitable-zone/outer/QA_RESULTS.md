# Gl 725 A discovery test

**No new planet passed the registered search. All 80 excluded or reserved SOPHIE measurements remain closed.** The strongest optical period was 71.52 days. It failed the score, noise robustness and prior alias tests. A second peak near 59 days became stronger in a model of correlated stellar noise. The [decision rules](QA_PLAN.md) allowed only the highest primary optical peak to advance.

## Measurements and chronology

The [timing and identity registration](joint725/time_lock.json) preceded the archive date checks, with the rounding adapter and coordinate issue documented in the [discovery protocol](QA_PLAN.md). The [discovery allocation](joint725/allocation.json) was verified on remote revision `3ba03b2054742ebd01d5702be0ddfe72334aa642` by 09:05:52 UTC on 14 December 2026. Only previously used discovery or control measurements were eligible. The timing audit and the public article exposed aggregate information. The remaining SOPHIE data are an internal reserve, and no prediction or test on them was made.

| Instrument | Eligible | After cuts | Role |
| --- | ---: | ---: | --- |
| SOPHIE | 84 | 84 nights | Previously used discovery dates only |
| CARMENES VIS | 55 | 54 nights | Earlier DR1 dates, one quality cut |
| SPIRou | 204 spectra on 102 nights | 195 on 98 nights | Previous A control, nine version cuts, consistency check only |

The [quality table](joint725/results/quality.csv) reports an unusable second infrared reduction. After the nine version cuts, all 195 alternate CCF velocities failed the quality gate. The auxiliary infrared check uses only the registered header velocity. Archive pointings showed a systematic eastward discrepancy. The component-specific [geometric check](joint725/aux_geometry.csv.gz) supports the A labels but cannot measure contamination by B. No velocities of B were used. Its reported planetary periods were included as nuisance terms and vetoes.

The [Robo-AO report](joint725/discovery/TIC359676790I-cl20200115summary.pdf) for the northern component reports no detected companions at that resolution. Its [91 contrast samples](joint725/discovery/TIC359676790I-cl20200115contrastcurve.txt) give interpolated contrasts of 1.43, 4.40 and 6.63 magnitudes at 0.2, 0.5 and 1.0 arcsec. This leaves unresolved or faint sources possible and gives no constraint on the much wider B component.

## Controls and sensitivity

The [published conjunction](https://doi.org/10.1051/0004-6361/202451646) gives a signed optical score of +3.66 for the known 11.2201-day planet, with free-phase amplitude 1.65 m/s and Q = 4.78. The alternative catalog interpretation as periastron gives −3.21. The [paired tests](joint725/results/controls.csv) retain the earlier convention discrepancy. Learning the phase from the other optical instrument gives +3.23 in SOPHIE and +3.07 in CARMENES. The optical prediction gives +1.91 in the infrared. The [retrospective GJ 687 control](joint725/results/control687.csv) gives +9.79 and +4.29 in the two directions. Opposite signed templates have the opposite scores, while a free-phase sinusoid is invariant to reversal.

[Injections](joint725/results/injections.csv) of both signs recovered the strongest peak within half an inverse baseline of the injected frequency and passed Q ≥ 6 in 0, 12, 129 and 208 of 208 trials at one, three, five and ten Earth masses respectively. These counts are conditional on this sampling, the fixed noise model and the observed residuals. They give no general exclusion of rocky planets.

## Registered outcome

Across 1,047 frequencies in the 20.60–82.08 day optimistic zone and 1,438.1 days of optical coverage, the [refined maximum](joint725/results/peaks.csv) gives Q = 4.55, below 6. Its conditional circular amplitude is 1.57 ± 0.35 m/s. This corresponds to an apparent minimum mass of 4.96 ± 1.09 Earth masses for 0.339 solar masses, without evidence sufficient for a mass detection. Optical phase transfer at that chosen period gives +2.49 and +4.03. Both instruments contributed to choosing the period.

The [null simulations](joint725/results/null.csv) ran 16,383 complete scans per calibration. Gaussian and shuffled maxima reach the observed score with fractions 0.00653 and 0.00787, rising to 0.131 and 0.157 after the registered local 20-family correction. The 7, 28 and 54 day block sign tests give 0.0715, 0.209 and 0.575 before correction. The correlated 103.1-day rotation model instead selects 59.13 days with Q = 5.06 and a locally corrected tail of 0.00977. This is over four independent frequency bins from the optical maximum and near the earlier 58.91-day indicator result. It fails the frequency agreement rule.

The 71.52-day peak lies 0.085 inverse baselines from the second rotation harmonic shifted by minus two annual frequencies. The [specific registered veto](joint725/results/aliases.csv) is the older 53.66-day SOPHIE maximum shifted by minus two annual frequencies, within the earlier search's wider frequency tolerance. Aliasing is plausible. The data cannot isolate a unique cause. The [outcome](joint725/results/outcome.csv) records all three failures.

## Exploratory checks after the decision

The reused [infrared data](joint725/results/checkIR.csv) project positively onto the 71.52-day optical phase at +4.83, but at 6.34 ± 1.31 m/s, about four times the optical amplitude. The two fitted sine and cosine coefficients together give a mismatch statistic of 24.11 on two nominal degrees of freedom. At 59.13 days it is 6.56. The [post hoc sensitivity tests](joint725/diagnostic/coherence.csv) yield mismatches of 10.84 and 13.28 under correlated noise. Adding annual and semiannual terms lowers the combined Q to 4.02 and 3.69 and the infrared scores to +1.97 and +1.64. Adding seasonal offsets and weather, velocity correction and drift covariates reduces those infrared scores to +0.82 and +0.95. The infrared velocities correlate with the barycentric correction at −0.52. Flexible nuisance models may also suppress real signals. These are diagnostic comparisons and cannot alter the selection or establish an astrophysical explanation.

## Offline reproduction

From this directory run `python -B qa_replay.py --local` with NumPy, SciPy, Astropy, pandas, PyArrow and Requests installed. The script verifies the [manifest](qa_manifest.json), rebuilds the date and measurement selections, checks both imaging reports and regenerates 16 registered and five exploratory tables in a temporary directory with network calls blocked. The [first replay](joint725/replay.log) counted 222 inputs before its log and this report were added. The reproduction uses archived discovery extracts and needs no access to the closed measurements.
