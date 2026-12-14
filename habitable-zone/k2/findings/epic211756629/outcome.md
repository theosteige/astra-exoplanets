# The registered EPIC 211756629 timing prediction failed

The C5+C18 discovery peak was selected for a prospective C16 test. The registration and its inputs were pushed to the private repository in commit `68f00d1319da6f688229e69f55e3be96b3a9381f` before retrieval. The forecast SHA-256 is `a4cea85990e2130727d147898645cff9d4e2767e2843a120043ba24e0c452820`. The K2SFF C16 file was retrieved at 2026-12-13 23:16:38 UTC. Its SHA-256 is `848f6e3e90f876df58599f03f6841759341d353157897c7bdf0bb8254813f085`.

| Cycle | Center, BKJD | Supported points | Depth in ppm | Local score |
|---|---:|---:|---:|---:|
| 30 | 3293.002337 | 5 | −281 ± 379 | −0.741 |
| 31 | 3325.177534 | 5 | 380 ± 506 | 0.752 |

The calibrated correlated-template score was 0.399 against the preregistered cutoff of 4.5. The phase rank was 0.3432 against a maximum of 0.003. Both windows were covered and neither met the minimum event score of 1.5. This timing prediction is a miss. No shift of its epoch, period, duration or aperture was attempted on the test observations.

The discovery-channel estimates are in `events.csv`. The C5 k2phot v1.0 data are from [ExoFOP file 448551](https://exofop.ipac.caltech.edu/tess/get_file.php?id=448551), supplied by Erik Petigura, with [k2phot source code](https://github.com/petigura/k2phot). The associated publications are Petigura et al. (2015), ApJ 811, 102 and Aigrain et al. (2016), MNRAS 459, 2408. The uncalibrated 2018 files were not used to pick the forecast.

The outcome SHA-256 is `d5a12005f33200d6f2581fa4147b7fde2faf2d7bd064c072f9660120ac7333ff`. To check the archived prediction, run `python verify_science.py` in the K2 directory. Add `--retrieve` to replay the original fit and held-out calculation.
