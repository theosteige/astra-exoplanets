# Cool K2 hosts across K2, TESS and CHEOPS

No new planet survived this study. Neither of the two exploratory dimmings passed the independent K2 Campaign 18 test. These forecasts must not be submitted as candidate planets. Test products remain distinct from discovery products.

## Archive allocation and depth

The catalog-only pass found 401 cool stars with a known or candidate inner signal and an estimated optimistic inner edge at or below 130 days. We excluded overlapping branches and earlier tests, leaving 278 targets (116 confirmed hosts and 162 K2 candidate hosts). We excluded all TESS products at three further positions near parallel FFI fields. The allocation at 8b9db9862b76ec3eaaaeb680ce36ce9f8829079d preceded new measurements. Earlier TESS discovery photometry is reused only in discovery.

The [NASA K2 catalog](https://exoplanetarchive.ipac.caltech.edu/) supplies physical priors and epochs. The optimistic-to-conservative flux boundaries use the one-Earth-mass Kopparapu polynomials. Radius-based mass proxies and catalog differences affect the derived periods and approximate radii. The search spans the optimistic zone between 5 and 215 days where permitted by each star. Most hosts have only partial coverage.

The discovery ledger contains 283 K2 campaigns in [K2SFF](https://archive.stsci.edu/hlsp/k2sff) and [pipeline PDCSAP](https://archive.stsci.edu/missions-and-data/k2) and 579 TESS sector pairs on 225 targets. Of the TESS inputs, 475 use two-minute SPOC products, 82 use QLP and 22 use TGLC. Twenty-eight allocated TESS visits were unavailable. The two K2 reductions share photons. The 33 reserved K2 campaigns, 160 TESS visits and 97 CHEOPS archive entries were excluded from discovery. CHEOPS entries can include multiple processing versions of one observation. A published Skydex article described phase-folded C5/C16/C18 data for EPIC 211407755. C16 on that EPIC was removed from prospective use. This leaves 194 hosts with a potentially independent space-based observation, without guaranteeing useful timing or sensitivity.

## Search and vetoes

The paired event search found 32,801 trial peaks including both signs and repeated reductions and ran 10,111 local fits. A second search evaluated 740 individual K2 features, then tried 1,010 TESS frequency fits for 134 weak or strong anchors. This secondary search did not require a stand-alone threshold crossing in the TESS series. Both stages use trapezoidal templates, catalog masking, duration-scaled local detrending, and an affine baseline with a mixture of eight covariance models to stress promising clocks. Scores are for ranking. They lack a global trials correction.

At fixed catalog periods and epochs, 19 of 25 deliberately unmasked controls reached a profile score of at least 5 in both K2 reductions. Zero did so at the opposite sign. Searching within a full duration of the catalog phase also yielded several spurious brightening peaks at transit shoulders. Tightening the comparison to the first and last predicted centers within 0.30 duration left 15 matched dimmings and zero brightenings in both reductions. These controls measure useful sensitivity on the discovery sample only.

Among outputs clearing the main screen, none predicted a reserved observation. The 12 dimming rows across the searches came from three hosts. They are not 12 independent signals.

- [K2-239](https://exoplanetarchive.ipac.caltech.edu/overview/K2-239) showed apparent 20.22 and 23.34-day signals. Their epochs disagree with the tabulated inner ephemerides. Both K2 reductions show additional dips at the intervening 10.1114 and 7.7792-day clocks. Their additional fixed log likelihood gains are 12.0 or larger in both reductions. These periods are close to the known d and c periods, respectively. One other apparent clock combines dips from the two families.
- [G 9-40](https://exoplanetarchive.ipac.caltech.edu/overview/G%209-40) showed a two-event 55.096-day hypothesis. At the next K2 cycle the target was already transiting at planet b's known phase. The unmasked K2SFF depth exceeded the median of 11 other b-transit templates by just 91 ppm, with 141 ppm robust scatter. The first feature was about 1,104 ppm. PDCSAP has fewer unflagged samples at the overlap, a 484 ppm excess and 262 ppm comparison scatter. Other K2 channels show simultaneous anomalies at the first feature. We rejected this clock.
- [K2-233](https://exoplanetarchive.ipac.caltech.edu/overview/K2-233) showed several matches at the same portion of TESS Sector 91. Around BJD 2460782.0015 the linear-template depth was about 2,954 ppm in the corrected series and −237 ppm in aperture flux. The sign discrepancy persists under alternative baselines. This fails the same-photon reduction check.

## Independent falsification

Two subthreshold dimmings and one brightening were selected from both search methods under the same additional criteria after inspecting discovery data. Their [locked test definition](kbridge/prospective/protocol.md) and 41 forecast epochs were committed at 89709264c5529dedb14d838ef549ce2d6e206d24 before Campaign 18 retrieval. These dimmings had central catalog-based radii of about 2.52 and 2.55 Earth radii, already above the requested limit. The controls share observing campaigns, not independent estimates of reliability.

| EPIC and event | BJD TDB ± days | Forecast ppm | SFF / PDC fitted ppm | Off-time upper-tail fraction |
|---|---:|---:|---:|---:|
| 211390903 dimming | 2458284.08350 ± 0.01715 | 1051 | 342 / 210 | 0.1875 |
| 212012119 dimming | 2458293.20264 ± 0.01261 | 1144 | −143 / −143 | 0.8246 |
| 211818569 brightening | 2458260.72795 ± 0.00860 | −1430 | +215 / +250 | 0.8401 |

Positive ppm denotes dimming. The JSON test record expresses each fitted depth relative to the hypothesized sign. We reversed the brightening row for the table. Both dimming epochs were covered. Both reductions preferred the null over the fixed depth prediction in all three trials. The two disputed central radius estimates are screening values, not measurements of new planets. The confirmed positive controls K2-121 b and K2-275 b and c all passed in both reductions. EPIC 211390903.01, a catalogued inner candidate, failed to recover at its catalog ephemeris. Ephemeris error is a possible cause. Its candidacy is not adjudicated here. The 1,246 eligible paired time shifts quantify within-campaign backgrounds, not a survey-wide validation probability.

The identifier and period filters cover NASA, TOI/CTOI, prior public parameter snapshots, archive TCEs, H Company public text files, the Exofinder repository and Skydex findings. Raw ExoFOP metadata was examined for eight high-interest hosts. The filenames and model checks do not establish public novelty. Uploaded time series were left unopened. Full literature and uploaded-file review, pixel localization, companion elimination and false-positive probability analysis remain incomplete for every new signal. No discovery passed an independent test, so the numerical work does not support a planet or a statistical validation.

## Replay

Run from the assembled outer directory with Python, NumPy, SciPy, pandas, Astropy, requests and a C++17 compiler. Use one BLAS thread for a stable numerical comparison. Raw curves are fetched into a temporary subdirectory and removed at exit.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -B kb_replay.py
python -B kb_replay.py --tests --discovery
python -B kb_replay.py --all-stars --tests
```

The first command checks both SHA-256 manifests. The second verifies the six public C18 products and the seven tests, and reruns the control and main diagnostic subset of 28 hosts. The last reruns all 278 hosts. The optional `--local-root` path points to a compatible populated raw cache. Replay starts from the immutable public-catalog selections, not live re-querying of mutable catalogs. Inactive 404s are historical entries. Reproduction verifies the signed search summaries, control results, time-shift scores and original raw-archive digests. The exploratory background checks and the observational allocation are stored in the manifests. The local full-host path and a public re-download of all tests and 143 discovery products on the 28-host subset both passed. This is a negative-result archive.
