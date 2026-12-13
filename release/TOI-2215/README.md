# A 14.245-day transit candidate around TOI-2215

**TIC 425561347 · Private, AI-assisted archival analysis · 13 December 2026**

Start with [the standalone discovery note](TOI-2215.pdf). Open [the individual transit views](figures/visits.html), [the Sector 13 control-star comparison](figures/archive-controls.html) and [the sensitivity chart](figures/sensitivity.html) locally in a browser. All three figures work offline.

Seven visits in four TESS sectors predicted two earlier dips in an archived fifth sector. The simultaneous fit gives **14.24516767 ± 0.000025 d** and **2.62 (−0.19, +0.21) Earth radii** if the transit occurs on the bright K dwarf. The fitted midpoint at cycle zero is **2459044.13866 BJD_TDB**. The discovery clock, obtained using fewer data, is intentionally different. The 5.777-day TOI and the previously reported 2.216-day signal are separate.

The evidence supports an additional **candidate**. A public-record search found no report of the 14.245-day ephemeris in the checked material. This is a dated search result with incomplete indexing. No priority ruling, mass measurement, peer review, official name or submission is implied. [NASA Exoplanet Archive inclusion](https://exoplanetarchive.ipac.caltech.edu/docs/exoplanet_criteria.html) requires accepted peer-reviewed science.

## Reproduce from a clean copy

The two Python environments are intentionally separate. Commands below use a POSIX shell and Python 3.12, tested on macOS arm64. Put the environments outside the extracted directory. The main replay compiles the two local C++17 kernels in temporary directories. It defaults to `c++` and respects `CXX`. No API token is needed. Use an unmodified copy for verification.

```sh
python3.12 -m venv ../toi2215-main
../toi2215-main/bin/python -m pip install -r requirements.txt
../toi2215-main/bin/python reproduce.py --full
```

The offline replay verifies SHA-256 checksums, reruns the search for this target, performs a separate fit starting at the recovered peak, and compares the predictive likelihood, extraction, image, probability and community tables. Full mode also reevaluates the stored joint samples, 4,096 phase shifts, same-detector comparisons, LCO image fits, dwarf grid, radial-velocity limits, stellar-orbit tests and the timing forecast. Successful completion prints `Reproduction checks passed.` followed by a reminder about interpretation.

| Additional check | Command in the main environment |
| --- | --- |
| Faster replay with the blind period search and without the expensive extensions | `python reproduce.py` |
| Partial replay when no compiler is available, omitting the search and separate fit | `python reproduce.py --skip-compiler` |
| Also compare original archived TESS light curves and pixel products over HTTPS | `python reproduce.py --full --verify-download --verify-pixels` |
| Recheck all 65 QLP light curves including the target against MAST | `python controls.py --verify-archive` |
| Verify statistical weights directly from the stored branch log evidences | `python audit.py` |
| Check CHEOPS times and empirical ground-based errors from the saved trials | `python external.py` |
| Rebuild the nearby probability for each star without changing the model | `python nearby.py` |
| Check all 55 predicted events and the UTC conversion of 275 timestamps | `python forecast.py` |
| Refit a full ensemble from the archived noise calibration | `python fit.py --seed 143010` |
| Remeasure faint-source fluxes or recompute the empirical binary grid | `python neighbors.py` or `python dwarfs.py` |
| Rebuild the five note plots, detector comparison and sensitivity chart under `reproduced/` | `python plot.py`, `python control_plot.py` and `python risk_plot.py` |
| Check the draft metadata, parameters and graph against the numerical tables | `python community/check_drafts.py` |

The fit and full replay can be slow. The search and baseline are recomputed from the four discovery light curves. The simultaneous physical fit was originally sampled in four ensembles with seeds 143010–143013. Full mode checks the retained likelihoods and posterior summaries. To resample, use `fit.py` with one or more `--seed` arguments. Small differences in compiled numerics may change Monte Carlo paths. Preserve mismatches for inspection.

The network options are additional source checks. TPF files must match the archived bytes. TESSCut can regenerate a different header, so the checks also compare actual fluxes, uncertainties, quality flags and timestamps used. An unavailable archive or changed product should be investigated before substituting data. The local arrays, QLP control export and digests remain available when archives are down.

## Regenerate a TRICERATOPS integration

```sh
python3.12 -m venv ../toi2215-tr
../toi2215-tr/bin/python -m pip install -r requirements-triceratops.txt
../toi2215-tr/bin/python camera.py
../toi2215-tr/bin/python rerun_tr.py
```

`camera.py` regenerates star properties, detector positions, dilution factors, aperture flux fractions and required eclipse depths from the pinned scene and pointing data. The wrapper supplies the catalog rows, observed pixels, stellar assumptions and background population to TRICERATOPS 1.1.0. The library performs its own depth and probability calculations. The configured Gaia field replaces a live catalog query. No manually rescaled probability goes into the primary results.

The default fresh integration uses 1,500,000 Monte Carlo draws and seed 253099. Its individual FPP is 0.00076438441112 and its NFPP is 0.000000076827462458, both **fractions**. The paper quotes the means of replicated runs as **percentages**. To test another archived entry, supply `--config` and `--seed` from [the integration table](validation/integrations.csv). A single call only resimulates that entry. The full audit reconstructs every scenario probability from stored log evidences and checks every individual run and group, including failures.

The project limits are FPP < 0.01 and NFPP < 0.001 as fractions. [Giacalone et al.](https://arxiv.org/abs/2002.00691) give 0.015 and 0.001 for short cadence. Here, the two measured custom apertures with SOAR imaging give means of 0.0931% and 0.0829% FPP, with 0.00000712% and 0.000959% NFPP. Both use the same four discovery sectors. They cannot be multiplied. See [all cases](validation/summary.csv) and [the complete scenario evidence](validation/branches.csv.gz).

The archive contains **218 seeded integrations** in 45 configurations, with 223.4 million nominal Monte Carlo draws. Four configuration means miss at least one limit. For the custom apertures, all 154 runs across the 30 cases outside Joint C pass both cuts. The largest individual values there are 0.226% FPP and 0.0387% NFPP. The [joint tests](checks/protocols/2215_validation3.md) were specified separately before running them. The 45 configurations explore assumptions and reuse data. Counting passing runs cannot give a planet probability.

* Removing the imaging constraint from the standard aperture gives a mean FPP of 1.317%. This result relies on the observed SOAR contrast curve and its conversion.
* A quadratic trend and a separate high-noise test on the wide pipeline aperture exceed 0.1% NFPP. TIC 425561258, 62.61 arcsec away, accounts for more than 99.9% of the mean nearby probability in each. The measured TESS image and resolved SkyMapper constraints strongly disfavor that source. The narrower apertures were introduced after these failures. The hypothetical weight changes in columns `fp0` through `nf50` show sensitivity to the wide companion only. The unmodified `FPP` and `NFPP` are the primary results.
* [Joint C](checks/protocols/2215_validation3.md) combines 50% extra noise with uncertain red magnitudes and mismatched stellar properties. The core mean NFPP is 0.0109%. All five outer runs breach the limit, with a mean NFPP of 0.304%. The southeast star supplies 71.9% of that mean. The assumed TESS brightness ratio for Gaia 6756796546689632128 is 7,258 ppm. The [grid at the observed G contrast](checks/colours/synthetic.csv) reaches 586 ppm. The 12.4-fold discrepancy helps identify an unrealistic assumption. The [per-star table](validation/nearby.csv) shows how the probabilities split among sources without changing their weights. The `contribution` column is the mean probability for a particular source. The `share` column divides it by the mean NFPP of that case. Both are fractions. Modeled intrinsic flux ratios precede aperture losses and use the TESS band.
* The two closest sources inside 4 arcsec are disfavored by the localizations, apparent flux, eclipse shape and the [two-pair image experiment](checks/lco/METHOD.md). Their light is unresolved in an ordinary TESS pixel. Biased astrometry, unusual colors or a hidden source remain possible.
* A false-positive probability conditional on an astrophysical model cannot quantify a search-wide instrumental false alarm. LEO-Vetter raises noise-related flags in some reductions. The [off-time tests](checks/phase/qlp_summary.csv) reuse the same exposures. The second Sector 13 event is free of the other two predicted transits. The first overlaps one. The positional outlier in Sector 94 warrants caution. A second fully flagged Sector 94 window was excluded.

## What happens if sectors are removed?

The [sector omission check](checks/phase/subsets.csv) uses the same 4,096 phases in all 31 nonempty subsets of the five sectors for each reduction. It holds the discovery clock, shape and noise parameters fixed. Its score is depth divided by conditional error. The [protocol](checks/protocols/2215_sector_omissions.md) describes the information cut. The full replay recomputes the table from the light curves.

* Every sector has a positive fitted depth in both series. Shifted controls of either sign equal or exceed the prediction in three of five corrected single sectors, two of ten corrected pairs, one of five simple-aperture single sectors and no simple-aperture pairs.
* For all subsets of three or more sectors the dip at the prediction exceeds the control extrema of either sign. Omitting one sector gives corrected scores of 8.66–10.09 and simple-aperture scores of 11.63–14.14. Omitting two gives 6.71–9.43 and 8.46–13.03, respectively. These overlapping subsets measure dependence on individual sectors after selection. They do not give independent p-values.

## Scope and provenance

| Location | Purpose |
| --- | --- |
| [Photometry](inputs/sources.json), [pixel products](inputs/pixels.json) and [control stars](inputs/peer13.json) | Public product URLs, IDs, SHA-256 and the compact exposure arrays used here |
| [Protocols](checks/protocols/) and [four-sector forecast](inputs/prediction.json) | Local decision record. The coarse test preceded retrieval of the earlier data. The refined prediction preceded examination of their measured results. No independent timestamp service was used. |
| [Posterior](checks/summary.csv), [visit depths](checks/depths.csv) and [archive prediction](checks/predictions.csv) | Marginal fit summaries, local tests and shared-draw predictive gains |
| [Scene](checks/scene/), [color grid](checks/colours/), [LCO](checks/lco/) and [orbital alternatives](checks/eclipses/) | Resolved observations, model sensitivities and false-positive checks |
| [Search records](checks/priority/README.md), [query log](checks/priority/searches.json) and [attachment index](checks/priority/files.csv) | Cross-identification by position, alternate names and period, including literature and community records |
| [Other time series](checks/coverage/README.md) | The retrieved CHEOPS visit missed these transits. The ground-based survey errors are too large to corroborate them. |
| [Follow-up tables](checks/followup/) | Predicted times conditional on the linear ephemeris and current time standards. No observing time is reserved. |
| [ExoFOP note](community/ExoFOP-summary.md) and [Skydex draft](community/skydex/findings/tic-425561347-14d245.md) | Private review materials. The ExoFOP parameter draft needs a published paper URL and a fresh suffix check before any upload. |

The package replays the selected target. It does not repeat the survey over 8,103 targets, reconstruct every reference catalog from scratch, rerun every Monte Carlo draw, regenerate CHIRON velocities from the raw spectra or certify absence of earlier publications. The primary pipeline, auxiliary scripts, intermediate summaries and historical tests are in the parent repository. Several tests reuse TESS data and stellar priors. Archive timestamps in the protocols record local chronology.

The note was typeset with Typst via `python book.py` using Charter, Georgia, Arial and Menlo. Rebuilding the document writes to the package. Do so in a separate copy after verification. Missing fonts affect typesetting only. See the final PDF page and individual input manifests for credits to NASA TESS, MAST, SPOC, MIT QLP, ESA Gaia and DPAC, ExoFOP contributors, LCO, SkyMapper, SOAR and the other data and software providers. No public release or upload is authorized by these files.
