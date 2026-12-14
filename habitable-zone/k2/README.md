# Archival K2 search for small temperate planets

This directory records a search, with no claim of a validated new planet. The positive controls are known systems. A periodogram peak by itself cannot establish a planet, locate its source or establish novelty.

One of the five prospective K2 timing tests recovered its predicted signal. [EPIC 211904757](findings/secondary/211904757/METHODS.md) had five discovery events in C5 and C18, followed by three predicted events in C16. The C16 EVEREST score was 7.18. The K2SFF score was 7.19 and the PDCSAP score was 1.67. These are three reductions of the same K2 measurements. Direct recovery and injected-source localization support a candidate. Statistical validation, a habitable-zone classification with stellar uncertainty and a public novelty determination are separate issues.

For the focused replay, install `requirements_211904757.txt` and run `python run_211904757.py --reproduce --selection`. The preregistered misses remain visible for [EPIC 211756629](findings/epic211756629/outcome.md), [211840179 and 211693763](findings/c16_pair/outcome.md) and [212609826](findings/secondary/212609826/METHODS.md). A miss records a failed forecast under the frozen rule. It does not exclude all alternative planets or timing models.

## What can be replayed

Use Python 3.12 with a C++17 compiler and the packages in `requirements.txt`. The tested interpreter was Python 3.12.13. Run commands from this directory. Numerical kernels use one CPU thread. The first full run needs network access and roughly 3 GB available for products and intermediate calculations. A fresh working copy avoids reuse of any earlier local experiments.

```sh
python -m pip install -r requirements.txt
python run_k2.py check
python run_k2.py controls
python run_k2.py all
```

- `check` verifies the frozen design, stellar metadata digests, calibration plan, positive-control seal, close-pair list and selected decision calculations offline.
- `controls` reconstructs six positive-control predictions, compares their stored draws and evaluates the original withheld light curves. It uses the hashes recorded at the first retrieval.
- `outcomes` checks the sealed science records without fetching additional data.
- `all` adds the primary search, targeted discovery-product checks, PDC search, external-recovery sample, blocked sample, EVEREST pass and additional cool-star pilot. Those stages can be run individually as `primary`, `checks`, `pdc`, `external`, `blocked`, `everest` or `latek`. It never requests a science target's separately reserved campaign. Raw downloads stay in `archive/`, numerical intermediates in `tmp/`.
- A current metadata comparison can be run separately with `python public_index.py refresh`. The public catalogs change. A changed source or changed target list must be recorded as a new snapshot before interpreting any difference.

## Design and data access

The primary design has 5,144 science EPIC identifiers plus 12 control systems. For stars visited twice, the first visit is for discovery and the second for testing. For the 664 stars visited in campaigns 5, 16 and 18, discovery uses 5 and 18. Campaign 16 tests the interpolated timing prediction. The 5,820 primary discovery products are [K2SFF](https://archive.stsci.edu/hlsp/k2sff) v1 default-aperture light curves from MAST. The split was frozen before acquiring the science discovery products. EPIC 211579112 (known K2-332 b) had been checked for file format before the split.

Two later designs add 1,553 EPIC identifiers with targeted TESS coverage listed in public metadata and 8,000 selected stars without that indexed coverage. We identified them without reading TESS fluxes. Across these designs, 178 stars have separate K2 subcampaigns. Discovery uses C112 and leaves C111 closed. Of the others, 1,539 require an independently registered external test and 7,836 are assigned a 19-day K2 timing test. The latter half-open interval begins 28 days after the first K2SFF timestamp. The service transmits the whole ASCII file. The reader hashes it while streaming and discards lines in this interval by timestamp before parsing a flux value or persisting the file. A time block in one instrumental reduction shares its detrending history with the training sample. A successful blocked test would still need separate archival evidence.

All assignments are immutable in `design/`. The primary seal is `f6e8aa2b691fd69bbeb1df431d11111230fcf3826b5e1e9e338a6f5b4258346e`. The two extension seals are `9e0ac56404267d724c5763010558582276489fffc0dc71a98493bf6c554c951b` and `e3aae334315e43c9a83ee3e4124c89498dbe2eb84776749ce2ceea51fc1bb76e`. A digest preserves byte identity. It does not provide an independent timestamp. Input ledgers record per-product digests and exclusions.

The public [NASA K2 targets and K2 planets/candidates](https://exoplanetarchive.ipac.caltech.edu/docs/K2Mission.html), [Hardegree-Ullman et al. stellar data](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/247/28/table1), [ExoFOP EPIC/TIC crossmatch](https://exofop.ipac.caltech.edu/tess/k2ticxmatch_20210831.csv.gz) and MAST TIC catalog provide target metadata. The spreadsheets in `design/` freeze these inputs after selection. The single-visit metadata table preserves exclusions applied to avoid active TESS searches. Coordinates, TIC identifiers, Gaia source identifiers and 2MASS names require separate checks. The initial three cohorts contain 14,709 EPIC identifiers and 14,708 distinct assigned TIC identifiers. EPIC 211944676 and 211944670 share TIC 178246933. `findings/pairs.csv` flags separations within 60 arcsec and possible exposure overlap. It deliberately overflags spatial neighbors whose withheld time blocks coincide. A flagged overlap needs a contamination audit or an independent archive before using a held-out success.

## Search and limitations

The first pass uses K2SFF corrected flux in parts per million and BKJD, equivalent here to BJD TDB minus 2454833. Known planet ephemerides are masked in the residual search. Controls are processed separately without masks. The kernel fits an exposure-integrated trapezoid with a local quadratic baseline at intervals of a third of a long cadence. It considers sparse event pairs, including integer cycle aliases across campaigns. It penalizes depth scatter, unequal event leverage, conflicting parity and missing events. The same steps run on brightenings and dimmings. Absolute scores serve only for triage.

A second pass flags cadences with shared departures across independent discovery targets, updates stellar priors and repeats the search. Local fits compare several detrending choices, event depths and leave-one-out scores. The [Kepler mission products](https://archive.stsci.edu/missions-and-data/k2) and [EVEREST](https://archive.stsci.edu/hlsp/everest) checks use the original discovery exposures. They diagnose sensitivity to detrending. They cannot serve as independent recoveries or provide independent likelihood factors.

Approximate radii use the square root of the fractional depth and an adopted stellar radius. Flux estimates assume the nominal bolometric luminosity, Kepler's third law and a circular orbit. The code uses the one-Earth-mass [Kopparapu et al. (2014)](https://arxiv.org/abs/1404.5292) coefficients for recent Venus, runaway greenhouse, maximum greenhouse and early Mars. Triage quantities ignore uncertainties in stellar parameters, unresolved light, impact parameter and eccentricity. A final inference must propagate these uncertainties and check the allowed temperature range. The injected controls intentionally use the search template. Their recovery fractions can overestimate real completeness.

The identifier screen includes NASA, ExoFOP TOI and CTOI, [H Company](https://zenodo.org/records/24033274), [Exofinder](https://github.com/colindm/exofinder), [Skydex](https://github.com/macrogrants/skydex), and [Lastovka et al.](https://zenodo.org/records/23504163). Its exact scope and hashes are in `findings/identifier_hits.json`. The screen cannot establish novelty. Additional target-level checks include direct catalog lookups, raw ExoFOP metadata including file descriptions and tags, literature, alternate names, neighboring EPIC identifiers and citizen-science posts. No rejected trial has a complete public-novelty certification. Files that could contain withheld data were left unopened.

## Control forecasts

The six forecasts for five known stars were frozen before opening their reserved observations. The SHA-256 of `findings/controls/seal.json` is `f5b4039694300182c19a4ceefe1901ea9a2f402750e516b98340c4475d56f66d`. The rule in `control_protocol.md` required an off-phase calibrated score of at least 4 and one-sided phase rank below 0.005.

| Known signal | Campaign | Score | Phase rank | Outcome |
|---|---:|---:|---:|---|
| K2-124 b | 16 | 34.701 | 0.000673 | recovered |
| K2-343 b | 16 | 6.958 | 0.001621 | recovered |
| K2-343 c | 16 | 11.481 | 0.000564 | recovered |
| K2-332 b | 18 | −0.565 | 0.729489 | missed |
| K2-117 c | 18 | 7.688 | 0.001041 | recovered |
| K2-95 b | 18 | 14.141 | 0.000443 | recovered |

In the twelve systems, the initial top lists matched 21 of 25 confirmed catalog entries, including 21 of 24 transiting controls. The misses include K2-3 d, K2-133 e and K2-117 b. K2-18 c is an RV detection. The broad discovery matching window also accepts some neighboring brightening peaks around real transits. The phase ranks use correlated shifts and are descriptive. Neither these controls nor the search scores imply a false-positive probability.

See `findings/multi_checks/` for the individual measurements, catalog evidence and rejection decisions.

## Additional discovery checks

The [EVEREST v2 catalog](https://archive.stsci.edu/hlsp/everest) supplied corrected FCOR time series for 640 of 642 assigned stars. These are a subsample of the primary search. The input ledger lists both exceptions. EPIC 211402904 C5 was unavailable and EPIC 210644048 C4 had only three usable positive fluxes. The 628 science stars produced 6,260 fitted trial clocks. For every sign, the analysis fits local baselines, checks individual-event support and measures sensitivity to a free step or slope in each uninterrupted pointing interval. The period search treats dimmings and brightenings symmetrically. The resulting noise is asymmetric. Very large brightenings, including flares, can yield large scores.

- `findings/everest/trials.csv` preserves 3,033 dimming and 3,227 brightening trials. Correlated aliases can occur for the same star.
- `reset.csv` and `reset_events.csv` record the pointing tests, including controls. The information ratios quantify the loss of sensitivity after adding local baseline parameters.
- `cross_reductions.csv` contains 380 dimming and 1,166 brightening trials that survived intermediate filters and had measurements from multiple reductions. Other than the sign reversal, the same rules apply. The leading dimming with at least three events, approximate radius below 2.55 Earth radii and worst reduced depth scatter below six was EPIC 211904757. Its weakest reduction scored 6.78, falling to 4.83 when its strongest supporting event was omitted. The same cuts admit brighter flares at larger scores. These discovery scores establish neither a false-alarm rate nor a planet probability.
- EPIC 212681560 at 58.351 days gave an FCOR score of 14.58 dominated by two isolated cadences near gaps. Its K2SFF score was −0.93. EPIC 211695088 at 27.335 days scored 6.52 in FCOR and 3.18 in K2SFF. Its weakest reduction scored 2.02. Both were deprioritized without using the reserved campaigns.
- In the twelve control systems the EVEREST top lists include a dimming match to 21 of 25 catalog entries and a brightening match to 16. The wide control-matching window admits nearby features in the opposite direction. This is why the held-out forecasts are reported separately.

The independent late-K and cool-star pilot selected 323 additional stars after public-identifier, temperature and overlap checks. Its 465 discovery PDCSAP products yielded 610 signed trial clocks. The roster and the prior-match flags in `findings/latek/identifier_hits.csv` remain separate so that the two indexed targets are visibly flagged even though they are retained for the discovery analysis. Two-event candidates across long seasonal gaps have many viable aliases and can predict no usable event in the designated test. No independent discovery was established in this pilot.

The [single-campaign diagnostics](findings/phase_checks/README.md) explain the alternate-reduction byte ranges and two prior reports that changed the triage. Scripts that require auxiliary, evolving catalog snapshots or another survey's enrollment list are retrospective selection aids. The frozen tables and input digests provide the entry points for replay of the time-series searches. Reusing the discovery data at a second period, cadence mask or extraction is always exploratory.
