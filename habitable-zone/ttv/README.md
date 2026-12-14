# A chronological Kepler timing search

This release documents a search for additional low-mass planets using **published Kepler transit times**. No new transit photometry, TESS timings, K2, MEarth or radial velocities enter this timing search. See STATUS.md for the scientific outcome. No object in this release can be claimed as a new validated or dynamically confirmed habitable-zone planet from discovery data alone.

## Offline reproduction

Use the release directory and a Python 3.12 environment with the packages in requirements.txt. No network access is needed for any check once the packages are installed. The original build used a single numerical thread on Apple silicon. Reproduction creates a disposable directory inside the release, so it needs local write permission.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py
.venv/bin/python reproduce.py --full --extensions --exact
```

The short command verifies signed files and all manifests, rebuilds the discovery table, outlier flags and ancillary shape joins from filtered public responses, exercises signed synthetic controls and replays an already released test if included. It never makes a request for a verification observation. The full command adds the periodograms, paired clocks, circular and eccentric perturbations, injected planets, sign and block controls, nonlinear integrations and aliases, variance propagation, forecast, orbital stability checks, single-clock analyses, the Kepler-1512 host reassessment, and post-test diagnostics. The full calculation can take several minutes on one core. The exact option requires identical generated tables byte for byte except acquisition times. Without that option the script also accepts small numerical differences when platform arithmetic varies. Numerical fits sensitive to starting conditions may still differ across platforms. The authoritative test always uses the original signed forecast.

The starting population and public metadata are frozen. Code that originally assembled those tables is preserved for audit. The earlier-sky exclusion lists, ancillary observatory inventories and large repository snapshots are external inputs to that selection. Their hashes are preserved rather than redistributing them. The offline check starts with the frozen allocation and raw permitted public responses. It does not requery live catalogs, repeat online literature searches, or recreate the private timestamp history.

The Kepler-1512 host probabilities and stellar parameters come from [Evans et al. (2024)](https://arxiv.org/abs/2409.02223). The numerical calculations use the tabulated values in triple1512.py, with a SHA-256 receipt for the article. For privacy and relevance, unsealed ExoFOP HTML excerpt lists in metadata/priority retain only public candidate-count lines in this distribution.

## Where to look

* PLAN.md and split.json establish the chronological split, exact KOI predicates and selection rules. sample.csv contains all the selected stars' KOIs. Only request=True rows contributed individual transit times.
* train/ stores the 14 server-filtered discovery responses with request receipts. The metadata/flags_* and metadata/shape.tsv tables use the same temporal restriction. discovery.csv, flags.csv and flag_audit.csv are checked joins. The archive time offset is **2454900 days**. Treating it as BKJD would shift times by 67 days.
* oscillations.csv and joint.csv test periodic and opposed-phase timing behavior. dynamics_base.csv, dynamics_clean.csv and eccentric.csv compare trial perturbers using projected residuals. injections.csv is off-grid simulation work at the original discovery cadence. A strong template or synthetic recovery does not identify the true mass or frequency in the real star.
* challenge.json, model_power.json, exactnull.json, stress.json and transit_capacity.json document alternatives, sensitivity and transit feasibility. The discarded initial Kepler-436 numeric fit used inadequate step sizes. Only the corrected challenge.py result is used. The first attempt is preserved separately as challenge_initial_unusable.json for transparency.
* minority.json, full296.json, quality.json, chopping.json, forward296.json, test_sources.json and stability.json record partial fits, five- and six-planet integrations, alternative selection cuts, analytical conjunction terms, extrapolation, controls and short integrations. A formal least-squares uncertainty at one local solution is not a marginalized mass posterior.
* pre296/PROTOCOL.md and pre296/lock.json specify a single prospective comparison of disjoint timing events. All synthetic control checks are identified explicitly. power296.json is a supplementary simulation made after freezing the rules. Its estimates are conditional on the assumed mixtures and errors. It uses no measured verification events. Timing forecasts for the putative body itself are illustrations at edge-on inclination.
* metadata/priority/ holds public index summaries and request receipts. These are an initial prior-art screen. ExoFOP file indexes are not an inspection of all uploaded content. Raw target JSON and HTML are excluded from the portable copy to minimize redistribution of user information. Catalog matches must be interpreted per signal.
* geometry.csv and geometry_summary.csv report theoretical TESS camera visits only. The observatory, HST, ExoClock directory and Kepler file-availability entries are metadata. They do not demonstrate on-sky coverage of particular transits or independent timed events.

## Sources and conventions

[Holczer et al. (2016)](https://doi.org/10.3847/0067-0049/225/1/9) supply expected transit times, observed minus calculated residuals and errors in minutes and flags. Rows from [VizieR table 3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/225/9/table3) are filtered on expected centers before retrieval. [Kane et al. (2019)](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/157/171) provide visual timing assessments. Selection uses NASA Exoplanet Archive Kepler DR25 and confirmed-planet metadata, [Berger et al. stellar properties](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/159/280) and [Kopparapu et al. one-Earth climate limits](https://doi.org/10.1088/2041-8205/787/2/L29). The resolved Kepler-296A example uses [Barclay et al. (2015)](https://arxiv.org/abs/1505.01845).

Numerics use [TTVFast](https://github.com/kdeck/TTVFast) in Jacobi elements. The independent analytical check follows [Deck & Agol (2015)](https://doi.org/10.1088/0004-637X/802/2/116). Short point-solution integrations use [REBOUND WHFast](https://arxiv.org/abs/1506.01084). The models omit the stellar companion's direct perturbation, stellar activity, mutual inclination, full eccentricity distributions and long-term evolution. Source identifiers and query hashes in this release take precedence over these explanatory links.
