# Seven-star UVES feasibility audit and three-star historical discovery test

**No signal cleared the registered discovery screen.** This release ends before testing any UVES measurement. It preserves a subthreshold feature for an explicitly separate exercise. None of the periods here establishes a new planet.

## Outcome

| Host | Usable D nights | Highest residual period (d) | K (m/s) | Nominal M sin i (Earth) | Local K/σ | Weekly adjusted p | 30-day adjusted p |
|---|---:|---:|---:|---:|---:|---:|---:|
| GJ 433 | 78 | 34.1275 | 1.37 | 4.17 | 3.27 | 1 | 1 |
| GJ 357 | 54 | 57.8084 | 2.56 | 7.64 | 3.52 | 1 | 1 |
| GJ 821 | 47 | 25.9051 | 2.67 | 6.19 | 4.03 | 0.198 | 0.145 |

Each local amplitude ratio is conditional on a selected frequency. The search-wide statistics compare the strongest improvement anywhere on each star's full HZ grid with 8,191 blocks of random sign draws and then apply a three-star correction. Nominal minimum masses assume circular orbits with the adopted stellar parameters. Stellar inclination and planetary inclination are unconstrained. Repeated devices or reduction methods for the same exposure do not supply independent evidence.

The GJ 433 feature was also vetoed by an activity harmonic and had a fixed-period R′HK diagnostic p of 0.0033. GJ 357's long feature lies close to its known 55.661-day planet. For GJ 821 (Wolf 918), signed HARPS and HIRES projections were +2.61 and +3.43 standard errors. Separately fitted phases differed from the shared fit by −0.011 and −0.032 cycle. They are fit on discovery data. The HARPS projection has only 11 accepted nights, and the BERV and Na D1 diagnostics have local p of 0.037 and 0.048. The 51.877-day third-ranked peak is close to twice the leading period. Additional activity and sampling explanations remain viable. The 86.2-day rotation is reported by [Engle & Guinan](https://doi.org/10.3847/2041-8213/acf472). [Tuomi et al. Appendix A.52](https://doi.org/10.48550/arXiv.1906.04644) flags a much longer near-year feature. Any exploratory forecast must preserve this formal discovery failure.

## Calibration and caveats

The [NASA Archive](https://exoplanetarchive.ipac.caltech.edu/overview/GJ%20357) GJ 357 b conjunction template produced signed z of +2.58 and reversed z of −2.58. The GJ 433 b check failed in the registered orientation (−7.58, reversed +7.58), although the 7.3705-day unconstrained phase was strong at K/σ 8.54. The published [Delfosse et al. solution](https://www.aanda.org/articles/aa/pdf/2013/05/aa19013-12.pdf) uses T0 = 2454287 ±1 d and ω = −156° ±54°. At its 7.3709-day period the best empirical discovery phase differs by about 157° from the nearly circular template. Orbital argument convention and the large ephemeris errors are possible explanations. The diagnostic remains a signed failure. Any future empirical calibration must predict external velocities from discovery data only and preserve the original sign check.

The two-sided injections recovered 2 of 64 three-Earth-mass trials and 44 of 64 ten-Earth-mass trials under the adopted recovery rule. These exploratory sensitivities use selected phases with alias exclusions, real residuals and the same grids. They provide no occurrence-rate bound. The discovery nuisance fit, aliases and instrument-specific coherence checks are documented in [UV_DISCOVERY.md](UV_DISCOVERY.md). [UV_TIME.md](UV_TIME.md) describes earlier stages. Its quoted descriptive 35-star count is superseded by 39 distinct labels in the verified VizieR index.

## Audit trail and replay

The calendar covers 486 full-BJD timestamps from [Butler et al. Table 2](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/158/251). The data selection contains only 81 HARPS RVBank and 106 CLS dates and velocities for the three selected stars. No UVES errors or velocities occur in these projections. A prior holdout in any approved alternate reduction excludes the night. All four other targets, 318 eligible future UVES rows and nine discovery-common UVES rows remain outside this measurement release. All archival timing failures and corrections are retained. The nominal calendar-power calculation was optimistic by design.

From the release directory, run `python -B uv_replay.py --local`. It validates static, timing, transport, discovery and release hashes, reconstructs nine cadence and sensitivity tables and ten discovery output tables in a temporary directory within the release, then compares them against their recorded versions. No network requests or archive credentials are required. Replay uses the preserved public projections and operational receipts. It does not reissue VizieR requests or refetch the historical bulk tables. The original access code remains available for provenance. Results are in [the discovery output folder](uves/results) and [gaps.csv](uves/gaps.csv). The projected tables include conditional diagnostics and aliases to support further review.
