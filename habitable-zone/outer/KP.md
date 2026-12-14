# Keck Planet Finder availability and orbital windows

**No science-star velocities were opened.** The sample lacks evidence for a long enough series of publicly reduced data to run the proposed two-stage experiment. No candidate or exclusion of planets follows from this exercise.

## Availability

The [time allocation](KP_TIME.md) led to 3,463 distinct public raw exposure identifiers from the Keck Observatory Archive. Of these, 46 belong to a separate calibration star and 3,417 to six science targets. Repeated visits on a single night do not provide independent phase coverage. The analysis joined observations separated by at most 0.55 days and excluded a whole group when an earlier projected observation from another survey occurred within 0.6 days. GJ 411 lost 32 exposures. [The summary](kpf/summary.csv) gives the usable groups and availability flags. The [earlier-project distances](kpf/distance.csv) and [exposure proposals](kpf/proposals.csv.gz) refer only to metadata.

The public [KOA KPF guide](https://koa.ipac.caltech.edu/UserGuide/KPF/reduced_data.html) describes a Lev2 link in each eligible row. The PyKOA listing route returned connection errors. The anonymous public More Search Options form and its standard one-row result table worked. A generic link in the instructions does not establish product availability. Each availability flag requires an exact matching identifier and linked reduced-product route in that row.

The first, middle and latest eligible nights were tested on each star, choosing the longest available exposure per night. Only four of 18 probes returned such a link. All four were from the latest nights. Neither GJ 411 nor GJ 3929 had one in any of the three sampled rows. This is a sample of availability. Earlier backfilled products and missing current products are both possible.

[KOA announced ingestion of Level 2 KPF products on 10 April 2025](https://koa.ipac.caltech.edu/news.html). After that date, the six targets have 5, 8, 7, 1, 0 and 12 eligible nightly groups, respectively. Even if every recent raw observation were reduced, this yields too few nights to split. Of 138 previously screened labels, 48 have [any recent observations](kpf/recent.csv) under the same age, exposure and publicity filters. No label has more than 17 recent dates. Earlier holdings could change this conclusion if availability expands.

A single anonymous public calibration product for HD 52711, KP.20251229.43257.20_L2.fits, was streamed in memory. Its 4,461,120 bytes have [SHA-256 and six identity checks](kpf/calibration_3.json). Its RV extension has per-order velocities, errors, CCFBJD, calibration and sky columns. The header has combined and slice-specific CCD fields. Only identity and schema were retained. No numerical velocities or uncertainty estimates were extracted. One calibration file could not establish a nightly error floor. No download package, preview, email, login or restricted resource was used.

## Conditional sensitivity

[The simulated split](kpf/prospects.csv) treats every nonconflicting raw night as if a common-quality reduction existed. It uses 1,401 log-spaced optimistic HZ periods per target, with a coarser 161-period grid to choose between chronological and paired-block reserves. The model projects a constant and trend, quadrature terms at catalogued shorter periods and curvature for a known long companion. The minimum eigenvalue of the projected sine-cosine information determines the weakest-phase sensitivity. In each subset the largest phase gap must be below 0.35 or 0.37 cycles, the normalized minimum information at least 0.23 or 0.18 and the baseline at least two or one cycles, respectively.

The alias screen uses the year, half-year and monthly periods, plus half, fundamental and double frequencies of known planets and activity or candidate signals with both first annual sidebands. Any separation under half an inverse discovery baseline is flagged. The spacing calculation tests the radial excursions of each known orbit against a circular trial body at its minimum mass, screening separations under 3.46 mutual Hill radii. It uses circular proxies for missing eccentricities and 10 Earth masses for a missing companion mass. These diagnostics do not establish stability, completeness or uniqueness. The power proxy is the *maximum tolerable* independent nightly RMS in m/s for nominal discovery and recovery signal-to-noise of five and three. It omits activity, instrumental changes, eccentricity, imperfect removal, data losses and the trial penalty.

- HD 219134 includes six [NASA archive clocks](https://exoplanetarchive.ipac.caltech.edu/overview/HD-219134), including disputed 94.2 d, plus [42.3 d activity](https://pureadmin.qub.ac.uk/ws/portalfiles/portal/48391151/he_HARPS_N_Rocky_Planet_Search.pdf#page=8), [22.83 d activity](https://doi.org/10.3847/0004-637X/821/2/74) and alternative periods. The annual sideband of 94.2 d falls near 127 d. Only 139.52–161.62 d passes all nominal diagnostics for a ten-Earth-mass orbit using the best proposed split. The highest tolerable noise is about 1.02 m/s for ten Earth masses or 0.31 m/s for three.
- GJ 411 includes the 12.94 d and 2,946 d companions, the [possible 215 d clock](https://doi.org/10.3847/1538-3881/ac5c47) and 56.16 d rotation. The widest surviving interval is 31.10–47.10 d. The best nominal noise ceilings are 2.09 and 0.63 m/s. The 215 d signal is an additional nuisance component in the fit and a hypothetical circular companion in the spacing calculation.
- Other stress periods include [HD 166620 rotation](https://doi.org/10.3847/1538-4357/ae4d3b), [HD 32147 annual and activity signals](https://doi.org/10.3847/1538-3881/abd639), [GJ 3929 activity](https://doi.org/10.3847/1538-4357/ac8480) and an [ExoFOP community clock](kpf/public/claims.json) for TOI-2274. All surviving intervals are in [the window table](kpf/islands.csv).

Only the preliminary [public catalogue and community checks](kpf/public/reports.json) were carried out. No full novelty audit was triggered. There were no planet fits or signed recovery tests to evaluate.

## Registrations and replay

The following remote commits preceded their respective public requests.

| Step | Commit |
| --- | --- |
| [Identity and time projection](kpf/time_lock.json) | d339821eee6636a69c13dd0020ff2ed82f231f9a |
| [Anonymous form](kpf/listing_lock.json) | a2d90fa03324d5900683135b433f66161624cef5 |
| [Embedded result rows](kpf/product_lock.json) | 165f3ae2e931b57fe23cf01f6768be208da8dde1 |
| [First calibration request](kpf/calibration_lock.json), stopped at the two-letter instrument code | d26e4b374b78aaf5d9100b3c75ac53128bd58e21 |
| [Exact instrument code](kpf/calibration_2_lock.json), stopped at the two-key file link | 6d21805c31569489fe31393403e8d0048d932478 |
| [Exact calibration link](kpf/calibration_3_lock.json) and [science availability only](kpf/coverage_lock.json) | 9bfb0a34c67fb2d81bae8a412e2b21f9de37186f |

From this directory run `python -B kp_replay.py --local`. Python 3.12, NumPy, SciPy, Astropy, PyArrow, Requests and Beautiful Soup were used. The offline replay verifies all immutable source projection receipts, checks nested lock digests, reconstructs the phase windows and labels from the saved times, verifies the one calibration schema and reproduces six derived tables. It does not retrieve any files or require the original large caches. [The run log](kpf/replay.log) records the check.
