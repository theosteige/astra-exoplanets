# CHEOPS and TESS on 99 cool hosts

**No new planet was validated or dynamically confirmed.** The velocity pilot failed for two low-significance TESS signals. Neither warrants submission as a discovery. All 173 reserved CHEOPS visits and 49 reserved TESS target-sectors remain unused.

## Allocation, evidence and interpretation

The [CHEOPS DACE archive](https://dace.unige.ch/cheops/) public metadata snapshot had 9,047 processing rows. Matching known or candidate cool hosts and collapsing file versions gave 125 hosts and 1,181 visits. The overlap audit excluded 26 hosts to protect other experiments. The surviving 99 hosts include known transiting, candidate and radial-velocity systems. The two apertures and every processing version of an exposure share a single role. Within a target we grouped visits no more than 0.55 d apart before choosing an interior reserve. Existing access history dictated prior TESS roles. The [allocation](cheops/allocation.json) and 21 dependencies were verified at private commit `2e5395f1d048838391e0314885bc5e36cc947368` before CHEOPS light-curve retrieval.

The [product ledger](cheops/products.json.gz) covers 782 discovery visits in both DEFAULT (25 px) and RINF (22.5 px) apertures, plus 412 TESS target-sectors. TESS comprises 394 two-minute products, 16 QLP sectors, one TGLC recovery and one 7 × 7 TESSCut extraction. The last recovery, GJ 160.2 S107, left the shortlist unchanged. Its timing uses a geocentric barycentric correction and may miss the spacecraft term. TESSCut can regenerate a FITS wrapper with different bytes. We compare numerical extractions as well as raw digests.

The [CHEOPS data product definition](https://www.cosmos.esa.int/documents/1416855/12897414/CHEOPS-UGE-SOC-DD-002-i1.16_data_products_definition_document.pdf/c0980d2d-595b-b0bd-6413-c569501eb242?t=1687517012308) describes BJD_TIME as the barycentric midpoint. The FITS header says TT. As a separate check we compared UTC midpoints at the first, middle and last measurement of every visit with the MJD TT and geocentric BJD TDB calculations. The largest absolute BJD difference was 0.00341 s. This is an empirical agreement at the cadence needed here. We did not add another 69 s offset. TESS epochs use BTJD, or BJD TDB minus 2457000.

We masked catalogued transit epochs and used signed transit templates. The CHEOPS model jointly fits an intercept and slope, a quadratic for long visits, roll harmonics, background, contamination, smearing and centroid motion. We profiled a fixed correlated-noise grid. An exploratory pilot still contained single-frame excursions reaching hundreds of thousands of ppm near orbit gaps. A symmetric running-median and background/pointing filter increased known-planet recoveries above score 3 from 37 of 256 covered events to 56 of 254 in DEFAULT. This change was made in discovery. The comparison is a tuning diagnostic. Of the 782 discovery visits, 720 had usable binned residuals covering approximately 2,300 hours after masks and quality cuts.

| Discovery quantity | Dimming | Brightening |
|---|---:|---:|
| DEFAULT event peaks | 239 | 253 |
| RINF event peaks | 193 | 194 |
| Paired aperture triggers passing the size and coverage filter | 20 | 27 |
| CHEOPS-triggered TESS clocks passing the exploratory screen | 0 | 9 |
| Pairs of different CHEOPS visits passing the combined TESS check | 0 | 0 |
| TESS-only clocks passing the exploratory screen | 29 | 64 |
| TESS-only clocks with a forecast in an allocated reserve window | 15 | 26 |

There were 7,837 retained TESS discovery trials, 539 CHEOPS-guided TESS fits and 113 CHEOPS pair aliases. These are correlated alternatives. No quoted single-clock score includes the global trial penalty. Both aperture reductions measure the same photons. We found 56 DEFAULT and 61 RINF positive controls at score ≥3 (33 and 35 distinct planets), with two opposite-sign events per extraction. At the published TOI-912 b ephemeris, 38 of 39 TESS transits scored above 2 in both detrended and aperture flux.

All 15 positive TESS forecasts had discovery-stage problems that made reserve access unwarranted.

* Twelve YZ Ceti clocks and one GJ 674 clock sit beside large impulsive excursions. The YZ Ceti 29.885 d pair has pre/post shoulder contrasts of +107/+3921 and +4812/−2079 ppm. GJ 674 S12 gives +18/+2123 ppm and a 15.3-noise-unit bright excursion. The [sideband table](cheops/wings.csv) preserves the asymmetries. Sideband masking alone leaves some high scores.
* GJ 251 at 20.35698 d falls near alternate minima of a 0.330856 d public TCE. Removing its harmonics learned outside ±1.5 candidate durations changes the joint score from 6.35 to 3.50 and depth from 319 to 116 ppm.
* The apparent 77.603 d TOI-178 pair combines known planets d and f. Unmasking the neighboring TESS events gives timing offsets +1.55, +1.70, +1.80 and +1.85 h for d, then −5.65, −5.80, −5.55 and −6.00 h for f in their respective epochs. The [timing audit](cheops/ttv.csv) identifies both branches. The coincident CHEOPS reserve measures the same putative event as one TESS transit and remains closed.

The [catalogue audit](cheops/catalog_check.json) searched NASA, TOI/CTOI, TCE, H Company, Skydex, Exofinder and other published metadata. We collected raw public ExoFOP JSON, orbit models, tags and upload lists for 24 signals or control hosts, summarized in the [record ledger](cheops/exofop.csv). Files and alias-level literature were not exhaustively cleared. These negative experiments do not establish public novelty.

## Two weak clocks and a frozen RV pilot

Neither clock had a predicted transit in an allocated photometric holdout. A local trapezoid fit to discovery data marginalized over a grid of correlated noise models. The 16th–84th percentile intervals condition on the selected period mode. The simple radius and flux estimates fix stellar properties, assume negligible dilution and ignore impact-parameter and eccentricity corrections. They are insufficient for physical classification.

| Host | BJD TDB midpoint | Period in d | Duration in h | Depth in ppm | Approximate radius in Earth radii | Estimated flux in Earth units |
|---|---:|---:|---:|---:|---:|---:|
| TOI-912 | 2458677.96212 | 37.583823 | 1.83 | 770 | 1.27 | 0.955 |
| GJ 160.2 | 2458455.34091 | 86.502360 | 7.25 | 188 | 0.98 | 1.207 |

TOI-912 had four weak discovery events. The S66 event contributes a negative log likelihood difference at the local maximum. Its period interval is 37.583625–37.583983 d. GJ 160.2 had three events and a longer duration than expected for a central circular transit. Its period interval is 86.501240–86.502998 d. Both estimates fall within the nominal optimistic Kopparapu limits using central stellar parameters. Neither is a detected planet.

The [RV protocol](cheops/rv/protocol.md), [manifest](cheops/rv/freeze.json) and 83 inputs were verified at private commit `faf779952247505e4d360f00043edd3e6d494014` by 00:12:21 UTC on 14 December 2026. The first registered request followed at 00:12:29 UTC. The [allocation ledger](cheops/rv/exposures.csv) identifies overlaps explicitly. All 24 DACE times already occur among the 33 ESO ESPRESSO exposures. The 22 previously searched HARPS epochs on TOI-912 were excluded. Exact opposite-sign controls, jitter, leave-one-night-out fits and split results are retained in JSON. The conditional errors below are fit diagnostics.

| Data and outcome | Signed amplitude in m/s | Interpretation |
|---|---:|---|
| TOI-912 ESPRESSO, [published reduction](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/705/A260/toi912e) | −0.183 ± 0.575 | 33 observations in 31 nights. Sign-flip tail 0.649. All five registered variants fail. |
| Same epochs, ESO Phase 3 CCF | +0.468 ± 0.647 | Reduction sensitivity only |
| Published ESPRESSO with five additional 2024 HARPS visits | −0.280 ± 0.585 | Supplementary joint check |
| GJ 160.2 [HIRES](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/255/8/table6) | −0.892 ± 1.014 | 47 previously available rows across 44 nights |
| GJ 160.2 pooled historical HARPS and HIRES | Fit invalid | Two HARPS K5 velocities near 147 km/s differ radically from the usual 25.27 km/s. The no-clipping analysis hit its jitter cap and gave a spurious −2.50 km/s amplitude. |

The original [RV receipt](cheops/rv/out/results.json) preserves the invalid pooled result and access failures. The zero-row VizieR schema omitted the record number later prepended to full data. A separate adapter matched columns by name, units and all frozen timestamps, yielding the [primary result](cheops/rv/out/vizier.json). Five HARPS spectra lacked primary CCF values. Their associated files supplied matching BIS and CCF times, masks and velocities through [ESO DataLink](https://archive.eso.org/datalink/links), recorded in [new_harps.json](cheops/rv/out/new_harps.json). The separate [UVES catalogue](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/505/859/targets) lists 33 measurements of GJ 160.2. The linked velocity file returned HTTP 404. This is missing evidence. Older GJ 160.2 surveys were already downloaded in bulk and count only as supplementary checks.

The registered circular control for TOI-912 b scored 1.52, below 3. The pilot therefore cannot rule out low masses. As an explicitly [post-hoc diagnostic](cheops/rv/out/posthoc.json), using the eccentricity 0.58 and argument of periastron −169° from [Lacedelli et al. 2026, Table 3](https://doi.org/10.1051/0004-6361/202557304) with rotation harmonics recovers b at 4.35 ± 0.46 m/s and gives −0.29 ± 0.47 m/s for the new clock. A separate post-hoc GJ 160.2 check removed three historical HARPS uncertainties above 8 m/s and gave −0.898 ± 0.933 m/s. Neither diagnostic replaces the registered result.

## Reproduction

Run from this directory with Python 3.12, NumPy, SciPy, pandas, Astropy, requests and a C++17 compiler. The replay creates a temporary directory beneath this folder. The code verifies the sealed allocations before access. Raw light curves stay outside the repository.

```sh
python -B ch_replay.py
python -B ch_replay.py --discovery
python -B ch_replay.py --all
python -B ch_replay.py --rv
```

The first command checks both seals and their 101 unique files. The second reacquires the ten diagnostic hosts, including both timing fits. The third repeats all 99 hosts. The fourth repeats the velocity analysis using only the registered exposures and the two retrieval adapters. With the external raw cache available, add `--local /path/to/outer` to avoid network access. Unavailable UVES data contribute no statistic. The replay tests scientific calculations against the archived observations. Public archive membership may change over time.

Verification covered 1,976 discovery products, 1,564 signed CHEOPS fits, 7,837 TESS trials, 539 guided trials, the pair and stress summaries, and both sets of timing draws. A fresh download for ten diagnostic hosts reproduced 299 products, including a TESSCut extraction with a regenerated FITS wrapper and an identical numerical digest. Fresh target-specific queries reproduced all 124 original RV measurements exactly by exposure, time, velocity and uncertainty. The recovered 33 ESPRESSO table entries and five additional HARPS observations also reproduced their signed results. The first public replay changed one already invalid alternate-mask mass by 0.000008 Earth masses through floating-point summation order. Reinstating the original export order reproduced the fit at the unchanged tolerance. No acceptance threshold or data exclusion changed. An extra local replay initially halted at the free-space guard. Subsequent local staging uses temporary read-only input references inside this working tree where supported. The replay retains 13 GiB of free space for local analysis and 15 GiB for new CHEOPS archive downloads.
