# Independent full-frame image extension

## Roles fixed before new data

The prospective roster has 6,785 source directions. Neither this survey nor the previous full-frame image search has requested these stars' light curves. The dated role table is the authority for the split across *all* reductions and archives of a sector. The approved cohort consists of the first 6,785 rows of the file in its recorded order. Each star has one chronological discovery prefix and a later reserve. The prefix was selected using catalog information, modeled noise and viewing geometry. Individual stars can have different chronological cutoffs.

* D labels a sector at or below 55 assigned to discovery. The primary product is TGLC. Another extraction of those very same exposures is permitted for discovery checks.
* T labels a sector in 56–96 assigned to discovery. The primary product is TARS. The absence of a file does not authorize a switch to a reserved sector.
* R labels a reserved sector. No product containing that sector's target flux, including a multi-sector file, is allowed before a per-target forecast is remotely recorded. Any unlisted sector or other epoch is sealed by default. Additional sectors can be listed in a later prospective forecast. A failed forecast cannot be redefined on the reserved data.

The roster records 26,459 D and 3,829 T star-sectors. There are 27,384 planned reserve visits through sector 110, with any later sectors kept closed. Counting visits is a geometry estimate. An archive can lack coverage or have poor quality. Verification must use evidence of actual event coverage. The 880 two-visit prefixes are the sparse subgroup. The other 5,905 have three or more visits. Discovery is prioritized and can stop for resource limits or a viable discovery. All actual admissions, archive failures and sample exclusions will be recorded.

## Isolation

The source pool comes from the Gaia Catalogue of Nearby Stars. Selection uses the earlier 57,765 survey directions without cataloged two-minute coverage, excluding 3,680 earlier directions including six controls and the earlier neighbor IDs. The metadata guards use propagated target positions in 2016, 2021 and 2027. Every direction must clear 315 arcsec to coordinated search lists, the earlier full-frame search, two-minute coordinates, known planet and TOI or CTOI catalogs, and selected previous archive work. Targets are at least 15 degrees from the ecliptic. An additional check verifies separation from the 3,367 late-K EPIC positions. LP 462-27 and K2-146 are explicitly excluded. The bounds apply to listed coordinates and cannot exclude an unlisted neighbor.

TARS is used for survey stars only when tars_ok is true. These targets clear 1,050 arcsec to the coordinated and prior full-frame lists, and to each other survey target. The extra margin protects active fields around the large pixel region used internally in that catalog. Only the target light curve is delivered. The direction check is supplemented by TIC, Gaia and position checks and a known-target veto before scoring. The expected score uses previous training noise as a prioritization model, with a relative information factor of 0.70 for TARS discovery visits. These are planning proxies, without a completeness interpretation.

## Discovery and controls

Methods can be developed using discovery products only. Search each usable star in both directions with the same detection code and thresholds. Compare shallow periodic events against single-event defects, harmonics, common detector excursions, alternate reductions and local crowding. Require supporting data across sectors and report how much the strongest event and sector contribute. Treat two-event aliases as a reduced-confidence population. A promising family must declare all selected clocks, their weighting and the look-elsewhere correction before reserve access. A single best off-time coincidence cannot qualify.

Previously available training exposures of six named controls (TOI-715 b, TOI-1452 b, TOI-2257 b, TOI-4336 A b, LP 890-9 c, LHS 1140 b) may be used for development. The TARS comparison of the same 62 sector exposures was made before selection. TARS and TGLC estimates from the same images are correlated. No control is independent confirmation. Injection and sign checks will be interpreted as calibration of the search procedure, not as planet validation.

## Before opening any reserve

Perform public priority screening on serious signals, using NASA, ExoFOP including raw target files and tags, H Company, Skydex, Exofinder, Lastovka, ADS or SciX, arXiv, Zenodo and DataCite. Preserve incomplete checks and avoid any novelty assertion where records cannot be resolved. Freeze hashes of the discovery inputs, code and predictions, including applicable exposure times, clocks, phase-marginal score, photometric normalization, aperture or PSF, primary and ancillary tests, control signs, numerical thresholds, exclusion rules and alias multiplicity. Communicate the forecast digest to the parent and wait for remote-record acknowledgement before requesting reserved data. Test each target once under that plan. A positive recovery would still need target localization, contamination and binary vetting, statistical or dynamical validation and explicit disclosure of weaknesses.

## Data attribution

Discovery uses [TGLC](https://archive.stsci.edu/hlsp/tglc) and [TARS](https://doi.org/10.17909/2sff-fn29) provided by MAST. TARS is Boyle, Bouma and Mann (2026), licensed CC BY 4.0. See the [data release description](https://archive.stsci.edu/hlsps/tars/hlsp_tars_readme.txt).
