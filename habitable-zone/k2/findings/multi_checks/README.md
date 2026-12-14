# Discovery-stage rejection log

These are adaptive checks on candidate clocks from the first signed search. They do not have the status of preregistered tests. The clock list in `trials.json` was assembled after looking at the discovery reductions. The sources of all 454 appraisals of these 18 clocks are recorded in `sources.csv`. Repeated measurements of the same photons, quality masks and reductions are correlated. No science target's reserved K2 campaign was used to accept or reject any entry in this log.

## Main cases

| EPIC | Period in days | Decision and evidence |
|---|---:|---|
| 212563954 | 28.62049 | Reject the novelty claim. EPIC 212563850.01 is about 9.44 arcsec away and has a published period of 14.311 d. The three centers differ from that ephemeris by 5.24, 3.07 and 0.90 minutes. The two EPIC identifiers are explicitly paired in [Kruse et al.](https://arxiv.org/pdf/1907.10806#page=18). |
| 211904757 | 44.41756 | The dip near BKJD 2318.29 had already been reported in a [2016 Planet Hunters discussion](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001ici/). A second event in C5 changes from a roughly 605 ppm dip in K2SFF to a 619 ppm brightening in PDC. This clock does not clear the evidence or novelty bar. |
| 211401870 | 46.62494 | K2SFF depths are 7,909, 6,857 and 6,468 ppm. At the same times EVEREST FCOR gives 580 ± 779, 198 ± 654 and 708 ± 784 ppm. The signal depends strongly on reduction. |
| 211705744 | 45.35211 | Three K2SFF events and an additional PDC center warranted a check. EVEREST FCOR at cycles 0, 1, 24 and 25 gives 333 ± 75, 163 ± 80, −99 ± 87 and 194 ± 83 ppm. An unresolved companion further limits the inference. See below. |
| 211952930 | 54.75866 | K2SFF gives about 2,567, 1,364 and 1,587 ppm. EVEREST FCOR gives 722 ± 213, 483 ± 276 and 71 ± 239 ppm. The last event is not robust across reductions. |
| 212791590 | 36.79729 | EVEREST FCOR gives 803 ± 209, 239 ± 208 and 245 ± 376 ppm. Only the first event is strong in this reduction. |
| 212594721 | 38.00627 | The two K2SFF events give about 2,605 and 3,365 ppm. PDC gives 648 ± 313 and 19 ± 633 ppm. |
| Several C5 objects | about 25.50 | Eleven targets passed the initial shortlist at almost the same three epochs. Nearby cadences show positive residual contrast above three robust standard deviations in as many as 26.5%, 11.6% and 11.2% of the comparison sample. The effect is shared across stars. See `common_c5.csv`. |

The table gives selected rejection reasons. Remaining clocks were weak, inconsistent, poorly covered, or insufficient to resolve cycle aliases. An incomplete test does not disprove a planet. `events.csv` includes the individual fits, quality words and missing support. The legacy column value `hard` denotes bit mask 1130799, corresponding to the [Lightkurve default Kepler flags](https://lightkurve.github.io/lightkurve/_modules/lightkurve/utils.html). The value `zero` means all nonzero quality words were excluded. The label `no_thruster` masks both possible and definite firing. See the [K2 data-processing notes](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/KSCI-19116-002.pdf#page=37).

## Unresolved binary at EPIC 211705744

The candidate host is TIC 337631446 and Gaia 657736411310949504. Gaia DR3 gives RUWE 7.215 and a nine-parameter acceleration solution. The [DR4 orbital table](https://gaia.aip.de/metadata/gaiadr4/nss_two_body_orbit/) contains two fits to the same observations. Both give an approximately 1,883-day astrometric binary orbit. The OrbitalAlternative solution gives 1882.79 ± 15.32 days, eccentricity 0.500 and inclination 32.64 degrees. This much longer period provides no dynamical evidence for a planet at 45.35 days.

The [DR4 mass table](https://gaia.aip.de/metadata/gaiadr4/nss_masses/) provides an ORBITAL_M1 estimate of 0.573 solar masses and a secondary range of 0.152–0.428 solar masses. It bounds the G-band secondary-to-primary light ratio between 0 and 0.34. The first-pass radius of 1.358 Earth radii assumed the single TIC radius. Holding that value fixed for the primary and using the G-band range as a rough Kepler proxy gives 1.358–1.572 Earth radii. A ratio of 0.389 would cross 1.6 Earth radii at the same nominal primary radius. A true correction requires a deblended primary radius, a Kepler-band flux ratio and identification of the eclipsed star. None is established by this calculation. The first trial's estimated 1.183 Earth flux is conditional on the blended stellar model.

Selected fields, request URLs and original response digests are preserved in `gaia_excerpt.json`. Recompute with `python checks_summary.py` from the K2 directory. To query the public tables again, run `python neighbors.py 211705744` and `python gaia_nss.py 211705744 657736411310949504 --dr4`. ExoFOP metadata entries in `catalogs.csv` include generic uploaded observations. Individual files with possibly withheld campaign data were deliberately not read.
