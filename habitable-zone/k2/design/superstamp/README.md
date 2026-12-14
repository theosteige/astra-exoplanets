# Static K2 cluster-field assessment

This is a metadata-only eligibility study. No image or new photometric time series was accessed. No target in this table has been authorized for a discovery or test observation.

[MAST K2SFF](https://archive.stsci.edu/hlsp/k2sff) describes 1,504 targets extracted from the C5 M67 mosaic and 2,357 additional light curves in C16 and C18. [MAST PSFK2](https://archive.stsci.edu/hlsp/psfk2) provides C5 point-spread-function catalogs and some associated extractions in the M67 and M44 fields. We treated the archive bulk scripts as filename lists. The catalog-only match overestimates coverage in Praesepe. Of 24,462 M44 input sources, 2,199 have a PSFK2 light curve in the file list. The corresponding M67 count is 4,166 of 4,167. We did not assume M44 had a contiguous three-visit mosaic. For repeat eligibility each return visit requires an actual K2SFF filename.

## Results

Crossmatch Gaia DR3 red sources (G below 19.1, BP−RP above 1.5, parallax above 0.8 mas) within 1.42 degrees of M44 and 0.50 degrees of M67. The dwarf screen requires BP−RP at least 1.90, absolute G at least 8.5, parallax significance at least five and RUWE under 1.55. Match PSFK2 and EPIC positions within 1.65 arcsec at J2000 or catalog epoch, rejecting conflicting matches. An EPIC/TIC cross-reference was missing for 28, 487 and 67 of the K2SFF filename IDs in C5, C16 and C18 respectively. Missing identity may hide repeats. These are field directions, with no assumption of physical cluster membership.

After the first guards, 56 M44 and 101 M67 dwarf-like directions had possible repeats, with 22 and 12 in a brighter subset. Requiring actual C5 filename matches reduced these to 25 and 101, with only 2 and 12 brighter matches. Additional overlap and public-index screens left 23 and 100. All 123 returned TIC metadata, and all were reidentified in Gaia DR3 with static 32.4 arcsec fields. No crossmatch rules out a blended companion or establishes novelty. No overlap with another target in this new table is guaranteed by the earlier roster checks.

[Estimated sensitivity](sensitivity.csv) uses a nominal mass and radius from absolute 2MASS K, the TIC temperature where available, an approximate unreddened luminosity and the received-flux limits in the broader K2 analysis. The noise estimate is the median K2SFF short-term scatter of the 45 closest matches in Gaia G among previously opened discovery stars, including controls. This is an optimistic proxy for crowded-field extraction. The predicted score assumes the inner conservative period, 52 percent effective information after duty cycle and geometry losses, and all catalogued G-band flux within eight arcsec blended. It does not account for all color effects, correlated noise or stellar activity.

| EPIC | TIC | Estimated radius in solar units | Discovery score at 1.6 Earth radii | Discovery score at 2.5 Earth radii | Test score at 2.5 Earth radii |
|---|---:|---:|---:|---:|---:|
| 211418902 | 46305452 | 0.354 | 5.64 | 13.78 | 10.95 |
| 211420214 | 437039297 | 0.272 | 5.39 | 13.15 | 10.45 |
| 211424321 | 46305366 | 0.373 | 4.02 | 9.82 | 7.80 |
| 211422625 | 437039310 | 0.265 | 2.77 | 6.77 | 5.38 |

Only these four pass the initial quality gates and projections above six in discovery and 3.5 on return at 2.5 Earth radii. They all have K2SFF files listed in C5, C16 and C18. The fourth is 89.67 arcsec from the third and would be excluded under the 105 arcsec rule. No M44 star passes this sensitivity screen, including the strongly blended EPIC 211914276. The darker stars, missing identifiers, unmodeled backgrounds and uncertainty in the G-band noise relation limit the survey's completeness.

## Reproduction

The acquisition programs are `catalog_superstamps.py`, `psfk2_assignments.py`, `screen_superstamps.py` and `neighbors_superstamps.py`. They access static catalogs or filenames only. The original query URLs, request parameters and hashes are preserved as JSON. Raw source catalogs are represented by compact position or identifier tables. The initial guard rebuild in `audit_superstamps.py` and `screen_superstamps.py` depends on simultaneous survey assignment lists and the prior search index as they stood on the analysis date. For an independent replay from the preserved tables use `python rank_superstamps.py` from the K2 directory. That step needs no archive service. The inventory does not release any of these candidates for fresh photometry.
