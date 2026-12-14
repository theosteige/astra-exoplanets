# Projected neighbors of K2 systems with a TESS footprint

## Scope and association

The input is the broad set of 838 directions in the imaging and planet-host inventory, before updated stellar cuts and later aliases. The 152 directed and repeat-host roster is a different selection. The two directed stars are included here. No photometric time series or image pixels enter this analysis.

The 66 arcsec catalog cones are centered on the EPIC/TIC crossmatch locations. Gaia DR4 supplied 80,040 unique source IDs and 80,540 direction-source associations. Some cones overlap. Coordinates and five-parameter metadata are projected in a local tangent plane, with Gaia positions at 2017.5. Missing proper-motion components are set to zero for positional screening and explicitly flagged. The estimated closest projected separations allow for constant relative motions within 2014–2018.8 and 2018.5–2027. These continuous windows bound possible approaches even when the telescope did not observe at closest approach. They are not sector-level offsets.

TIC positions propagated from J2000 are matched to the unchanged Gaia ID within 1 arcsec, or to a unique source within 0.5 arcsec if no other source is within 1 arcsec and the G magnitude differs by less than 0.8. The reference is verified in 802 directions. In the other 36 the provisional center and its projected neighbors require manual review. Sources outside the initial cones, unresolved objects and poorly measured motions remain possible.

## Gaia and ESP-UCD

There are 613 directions with at least one other Gaia source projected to within 21 arcsec at some point in the TESS era. For the rough brightness screen, apply [Stassun et al. (2019), equation 1](https://arxiv.org/pdf/1905.10694#page=5) to observed rather than intrinsic Gaia colors in the stated range of −0.2 to 3.5. The 544 directions with a nominally bright neighbor reach an apparent 500 ppm if that neighbor fully disappears with equal throughputs for both sources, ignoring other flux. Another flag marks 215 directions with at least one neighbor of unknown T proxy, including very red objects. The two sets overlap. This is a warning proxy with no pixel-response model, color calibration for Gaia DR4, extinction correction or aperture correction. An empty or faint-neighbor flag cannot exclude a background eclipsing binary.

Of 46 Gaia DR4 [ESP-UCD](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_espucd.html) source IDs, five are provisional central sources and 41 appear in 43 other source-direction pairs on 36 distinct targets. Four noncentral sources project within 21 arcsec of the center. These surround EPIC 204129699, 222179058, 246380972 and 247795097. The ESP-UCD selection extends up to a temperature estimate of 3000 K, with quality from 0 (best) to 3. It does not demonstrate that a source is a bound companion or even a brown dwarf.

A separate permissive motion screen requires a positive neighbor parallax above three times its uncertainty, parallax difference below three times the quadrature sum of formal errors and 0.05 mas, and two-dimensional proper-motion difference below three times the quadrature sum of component errors and 1.5 mas per year. These floors allow for unmodeled differential effects. There are four motion-consistent noncentral ESP-UCD matches. All four have imaging entries, which does not imply coverage of or sensitivity to these wider sources.

| EPIC | Imaging index | DR4 source ID | Closest TESS-era offset | ΔG | ESP-UCD quality |
|---|---|---|---:|---:|---:|
| 204129699 | NIRC2 | 6050191241553943808 | 8.40″ | 8.33 | 1 |
| 247795097 | NIRC2 | 147799209159857280 | 18.38″ | 2.90 | 0 |
| 204414551 | Zorro | 6243406392685698688 | 32.06″ | 4.15 | 0 |
| 247592463 | 'Alopeke | 145213226532259456 | 57.74″ | 1.98 | 3 |

## AllWISE

Match [AllWISE II/328](https://cdsarc.cds.unistra.fr/viz-bin/cat/II/328) positions to Gaia propagated to 2010.5. Count every Gaia coordinate inside 6.4 arcsec as a potential blend. [Single-exposure W1 and W2 FWHMs](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec1_1.html) are about 6.1 and 6.4 arcsec. A nearest match within 2 arcsec is flagged ambiguous if another match lies within 2 arcsec. No Gaia parameters are assigned to unmatched infrared detections. AllWISE-only separations are epoch-specific and cannot be treated as TESS positions.

For a deliberately broad caution list, require A or B photometric quality in W1 and W2, zero contamination flags in both bands, no extension flag, W1−W2 error below 0.25 mag, and either W1−W2 above 0.35 or Gaia G−W2 above 5. Require a distinct position beyond 6.4 arcsec from the propagated target for the neighbor counts. A supplementary strict flag requires either W1−W2 minus two standard errors to exceed 0.35 or G−W2 to exceed 5.5. These are analyst-defined triage thresholds. Galaxies, reddened stars, chance alignments and mixed sources can satisfy them. Red colors alone do not establish an ultracool object. Blue, unresolved, fainter, blended, out-of-cone or differently flagged objects are neither ruled out nor fully enumerated.

EPIC 204414551 has a plausible AllWISE association J155938.14−222618.2 for the Gaia ESP-UCD neighbor. Its W2 halo flag and two Gaia positions within one nominal W2 FWHM prevent trusting its measured color. The Gaia RP contrast of about 3.72 mag corresponds to a roughly 31,400 ppm upper scale under a two-source model with equal throughput in that band. This is not a TESS contrast measurement. It makes a pixel and passband model essential before assigning a TESS transit to this host.

## Completeness, retrieval and control limits

The eleven VizieR catalog responses included 14,342 associations on 837 directions. The single empty field, EPIC 249609932, returned 16 static AllWISE positions from the [IRSA table](https://irsa.ipac.caltech.edu/TAP/sync) under the identical 66 arcsec query radius. These replace the empty field. Recomputed separations agree with the VizieR separations to within 0.01 arcsec. The final audit has 14,358 associations on 838 directions. A near-central IR match is present on 808, subject to confusion and source identification uncertainty. The Gaia DR3 fallback query was stopped after WISE retrieval because the Gaia DR4 catalog was already available and had been used for all associations.

| Offset at the WISE epoch | Distinct red detections | Directions with one or more | Red with no 2″ Gaia association |
|---|---:|---:|---:|
| <21″ | 46 | 44 | 33 |
| <42″ | 372 | 265 | 246 |
| <66″ | 976 | 505 | 607 |

There are no reliable separate red sources meeting the motion criterion plus an unambiguous Gaia association. Three of the four motion-consistent ESP-UCD sources have WISE matches within 2 arcsec, each with at least one contamination flag in W1 or W2. None of these infrared non-detections or flags excludes the Gaia source. A host with potentially blended detections needs epoch-specific archival pixels, PRF localization, multi-band companion constraints and an eclipse budget before any statistical validation.

The [candidate source table](wise_ucd.csv.gz) combines all ESP-UCD associations with available WISE associations. The [direction index](infrared_flags.csv.gz) lists counts and identity diagnostics for every field. [Infrared details](infrared_neighbors.csv.gz) retain the filtered red objects and apparent target matches. The underlying field centers are in the frozen [catalog census](../host_inventory/census.csv.gz). Raw catalog responses are not tracked. Their queries and checksums are preserved. Use the following from the K2 directory to replay. Pre-existing caches are checked on access. A changed response from a live service requires explicit comparison to its preserved digest.

```
python host_catalog_replay.py --restore
python host_cones.py g4
python host_ucd.py
python host_fields.py
python host_ir_crosscheck.py
python host_blends.py
python host_infrared.py
```

The restore step checks all 100 responses for the host and supplemental Gaia fields, ESP-UCD and WISE. The small row-order index can restore a response returned in a different row order only if its sorted data digest matches. Each restored byte sequence must then match its recorded digest. VizieR timestamps and comment lines are outside its data digest. In the working cache, rerun the same verification without the restore flag.
