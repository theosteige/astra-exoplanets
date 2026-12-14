# GJ 4274, static Gaia cross-check

The primary is Gaia source 2595284016771502080. The [Gaia DR4 catalog subset](GaiaSource.json) contains the primary and 43 other catalog entries within 180 arcsec of its DR4 coordinates at the catalog epoch. The closest other entry is about 16.26 arcsec away at G = 20.88. Its angular distance at other epochs will change with the large proper motion of the primary.

For GJ 4274 the reported parallax is 138.0384 ± 0.0103 mas, RUWE 1.023 and astrometric excess noise 0.0379 mas. The image-parameter determination goodness of fit has a substantial harmonic amplitude (0.627, phase 158.74 degrees) despite a multi-peak fraction of zero. This is a warning for unresolved structure or scan-angle effects. No binary exclusion, mass constraint or likelihood multiplier follows from these checks.

The eight non-single-star and optical-pair files and the source-environment partition returned zero matches. The script checks each available identifier column, including secondary identifiers in the selected files. A secondary or child indexed by a parent in another spatial partition could be missed. Missing catalog membership cannot rule out a physical companion.

## Reproduction

ESA's [VOParquet bulk download](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_changes_compared_with_previous_version/ssec_cu9arch_bulk_download.html) was used while TAP queries were unavailable. The [reader](../../../src/static_nss_bulk.py) selects files by source-ID prefix and reads metadata, relevant identifier columns and static sky columns via HTTP byte ranges. No velocity, epoch series or orbital fit is used. Every saved range has a hash. No error response counts as a null. Rerunning compares the result after removing retrieval UTC fields. A separate geometric check confirms that all 82 order-12 nested HEALPix cells intersecting a 230 arcsec radius fall strictly inside the selected source-ID interval, including margin for the small-angle approximation used for the 180 arcsec table.

From the `habitable-zone` directory, using Python 3.12 with requests, pyarrow, pandas, NumPy, astropy and astropy-healpix 2.0.1, run

```sh
python -B src/static_nss_bulk.py run gj4274
python -B src/static_nss_bulk.py verify gj4274
```

The second command works offline. A cache location can be selected through `GAIA_STATIC_CACHE`. The two sky files' metadata and the actual read range are retained in the sky subset. The validation does not require time-series data.
