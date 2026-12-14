# What the public K2 uploads disclose for EPIC 211904757

I found no period, marked transit, candidate assignment or search result in the four public K2 attachments for [TIC 175264879](https://exofop.ipac.caltech.edu/tess/target.php?id=175264879). The underlying measurements are public and contain the same exposures used in this study. Their publication alone does not show that anyone previously identified this signal. The check cannot determine what analyses the uploaders ran or whether a different archive reported a detection.

The [archived target JSON](../../../../../refs/records/175264879/exofop.json) has SHA-256 `42f2fab4c63c923fcb6a233c6d8dac57afd3fc250e30a83a98d2c5f6c05222dc`, matching the [registration](../c16/registration.json). The TOI, CTOI, planet-parameter and time-series arrays are empty. All seven file records have empty planet and TOI fields. The file list includes three other attachments, two UKIRT images and a stellar photometry file. This content check is limited to the four K2 products.

## Photometry and masks

The [Campaign 5](https://exofop.ipac.caltech.edu/tess/get_file.php?id=440864) and [preliminary Campaign 16](https://exofop.ipac.caltech.edu/tess/get_file.php?id=753656) photometry files document K2phot v1.0, commit `0e63443fee2083618488daec2635a9d1af284731`. Both credit Petigura et al. (2015) and Aigrain et al. (2016). Their 39 comment lines are identical after normalizing the aperture size, nine versus seventeen pixels. The only search-related line defines the Boolean field `fmask` as “Observation ignored in transit search”. Both CSV payloads consist entirely of numeric measurements, times, cadence identifiers and Boolean masks.

| Campaign | Rows | Thruster | Background | Both | Excluded by fmask | Additional exclusions |
|---|---:|---:|---:|---:|---:|---:|
| 5 | 3,620 | 254 | 1 | 0 | 255 | 0 |
| 16 | 3,888 | 311 | 16 | 6 | 321 | 0 |

On every row, both `fmask` and the Gaussian-process exclusion field `fdtmask` equal the union of `bgmask` and `thrustermask`. To check the locations of the flags, I used [median fitted times and duration](../joint/summary.csv), converted the preliminary timestamps with the [median offsets](archive_clock_minutes.csv), and counted midpoints within half of the 0.06236-day duration on either side of each center. Only one of 18 available rows was flagged. That row, Campaign 5 cadence 107646, has the thruster flag. The timing window is a diagnostic for the mask contents. It does not include every partially overlapped exposure and gives no independent test of the transit.

## Images and headers

I inspected both pages of the [Campaign 5 diagnostic PDF](https://exofop.ipac.caltech.edu/tess/get_file.php?id=363116) visually. Page one shows the K2 aperture and historical red POSS images from 1954 and 1989. Page two shows raw and detrended Campaign 5 flux against time, with no marked events or periodic fit. Each page contains one raster image and zero text, links or annotations. There are no embedded files. Image inspection is necessary because text extraction cannot read these plots. The two historical fields are already seen in these diagnostics.

The [Campaign 16 kadenza FITS](https://exofop.ipac.caltech.edu/tess/get_file.php?id=755296) contains a primary header, a 3,888-row target-pixel table and an aperture image. Scanning all 388 header cards, including values and comments, found just two search-related word matches. Column nine describes cosmic-ray detections. The auxiliary header entry `TUNIT13` describes a rolling-band level in sigma. This is an instrument entry with `TTYPE13=RB_LEVEL`, `TFORM13=0E`, `TDIM13=(0,8)` and only 12 actual table fields. Neither match describes an astrophysical detection.

## Reproduction

Run `python exofop_header_audit.py --verify` in the K2 directory after the standard [K2 reproduction](../METHODS.md). With the packaged target JSON, `python exofop_header_audit.py --fetch --verify` also works without a local light-curve cache. It fetches only the four pinned [attachments](attachments.csv) and checks byte lengths and SHA-256 digests before parsing. This audit used Astropy 8.0.3 and PyMuPDF 2.2. The [machine-readable audit](content_audit.json) includes matched header cards, all file assignment fields, exclusion counts, per-event cadence numbers and the PDF structure. Reread the two PDF pages visually to verify the plot descriptions.
