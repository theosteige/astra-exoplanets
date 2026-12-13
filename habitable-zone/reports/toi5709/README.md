# TIC 286813592 (TOI-5709) · independent tests

**Status on 2026-12-13 UTC — unvalidated.** Three discovery events suggest a possible 50.60200 d clock. The point prediction has a depth of 1,608 ppm, duration of 3.01 h and reference mid-time BJD TDB 2458900.20629. Its uncertainty assumes the chosen cycle count and a linear orbit. A nominal planetary radius would be roughly 2.2 Earth radii. Discovery sector 46 dominates the fit. The signal could still be a false alarm.

## What was held out

The [hashed prediction](../../outer/toi5709/freeze.json) at 22:12:16 UTC records the five discovery sectors and 2,048 draws. The [test definition](../../outer/toi5709/test_plan.md) and [supplement](../../outer/toi5709/external_protocol.md) specify the independent checks. Commit aa875ad stores those files. The ZTF retrieval followed the original local freeze. The Gaia and ASAS-SN retrievals followed both the local freeze and the supplemental plan. Times and hashes are in the [external record manifest](downloads.json) and [ZTF record](../../outer/toi5709/ztf.meta).

| Archive | Fixed prediction | What the test establishes |
| --- | --- | --- |
| TESS sector 72 | The fourth expected in-survey event coincided with a data gap. | No independent exposure in the [calibrated FFI inventory](../../outer/toi5709/s72_coverage.json) covers it. |
| ZTF | 492 usable observations out of 651. Closest point 4.01 h from a predicted center. | No [overlap](../../outer/toi5709/ztf_results.json) under any stored prediction. |
| Gaia DR4 photometry | 69 G visits with quality zero. Closest G point 9.69 h from a predicted center. | No [overlap in G, BP or RP](gaia_visits.csv) under any stored prediction. |
| ASAS-SN | 16 of 7,509 observations on three nights land in transit. The fitted loss is 3,524 ± 8,869 ppm. | Expected formal signal-to-noise only 0.20. Of 505 control phases the empirical upper-tail rank is 0.377. The [stricter selection](asassn.csv) reverses the sign. |
| Gaia DR4 radial velocities | 21 velocities. The fitted signed semi-amplitude is −0.39 ± 0.52 km/s at P and +0.40 ± 0.54 km/s at 2P. | The [circular fits](gaia_rv.csv) give no mass detection. They lack the precision required for this planet hypothesis. |
| ExoFOP uploads | All nine [measurement tables](timing.csv) miss the extrapolated transit windows. | The nearest time is 13.9 days from a predicted center. |

## Scope of the prior-art check

The NASA Exoplanet Archive TOI table and the [ExoFOP target](https://exofop.ipac.caltech.edu/tess/target.php?id=286813592) list the 3.381 d signal. The PS query by TIC returned zero rows. A search of the public JSON, tags and [96 uploaded files](exofop_checks.csv) found no explicit 50.60 d record. Uploaded images were checked via their metadata, the compressed bundle via member names and image metadata, and spectra via FITS headers. A text scan cannot rule out an unlabeled signal in a graphic. Three [arXiv queries](arxiv.json) returned no titles. These limited checks do not establish public novelty. No statistical validation, secure target localization or claim of a planet follows from these results.

## Reproduction

From the habitable-zone directory run `python src/replay5709.py --retrieve`. The program verifies the fixed predictions, then checks retrieved data against the original hashes before replaying the Sky Patrol and ExoFOP calculations. Remote data can change. A digest failure requires a documented new snapshot. Omit the flag for a cached run. Text extraction uses pdftotext if available and falls back to PyMuPDF. To replay the separate ZTF and FFI coverage calculations, work in a temporary copy of the outer directory and run `python independent5709.py` followed by `python ztf5709.py`. Compare the new download digests with the original record before interpreting the output. The report distinguishes the coverage checks from evidence for a transit.
