# EPIC 211410771 before the Campaign 16 test

Conditional on an orbit of 35.215047 days around the catalog dwarf, the incident light is 0.481 times Earth's (0.463–0.499). The star has an estimated 0.263 solar masses, 0.288 solar radii, 0.00872 solar luminosity and effective temperature 3289 K. A 332 ± 78 ppm loss treated as simple area gives 0.57 Earth radii (0.50–0.64). This proxy does not account for limb darkening, dilution, stellar multiplicity or finite exposure time. It does not establish composition.

Using [the same host model, error floors, source references and dust checks](../epic211718187/HOST.md), the [nominal conservative habitable zone](host_forecast.csv) spans 21.52–59.16 days, and the optimistic interval spans 15.10–64.08 days. Every draw of the specified J and K luminosity models was inside the conservative zone. This is conditional on a circular orbit and on the star emitting all the relevant light.

The [catalog extracts](../../provenance/fields/epic211410771/) identify Gaia 602102879587825536, TIC 443965408, 2MASS J08400985+1148136. The parallax is 26.60 mas and G is 13.655. The star has a 177 mas per year proper motion. The G = 21.25 neighbor at 15.60 arcsec has about 920 ppm of the target's G flux. Its possible contribution therefore requires aperture and pixel checks if a signal repeats.

The previously surveyed TESS star had a separate exploratory 21.2333 day clock. The K2 analysis excludes all TESS data. The prospective C16 search is fixed to [two event windows](../../k2/findings/coherent/211410771/c16/registration.json). The discovery-only placement tests show limited sensitivity. A miss can be inconclusive. A recovery would require additional vetting.

From the habitable-zone directory run `python src/epic211718187_stellar.py 211410771`. The shared script reproduced the previously committed control calculation for EPIC 211718187 byte for byte after adding this second target.

