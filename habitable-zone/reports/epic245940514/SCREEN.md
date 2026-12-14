# C12 screening of EPIC 245940514

TIC 49710644, Gaia 2436606380916952704, 2MASS J23283383−1112007 and APASS 7411569 identify the same high proper motion star. The following is an early check conducted before testing the two leading periods of approximately 15.72 and 31.44 days. Their common event prediction cannot distinguish them.

## Public claims

* The [raw ExoFOP metadata](../../provenance/fields/epic245940514/exofop.json) contain no observation files, public planet entries or local community claims. The [target-page check](exofop_audit.json) includes the corresponding HTML and files review. Both public TOI and CTOI lists were searched independently.
* The NASA Exoplanet Archive exact TIC check, the 6 arcmin [K2](priority/k2pandc_cone.json) and [confirmed-planet](priority/pscomppars_cone.json) queries returned no match. The TOI spatial function returned HTTP 400. A [larger rectangular query](priority/toi_box.json) worked and returned zero rows. Searching only the TIC identity column in 343,215 rows of previously collected SPOC threshold crossings returned zero. It does not establish the absence of later or unindexed candidates.
* We checked the [H Company record](https://doi.org/10.5281/zenodo.24033274), Skydex, and Exofinder in the [file-level](public_repositories.json) and [catalogue](catalogue_check.json) sweeps. No matching claim was identified.
* [NASA ADS and SciX](../../provenance/scix/epic245940514_expanded.json) returned no results with the expanded alias group. The [positive control](../../provenance/scix/epic245940514_control.json) returned results. The [arXiv API](priority/api_target.json) had no matching title, author or abstract record and returned [62 records for the control](priority/api_control.json). A separate [38,998-paper index](priority/paper_counts.json) had no match. Full-text coverage, non-indexed tables and untagged citizen-science posts remain limitations.

## Stellar scale and period ambiguity

The nearest other Gaia source in the 72 arcsec field is 27.13 arcsec away, 4.58 magnitudes fainter in G. This is bright enough for a diluted eclipse. The star's catalogue RUWE is 0.981, with no multi-peak fraction. Its variability classification is SOLARLIKE. These quantities do not locate the dip. The nearest faint contaminant, a closer unresolved pair and recurrent activity all require scrutiny.

[Host calculations](colors.csv) use 2MASS AAA photometry, the 82-detection position match in Pan-STARRS DR2 and the parallax with and without a tentative zero-point correction. Sparse single detections are excluded. The VizieR optical queries in this run yielded column descriptions only. The optical flux comes from MAST. We use PS1 r as an approximate input, with an 0.08 mag uncertainty and ±0.12 mag sensitivity shifts. The J and K corrections share data and serve as cross-checks. The resulting stellar mass and radius are approximately 0.270 and 0.294 in solar units. The [code](../../src/k2_cool_forecast.py) uses the Mann relations and the Kopparapu one-Earth-mass runaway greenhouse boundary.

The 31.44-day period gives about 0.54 times Earth's irradiation. At 15.72 days the estimate is 1.37 times Earth's irradiation. The conservative inner edge is near 21.1 days and the optimistic inner edge near 14.8 days under the nominal models. A 62.88-day alias is on the outer optimistic boundary. Approximate radii in this table use rounded event depths for planning only and assume a dark, undiluted occulting disk. No validation or archival confirmation follows from these checks.

