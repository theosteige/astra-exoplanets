# TESS short-cadence and full-frame extension beyond the nearby sample

## Population

Use the 204 static stars and 7,574 footprint projections in this directory as the parent of this extension. The first pass selects cool stars outside the earlier nearby and already tested cohorts. Crossmatch the mission target list by sky position and identifier against TIC and Gaia. Recompute the radius and habitable-zone scale and require a primary between the adopted temperature and size limits. The static one-Earth-radius projected score threshold of 0.97 is for ranking. It is optimistic, particularly for faint targets where full-frame photometry may be unavailable. This pass favors high ecliptic latitudes and tests the upper end of the allowed radius range. Neither geometric coverage nor a noise forecast constitutes a successful test.

Veto stars with a textual prior signal match at the broad catalog stage, even if the period could differ. Both real public detections and spurious matches can remove stars. Check the raw ExoFOP JSON including listed files for every prospective star before any science access. Images labeled only as Robo-AO observations or contrast curves can stay. Fetch actual attachments for leaders. Check every serious lead in the literature and citizen-science records before spending a reserved epoch. Record gaps or inaccessible services.

## Exposure assignment

A whole star-sector is the observation. No cross-cadence reuse. Sort by increasing sector and take the prefix whose projected fractional information is nearest 69%, with at least five discovery sectors and four reserved sectors. In the information score downweight full-frame sectors later than S55 on faint stars because TGLC products are sparse there. Reserve all unlisted sectors and every alternative product from each held-out sector. Do not use a new cadence from a reserved sector even if it appears during this search. A failed product carries no weight. Never move a reserved visit into discovery to compensate. Use only the matched target, no neighboring light curves or field bundles.

## Analysis

Use standard SPOC quality-zero short cadence when selected, otherwise public full-frame products in fixed precedence. Keep both flux channels. The initial scans on the discovery observations are exploratory. Use the same filters for both signs, with the published positive benchmarks from the earlier search as instrument tests. Check symmetric light-curve injections and measure recovery above the noise. A high scan score after period and epoch selection is a lead only. Inspect the actual time stamps for gaps, individual-event leverage, detector issues and repeated red noise. Every held-out trial requires a separate dated and hashed prediction and decision rule at the cohort level, with real known controls and inverse signs. No planet classification can rest on discovery scans alone.
