# Next search choices from metadata alone

**Recommendation.** Avoid another broad sweep of the remaining ordinary FFI targets at the same sensitivity. A small low-latitude pilot is worth considering if catalog and detector checks can exclude blends first. For an Earth-size goal, prioritize higher precision or intrinsically smaller, closer stars outside this footprint. Revisit existing public RV and timing archives on quiet targets before extending to fainter FFI directions.

The pre-acquisition eligibility table had 20,212 rows. Of the 13,427 outside the final 6,785-star survey, 6,866 remain after the original brightness, astrometric and latitude cuts and a conservative 1,050-arcsecond separation from active fields. [The calculation](strategy.py) uses only catalog positions, proper motions, visit counts and the old noise model. No target measurements or future-sector fluxes were requested. It allows each target to use the best of 14 hypothetical temporal splits. This optimistic count assumes 19 useful days per sector, reference period 1.25 times the estimated recent-Venus boundary period, 70% weight for a TARS discovery visit, and at least three and two expected events in discovery and test. The [printed pairs](strategy.log) give the number reaching the two score thresholds, followed by the number also meeting the event-count limits.

| Population | 2.4 Earth radii, projected 7 / 5 with enough events | 1.6 Earth radii, same test |
| --- | ---: | ---: |
| Original survey roster, best possible split | 764 | 0 |
| Remaining after the same cuts | 0 | 0 |
| Same remainder, 25% lower noise | 1 | 0 |
| Same remainder, 50% lower noise | 1,078 | 0 |
| Remaining that fail at least one original cut | 83 | 0 |

The last row has 63 stars failing only the latitude preference. [The metadata-only list](plane_screen.csv) flags 19 with 4° < |b| ≤ 7°, RUWE < 1.15, no Gaia multiple-peak indicator, and stellar radius below 0.30 solar. Five reach projected scores of at least 9 and 6 for an assumed 2.4-Earth-radius world. Sixteen of the 19 would require a TARS discovery visit for the tabulated split. These are possible search directions, not signals. No observing roles have been assigned.

The 1,050-arcsecond clearance applies to coordinated fields, earlier explored FFI directions and this survey, plus the MEarth and nearby and late-K K2 rosters checked at multiple proper-motion epochs. None of the 19 also clears 1,050 arcseconds to the broader catalog of all historical two-minute and known-host coordinates. The minimum in that catalog is about 324.5 arcseconds. A future allocation must recheck every current team roster, the actual aperture geometry, prior reports, and proper-motion paths before any exposures are requested. This list must not be treated as a guarantee of no prior overlap.

For a pilot, rank the five strongest metadata rows first. Check Gaia source density and color-based flux ratios, potential eclipsing contaminants, and applicable archive footprints. Use only directions that survive those checks. Prefer targeted small images where enough precision and spatial separation are achievable. Set disjoint discovery and later visits in advance. Evaluate the same sign-reversed controls and known calibrators. Freeze predictions before opening any independent test. The original signed discovery screen retained more brightenings than dimmings, and the injections had weak sensitivity below 2 Earth radii. Repeating that search at fainter magnitudes would have limited value.
