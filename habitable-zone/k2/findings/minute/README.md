# K2 short-cadence feasibility

This is a static census of the [approved programs](https://keplergo.github.io/KeplerScienceWebsite/k2-approved-programs.html) and their [combined table](https://keplergo.github.io/KeplerScienceWebsite/data/GO_all_campaigns_to_date.csv), with a geometric estimate of the gain from shorter integration. No short-cadence timestamps, quality flags, fluxes or pixels were accessed. A program label is not proof that usable data were delivered.

The source table, downloaded on 2026-12-14 at 11:04:19 UTC, matched an earlier independent SHA-256 receipt. The preliminary table `short.csv.gz` deliberately includes every star with a program string containing “SC”. This also catches `DISC` in names for bright-star masks and tile names. Only explicit `GO[0-9]+_SC` labels enter `standard.csv.gz` and the results. Campaign 9a and 9b count as one. This leaves 2,275 distinct EPICs, with 664 listed for more than one campaign and 172 having that label in multiple campaigns. All 45 multi-short-cadence white-dwarf program cases in the earlier census retain that designation.

The 20 listed K2 cohorts give 153 unique matches with stellar estimates. The first occurrence in the precedence order in `minute_power.py` supplies adopted parameters. `matches.csv` retains cross-list matches. Among 115 recurring directions, 85 lacked a prior host flag in the local selection history. Of these, 23 have a short-cadence program in an original discovery visit and eight have one in an assigned return as well. Neither the counts nor the program labels change any assignment, and previous observations remain spent.

## Sensitivity

At the same photon rate, the matched-filter information for a transit with normalized deficit h is proportional to the time integral of its squared, exposure-averaged template. I used a 13% ingress trapezoid, circular orbit, negligible planet size in the duration, 34 log-period values across the optimistic zone and 26 impact parameters from 0 to 0.96. The numerical integral averages over unknown sampling phase. The assumed 29.42-minute cadence and one-thirtieth short cadence approximate the [Kepler integration pattern](https://archive.stsci.edu/kepler/manuals/Data_Characteristics.pdf#page=10). The model omits read noise, reduction loss, changing duty cycle and correlated noise. It cannot forecast gains from alternate flare cleaning.

The median of these 23 stars' typical signal-to-noise ratios improves by 2.24%. Only two exceed 10% in this calculation.

| EPIC | Discovery label | Return label | Median gain | 90th percentile gain |
|---|---|---|---:|---:|
| 211332457 | C5 | C18 | 13.0% | 30.3% |
| 212178513 | C5 | none in C18 | 10.9% | 25.2% |

For EPIC 211332457 the previous 7.12095-day fit has a 70.6-minute duration. The integration-only rescaling gives a score of 4.10 from 3.84. No additional dimming injection in the previous sample moved above a nominal raw score of 8. The counts stay at 0/5, 2/5 and 5/5 for radii 1, 1.6 and 2.5 Earth radii. These are projections on prior long-cadence summaries and cannot validate a signal. EPIC 212178513 also has an earlier survey overlap. Neither direction warrants a new opening from this estimate alone.

Run `python minute_power.py --check` from the K2 directory for offline verification. Add `--catalog` only to verify the public program table again. Tables processed by this script are static catalogs and two existing discovery summary files.
