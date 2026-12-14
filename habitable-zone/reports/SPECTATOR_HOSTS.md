# Irradiation and priority of two early K2 signals

These are discovery hypotheses. The original search found two qualifying dips and five brightenings across five stars. The [alias checks](../k2/findings/neighbor_aliases/RESULTS.md) use the same observations. No return visit influenced this stellar calculation.

| EPIC | Period (days) | Radius scale (Earth) | Incident flux from J / K (Earth) | Fraction in optimistic zone from J / K |
|---|---:|---:|---:|---:|
| [212464711](spec212464711/photometric_scale.csv) | 11.913467 | 0.94 | 1.318 / 1.291 | 0.998 / 0.998 |
| [211840719](spec211840719/photometric_scale.csv) | 12.376451 | 1.07 | 1.416 / 1.388 | 0.880 / 0.916 |

Both hypotheses fall hotward of the conservative zone. The 23.826934-day alternative for EPIC 212464711 would receive about 40% as much flux as the listed period if the light is lost from the same star. The radius column rescales the original area estimate with the revised stellar radius. It excludes uncertainty from transit depth, impact parameter and dilution.

[Gaia DR3](../k2/design/spectators/footprints/field.csv) supplies parallaxes. Both live ESA source requests returned an HTML service outage, so no DR4 row was used. We cross-checked the identifiers in the ExoFOP target records. The stellar calculation uses 2MASS photometry recorded in the TIC, the Pan-STARRS mean r magnitude with a 0.08 mag uncertainty floor and the IRSA dust column. Following the empirical M-dwarf [radius and bolometric corrections](https://doi.org/10.1088/0004-637X/804/1/64) and [mass relation](https://doi.org/10.3847/1538-4357/aaf3bc), the code propagates shared parallax and color uncertainties through the [Kopparapu boundaries](https://doi.org/10.1088/2041-8205/787/2/L29). It draws a uniform fraction of the full dust column as a sensitivity bracket and also computes clear and full-column cases. J and K share the same color and distance. The listed fractions describe the adopted single-star calculation. They provide no validation probability.

The NASA, TOI, CTOI, ExoFOP, DOI, arXiv and SciX exact identifier checks returned no planetary record at either target. The [first](spec212464711/public_repositories.json) and [second](spec211840719/public_repositories.json) repository searches retain period-only matches separately. Neither search turned up the target IDs. Each raw ExoFOP record lists three files. Descriptions identify photometry diagnostics and a light curve, plus a stellar model on the second star. Their contents remain unexamined. Full file review, single-event history, pixel localization and independent recovery are outstanding. A lack of hits alone cannot establish priority.

Run `python -B src/spectator_hosts.py` from the project directory to reproduce the two tables using the stored static inputs. Each calculation uses 131,072 draws. The script checks input hashes and requires output byte agreement.
