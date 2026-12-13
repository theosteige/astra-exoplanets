# Radial velocity audit

The six saved prediction files in [rv_coord](../rv_coord/predictions/) reproduce their original hashes. Running [the local verifier](../rv_coord/scripts/verify_all_seals.py) compiled 94 rows. These are test invocations. The same star and sometimes the same exposure contribute to multiple rows. The positive and negative labels were assigned before each campaign’s test. Some data were also used in earlier campaigns, so a campaign-specific holdout does not guarantee a project-wide holdout.

| Screen | Positive controls | Activity or other negative controls | Exploratory targets |
| --- | ---: | ---: | ---: |
| Fixed phase z ≥ 3 | 16/29 | 0/10 | 1/55 |
| Marginal Δln L > 1 and best local z ≥ 3.5 | 22/29 | 4/10 | 2/55 |

The four negative-control passes in the more flexible screen include TOI-455 and three archive variants for BD+52 857. All four give **negative** amplitude at fixed phase. This is a warning about period uncertainty, aliases, and correlated data. The flexible screen is unsafe for a confirmation claim. GJ 1, the fixed-phase success among exploratory targets, is compromised by rotation, short time coverage, and activity indicators. [Full research log](../rv_coord/reports/final_report.md) and [test table](../rv_coord/reports/master_blind_summary.csv).

Several earlier velocity estimates in [the initial campaign](../rv_neon/) are affected by velocity units or commissioning spectra, documented in the later audit. Use those files as an exploratory record. There is no dynamical confirmation in either set. The earlier raw campaign summaries include provisional language about novelty and independent recovery. Those descriptions do not establish mission-wide clearance.
