# Gl 445 optical discovery result

**No peak qualified for a new prediction.** This is an archival discovery-screen failure. There is no new planet or measured upper limit from this screen. All 205 reserved Gl 445 SPIRou products, the 36 later CLS records, and all TOI-2120 science remained closed. No changes were made to any earlier reserved set.

## Provenance

The [date projection](pairir/time_lock.json) was preserved with 185 dependencies at remote `3dd15aa65794d229787d37f7428e399d677c013d` before 11:47:19 UTC on 14 December 2026. The [optical allocation](pairir/allocation.json), [decision criteria](DT_PLAN.md) and 241 dependencies were verified at remote `c129d270309b5662b3d19254c7fbd0341b1da4a9` by 11:55:12 UTC. The two selected legacy extracts were created at or after 11:55:16 UTC. The [CARMENES receipt](pairir/discovery/carm.json) covers 66 rows, [HIRES receipt](pairir/discovery/cls.json) 28 rows. Only the pre-split HIRES subset and previously available CARMENES DR1 were used on this star.

One CARMENES record lacked a usable primary value or uncertainty. The [primary reduction](pairir/results/stats.csv) combined the remaining 65 measurements into 63 nights with a median internal uncertainty including the nightly floor of 1.33 m/s. All 14 pre-upgrade and 14 post-upgrade early HIRES nights survived. Each HIRES configuration had its own zero point, slope and 467-day pair. The Gl 445 literature, astrometric ambiguity and unrecovered primary orbit table are addressed in the [plan](DT_PLAN.md). The published hypothesis is a nuisance. No independent mass measurement is attributed to it.

## Evidence

| Search | Leading period in days | Semi-amplitude in m/s | Q | Larger empirical tail | Projected signed SPIRou score |
| --- | ---: | ---: | ---: | ---: | ---: |
| CARMENES | 29.4064 | 1.57 ± 0.47 | 3.355 | 0.857 | 1.60 |
| CARMENES and HIRES | 29.3848 | 1.81 ± 0.52 | 3.508 | 0.750 | 1.87 |

The [leading frequencies](pairir/results/peaks.csv) are correlated through shared observations. Both are near the mean synodic month. Only the CARMENES fit met the formal lunar veto on its own shorter baseline. The fixed-frequency nominal tails 0.0059 and 0.0033 do not account for selection. The [16,380 maximum-score draws](pairir/results/maxima.csv.gz) include both tracks at every draw and protect the two-track family within this experiment. No search-wide confidence for the whole mission is implied. Neither track met the Q, maximum-tail, sensitivity or prospective-power requirements. None of the [eight assessed frequencies](pairir/results/admission.csv) passed either threshold. The scores in the last column were derived from the observing calendar and the fitted optical curve, without measuring any reservation.

The [38.142-day GJ 687 b control](pairir/results/ctrl687.csv) had signed projections of +9.79 from CARMENES to SPIRou and +4.29 in reverse. The [eccentric 2.644-day GJ 436 b control](pairir/results/ctrl436.csv) reached +3.80. Reversed signs had exactly opposite scores. These are retrospective controls from earlier experiments only. The strength of the controls does not establish sensitivity to three-Earth-mass planets, especially under the [observed windows](pairir/forecast_power.csv).

## Offline reproduction

Keep all files listed in [the release manifest](dt_manifest.json) in this directory structure. With Python, NumPy, SciPy, PyArrow, pandas, Astropy and requests, run `python -B dt_replay.py --verify` and then `python -B dt_replay.py --local`. The local mode checks both sealed projections, prior IDs, exclusions, information from the mission schedules, all synthetic rehearsals and control signs, the two legacy extraction receipts and every discovery table. It reuses the signed sky and publication checks without requerying live services. No retrieval of archive data or execution in the previous workspace is needed.
