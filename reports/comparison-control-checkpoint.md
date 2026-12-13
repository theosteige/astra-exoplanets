# Comparison runs saved on 13 December 2026

Separate from TOI-2215. These are auxiliary checks on previous targets. They do not enter the TOI-2215 validation, survey false-alarm statement or candidate-selection rule. The two simulations were paused while the computer was on a low-power adapter and then closed at the last completed output. The original shards are preserved in the local working directory. The consolidated tables are tracked in Git.

| Experiment | Completed | Planned | Files |
| --- | ---: | ---: | --- |
| HIP 8152, block signs | 768 | 768 | [Null results](../results/hip8152/resample_null.csv) |
| HIP 8152, circular shifts | 768 | 768 | [All trials](../results/hip8152/resamples.csv.gz) |
| HIP 8152, main injection | 768 | 768 | [Recovery](../results/hip8152/resample_inject.csv) |
| HIP 8152, weak injections | 166 | 256 | Same recovery table, partial |
| Four other TIC targets, batches per star | 234 | 256 | [Counts](../results/bright/control_counts.csv) and [trials](../results/bright/control_trials.csv.gz) |

The HIP file includes the observed series, a removal and a re-addition, for 2,473 rows in total. For TIC 356158613, 80682484, 28116365 and 197591675, each 16-series batch contributes to a mixed design. The 3,744 rows per star include the observed and subtracted series, 1,403 wild, 1,403 rotation, 468 inject and 468 shift trials. The signs in the control counts use d for dimming and u for brightening. A match is a period and epoch recovery in the stored grid. A score applies additional cuts to the top retained templates. These trials were run at selected targets and do not quantify a survey-wide false alarm rate.

The following commands resume the optional experiments in the **original populated analysis directory**. The survey and data caches are excluded from the repository. Each simulation tests for existing output and writes new shards through a temporary file.

```sh
python src/hip_resample.py wild:341101:768 rotate:342101:768 inject:343101:768 weak:345101:256
python src/multi_resample.py 0 256 356158613 80682484 28116365 197591675
python src/other_search_controls.py
```

The last command can also read the consolidated trials from a clean checkout. Refer to [the earlier test design](hip8152_tests.md) and the individual target reports before using the results.
