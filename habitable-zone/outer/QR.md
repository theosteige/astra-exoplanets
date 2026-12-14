# Nearby-planet RV residual search

**No qualifying new planet.** All 124 reserved measurements remain unopened. The analysis used only the 210 registered discovery rows from three time series. Earlier [metadata](QR_TIME.md) and the [observing split and thresholds](QR_PLAN.md) describe the census of 108 cool hosts, the ten-star date-stage roster, the prior exposure guard and the three selected stars.

## Results

The frequencies cover the full nominal optimistic habitable zone at each star. Errors and astronomical activity make the mass estimates below apparent circular minimum masses. None establishes a planetary mass. Probabilities refer to the maximum fit improvement over the whole zone, multiplied by three for the number of stars. Each test used 8,191 draws. The signed detection criterion required all three probabilities to fall below 0.01.

| Star | Peak in days | K in m/s | Apparent Earth masses | Gaussian | Whole-night signs | Weekly signs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| GJ 3988 | 11.198 | 4.05 | 4.59 | 1.000 | 0.322 | 0.976 |
| GJ 1151 | 28.630 | 1.70 | 2.44 | 1.000 | 1.000 | 0.707 |
| Gl 725 A | 53.660 | 1.87 | 5.27 | 0.037 | 0.050 | 0.361 |

[Primary fits](quiet/fits.csv), [nulls](quiet/nulls.csv), [competing frequencies](quiet/broad.csv), [sampling aliases](quiet/aliases.csv), [activity indicators](quiet/activity.csv) and [leave-one-night fits](quiet/leave.csv) record the full checks. On all three stars at least one period outside the zone had a larger improvement. GJ 3988 has no contemporaneous activity columns in its projected IRD table. On GJ 1151 the H-alpha index peaks near 28.07 d, and activity regression moves the leading velocity period to 9.75 d. GJ 1151 also has a 1,073-day gap between its discovery seasons.

For Gl 725 A, 53.66 d is consistent with half the reported 103.1 ± 6.1 d stellar rotation. Joint indicator regression moves the peak to 58.91 d. A supplementary [rotation covariance grid](quiet/gp.csv) used one, three or eight rotation periods of coherence and three choices for the periodic kernel width. The best restricted-likelihood fit at 103.1 d reduces the improvement at the original period from 16.46 to 5.29 and shifts the highest peak to 26.87 d. The [conditional tests](quiet/gp_nulls.csv) there all give corrected probability one. This comparison cannot establish a specific physical origin.

## Sensitivity and limitations

The [known clocks](quiet/recovery.csv) gave free-phase amplitude divided by formal error of 3.25, 0.50 and 3.94 respectively. The fixed-phase projections using the static NASA periastron labels for GJ 3988 b and Gl 725 A b and the conjunction label for GJ 1151 c gave +0.13, +0.61 and −1.72. No published-phase control passed three. [Reinterpreting the two periastron labels as conjunctions](quiet/phase_diagnostic.csv) gives +3.28 and +3.54. This is a post hoc convention check only. The original signed control failures stand. A free-phase fit must be invariant to velocity sign, and [all 5,562 frequency checks](quiet/signs.csv) reproduced this symmetry exactly.

A post hoc [power calculation](quiet/power.csv) injected circular orbits at log-uniform periods and random phase into Gaussian noise using the fitted discovery covariance at each star. It counted a recovery if the peak met all three original [maximum-statistic thresholds](quiet/critical.csv) and was within half an inverse observing span of the true frequency. Of 2,048 trials at three Earth masses on each star, 5, 45 and 7 met both conditions. At ten Earth masses the counts were 1,424, 983 and 1,979. These tests condition on the fitted covariance and use the discovery stage alone. Actual full-validation completeness could be lower. The search cannot exclude rocky planets.

The early [community](quiet/public/reports.json) and [raw ExoFOP metadata](quiet/public/claims.json) checks found no additional period among these three in their identifier matches. No peak warranted a full novelty audit, upload inspection, independent test, confirmation or validation.

## Reproduction

Use Python 3.12 with NumPy, SciPy and Requests. Versions tested were 3.12.13, 2.5.5, 1.18.1 and 2.34.2 respectively. Run from the release folder. Public replay retrieves the exact registered discovery rows, checks each projected table digest against its original receipt, recomputes all 15 science outputs and compares them with the stored tables. The package includes metadata snapshots and checksums. It omits velocity rows. A local replay uses the private discovery cache only when present in the parent directory. Failed selectors or changed observation identities abort the run. This reproduces the velocity analysis starting from the frozen metadata, without repeating surveys of mutable public catalogues or touching earlier research folders.

```sh
python3 -B qr_replay.py
python3 -B qr_replay.py --mode public
```

The [local](quiet/replay_local.log) and [fresh public](quiet/replay_public.log) transcripts record the tests. The [manifest](qr_manifest.json) binds all release contents and records both pre-access private remote revisions.
