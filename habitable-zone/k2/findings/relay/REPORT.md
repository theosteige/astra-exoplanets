# Two K2 and TESS discovery pairs

Neither target supports an independent test. The analysis read the two registered TESS discovery light curves and the previous K2 discovery and control products only. The two C17 light curves, TIC 178944100 sector 91 full-frame measurements and all other reserved data remain unopened. No detection or statistical validation is claimed.

## Order and provenance

The registration digest was `0d82c9fabef5927da992eedef7bf616496ee1ebab367f56833c2551da50ccf9e`. The private remote at `aede583192bddb96843cefb24c60f6620ef1a549` was verified at 07:55:36 UTC on 14 December 2026. Authorization followed at 07:55:53 UTC. Both original TESS FITS files arrived after 07:55:57 UTC. The access statement and archive URLs, times, file digests and bin counts are in `authorized.json` and `source.json`. Offline verification preceded numerical work.

## Results

| EPIC | TIC | TESS sector | Maximum dimming score | Dimming review / stress | Brightening review / stress |
|---|---|---|---:|---:|---:|
| 212744106 | 178944100 | 46 | 5.84 | 0 / 0 | 9 / 0 |
| 212817431 | 203206043 | 91 | 8.99 | 1 / 0 | 23 / 7 |

Each sign retained 48 periods per target. Scores describe a search with many trials and correlated aliases. Several brightening periods share events. Their abundance is a warning against interpreting any uncalibrated score as a false alarm probability.

The sole dimming to reach review, on EPIC 212817431, had period 13.729893424 d, reference time 2427.544994001 BKJD, duration 1.271 h and combined score 8.54. This reference time is simply an ephemeris origin. The only contributing K2 event at 2413.81510 BKJD had one core sample within 13.1 min of a reset. Its K2 score fell from 7.82 in the mixture to 0.77 in FCOR alone and was 6.01 in K2SFF alone. Five other predicted C6 windows failed the observable template criterion. TESS scores were 2.94 and 2.07 at 5942.3977 and 5956.1276 BKJD, with the first near the sector boundary. Removing inadequately covered events left zero stable joint support. Of 244 tested alternatives including this clock, 22 had score above eight, driven by the same K2 event. This fails both reduction consistency and stable coverage. All 24 retained two-event dip clocks, including 29.4494 d, shared a higher raw score of 8.99. Their TESS score of 3.53 fell below the required 4.25.

The full signed dispositions and event-by-event diagnostic data are archived. Historical variable names `n5,z5` denote the first input (C6), and `n18,z18` the second (TESS). The `index` field is local to the target and sign. Scores, injected recoveries and counts are discovery diagnostics only.

## Checks

All four known K2 planets and nine known TESS planets produced positive responses at their published ephemerides, with scores from 6.03 to 42.04. These use the existing discovery controls and do not measure blind recovery. Of twelve timing draws per star, six and seven had the required support in both missions. Across two radii and signs the 96 injection responses and all 16 blind searches are preserved. Seven of eight blind injected dimmings and six of eight injected brightenings matched the input timing. Five of each sign met the review cuts. These small samples cannot establish survey completeness. Injection after pipeline processing excludes upstream attenuation. For example, on EPIC 212744106 the median recovered fraction for visible 2.5 Earth-radius dimmings was only 0.42 even at this stage.

As a supplementary audit, `relay_windows.py` reuses the 16,384 static period, phase and duration draws per host. It counts time samples inside each predicted transit and asks if at least one event per discovery instrument has at least 75 percent of nominal in-event support. It never reads the return data. In TESS sector 46, 4,157 retained eight-minute bins span 25.37 d and the largest interval between points is 2.27 d. In sector 91 the 2,808 bins cover only about 15.60 of 23.68 d and the largest interval is 7.71 d. Nominal complete-window geometry in both discovery campaigns was 65.6 and 75.2 percent respectively. Actual substantial sampling in both was 62.6 and 49.4 percent. These estimates compare planned visibility to realized sampling under a specified threshold. They ignore red noise, partial-bin weights and detector systematics. Neither is a probability that a planet exists.

## Reproduction

Use the locked steps in `design/relay/PROTOCOL.md` through the injection stage. Then run `python relay_windows.py DIGEST` and `python relay_report.py DIGEST --close` from the K2 project root, substituting the registration digest above. The duty-cycle diagnostic and this report were added after the locked search. They do not change the ranking or the disposition.
