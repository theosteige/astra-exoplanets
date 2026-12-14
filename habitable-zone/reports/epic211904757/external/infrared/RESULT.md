# Infrared coverage and sensitivity

**No useful transit constraint.** The candidate at 26.67 days has no samples meeting the 1% padded threshold in either infrared archive. SPHEREx misses both clocks in all 220 frames. The closest frames are 249.94 minutes and 5,238.90 minutes from the respective centers. Among 303 WISE times the closest to a candidate transit is 78.33 minutes away. The largest geometric overlap probability is 0.049%. Expanding to a full duration each side plus an hour yields two WISE times, excluded under the [original rule](PLAN.md).

Only the exploratory 75.67-day comparison clock has a nominal overlap. WISE frames taken 11 seconds apart cover the same predicted event near MJD 56772.47. A frame 95 minutes earlier has just 0.076 of the mean profile weight. These data already entered static characterization. They provide no independent confirmation.

## Comparison stars

I fixed the [control rule](CONTROL.md) in commit `a35eb81a`. Sixteen reference stars supplied 211 pairs sharing the cadence and brightness criteria. After frame correction, the paired weighted W1 and W2 depth has a scaled median absolute deviation of 1.46% and an RMS about the median of 1.77%. The false trigger fractions are 0.76% for dips and 0.39% for brightenings. Stars contribute equally, so these fractions differ from counts divided by 211. Each star supplies multiple pairs and the same frames contribute to multiple reference estimates.

The largest predicted WISE depth on the nominal coeval grid is 2.69%, for the 0.060 solar mass, 0.5 Gyr case. Its implied occultation hides almost all of that secondary's light. The [injection table](recovery.csv) gives 12.0% and 15.2% sensitivity for the two directions even here, below the required 80%. A 1,224 ppm signal is effectively indistinguishable from noise. The actual target photometry was therefore left unscored. No probability factor or extra credit is assigned to either period.

## Replay

Run `python -B src/epic211_infrared_window.py evaluate` and `python -B src/epic211_infrared_power.py` from the project directory. The first matches only the timestamps and digests against the [locked predictions](forecast.json) and writes the [coverage summary](coverage.json). The second reads only control photometry and stellar models, with [input and result hashes](feasibility.json). Both compare existing tables before accepting a repeat.
