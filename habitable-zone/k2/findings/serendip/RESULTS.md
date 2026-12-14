# No return campaign released

The 27-star discovery search found **one** dimming and **seven** brightening clocks above the exploratory screening thresholds. Five different stars generated the brightening clocks, including two on the lone dimming star. None of these events justifies releasing a later K2 visit. The low detection efficiency for smaller injected signals limits what this null result says about the population.

## Integrity and coverage

Registration `c6aa89048b6e71a39584caca8d3d3d64113b6a4c86ced176536204853920a7c4` and the 147 inputs were verified at private commit `cf302c08f6f20eb793dc74f6df3572f3b7dfadf9` at 09:48:12 UTC on 2026-12-14. Requests started at 09:48:33.137527 UTC. The last science response was logged by 09:49:17.314178 UTC. All 81 discovery files and the 15 spent control products passed their checks. These are three reductions of each of 32 first campaigns. All later K2 observations, pixel products, and external observations remained closed. See receipts.csv for URLs, response digests and times, and accounting.csv for every clock type and sign including searches with no threshold crossings.

## Known signals and sensitivity

The period search returned K2-288 B b, K2-72 e, K2-9 b, K2-332 b and K2-117 b as the highest-ranked dimming clocks in their respective systems. K2-117 c ranked seventh. No matching inverted clock was recovered. These are blind search ranks within known systems. Discovery screen cuts can still exclude some of the controls.

The analysis injected 108 artificial signals, with the same orbital phases in dips and brightenings and real cadence gaps retained. Among the 27 stars, 12 had at least two covered events for the 1.6 Earth-radius trials and 14 for the 2.5 trials. Correct periods passed screening for 2/12 dimmings and 0/12 brightenings at 1.6, then 5/14 for either sign at 2.5. Of six stars with nominal multiple-event signal-to-noise at least eight at 2.5, five passed in each sign. The two stars exceeding that nominal threshold at 1.6 both failed the strict screen in both signs. The two positive 1.6 recoveries came from below the nominal threshold. Including isolated-event recoveries gives 3/27 and 7/27 for dips, 0/27 and 8/27 for brightenings at the two sizes. The small paired samples do not support extrapolating a recovery efficiency to all K2 stars.

## EPIC 211706555

Three possible events at BKJD 3269.0028, 3302.4438 and 3335.8848 implied a period of 33.4410 d. The common score was 4.05, the weakest of three corrected flux statistics was 5.29, and the weakest retained statistic after deleting the strongest individual event was 2.66. The maximum odd/even contrast was 3.29. We examined the detector behavior after initial selection. The following evidence is exploratory and uses the same discovery photons.

* The middle event immediately follows a thruster flag. Its integrated window includes two full-mask rolling-band warnings. The third includes four such warnings, two in the optimal aperture, as defined in [K2 data release notes, Appendix A](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/KSCI-19116-002.pdf#page=37). The local quadratic fit to raw SAP gave a bright residual at event three against a steep decline. A separate linear fit in challenge.csv illustrates baseline sensitivity.
* Requiring zero quality bits leaves only 19% of the third event's modeled weight in its core. A fitted depth is unavailable. Regressing raw SAP against spacecraft position using data away from predicted transits gives 1,235 and 3,791 ppm for the two scoreable events. Their common-depth reduced chi-square is 9.61. Alternative position smoothings give 6.22 to 8.89. The 34.487 d brightening on the same star reaches 6.09 with reduced chi-square 0.64 in the main position model.
* No other signed Campaign 16 discovery star is on the same detector channel 26. At each of these times the highest contemporaneous FCOR dip among ten or eleven available field stars is below two in signal-to-noise. This does not eliminate a local artifact.

The event list, detector trajectories, signed calibration and unfavorable outcomes remain in this directory. No independent recovery, radius determination, statistical validation or novelty claim follows.

## Reproduction

From the K2 directory, set `REG` to the registration digest above and allow one BLAS and OpenMP worker. The stored astrometric, receipt and trial tables can be verified offline. To regenerate the science measurements, use a clean copy with the original K2 products or a matching MAST response and a separate output location for comparisons. Runtime timestamps will differ on a new retrieval. The control NPZ digests apply to the original cache. A fresh MAST download must instead match the original raw digest.

```sh
python serendip_sources.py
python serendip_freeze.py --check "$REG"
python serendip_search.py "$REG" --retrieve
python serendip_vet.py "$REG"
python serendip_release.py "$REG"
```
