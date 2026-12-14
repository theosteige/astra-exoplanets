# Three cool K2 targets in the direction of M67

The [release entry](release.txt) precedes retrieval of six public K2SFF text products. The stars were selected by position, photometry and coverage and need not belong to the cluster. [Receipts](receipts.json) include the four previously used control products. The new sample had no C16 or external flux access. The original spatial masks are recorded in [guard.csv](../../design/m67/guard.csv). The later 300 arcsec policy applies to future cohorts.

The signed C5 and C18 search retained 400 trial solutions across all five stars. At the [three control ephemerides](controls.csv) there were significant dimmings for K2-343 b and c and K2-124 b with no opposite-sign recovery. Of the 101 [local fits](checks.csv) for the new stars, only EPIC 211424321 had clocks surviving the consistency filters. All five dimmings scored below all four brightenings on that star. The best dimming had period 49.6656 days, rank 5.03, minimum local z 5.68 and weakest campaign z 2.43. The best brightening had rank 5.77. The five dimming periods are not independent, with nearly coincident first events at 2362.24 and 2362.25 BKJD and another pair at 2334.03 and 2334.05 BKJD.

| EPIC | Injected dimmings recovered | Injected brightenings recovered | Reason to deprioritize |
|---|---:|---:|---|
| 211418902 | 0/3 | 0/3 | Large low-frequency variations, no consistent C5 and C18 dimming |
| 211420214 | 3/3 | 2/3 | Leading 47.32 d fit has 97 percent leverage from one cadence and an area radius of 3.01 Earth radii |
| 211424321 | 3/3 | 3/3 | Four stronger competing brightenings |

There were no reversed [injection recoveries](injections.csv). The injections have a nominal total white-noise score of ten, on three clocks per host. These small counts do not estimate a universal completeness fraction.

[Individual-event checks](isolated.csv) and [variability summaries](variability.csv) are descriptive additions following the search. In EPIC 211418902 the 21.87 day trial had a strong C18 score but opposite C5 sign and a common-depth fit with poor residuals. The highest isolated C18 dimming near BKJD 3458.235 has a depth around 9,400 ppm and projected area radius 3.74 Earth radii. The C5 series also shows a positive excursion exceeding six times its median stellar flux. These structures are outside the reliable range of this aperture analysis. No C16 test is requested. These data cannot exclude all small planets.

Run the following from the K2 directory after restoring the products described in the design. The first two commands verify the signed inputs and the saved outputs. The third computes the supplementary diagnostics on the same ten files. The registration and both initial analyses were replayed with networking disabled.

```sh
D=4c5e3656ccba09389800b56f80faa0bca26c0954107317306f177d69160ee454
python m67_data.py "$D"
python m67_search.py "$D"
python m67_isolated.py "$D"
```
