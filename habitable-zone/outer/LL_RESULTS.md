# LHS 3154 two-sector discovery result

**No signal qualified for an independent test.** This is an archival non-detection with limited sensitivity to small planets. It places no meaningful constraint on nontransiting systems.

The SHA-256 of latecool/allocation.json is `e6340bac73553d8a034fbf5a228a86ec9bc85a52dda4052bdaae4cdef5d4b107`. The verifier reported the private remote revision 2311efcf1bba236adf1d4c9e53dd3f7856aa827d and all 94 dependencies verified by 07:28:21 UTC on 14 December 2026. All eight previously used TOI-6002 control files matched their original raw hashes. The later LHS sectors 51 and 78, associated pixels, other missions and velocities remain sealed.

## Results

TESS SPOC sectors 24 and 25 returned 13,604 and 17,246 quality-zero finite time and PDC samples, respectively. After complete-case filtering and binning, 7,158 and 8,766 bins entered the analysis. The search spanned 64,186 periods for each sign. Counting phase and duration templates gave 2,402,053,626 signed trial positions. Trial positions are correlated and their count is a diagnostic. The pipeline then refit 48 dimming and 48 brightening peaks locally.

The strongest refitted dip was the 35th BLS peak at 6.553878 days with seven supported windows. A fitted depth of 5,704 ± 1,247 ppm gave a score of 4.575 in corrected flux and 4.850 in the uncorrected aperture. Omitting one event reduced the minimum score to 3.862. The strongest brightening scored 4.423. The 6.55-day feature failed the 7.5 threshold, leave-one-out threshold and trial-count screen. The retained period is a record of the rejected fluctuation only. The signed candidate list and local event measurements are in latecool/screen.

The real positive control at the published TOI-6002 b ephemeris recovered 18 events across eight sectors, yielding 3,904 ± 375 ppm and scores of 10.405 and 10.350 in the two reductions. The short blind search on its sectors 54 and 55 failed to retrieve the known clock in its retained peaks. These different results show why the full positive-control score cannot be used to claim two-sector search completeness.

| Injected Earth radii | Dips passing out of six | Brightenings passing out of six |
|---:|---:|---:|
| 1.0 | 0 | 0 |
| 1.6 | 5 | 5 |
| 2.5 | 1 | 4 |

All twelve 2.5-radius injected signals had scores above 12. Five of the six dips and five of the six brightenings passed all criteria other than the size cutoff. The input size lies exactly on the upper acceptance boundary, so upward noise fluctuations are censored. These are prespecified fixed-time tests without a period search. They probe scoring and selection only.

## Reproduction

Run from this directory with Python, NumPy, SciPy, Astropy and requests. The package contains the selectors, signed access record, per-file receipts, and seven outputs. Raw or compact light curves are omitted from the release. The receipt-only command does no network work. Public replay downloads exactly the ten authorized discovery/control products in temporary storage inside this directory. It requires the original file SHA-256, exact extracted field bytes, matching identity and time headers, and identical seven results. No holdout paths are requested. The default recomputation mode expects a local discovery cache.

```sh
python -B ll_replay.py --receipts
python -B ll_replay.py --public
```

The static catalogue inputs relevant to the result and projection digests accompany this stage. Repeating the complete original survey-wide preselection also requires the historical inventories in addition to this package. AstroPy BLS and numerical results may change with dependency versions. Treat any mismatch explicitly.
