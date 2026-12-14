# EPIC 220166618 and the independent K2 Campaign 8 test

**No recovery.** The [test design](design.md) and [input commitments](lock.json) were committed privately at 338c7807fa888c8579fdf4a3f8ee7fa84400f5bd before retrieval. The 14.495792 day TESS clock predicted about 7,014 ppm of dimming. With all six K2 events included, the FCOR average is −539 ± 440 ppm after the measured 1.319 noise factor (adjusted score −1.22). PDC gives −1,622 ± 895 ppm. The fixed and timing-marginalized FCOR log likelihood gains are −254.71 and −39.51. The independently predicted positive flux excursion also fails and covers only one event.

The positive controls K2-151 b, K2-150 b and K2-384 f had adjusted FCOR scores of 25.91, 13.50 and 12.24. Only K2-384 f passed the complete frozen rule. The first two had larger event scatter than allowed (p about 0.000008 and 0.000117). The minimum of two qualifying controls was therefore missed. This prevents a calibrated exclusion. The measured negative depths do disfavor repetition at the frozen times.

The [original scores](result.json) retain the missing SFF outcome. The locked parser treated a terminal comma as a third field in the archive text. A [separate diagnostic](../../../src/epic220166618_txt.py) strips it from the same bytes, giving −607 ± 449 ppm (adjusted score −1.35) for the dimming prediction. [These supplemental results](sff_format_diagnostic.json) cannot change the decision. The TESS Sector 42 check remains governed by its own signed test.

Archive URLs and SHA-256 records are in [inputs.json](inputs.json).

