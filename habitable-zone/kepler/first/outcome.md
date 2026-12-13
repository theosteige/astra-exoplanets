# Kepler-1650 prospective result

**The additional 33.7462-day dimming failed.** This target does not advance.
Kepler-1650 b remains a positive control. This is an archival experiment,
with no new planet identification or exclusion of smaller companions.

The discovery quarters suggested a 370 ppm, 3.32-hour signal in KIC 7304449.
The known 1.53818-day transits had been masked. The archive check found
the known planet under TIC 273502299. A close numerical match in UKIRT
upload 154552 was part of a star's declination, 42°51′33.77″. No equivalent
33.75-day signal surfaced in the preliminary records review. Additional
priority work was discontinued after the photometric failure.

The [forecast](prospective.json), [protocol](../test.md) and code were
pushed at commit d57394ded7544bda10b8bee835d09756afef4960 before retrieval
of Q3, Q10, Q13 and Q16. The nine covered PDCSAP epochs yielded 68 ± 88 ppm
at the specified times, a signed score of 0.77 against an expectation
of 4.22. The SAP score was 0.94. Marginalizing over the discovery draws
gave a log predictive ratio of −1.63, favoring the no-dimming model.
The competing brightening also failed. The known inner planet yielded a
signed score of 21.26 with the same quarters. All nine published controls
with usable windows had positive signed scores above four in PDCSAP.
Kepler-62 f had no covered event. These published-clock checks include
ephemerides informed by the full mission.

See [scores](blind/scores.csv), [event measurements](blind/events.csv),
[phase offsets](blind/phases.csv), [prediction averages](blind/posterior.json)
and [MAST receipts](blind/receipts.json). From the habitable-zone directory,
run the following commands in a fresh checkout at the recorded version.

```sh
python src/kepler_test.py verify first
python src/kepler_test.py test first
```

The second command downloads only the allocated test quarters, requires their
recorded SHA-256 values and regenerates the compact result tables. The
original retrieval timestamps remain in the committed receipts. The epoch
convention is BKJD everywhere in this experiment, including fields called
`btjd` in shared code.
