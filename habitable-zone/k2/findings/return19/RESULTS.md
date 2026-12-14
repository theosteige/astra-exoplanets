# Campaign 19 recovery outcomes

**Neither clock recovered.** Both tests passed the coverage requirement. Each failed all five remaining gates. All 42 C19 visits are now spent. These measurements cannot serve as future independent tests.

The [protocol](../../design/return19/PROTOCOL.md), [comparison roster](../../design/return19/sample.csv) and [pre-access correction](../../design/return19/READ_FIRST.md) were remotely verified by 05:04:35 UTC on 14 December 2026. [MAST retrievals](receipts.json) began at 05:04:47 UTC and ended at 05:04:53 UTC. There were no substitutions. The [decision record](verdict.json) was reproduced exactly in an offline replay.

| EPIC | Predictions supported | Expected median z | Weighted z | Dip score | Brightening score | Dip phase rank | Adjusted pool rank | Eligible comparisons |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 246296954 | 92.6% | 2.11 | 0.46 | −1.150 | 0.284 | 0.873 | 0.930 | 20 of 20 |
| 245953583 | 100% | 1.89 | 0.99 | −0.847 | −0.763 | 0.785 | 1.000 | 20 of 20 |

These are the primary position-corrected PDC diagnostics. The median expected matched-filter z assumes the C12 shape and the independently measured C19 noise. The two best supported templates had z of only 1.44 and 2.28 respectively before deleting any cadence. SAP weighted z was below 0.30 in each case. These data do not corroborate the selected C12 clocks.

[Signed comparison-star injections](injections.csv) passed the initial score and sign-ratio cuts for 6 of 20 dips and 10 of 20 brightenings for EPIC 246296954, and 3 of 20 dips and 4 of 20 brightenings for EPIC 245953583. These counts describe only part of the decision procedure on comparison stars. They do not measure target-specific detection completeness. The low power and timing uncertainty preclude ruling out planets on either star.

No other measurement was released by the [authorization](release.txt). Reproduce the [signed registration](../../design/return19/registration.json) and the decision with the following commands from the K2 project root. Omit the second command if the cache is already present.

```
python return19_register.py --verify e98c45e114efed207c224f9cb1253e0c95e193e155c2ca59232cf35d1c7fad91
python return19_test.py e98c45e114efed207c224f9cb1253e0c95e193e155c2ca59232cf35d1c7fad91 --retrieve
python return19_test.py e98c45e114efed207c224f9cb1253e0c95e193e155c2ca59232cf35d1c7fad91
```

The expected SHA-256 of the decision is `1490bc99192b8a40fa81a99f344d8d5b2cf1a9ba1cd37536bda164bc5be15863`.
