# FFI trial ledger

These are selected photometric tests. A positive score denotes dimming unless otherwise indicated. No entry is formal validation. The known TOI-715 b control and the previously catalogued shorter-period signal on TIC 198079261 are not discoveries. The clock columns represent a separate prospectively specified template integrated over an estimated joint timing distribution. Same-pixel ancillary statistics cannot establish independent recovery.

| TIC | Period (d) | Radius proxy (Earth) | Flux proxy (Earth) | Later sectors received/planned | Events | Depth ± formal error (ppm) | Fixed z | Clock z | Inverted z | Gaussian z | Outcome |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| [271971130](heldout/5262666416118954368_test.json) | 19.287877 | 1.82 | 0.684 | 2/2 | 5 | +4,626 ± 1,085 | +3.75 | — | — | +5.40* | Failed (Control) |
| [270257041](heldout/1361918431457900416_test.json) | 13.033315 | 2.02 | 0.659 | 3/3 | 6 | -6,612 ± 2,766 | -2.39 | — | +0.25 | — | Failed |
| [258627097](heldout/2274685705837894272_test.json) | 28.359581 | 2.29 | 0.236 | 13/13 | 12 | -229 ± 875 | -0.21 | — | +0.06 | — | Failed |
| [166671015](heldout/4744208406873052032_test.json) | 19.221324 | 2.18 | 0.842 | 5/5 | 6 | -691 ± 722 | -0.88 | — | +0.56 | — | Failed |
| [198079261](heldout/4678628654309752576_test.json) | 8.452988 | 1.47 | 0.542 | 14/14 | 43 | +1,740 ± 1,533 | +1.14 | — | -1.73 | — | Failed (Prior alias) |
| [220524192](heldout/4721434703563356928_test.json) | 22.700940 | 1.95 | 0.731 | 5/5 | 7 | -1,201 ± 716 | -1.62 | -1.43 | -0.85 | — | Failed |
| [229669951](heldout/1654781702932625792_test.json) | 16.769062 | 2.06 | 0.642 | 17/17 | 27 | -1,791 ± 1,600 | -1.01 | -0.94 | -0.44 | — | Failed |
| [199504686](heldout/1713962950656366592_test.json) | 19.629829 | 1.82 | 0.348 | 3/3 | 4 | -3,058 ± 3,397 | -0.90 | -0.78 | -0.89 | — | Failed |
| [260162781](heldout/5500173537741961216_test.json) | 27.427102 | 1.40 | 0.945 | 17/17 | 18 | +1,060 ± 262 | +2.89 | +2.95 | +1.33 | +0.04* | Failed |
| [272316378](heldout/5214666961130460160_test.json) | 19.224609 | 1.60 | 0.600 | 16/16 | 24 | -644 ± 524 | -1.23 | -1.31 | -0.98 | -0.81* | Diagnostic only |
| [284891295](heldout/1420553668579541248_test.json) | 6.484125 | 1.38 | 1.427 | 19/19 | 65 | -321 ± 2,432 | -0.13 | -0.03 | -0.85 | -0.67* | Diagnostic only |
| [350743717](heldout/4765619334239519232_test.json) | 15.691616 | 2.02 | 0.845 | 18/18 | 19 | -4,302 ± 2,051 | -1.57 | -0.66 | +1.08 | No baseline | Failed |
| [236764423](heldout/2257549748399603584_test.json) | 19.264433 | 1.86 | 0.411 | 17/17 | 22 | +1,440 ± 1,569 | +0.88 | +0.88 | +0.27 | -0.25 | Failed |
| [349972498](heldout/5289227284152331648_test.json) | 16.310272 | 1.64 | 0.655 | 19/19 | 31 | +1,713 ± 2,375 | +0.69 | +0.85 | +0.19 | -1.14 | Failed |
| [33716289](heldout/4628749515476145792_test.json) | 17.404537 | 2.10 | 0.721 | 18/18 | 28 | +33 ± 134 | +0.14 | +0.57 | +0.85 | -0.04 | Failed |
| [219776794](heldout/1435671334986092032_test.json) | 11.036883 | 2.16 | 1.162 | 19/19 | 39 | -752 ± 2,091 | -0.32 | -0.22 | +0.48 | -0.65 | Failed |
| [394506255](heldout/5839442041074641536_test.json) | 20.753541 | 1.50 | 0.781 | 4/4 | 2 | +163 ± 681 | +0.16 | +0.49 | -1.38 | +1.84 | Failed |
| [388077738](heldout/2270820647589168256_test.json) | 22.615208 | 2.47 | 0.719 | 12/12 | 13 | +772 ± 870 | +0.71 | +0.45 | -1.05 | +0.16 | Failed |
| [402847809](heldout/565741858259320448_test.json) | 22.586352 | 2.03 | 1.048 | 7/7 | 7 | -1,350 ± 771 | -1.19 | -1.35 | -0.07 | -0.97 | Failed |

An asterisk marks a retrospective Gaussian extraction. The two diagnostic-only trials have a nonpositive median target flux in one sector each. Their numerical scores exclude that sector under rules recorded after retrieval. Later trials have a predeclared sector normalization rule. All scores refer to the frozen trial period, including the catalogued period alias on TIC 198079261. The [lock ledger](trial_receipts.csv) provides timestamps and SHA-256 digests. A dash indicates a statistic that was unavailable or was never predeclared.
