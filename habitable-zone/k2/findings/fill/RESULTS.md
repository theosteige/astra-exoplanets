# Six-star K2 and TESS search

The search found **one K2 single dip worth localizing**. It yielded no reliable period and no planet validation. The first-pass allocation was [registered](../../design/fill/registration.json) before opening any of the nine new TESS visits. The three new late-sector image files and the six earlier TGLC files all passed offline replay. Old K2 observations were already discovery material. All six return campaigns and the five separately listed TESS reserves remained unopened.

The [signed index](signed_index.csv) contains all six stars. The search retained 288 dip and 288 brightening periods. Its screening cuts advanced 19 and 4 respectively, with 12 and 1 surviving the prescribed stress checks. These counts describe trial periods. Many periods use exactly the same exposures.

* Eleven positive survivors share one five-cadence C5 dip near BKJD 2365.22 on EPIC 211407372. They span 41.0005 to 101.9212 days. The inverted signal shares the star, at a different epoch. Previous analysis of the same C5 data had already rejected a 47.9438-day pairing involving this dip. No phase prediction is independent evidence at this stage.
* The other positive survivor, EPIC 212663784 at 19.9450 days, depends on one exceptional C6 measurement and fails the [missing-repeat test](../fill_check/verified/REPORT.md). No other star passed the registered stress cuts.

## Sensitivity

At fixed ephemerides, all four known K2 planets had positive scores of 10.93–34.73. The three TGLC planets scored 4.29–16.22. These are expected-phase checks, with no search trials. The five TESSCut checks were much less sensitive.

| TESSCut control | Sector | Events | Main score | Alternate score |
|---|---:|---:|---:|---:|
| K2-242 b | 46 | 3 | 2.05 | 2.51 |
| K2-242 b | 91 | 3 | −1.32 | −1.54 |
| K2-124 b | 46 | 2 | 2.96 | 2.29 |
| K2-332 b | 46 | 1 | 0.15 | −0.77 |
| K2-43 b | 46 | 6 | 3.09 | 2.01 |

K2-242 b has 9.8 hours of nominal timing uncertainty recorded for a two-hour transit. K2-332 b was missed with only one sampled event. Both outcomes remain in [the control table](controls.csv). The inverted control scores are exactly opposite in sign within numerical tolerance.

Of the 72 period and phase draws per radius and sign, 45 had the prespecified support in both archives. At 1.6 and 2.5 Earth radii, respectively, 6 and 29 dip trials had fixed-period scores above 7.25 with each mission above 2.75. These are diagnostics before the other ranking cuts. Among the first supported injection on each star, the full search matched 5/6 injected dips at each radius and admitted 2/6 to review at each radius. For inverted injections it matched 2/6 and 4/6 respectively, with 0/6 and 2/6 admitted. The small, support-conditioned samples do not measure survey completeness. Injections precede the discovery detrending but follow upstream archive processing and aperture extraction. [Per-trial records](injections.csv) and [summaries](sensitivity_observed.csv) include calendar misses.

## Reproduction

The public product URLs and checksums are in the [discovery receipts](source.json) and [allocation](../../design/fill/PROTOCOL.md). Original checks stopped intact on two transport differences. The [header comparison](compatibility.md) preserves the earlier raw-header convention for the exact five calibration images. The [staging check](transport.md) permits a single verified archive redirect for the three assigned 7×7 requests. The initial failed 303 ledger stays at [715179_91.json](network/715179_91.json), with the successful follow-up in [715179_91_restored.json](network/715179_91_restored.json). No science filter or search rule changed.

Run these commands at the K2 project root with the signed historical products available in the documented cache locations. The original external_pixels control files must match the exact FITS digests. A newly generated, date-stamped service copy may fail this stronger check.

```sh
R=d6e58789713c5f184be3f575c0e30de0a9abd3a97d83c2f256205476b055304f
H=b6649766e01d6f93a1d89e3400e2258cf686cc5a24c92e9c39e724b678080939
T=5af17c06b95a437977200142699f8e9a4ae702a02a768bf5565c3dc8462da97c
python transport_fill.py "$T" "$H" "$R" --check ..
python transport_fill.py "$T" "$H" "$R" --restore ..
python compat_fill.py "$H" "$R" --offline ..
python compat_fill.py "$H" "$R" controls ..
python fill_search.py "$R" native ..
python fill_search.py "$R" inject ..
python summarize_fill.py "$T" "$H" "$R"
```
