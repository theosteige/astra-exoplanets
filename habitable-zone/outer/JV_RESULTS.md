# GJ 1151 discovery search

**No new planet passed.** All 30 reserved observations remain unopened, including the 25 that met the stricter date mask. The strongest candidate frequency failed the primary score, all maximum-statistic tests, cross-instrument phase transfer and the single-night removal test. A circular mass conversion at that frequency is a noise-peak diagnostic.

## Evidence and archive boundary

The [preregistered design](JV_PLAN.md) follows the earlier [infrared feasibility check](SJ_TIME.md). Its [discovery authorization](joint1151/allocation.json) has SHA-256 `92afd40b0c98a4b71bd9197ef8e07d478599cdde0c1612120179010e531c9959`. All 191 inputs plus this authorization were verified in private revision `e013005fb73eb2de4d28deb3bb20959e37b503ca` by 08:47:12 UTC on 14 December 2026, before the new headers. No later CARMENES measurements were released. The [observing roles and separation checks](joint1151/precheck.json) were planned from metadata only.

The archive supplied all 359 CADC ranges for a total of 62,899,200 bytes. The [receipt](joint1151/discovery/receipt.json) preserves the original digest and the digest after removing transient CADC path segments. The [per-record ledger](joint1151/discovery/ids.csv.gz) verifies identical fields apart from the public route. Compressed [header projections](joint1151/discovery/headers.jsonl.gz) include the archive identity, version, returned range hash and terminal host. Terminal location identifiers are descriptive only. Original temporary redirects are excluded. The [public Robo-AO text](joint1151/discovery/RoboAO.txt) contains 97 contrast pairs over 0.035–1.723 arcsec. It reaches roughly 2.5 magnitudes at 0.5–1 arcsec. The contrast curve does not eliminate every close or faint companion.

The [quality ledger](joint1151/D_results/summary.csv) retained all 71 DR1 on 64 nights, all 44 HARPS-N on 34 nights, and 229 of 247 GJ 1151 infrared spectra on 57 nights. The 18 infrared exclusions comprise 15 processing-version mismatches and three gross outliers. The GJ 436 b control retained 110 of 112 spectra on 20 nights, excluding two mismatched versions. All three discovery channels span 2,289.73 days together.

## Results

The [strongest maximum](joint1151/D_results/peaks.csv) at 22.6637 days has a formal K of 1.086 ± 0.316 m/s and a circular minimum-mass proxy of 1.48 ± 0.43 Earth masses. The selected-grid Q was 3.440 against a cutoff of 6 across 2,270 trial frequencies. The uncertainty conditions on that frequency and fixed nuisance weights. It cannot measure discovery significance.

| Discovery check | Result |
| --- | --- |
| [Whole-search tails](joint1151/D_results/null.csv), 8,191 draws each | Permutations 0.4369, seven-day signs 0.4191, 28-day signs 0.3900. All 1.0 after the local family factor. |
| [Leave-one-instrument phase transfer](joint1151/D_results/transfer.csv) | DR1 +3.21, HARPS-N +1.73, SPIRou −0.044 standard errors. Period selection used all three instruments. |
| [Single-night excision](joint1151/D_results/influence.csv) | Removing BJD 2459020.39442 in DR1 gives Q 2.68, under 80% of the full value. |
| [Reduction and nuisance changes](joint1151/D_results/stress.csv) | Q 2.92–3.76 over 15 reductions. [Activity diagnostic](joint1151/D_results/diagnostics.csv) maximum 2.22 for infrared CCF width. |
| [Alternative signals](joint1151/D_results/competitors.csv) | Known c at 389.7 days gave Q 8.00 with offsets and slopes. The disputed 2.018-day clock gave Q 1.88 and the old 28.62993-day peak Q 0.45 after removing c. |
| [GJ 436 b control](joint1151/D_results/controls.csv) | Signed eccentric amplitude +21.42 ± 5.64 m/s, z +3.80. The opposite template gives −3.80. |
| [Retrospective Gl 687 b](joint1151/D_results/control687.csv) | CARMENES to infrared +9.79, reverse +4.29 at 38.142 days. These earlier data were already inspected. |

[Signed injections](joint1151/D_results/injections.csv) recovered the correct frequency within half an inverse observing span and reached Q at least six in 0/176 at one Earth mass, 164/176 at three, and 176/176 each at five and ten. This is conditional on the actual velocity residuals, circular waveforms, the selected frequencies and the already estimated weights. It measures neither a full validation rate nor completeness at every phase. The [gate record](joint1151/D_results/eligibility.csv) fixes the disposition at zero. No second-stage test or planet announcement is authorized.

## Offline verification

Use the supplied package and Python environment with NumPy, SciPy, Astropy, PyArrow and requests. Run from the directory containing [jv_manifest.json](jv_manifest.json).

```sh
python3 -B jv_replay.py --local
```

The [replay](jv_replay.py) verifies the full input inventory, compressed projections, old optical hashes, signed dates, exposure identities and source separation. In a new temporary directory with network calls blocked, it checks the two power projections and synthetic test, rebuilds 15 discovery outputs and compares to the packaged tables with the specified numerical tolerance. The [transcript](joint1151/replay.log) records the initial core replay before adding this report and transcript. An initial wrapper collision between the local root variable and an imported SQL fragment was corrected before the successful run. The acquisition code, planetary model and registered search did not change.
