# ν² Lupi calendar audit and disposition

**No independent test was possible under this design.** No new velocity, precision, activity, spectrum or photometry field was opened for this target. The [timing design](HW_TIME.md) was stored in private revision e1d8ad1a before the eight requests. All queries matched the exact object and approved columns. They returned 4,116 records across tables, including alternate reductions of common observations. The [exposure audit](sporeshwo/timing/exposure_dates.csv.gz) and [overlap counts](sporeshwo/timing/overlap.csv) distinguish catalog rows, calendar days and independent nights.

## Additional archive overlap

While checking earlier work outside the RV directories I found the [entire HWO machine-readable table](https://content.cld.iop.org/journals/1538-3881/170/6/343/revision1/ajae0b62t5_mrt.txt) had been downloaded for HD 14412. The earlier source code shows a parallel bulk request and subsequent filtering on the Henry Draper number before fitting that unrelated target. The [receipt audit](sporeshwo/history_extra.json) preserves the original uncompressed digest `bc60be32cdbab7b27bdb682ad847c41480d8c91dc174af246e764bbb809358fa`, the size of the compressed file, the prior source code digests and the filter signature. I reviewed the earlier receipt, file size and code. I did not open that payload. Its presence disqualifies every matching record as an independent test under this search's conservative disclosure rule. This does not imply that the previous analysis fitted ν² Lupi.

## Night-level feasibility

The HWO timing projection returned 1,285 exposures, including 677 HARPS, 46 HIRES, 494 UCLES and 68 PFS exposures. Integer BJD days initially gave 461 instrument-days. Two pairs of adjacent observing nights in Australia shared the same integer BJD. Applying a uniform 0.55-day gap threshold to each instrument gives 169 UCLES nights and reproduces the published 463-night total. Both counts remain in [the audit table](sporeshwo/timing/check.csv). All these records are discovery-only. The projected ESO and DACE schedules include alternate products and overlapping nights. In particular, the 217 DACE ESPRESSO spectra cover only two nights and the 220 ESO NIRPS products cover two nights. Deduplicating and counting new observations more than 1.02 days from any archived date gives only four independent groups. The design required at least 25. No discovery analysis was warranted.

The [schedule-only projection](sporeshwo/timing/sensitivity.csv.gz) uses a grid of 160 optimistic-zone periods. It projects away nuisance terms before measuring the expected known-period signal amplitude in noise units. The models in [hw_power.py](hw_power.py) assume one datum per grouped night with per-instrument offsets, drift and three known planets. The nominal case adds annual harmonics at the one-year frequency and a quadratic trend. The stress case increases the assumed errors by half, allows additional frequencies and adds instrument-specific slopes. These simulations use assumed noise, not measured uncertainties. They do not account for stellar red noise, uncertain ephemerides, data rejection, unknown inclination or the period search.

| Discovery-only scenario | Median projected score at 3 Earth masses | Median projected score at 10 Earth masses |
|---|---:|---:|
| Uniform 1 m/s and reduced nuisance model | 3.81 | 12.69 |
| Illustrative instrument noise | 2.00 | 6.68 |
| Higher noise with more nuisance terms | 1.29 | 4.30 |

The expected [positive-control sensitivities](sporeshwo/timing/controls.csv) are predictions derived from the published orbits. A recovery or planet claim cannot follow from these projections. The [comparison case](MA.md) likewise remained a static feasibility calculation.

## Local replay

Use `python -B hw_replay.py --verify` and `python -B hw_replay.py --local` from the bundle directory with Python, NumPy, SciPy, Requests, Beautiful Soup and PyArrow installed. The first command verifies the file hashes, date lock, selector contents, measurement exclusions and source counts. The second reproduces the exposure joins, group counts, power projections and static comparison sensitivity. No network or previous cache is needed. The original acquisition source describes the historical access and is not run by the replay.
