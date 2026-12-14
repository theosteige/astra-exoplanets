# SPIRou survey of five nearby cool stars

**No signal met the discovery conditions.** The 1,506 reserved spectra remain unopened. This result sets no formal exclusion limit on small planets. The [search design](SP_PLAN.md), [static stellar audit](SP_TIME.md), [registry](spirou/storage.json) and [offline replay](sp_replay.py) document the scope.

## Observations

The study used public [CFHT SPIRou data at CADC](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/search/). Accounting for proper motion changed several previous associations substantially. For example, GJ 1103 has a nominal stellar mass of 0.195 solar masses in the [updated screen](spirou/stars.csv), compared with 0.89 in the earlier inventory. The primary and alternative stellar calibrations only define period search windows. No new light curve, independent instrument or unassigned spectrum was read.

The [night allocation](spirou/allocation.csv.gz) is globally chronological for each target. A night cannot appear on both sides anywhere in the seven targets. Of 4,787 distinct public products, 2,407 were assigned to discovery on 401 shared instrument nights, 1,506 to later testing on 236 different nights and 874 to exclusions. Observations on the last two lists stayed closed. Two attempts on the first six authorized products returned only redirect responses. Two subsequent transport amendments preserved the same product identities and bounds and required archive-directed public routes.

| Registration | Private revision verified before access | UTC on 14 December 2026 |
| --- | --- | --- |
| [Dates and identity only](spirou/time_lock.json) | `60dae391f64a5774dc00d605f73870c564f8fb0a` | 04:54:11 |
| [Discovery authorization](spirou/allocation.json) | `9f8b4cfb4c0de667bd065afc87cc2c54b2cec23e` | 04:58:10 |
| [Canonical catalogue address](spirou/route.json) | `34775f4e29de32e37389250784c8a078ac598f80` | 04:59:17 |
| [Public storage routing](spirou/storage.json) | `46dee2b2fb8669f5a79497f5632e34e0bf47a0ee` | 05:02:52 |

All 2,407 discovery products returned bounded FITS header projections between 05:04:00 and 05:30:31 UTC, totaling 422,265,600 downloaded bytes. The uncompressed projection SHA-256 is `e050a224aca9e29c00ee890f470143f8aa6287252038dc12609df888fcb8cafa`. The [audit](spirou/versions.csv) retained 2,361 APERO 0.7.295 POLAR_FP exposures and excluded 46 older reductions. Only the accepted records are used. All these passed object identity tests. The largest difference from predicted midpoint was 49.46 seconds or less, and the BJD and UTC differences agreed within 0.025 seconds. There were 301 science and 283 control star-nights after filtering.

## Search outcome

The primary estimator adds the reported drift in m/s to MKT_ARV and bins all accepted exposures of each night. Diagnostics include reversed and zero drift corrections, an alternative cross-correlation velocity, exposure halves, weight choices, and rotation, red-noise and calendar effects. The GJ 3877 cross-correlation values were unusable, with a median near 1299 km/s. No attempt was made to repair them. Each [frequency scan](spirou/powergrid.csv.gz) used both stellar estimates and 24 grid spacings per independent frequency interval. The nominal circular masses are minimum masses under the primary stellar estimates. None constitutes a measured planet mass.

| Science target | Accepted nights | Peak days | Semi-amplitude m/s | Nominal minimum Earth masses | Adjusted weekly p |
| --- | ---: | ---: | ---: | ---: | ---: |
| GJ 1103 | 76 | 30.6265 | 2.59 | 4.26 | 0.102 |
| PM J09553−2715 | 56 | 58.2358 | 6.02 | 16.16 | 0.092 |
| Gl 299 | 65 | 30.0904 | 3.17 | 4.22 | 1.000 |
| PM J18482+0741 | 70 | 14.4582 | 3.38 | 3.52 | 1.000 |
| GJ 3877 | 34 | 9.0614 | 3.91 | 2.64 | 1.000 |

The [null calculations](spirou/null.csv.gz) used maximum power over the full period grid for 8,191 sign flips of residual blocks, refitting linear nuisance coefficients at fixed fitted noise weights. The weekly probability includes a factor of five for the search stars. Its required value was below 0.05. This is a conditional calibration that may be imperfect under activity, a drifting zero point or few observing blocks. It gives no survey-wide probability across different instruments.

* **GJ 1103** gave a much smaller adjusted probability of 0.0116 with independent-night flips. The weekly and 28-day values were 0.102 and 0.114. A quadratic trend changed the preferred period to 33.10 days. Chronological half-sample phase transfer was only 1.19 standard errors. The fitted spectrum S/N also varies at this period. The [calendar diagnostic](spirou/calendar.csv.gz) found a 0.968 correlation of the fitted waveform with the twelfth annual harmonic at 30.438 days. Conditioning on that alternative reduced the fixed-phase score to 1.73. This indicates degeneracy with the observation calendar, without identifying an instrumental cause.
* **PM J09553−2715** exceeded the mass ceiling and had a 0.269-cycle phase gap. Adjusted probabilities were 0.00061, 0.0916 and 0.615 for one-, seven- and 28-day blocks. The waveform correlated at 0.958 with a two-lunation model, leaving a conditional score of 1.98. The other three stars had stronger [out-of-band maxima](spirou/expanded.csv) and weak weekly results.
* Additional [drift and noise tests](spirou/stress.csv.gz), [activity indicators](spirou/proxies.csv.gz), [deletions](spirou/deletion.csv.gz) and [same-night checks](spirou/common.csv) are exploratory. The calendar alternatives were examined after the primary analysis. None was used to change the threshold.

The [early prior-art inventory](spirou/public/reports.json) includes known catalogue and search-list checks. No target qualified for a full file-by-file literature and community audit. GJ 3877 has an [existing 18.5664-day report](https://github.com/colindm/exofinder/blob/076f4e388afc5de00a04f6b646cc104c958dae32/checked/471012770-tce-18566.json), and its [spectral properties](https://doi.org/10.1086/429788) warrant particular caution. [Donati et al.](https://doi.org/10.1093/mnras/stad2301) report tentative rotation constraints on GJ 1103 and PM J09553−2715. The late-type stellar parameters and rotation models are uncertain. No public novelty claim follows.

## Controls and sensitivity

**The signed GJ 4274 recovery failed.** Published periods of 1.6339 and 69.57 days led to free-phase semi-amplitudes 5.27 and 4.91 m/s on the 60 discovery nights. Table 3 of [Charpentier et al.](https://doi.org/10.1051/0004-6361/202557666) gives epochs 3115.047 and 3097.87 relative to BJD 2457000, consistent with the [NASA catalogue fields](spirou/public/models.csv.gz). The [public manuscript](https://hal.science/hal-05490009/document) checked here had SHA-256 `0e6222b9d5983f149016c41052d1ee5b5dbab35ea5a0aa1e25c99dae72a1c1b5`. Interpreting those epochs as inferior conjunction and taking a negative sine as the circular velocity template gave **−5.31 ± 1.17 and −4.91 ± 1.20 m/s**. Inverting the templates gave +4.53 and +4.10 standard errors. Relative to the nominal phase, the [offsets](spirou/conjunction.csv) were +0.487 ± 0.036 and −0.464 ± 0.042 cycles, with fit errors only. Both signs were also negative under the noisier independent CCF estimator on the same exposures. The epoch or velocity convention responsible has not been established. No sign was changed after seeing the observations. These existing planets were found using SPIRou, so shared exposures would also prevent independent validation.

For [Barnard's star](https://ui.adsabs.harvard.edu/abs/2025ApJ...982L...1B/abstract), nominal directed scores in increasing period order were −1.29, −0.05, +3.37 and −0.94. The single positive score for c has amplitude 1.16 ± 0.34 m/s, greater than the published 0.452 m/s. The four planned amplitudes were below nominal discovery sensitivity. These [controls](spirou/controls.csv.gz) do not establish reliable sub-m/s performance.

A free-phase sinusoid absorbs sign inversion as a half-cycle shift. The [injections](spirou/injections.csv.gz) therefore used two fixed phases and both signs at nine periods on each star. Of 180 trials at three Earth masses, 78 returned within half an independent frequency spacing and 18 of those passed a nominal directed score of five. At ten Earth masses these counts were 159 and 155. These conditional experiments reuse observed residuals and estimated baseline weights. They do not measure validation rates or population completeness. See [per-star results](spirou/recovery.csv).

## Replay

Inside the release, run `python -B sp_replay.py` for the receipt audit or `python -B sp_replay.py --local` to regenerate the planning and numerical tables offline. The replay uses NumPy, SciPy, Pandas, Astropy and Requests. It uses the compressed header projections, static reference and date tables and the immutable registrations. It verifies the received-byte receipts and the identity of each stored projection. The original FITS payloads are not bundled. The [verification log](spirou/replay.log) records a network-disabled rebuild.
