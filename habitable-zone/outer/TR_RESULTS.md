# TRAPPIST-South ground search

**No event passed the signed screen. No new planet, orbit or false-positive probability is inferred.** All TESS, external ground, spectroscopic and Gaia measurements stayed outside this test. The other eight scheduled targets have dates only.

## Provenance and prior work

The study used the [published survey](https://academic.oup.com/mnras/article/497/3/3790/5871832) and the [public VizieR tables](https://vizier.cfa.harvard.edu/viz-bin/VizieR-2?-source=J/MNRAS/497/3790). The survey team had already searched these light curves, including 10,000 periods from 0.8 to 10 days. An isolated dip here would be an exploratory lead, subject to both prior-report and systematic-error checks.

| Earliest access | Registration | Verified private commit |
|---|---|---|
| Public names and heliocentric Julian dates, 17 targets | trappists/time_lock.json | 74662aae970e71d4ab87b2ecfb26bc777d4abee6 |
| Nine named discovery targets | trappists/allocation.json | 04b51730af9ddd06ba26ae7cc1aefcf06c32e92e |
| Exact request retry | trappists/retry.json | a059a22638455491ed355be935fbd42c934ad65e |
| Identical requests at another CDS-listed public mirror | trappists/alternate.json | 4d11423e5ff1abf04bf1ef07dd4c0ec99c89de7f |

The Harvard HTTPS catalogue supplied all 87,341 initial dates. The first discovery request and a bounded retry later returned short database errors with HTTP 200. A previously successful static target-list query then failed similarly. Alternate catalogue checks timed out at IDIA and NAOJ. [CDS's mirror list](https://vizier.cds.unistra.fr/) includes China-VO, whose HTTP service returned the same 40 catalogue rows and the same eight column names. HTTPS to that mirror timed out. After a separate registration nine public selectors returned all 57,056 observations. Each target number, name, record identifier and time string agrees with the earlier HTTPS projection. Individual brightness values from the cleartext service are provisional. The receipt hashes reproduce the returned data but cannot authenticate them independently. Any positive lead would need secure corroboration. No such result is advanced.

## Evidence

The search attempted 92,857 combinations of center and duration in 100 nights, testing both signs for 185,714 total trials. Each night contributed its best admissible dip and brightening when available. The 95 retained dip maxima peaked at 11.813. The 96 brightening maxima reached 14.053, preventing any promotion. These local scores are not calibrated sigmas. Underestimated errors on rapidly varying stars can generate large scores of both signs. The principal and reversed-sign peaks both belong to target 10, 2MASS J22135048−6342100. Its strongest dip is at HJD 2456909.6792, with a fitted width of 1.71 hours. The highest brightening is at HJD 2457276.7625. These are survey HJD labels with unspecified time scale.

As a post hoc check only, a Lomb–Scargle scan from 1 to 20 cycles per day of the nightly median-normalized differential flux at target 10 peaks near 3.437 hours, with normalized power 0.515. Seven nights have a dip and a brightening each scoring at least six, separated by a median 1.75 hours. A repeating brightness variation can explain these data. This diagnosis does not identify its physical cause and never changes the promotion rule.

| Injected radius in Earth radii | Recovered dips of nine | Mirrored brightenings of nine |
|---|---|---|
| 1.0 | 0 | 0 |
| 1.6 | 6 | 5 |
| 2.5 | 6 | 6 |

These injections used a fixed center and duration per target selected from observation times. They do not measure blind completeness. A synthetic mirrored event pair reproduced equal scores. The actual known planetary system TRAPPIST-1 was independently reserved and excluded. This sample has no real-planet recovery control. Eight further targets have no brightness measurements in the package.

## Reproduction

Run `python -B tr_replay.py` from the evidence directory for the offline check. It verifies the entire registration chain, recomputes the mirrored synthetic pair, and regenerates the coverage table, signed search, sensitivity and variability diagnostics in a fresh temporary folder under this directory. See TR_PLAN.md and TR_DISCOVERY.md for the design. The release preserves the transport failures and the nine approved discovery extracts. The original network selectors are provided for audit and refuse to overwrite an attempt.
