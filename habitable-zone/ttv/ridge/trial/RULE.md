# Prospective timing test for six TESS signals on five stars

This is an exploratory search followed by a conditional replication test. No planet has been validated. The signed role table for the 200-star sample was verified on remote commit e34eae535720efb00f794d37eabb585165846d4a on 2026-12-14 at 05:08:13 UTC. All early TGLC discovery results, including both signs, informed the present choice. Signed diagnostics summarize 1,887 successful discovery measurements in 1,891 assignments. The full list of SHA-256 digests for all per-star source receipts, reductions, search results and camera controls is in the ledger. Six signals were chosen after inspecting the discovery data. None of the 69 new sector products for the five directions were requested by this study before registration.

## Predictions

| TIC | Period in days | Midpoint in BTJD | Duration in hours | Radius proxy in Earth radii | Scheduled visits |
|---|---:|---:|---:|---:|---:|
| 150188071 | 10.69613832 | 1886.046320 | 1.043 | 1.40 | 17 |
| 310000288 | 36.58504792 | 2061.786393 | 1.563 | 2.36 | 6 |
| 229674997 | 12.56156750 | 2185.692056 | 1.090 | 2.20 | 18 |
| 236772408 | 25.26640919 | 2151.001184 | 1.692 | 2.18 | 16 |
| 272704061 | 46.04027661 | 2208.337913 | 2.916 | 2.38 | 12 shared |
| 272704061 | 29.47679211 | 2293.691932 | 1.677 | 2.25 | same 12 |

The exact periods, phases, durations, ingress fractions, sign, visit identities, expected event times and alternative brightening clocks in the JSON registration govern this test. The cited radii are discovery posterior medians assuming zero dilution and the nominal host. They are conditional on real signals. The last two periods are competing hypotheses on the same object. Tests share one data release. A single recurrence in the shared windows would not establish both periods.

All five directions have nominal periods within the [Kopparapu optimistic boundaries](https://doi.org/10.1088/2041-8205/787/2/L29) under the available stellar sensitivity cases. The zero-extinction and single-star assumptions, a provisional radius estimate, and the limited meaning of an optimistic zone all require follow-up. An independent luminosity check uses the corrected [Mann et al. bolometric corrections](https://www.chara.gsu.edu/files/papers/2015_Mann_ApJ_804_64.pdf) where V and J are available. Separately, TIC 410487558 at 22.97 d falls outside the Recent Venus limit under the TIC or Gaia temperature estimates and barely inside under alternative luminosity estimates. No test is scheduled for that star.

Static archive and repository searches, with raw ExoFOP target data and DOI results, are logged in the literature folder. A batch TOI query covers TIC 150188071 after an individual request timed out. Indexing and alias coverage remain imperfect. An unresolved SciX request on this specific target means a match could have been missed. No novelty assertion is being made. Contact to outside reviewers and submissions are not part of this test.

## Possible blended eclipses

The target assignment remains unproved. The Gaia G and RP estimates in the blends file assume equal throughput of all known sources within 32 arcseconds and no stars outside that separation. Actual TESS throughput and the behavior of the TGLC mean subtraction differ. In the catalog at the same Gaia epoch, TIC 229674997 has sources 1653539972050953856 and 1653539972051026176 approximately 3.61 and 7.36 arcseconds away. Eclipses reducing their own light by approximately 28% or 14% in G, respectively, could mimic the 12,539 ppm discovery signal. RP proxies are 36% and 17%. These companions cannot be resolved cleanly by the TESS photometry alone. TIC 150188071 has a source about 18.2 arcseconds away, Gaia 5481079208360163328, for which even a 6% eclipse in G could suffice. A nondetection in a Gaia variability table eliminates none of these possibilities.

## Held-out procedure

Only the exact registered 9 by 9 pixel TESSCut links are eligible, one sector at a time, after a separately verified remote receipt. The discovery directions and the [public TESS schedule](https://heasarc.gsfc.nasa.gov/docs/tess/sector.html) supplied the forecasts. Previously used sectors on these stars are excluded, regardless of extraction. No other instruments or targets are authorized.

Require matching sector, camera, CCD, timing frame, cadence and propagated central position. Correct to BTJD using the built-in Earth ephemeris, ignoring the much smaller Earth-to-spacecraft displacement. Retain quality-zero finite stamps. Measure a Gaussian profile with a fitted local plane and an independent calculation on the same pixels using a weighted aperture and median sky. Save original and reduced digests and reduced vectors. Retrieving the same measurements later requires matching the scientific arrays, including time and quality. The web service can regenerate ZIP metadata. Up to four original-term transport attempts may be made before a visit is marked unavailable. Reject identity, cadence or extraction failures. Log failure and preserve its exclusion. Finish all 69 attempts before timing scores. Failure of a predictive test cannot be reversed by another extraction, a different period or another sector.

For each clock use exactly 64 templates including the central discovery result and 63 stratified samples of period, epoch, duration and ingress fraction from the joint discovery model. The discovery likelihood is conditional on one mode, uses a common positive depth with linear local baselines, accounts for finite integrations and omits previously identified shared camera events when available. Observed samples within 3.45 durations of a predicted center are fitted at fixed timing, projecting out the local constant and slope. Both signs use symmetric clipping. Sector errors are inflated by the empirical MAD scale of the noncentral phase scores with a floor of one. Cyclic shifts on a 256-position phase grid per sector keep the relative template correlations within each sector. For each of 8,191 draws, independently select one offset per sector, keeping the clock family and scale calculation fixed. Require at least three events in three different sectors in any tested combination, including each retained draw. Compute the null tail with a plus-one correction after repeating the same maximum across all 64 templates.

A signal passes only if all of these hold.

* The primary Gaussian maximum is at least 5.1, with mean of all 64 central-phase scores at least 3.0, counting uncovered values conservatively.
* At least three sectors have a positive score, and leaving out any one sector or the strongest single event from any sector leaves a score at least 3.4.
* The nominal-direction peak exceeds the opposite sign on the same clock family. The empirical one-sided tail is at most 0.0015 with at least 2,048 eligible randomizations. Across six clocks the Bonferroni bound is 0.009 under exchangeable sector phases. Observing gaps, coherent stellar activity, spacecraft systematics and nonstationarity can break that assumption. No global discovery false-positive probability follows.
* The alternate aperture score at the winning template is at least 3.0 with at least three covered sectors. This is a reduction check on the same data.
* The strongest retained discovery brightening clock, separately registered, fails those same gates in its own direction.

A sparse test unable to cover three sectors is inconclusive. A failed test excludes the requested discovery claim on these data. It does not establish absence of the underlying planet. Historical positives were assessed using the registered controls only. TOI-1452 b, TOI-715 b and TOI-2257 b pass the reference check. LP 890-9 c does not. Sign reversal is exactly reproducible on the controls, and no corresponding brightening passes. Those controls were previously searched and use TGLC, so their results test the timing algorithm and do not independently calibrate TESSCut extraction. The injection and synthetic calendar studies omit upstream selection and may overstate recovery power.

A passing score warrants further vetting only. New work would need detector checks, pixel and PRF localization, close-neighbor and bound-companion exclusion, binarity and eclipse diagnostics, stronger novelty review and full dynamical or robust statistical validation.
