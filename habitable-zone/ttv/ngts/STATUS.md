# NGTS discovery and prospective TESS recurrence test

**No new planet passed.** The only independent test failed. The observations place limited constraints on shallower or differently timed events. The remaining 759 planned science visits across the original NGTS allocation stay closed. None of the exploratory peaks is a validated planet.

## Recorded sequence

All times refer to 14 December 2026 UTC. Files in this directory are portable copies of the original records. Hash verification works without access to the private project remote.

| Stage | Release UTC | Remote record | SHA-256 registration |
|---|---|---|---|
| NGTS discovery | 04:24:53 | b9db8d0892b95093da0d18450985fd7e8a84e630 | f07663b4ed6c584ee172965c5306b8c08e2f384839c4ee34f740f782d366a598 |
| NGTS reassociation | 04:40:14 | e0ce6344ebcdd1366cdb30c5d7f89b2ee9dce255 | 822948e8b3f7d744a9133cda24c7b2669414ad8de1e96124d222ec23dd0970ba |
| TIC 197642547 prospective test | 04:55:39 | 5291e337e5b71ec9dfaa56c12cb7a45f1791037b | 81f4b7eae68be054e85d899a98dfb8ecd071e38d7c177df296f9612f6203dffc |

The [ground plan](PLAN.md), [association rules](CORRECTION.md) and [TESS forecast](forecast8/RULE.md) specify roles. Each acquisition followed independent verification of the applicable registration. Ground data and detector development were exploratory. Only one conditional prediction received a prospective test.

## Identity and usable sample

The [NGTS DR2 release description](https://www.eso.org/rm/api/v1/public/releaseDescriptions/154) and [source table](https://www.eso.org/qi/catalog/show/342) provided identifiers, counts and field dates. The 187 ground directions comprised 180 science stars and seven known hosts. The initial ESO lookup matched all five per-bit flag counts for just 113 stars. For 74 sources, including four positive controls, exact published identifiers retrieved inconsistent flag populations. The first 185 successful products and preliminary rankings were retained for accounting. All inconsistent series were excluded.

Before retrieving any alternate data we used field-level catalog displacements and 100 aggregate count probes to specify 74 candidate lookup labels. The [recorded correspondences](mirror/verified.json) depend on the captured table order. A future unordered query need not reproduce that order. These are inferred, tentative correspondences and carry no official ESO endorsement. The registration preserves the 23 catalog order hashes, and replay checks the actual fixed choices against raw aggregate count replies. One prospective lookup, index 56, had just 38 unflagged points and was skipped without a light-curve request. All 73 retrieved alternate labels passed the prescribed counts, position, flux and validity checks. See the [test count erratum](CORRECTION_ERRATUM.md) for a preserved diagnostic print error. Indices 60 and 64 had unusable dates or flux. At 177 and 180 the conservative first-stage valid count limits failed by 41 and 34 samples relative to catalog values.

Final analysis used 109 direct and 73 reassociated products, covering 175 science and seven control hosts. The accepted inputs contain 32,552,309 measurements reduced to 2,353,595 three-minute bins. Across all lookups the receipts account for 46,803,736 rows and 2,823,668,128 decoded payload bytes. Of the recorded issue files, 160 represent storage checks that stopped a request before network access. Retries followed a revised storage allowance. These are separate from two failed series and index 56.

HJD UTC was converted to BJD TDB minus 2,457,000 using the projected solar barycentric correction, spanning 65.807 to 72.074 seconds. The maximum grid interpolation discrepancy in sampled exact evaluations was 0.000040 second. This measures numerical accuracy only. Unknown acquisition timestamp conventions and instrumental offsets can affect absolute timing.

## Calibration and signed search

The primary search fit both signs over the actual nightly observing windows. A second filter modeled recurring solar, sidereal and neighboring nightly phases with the current night excluded. Local regressions, partial-night events, daily aliases and common neighboring excursions were examined. Multiple periods, preliminary quality gates and both filters enter the ground ranking. These scores cannot be interpreted as formal significances.

* Of 12 published planets, NGTS-4 b and NGTS-1 b ranked first in the blind dimming results on their accepted hosts. Forced scores were 5.58 over 12 covered events and 16.00 over ten. NGTS-1 b was recovered only after reassociation. Other planets had at most three suitable events. The known-host sample favors high-amplitude, short-period planets, and four of its stars required label repair.
* The signed ranking retained a nominally habitable-zone dimming at or below 2.5 Earth radii for 31 distinct science stars and a brightening for 32. Two dip-pair entries and no bright-pair entries passed that proxy cut. These are exploratory counts.
* In 32 schedule-matched injections, 12 had zero usable windows, 11 had one, four had two, four had three and one had four. Neither filter recovered any 1.6 Earth-radius injection. At 2.4 radii both filters recovered two dimmings and three brightenings in their retained lists. Seven extra, deliberately high-significance examples with at least four covered events were recovered for each sign. An eighth had no adequate calendar draw. Injections were applied after binning. Upstream dilution and survey processing may lower real sensitivity.

## Two follow-up clocks

**TIC 47955907** had a 6.7238073-day dip in four nights. Three partially covered events added almost no support, with a signed score of −0.07 in the linear-baseline fit. TIC 47955908 is 14.57 arcseconds away, near the NGTS aperture edge, and has about a quarter of the target's catalog flux. The initial size proxy was near 2.5 Earth radii. The source association was inferred. TESS remained closed.

**TIC 197642547** had a 4.73113591-day dip in the original, directly associated NGTS series. Seven complete or partial nights gave a combined linear-baseline score of 4.52. Size proxies were roughly 2.3–2.5 Earth radii. The inner optimistic period varies from 4.682 to 4.849 days between stellar estimates. Habitable-zone membership is insecure. Local NASA, ExoFOP JSON and community grids, H Company, Skydex, Exofinder, Planet Hunters NGTS, DataCite, Zenodo and indexed literature checks did not reveal a convincing counterpart for either clock. Invalid sentinel IDs produced unrelated initial DOI hits. The follow-up queries dropped the sentinel and included valid identifiers. Dynamic ADS/SciX pages were inconclusive. This evidence does not establish novelty.

The joint period, epoch and duration samples were fixed before opening TESS. The timing simulator assumed 10,000 ppm hourly scatter. Its approximate first-stage detection rates were 86% at 22,000 ppm and 0.9% at 10,000 ppm before full empirical and robustness cuts. Real sector noise ranged from 6,558 to 10,009 ppm per hour. The previously observed TOI-715 b served as a retrospective positive control with 18 events and score 13.28. Synthetic null and opposite-sign trials failed while the injected trial passed.

The five-sector test used only sectors 28, 68, 95, 105 and 106, with 256 fixed clocks per family and 4,095 calendar shifts per family. The highest dip score was **1.967**, with empirical upper-tail probability **0.9443**, over 23 covered events. The selected fit gave 4,967 ± 2,524 ppm before accounting for maximization. Removing one sector lowered the score to 1.278. A second aperture scored 1.496. The 5.02047843-day brightening control reached 3.119 with probability 0.2563. The test failed the [registered criteria](forecast8/RULE.md). See the [unaltered result](test8/result.json) and [injection and sample counts](totals.json). No re-optimization on the five sectors was allowed. No further source validation or discovery claim is warranted.

## Replay

Use Python 3.12 with an available C compiler named cc and the [recorded dependencies](requirements.txt). The original run used Python 3.12.13 on macOS. All checks refuse optimized Python because assertions are required. Compiled code and intermediate products live in a fresh temporary directory. The runner pins numerical libraries to one thread.

```sh
python3 -m venv env
env/bin/python -m pip install -r requirements.txt
env/bin/python -B replay.py --integrity
env/bin/python -B replay.py
```

The first mode needs only the standard library. It verifies every manifest member, the three registrations, the aggregate probes, the sample totals and all five TESS identities. The default offline replay also repeats both ground searches on seven accepted control hosts and both reviewed targets, checks their coverage, recomputes ground-clock posteriors, simulates sensitivity, reruns the retrospective and synthetic controls, and reproduces the registered TESS test from its two extracted series. The archive includes all acquisition receipts, the signed search summaries and all injected-case outputs. Survey source selection and external records are preserved as metadata snapshots. Historic bulk catalog orders and all original sky survey products are outside this compact archive.

For the broader rerun, use one of the following invocations. The first requires an existing work directory with matching ground NPZ files and TESS pixel receipts. The second fetches only the accepted ground observations and the five spent TESS cutouts from ESO and MAST, one request at a time into a separate writable cache. A partial successful cache can be reused. The third spot-checks the two reviewed ground subjects with identical public queries. Use a fresh directory for public reruns. Signed acquisition routines enforce 12 GiB of free disk space, though retained data are much smaller.

```sh
env/bin/python -B replay.py --cache /path/to/ngts-work
env/bin/python -B replay.py --redownload /path/to/empty-cache
env/bin/python -B replay.py --spot /path/to/empty-spot-cache
```

Full replay checks all 182 accepted pairs of signed filters, consensus, ranking, all 40 injection sets and both TESS reductions from pixels. It deliberately omits re-acquisition of rejected, misassociated or unreleased data. Public refresh verifies hashes on sorted ground measurements and derived arrays, along with TESS measurement hashes. HTTP timestamps, unordered row order and generated ZIP headers may vary. Strict numerical checks can fail with changed library builds, architecture or revised archive products. A failure should be investigated without overwriting the original receipts.

Based on data collected under the NGTS Project at the ESO La Silla Paranal Observatory. This research has made use of the services of the ESO Science Archive Facility. This analysis also uses TESS data from MAST and the TGLC high-level products for the prior control. Funding for the TESS mission is provided by NASA's Science Mission Directorate.
