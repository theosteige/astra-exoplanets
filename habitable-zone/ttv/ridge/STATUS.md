# Nearby cool dwarfs with previously unsearched TESS visits

No proposed signal was independently recovered under the registered criteria. No new planet is reported.

The original split and 29 dependencies were independently verified at remote revision e34eae535720efb00f794d37eabb585165846d4a by 05:08:13 UTC on 14 December 2026. This assigned 1,891 discovery visits and 1,563 later visits across 200 stars. The archive returned 1,887 TGLC files. Four files were unavailable at both approved locations. There were 3,744,942 accepted discovery samples spanning 39,852 effective star-days. Of the 200 hosts, 195 lacked a two-minute listing in the original catalog. Five had listings but no prior time-series analysis under the applied guards. Those five include TIC 150188071. TESS samples from the same sector would have shared exposure times, so no other product in a previously used sector counted as a recovery.

## Discovery sensitivity

The search paired individual events and independently scanned repeated transits over trial periods and phases. A shared matched filter integrated a trapezoid over the measured exposure and removed local linear trends. Fits used both signs, the aperture and PSF measurements, aliases at phases outside the proposed windows, and leave-event and leave-sector diagnostics. The pilot retained 3,086 refined fits. The first cut left 50 stars with dimmings and 53 with brightenings, including two on each side with a nominal Earth-like radius. The score distribution gives no clear discovery excess. Three high sparse peaks, survey ranks 5, 59 and 60, were compromised by coincident camera features. Comparisons used only the registered discovery directions and corrected the detector times for sky position. A lack of useful reference stars is inconclusive.

A further assessment of baselines, clipping, transit shape, data gaps and same-period phase offsets retained seven dimmings and four brightenings above an exploratory score of 5.5. Some decisions included physical and contamination checks. The selected six periods were not a threshold-only sample. Reports of multiple possible periods on one star could describe aliases rather than separate objects.

Four of six known planets were recovered as the first ranked blind clock, and the period rankings inverted exactly on flux reversal. LHS 1140 b and LP 890-9 c were missed. Signed injection trials on 24 stars added 1.6 and 2.4 Earth-radius signals and their mirror images to the actual TGLC measurements. Geometry and orbital phase were common to each set of four. Among the four best nominal 1.6-Earth sensitivity targets, three dimmings at 1.6 and four at 2.4 were in the first 20 clocks. In the other 20 hash-selected stars these counts were zero and ten, compared to three and eleven for the inverted signals. Only 14 of these 20 had at least three covered events. These small-sample tests exclude upstream pipeline losses and are not a calibrated completeness function.

## Prospective test

The SHA-256 of the [prospective lock](trial/lock.json) is 2d50771d383ff10558c29d8274b91fb17e0356cbfa1a86706dfe4a3c469d20f7. The independent verifier confirmed the 248 referenced inputs and remote revision a8d5e558e05348db82505c8e105b1b2639bcd63b by 05:26:14 UTC. Only then were the exact 69 public TESSCut requests released. Twenty-three fetched products failed the predetermined input checks. Their raw ZIP hashes are kept, and their excluded pixels were not used or retested. The receipt stores a bare assertion failure and does not identify the failed individual condition. Their absence can reduce sensitivity. The registered extraction and all six timing tests were completed without tuning to the later data.

| TIC | Period, days | Accepted visits | Events | Fixed score | Best of 64 | Phase tail | Alternate aperture | Brightening test |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 150188071 | 10.696138 | 17/17 | 41 | −0.455 | +0.021 | 0.9705 | −0.814 | 1.485 |
| 310000288 | 36.585048 | 2/6 | — | — | — | — | — | — |
| 229674997 | 12.561567 | 5/18 | 7 | +0.491 | +3.634 | 0.0115 | +3.738 | 3.694 |
| 236772408 | 25.266409 | 10/16 | 12 | −0.514 | +0.576 | 0.6776 | −0.925 | 2.641 |
| 272704061 | 46.040277 | 12/12 | 8 | −1.060 | −0.012 | 0.8950 | +0.636 | 0.800 |
| 272704061 | 29.476792 | same 12 | 9 | −0.786 | −0.380 | 0.9192 | −0.767 | same 0.800 |

TIC 150188071 was the rocky-size priority and produced a near-zero maximum. TIC 310000288 was inconclusive because fewer than three sectors were accepted. TIC 229674997 showed the largest positive maximum but failed several conditions in the [registered procedure](trial/RULE.md), including the 5.1 score minimum, the empirical tail ceiling, the posterior-average minimum and the leave-sector requirement. Its fitted 60,575 ± 16,670 ppm depth was much larger than the approximately 12,539 ppm discovery posterior median. Its independent brightening clock had an even larger primary score, although it too failed the test. Nearby Gaia sources within 8 arcseconds still permit substantial contamination. No transit on these targets has been ruled out in general. A recurrence at the tested predictions was not demonstrated.

The 1,494 other reserve visits remain unopened. No follow-up claims of novelty, pixel localization, false-positive probability, dynamical mass or habitability are warranted. The [reproducibility guide](README.md) describes which historical and prospective observations are distributed and which need fresh archive access.
