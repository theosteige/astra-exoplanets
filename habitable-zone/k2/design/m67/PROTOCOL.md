# Three M67 field stars with three K2SFF visits

The [field audit](../superstamp/README.md) identified three stars with adequate projected sensitivity and independent return visits. The [neighbor check](guard.csv) reports a minimum of 146.007 arcsec from earlier K2 work and 232.622 arcsec among these three stars. No direct EPIC, TIC or Gaia matches occurred. Concurrent external surveys were excluded within 300 arcsec, and [additional RV fields](rv_check.csv) have no overlapping identifiers. This is a search for field stars in the M67 direction, without assuming cluster membership.

## Roles

Only the six C5 and C18 K2SFF default-aperture text files listed for EPIC 211418902, 211420214 and 211424321 may be newly requested. The C5 and C18 K2SFF products for two earlier control stars, EPIC 212072539 and 212154564, are reused with their original digests. Their earlier C16 use cannot supply new evidence. Campaign 16 on the three science stars is held untouched. This lock does not authorize any alternate reduction, PSFK2 light curve, giant aperture, image, time series from another mission or radial velocity. Each return visit requires separate review for prior public reports, a further forecast, trial accounting, remote verification and explicit release.

## Discovery rule

Use the signed paired-campaign algorithm in `coherent_kernel.py` and `coherent.cpp` for the K2SFF default-aperture series alone. The first-order stellar estimates are from the field audit. Require at least one supported event center per campaign, fit both signs and search integer cycle-count assignments up to 73 d. This leaves parts of the outer HZ unsearched. The control ephemerides are evaluated with the original relaxed control bounds. For each science star inject a dimming and a brightening at the same three interior log-period fractions between the optimistic inner limit plus 2.5 percent and the lesser of 69 d or 98 percent of the optimistic outer period. The nominal common ideal score is ten before filtering, with a 30,000 ppm amplitude cap. Record poor sample coverage and all losses.

The original profile ranks template matches. Three unsmoothed local fits then use basic linear, quadratic and narrower linear baselines. Retain clocks with score at least 4.6 under every baseline, score at least 2 after dropping the strongest event, a minimum individual-visit score of 1.35, maximum depth inconsistency statistic at most 5, plausible geometric duration and radius, and adequate distribution over cadences. Trigger and rank details are fixed in `m67_search.py`. These are exploratory cuts. No combination of these fits supplies an independent recovery, validated host identification or calibrated false-positive probability.

## Replay

Run `python m67_freeze.py` from the K2 directory using the preserved metadata tables. With the externally recorded digest as `LOCK`, the authorized discovery command is `python m67_data.py "$LOCK" --retrieve`. An offline check is `python m67_data.py "$LOCK"`, followed by `python m67_search.py "$LOCK"`. The script checks campaign-specific time ranges, previous product hashes, and the original control assignments. Campaign 16 has no supported download path in this design.
