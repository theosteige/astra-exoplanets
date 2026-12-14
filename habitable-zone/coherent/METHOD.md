# A second period search on the original TESS discovery sectors

This is an exploratory search. The [allocation](allocation.json) retains the earlier per-star split and vetoes earlier tests on these stars and nearby fields. It admits 1,001 targets still in the working cache and 6,823 targets with discovery-only data recoverable by hash. The seven known planets have separate roles. No reserved flux or new period-finding claim is part of the checks below.

## How the search handles sparse visits

A single locally filtered series combines the two flux reductions of each discovery visit, which share photons. The [initial grid](discovery.json) folds all allowed period strips and searches both signs. Each trial period has an integer part in grid samples and a fractional part stepped finely enough to drift by one grid sample or less over the entire time span. Each delay is rounded from the absolute cycle number. A trial has to cover three or more events. Matched-filter weights are limited and the signed single-event statistic is clipped at 4.35. The first pass keeps up to 64 maxima per width and sign. These scores have a substantial trials factor.

[Refinement](../src/period_refine.py) revisits every retained seed with 49 initial and final arrival-time shifts on an interpolated four-minute grid. The flux samples themselves have eight-minute bins. We keep every observable event, clip the single-event statistic at 4.8, require at least 2.05 effective events, and record the weakest leave-one-event and leave-one-sector statistics. A ranking score uses the clipped sum at 72% weight and a 28% penalty for loss of signal when one event is removed, plus a small penalty for excess scatter. The top 80 distinct solutions per sign are available for further examination. The scores are for selection. They do not measure planet probability.

## Sensitivity on discovery data

Six of the [seven known planets](check/recoveries.csv) rank first among dips. LP 890-9 c ranks 15th after refinement. Its highest-scoring alias is near three times the orbital period. [Independent summation over the full time range](check/arithmetic.csv) agrees to within 6 × 10⁻¹² on all 1,120 results and reversing the whitened stream exchanges the signs exactly.

The [injections](check/injection.csv) are 32 distinct synthetic clocks, each tested once at each sign on a common noisy star. Equal numbers came from each side of the scheduling score of one. The orbits deliberately have at least three discovery events in at least two sectors. Dips and brightenings are introduced before detrending. For each sign, any of the top 80 distinct solutions qualifies if its period is within 0.1% and at least 80% of the observable midpoints are within 0.45 injected durations. Searches of the two signs use the same rule.

| Radius in Earth units | Dimming recovered | Brightening recovered |
|---:|---:|---:|
| 1.00 | 1/8 | 0/8 |
| 1.35 | 3/8 | 2/8 |
| 1.60 | 5/8 | 5/8 |
| 2.25 | 7/8 | 7/8 |

These small samples measure recovery conditional on favorable coverage and include the full list of ranked solutions. Sensitivity at the top rank is lower. An unobserved transit cannot count as a miss. No inference on planet occurrence or a global false-alarm rate follows from these trials.

## Reproduction

From the original cache root, run with assertions and the source directory on the Python path. The scripts verify the files named by the allocation and the discovery input hashes. In a new work directory, restore the relevant discovery caches from the TESS acquisition receipts first. Each raw grid product includes a digest of the input and search configuration.

```sh
python -B src/period_grid.py unit
python -B src/period_batch.py control
python -B src/period_batch.py inject
python -B src/period_refine.py control
python -B src/period_refine.py inject
python -B src/period_checks.py
python -B src/period_batch.py scan 0 1001
python -B src/period_refine.py scan 0 1001
```

The [check index](check/index.json) records the program and result hashes. Only the first five commands plus the verifier are needed to reproduce the control checks. The science scan and later analysis have separate products.
