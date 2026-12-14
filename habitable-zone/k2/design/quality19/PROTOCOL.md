# Exploratory matched-cadence rerun

This is a second, exploratory search on exactly the 145 allocated discovery visits and four prior controls. During the first retrieval, inspection of the two directed discovery cases showed very large outliers in EVEREST, including quality flags 4194304, 4227072 and 16777216. FCOR dropped by more than 5% on multiple cadences where the other reduction did not support the same signal. That observation motivated the new gate. The earlier design and outputs remain intact. No subsequent K2 campaign or external measurements may be accessed. The second set of ranks is correlated with the first and provides no independent confirmation.

Keep only time matches within 0.0001 d, with FCOR flags equal to zero or 16777216. On the matched samples in each reduction, subtract the 31-point running median for this rejection rule only. The scatter scale is the MAD of adjacent first differences divided by the square root of two and scaled for Gaussian noise. Set a depth allowance equal to a 3.25 Earth-radius area ratio on the planning star. Drop simultaneous cadences from both reductions if either absolute residual exceeds this allowance plus six noise scales, or their absolute difference exceeds the larger of 42% of the allowance and eight times the quadrature sum of noise scales. Retain original unclipped values at the remaining times. Augment the pointing resets with the new gaps. Require 600 times after matching and after rejection. Record failures in the denominator.

The signed duration, period, fitting and selection rules are unchanged. Use all eight catalog ephemerides for controls. In each discovery star inject both signs of a single synthetic periodic signal before applying the new gate, drawing once with a deterministic seed, log-uniform between the nominal optimistic periods. Choose the epoch uniformly over one orbit, impact parameter uniformly between 0.025 and 0.925, and radius by EPIC modulo five from 0.9, 1.2, 1.5, 1.9 and 2.3 Earth radii, respectively. These injections precede the new clipping but follow the original archive reduction and known-planet masking. Count no observed transit as a miss. Score periodic and paired solutions only if the period is within 0.3% and the outermost fitted centers agree to within 0.68 or 0.53 durations respectively. Count an isolated match only as timing recovery within 0.53 durations. Preserve wrong-sign recoveries and timings separately from period recovery.

After replaying the base discovery inventory and verifying the seal, run the following without additional downloads in the K2 directory.

```
python tail19_quality_freeze.py
python tail19_quality.py "$QUALITY_SHA256"
```
