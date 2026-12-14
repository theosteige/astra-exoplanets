"""Signed H-family accounting fixed before D. Each entry counts even if numerically duplicated."""
from pathlib import Path
import csv, math
from statistics import NormalDist
def critical(count):
 assert type(count)==int and count>0
 return max(3.5,-NormalDist().inv_cdf(.01/(2.*count)))
def census(root):
 # No estimates of effective trials. Charge all 4x16 possible slots per discovery star
 # in the original stress, all actual signed clocks and all controls in the primary.
 with (Path(root)/'roster.csv').open()as f:stars=list(csv.DictReader(f))
 return sum(int(r['science'])for r in stars)*64+sum(bool(r['control'])for r in stars)
def spec(root,count):
 full=census(root)
 assert 3<=count<=full
 return dict(primary=count,primary_tails=count*2,stress=full,stress_tails=full*2,
             critical=critical(count),critical_stress=critical(full),alpha=.01,
             tail_floor=3.5,min_H=2,min_H_stress=3,min_D=4,min_D_smooth=6,
             MC=131071,confidence=.99,prior_calibration_changes=True)
