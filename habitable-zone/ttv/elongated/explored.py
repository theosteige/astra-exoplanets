"""Build discovery-only timing forecasts for all cases passing the robustness challenge."""
from design import *
from clock import build
from diagnose import analyze
import os
def run(root,challenge):
 records=rows(root/'challenge.csv')
 for q in records:
  if q['gate']!='True':continue
  k=int(q['KIC']);j=int(q['label'])
  if challenge=='clock':
   build(k,j,root,write_grid=False)
  elif challenge=='diag':
   analyze(k,j,root)
  else:raise ValueError(challenge)
if __name__=='__main__':
 import sys
 run(Path(os.environ.get('ELONGATED_ROOT',str(D))),sys.argv[1])
