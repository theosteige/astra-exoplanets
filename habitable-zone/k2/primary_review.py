"""Reproduce the two discovery rankings and raw, robust and baseline stress checks."""
import sys
from pathlib import Path
import shortlist,rank_k2,vet
from control_summary import controls,sign_audit

def run(stage):
 if stage=='primary':folder='results';rank='tmp/full.csv';out='vet_full'
 elif stage=='clean':folder='clean';rank='tmp/filtered_clean.csv';out='vet_clean'
 else:raise ValueError(stage)
 shortlist.R=Path('tmp')/folder
 rank_k2.rank(rank)
 vet.main(n=400,path=rank,run=out)
 controls(stage);sign_audit(f'tmp/{out}.csv')
if __name__=='__main__':run(sys.argv[1])
