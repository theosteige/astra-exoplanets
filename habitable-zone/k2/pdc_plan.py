"""Lock a second discovery reduction on a K2SFF-selected subset."""
from acquire import D,A,sample,LOCK,sha,stamp,write
from pathlib import Path
import json

def selected(stars):
 return [r.epic for r in stars.values()if r.train==(5,18)or r.known=='True' or r.control]

def create():
 p=D/'pdc.json'
 if p.exists():raise RuntimeError('plan already exists')
 a=sample()
 inspected={(int(x.parent.name),int(x.stem.split('_')[1])) for x in (A/'checks').glob('*/mast_*.fits')}
 for e,c in inspected:assert c in a[e].train
 epics=selected(a)
 policy='Inspect every C5+C18 discovery pair, plus known planet/candidate hosts and controls assigned in the primary K2SFF split. Re-use existing held-out assignments. PDCSAP and K2SFF are correlated reductions of the very same discovery photons. Existing PDC inspections are explicitly included in the adaptive development history. Unseen campaigns are never read here.'
 obj=dict(parent=LOCK,utc=stamp(),policy=policy,previous_pdc=sorted(inspected),epics=epics,n_visits=sum(len(a[e].train)for e in epics))
 write(p,(json.dumps(obj,indent=2)+'\n').encode())
 print(sha(p.read_bytes()),len(epics),obj['n_visits'],len(inspected))
if __name__=='__main__':create()
