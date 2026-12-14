"""Extended aliases against saved repository members, Zenodo and planet tables."""
from freeze import *
import zipfile
sys.path.insert(0,str(D.parent/'ngts'))
import screen
def add():
 targets={};cats=read(D/'blends.json')
 for x in cats:
  tid=x['tic'];names=read(D/'literature'/tid/'supplement.json')['terms']
  names=[q for q in names if q not in ('','None','TIC')]
  targets[tid]=names
  for q in x['neighbors']:targets[q['gaia']]=[q['gaia']]
 result=screen.check(targets)
 print([(k,v[:3])for k,v in result['hits'].items()if v])
 p=D/'literature'/'alias_hits.json'
 if p.exists():assert read(p)==result
 else:write(p,result)
if __name__=='__main__':add()
