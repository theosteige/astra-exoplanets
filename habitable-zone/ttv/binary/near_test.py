"""Secondary check for known binaries on nearby Gaia DR3 IDs. The primary selection and all ranks stay fixed."""
from freeze import *
import math
def check():
 a=load(D/'near_archive.json');g=load(D/'gaia_catalogs.json');assert a['lock']==verify()and a['other_positions']==160
 assert set(a['total_covered'].values())=={160}and not any(a['unchecked'].values())
 for r in a['references']:
  job=g[r['reference']]
  assert [(t['status'],t['field'],t['range'],t['sha256'])for t in r['requests']]==[(t['status'],t['field'],t['range'],t['sha256'])for t in job['requested']]
 fields={v['GaiaDR3']:v for v in read(D/'field.csv')}
 out=[]
 for v in a['identified']:
  s=str(v['source_id']);z=fields[s];k=v['host'];assert k==z['host']and not int(z['science'])
  p=1./v['frequency']if v['kind']=='frequency'else v.get('period')
  if p:
   out.append(dict(KIC=k,source=s,near_kic=z['KIC'],kind=v['kind'],period=p,sep=float(z['sep_min']),G=float(z['G'])))
 return out
def report(root):
 import csv
 prior=check();candidates=read(root/'evidence_stress.csv')
 out=[]
 for r in candidates:
  periods=[]
  for p in prior:
   if p['KIC']!=r['KIC']:continue
   a=float(r['P'])/p['period']
   long=max(a,1./a);q=round(long); limit=max(.05,.5*float(r.get('d')or .2))
   if (q<=25 and abs(long/q-1.)<=.005)or (a>=1. and abs(long-q)*p['period']<=limit):periods.append(p['source']+'x'+str(q))
  out.append(dict(key=r['key'],gate=r['gate'],sign=r['sign'],nearby=' '.join(sorted(set(periods)))))
 doc=dict(note='Post-registration contaminant audit. Does not change any primary threshold. Exact Gaia DR3 identifiers in Gaia DR4 may miss renumbered sources.',outer=prior,flags=out)
 path=root/'neighbor_flags.json'
 save(path,doc);print('Detected external aliases',sum(bool(t['nearby'])for t in out),'of',len(out))
if __name__=='__main__':
 if sys.argv[1:]==['check']:print('Verified',len(check()),'cataloged neighbor period rows.')
 else:report(D)
