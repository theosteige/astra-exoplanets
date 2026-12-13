"""A separate native, high-sensitivity recovery search on stars outside the prospective sample."""
from pathlib import Path
import csv,math,json,hashlib,datetime
from overlap import read,digest
D=Path('deeper')
def plan():
 source=json.loads(Path('prospective/freeze.json').read_bytes())
 reject=set(source['exclusions'])|{int(r['tic'])for r in read('prospective/clocks.csv')}
 h={int(r['tic']):r for r in read('target_list.csv')}
 valid={(int(r['tic']),int(r['sector']))for r in read('prior_access.csv')if not r['history']}
 eligible={t for t,s in valid}
 # Also remove potential diagonal aliases of target apertures already used for tests.
 def independent(r):
  a,d=map(float,[r['ra'],r['dec']])
  for tic in reject:
   if tic not in h:continue
   x=h[tic]
   if 3600*math.hypot((a-float(x['ra']))*math.cos(math.radians(d)),d-float(x['dec']))<105.:return False
  return True
 active=[r for t,r in h.items() if t not in reject and t in eligible and float(r['rad'])<=.55 and float(r['teff'])<=3900 and int(r['discover_n'])>=3 and float(r['tmag'])<=14.5 and independent(r)]
 active=sorted(active,key=lambda x:-float(x['priority']))
 keep=set(int(r['tic'])for r in active)
 visits=[r for r in read('split.csv') if int(r['tic'])in keep and r['discovery']=='True'and r['role']=='discovery']
 # Only missing native two-minute light curves are downloaded here. All other data are the original discovery visits.
 missing=[r for r in visits if r['method']=='2min' and not Path('observations',r['tic'],f"{int(r['sector']):03d}.npz").exists()]
 score=[str(len(active)),str(len(visits)),str(len(missing)),str(len(set(r['tic']for r in missing)))]
 print('stars, planned discovery visits, missing native visits, affected stars',*score)
 D.mkdir(exist_ok=True)
 assert not (D/'selection.sha256.json').exists()
 for filename,records in [('stars.csv',active),('downloads.csv',missing)]:
  with (D/filename).open('w',newline='')as f:
   w=csv.DictWriter(f,fieldnames=records[0].keys());w.writeheader();w.writerows(records)
 paths=['split.csv','prior_access.csv','target_list.csv','prospective/freeze.json','prospective/clocks.csv','deeper/stars.csv','deeper/downloads.csv','deep_inventory.py']
 x={'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'files':{k:digest(k)for k in paths},'excluded':sorted(reject)}
 (D/'selection.sha256.json').write_text(json.dumps(x,indent=2,sort_keys=True))
def verify():
 m=json.loads((D/'selection.sha256.json').read_bytes())
 for k,v in m['files'].items():assert digest(k)==v,k
def get():
 import acquire as a
 from types import SimpleNamespace
 import collections
 verify();q=read(D/'downloads.csv')
 def one(r):
  assert r['role']=='discovery'and r['discovery']=='True'and r['method']=='2min'
  return a.get_one(SimpleNamespace(**r),D/'native')
 c=collections.Counter()
 with a.ThreadPoolExecutor(2)as ex:
  for i,z in enumerate(ex.map(one,q)):
   c[z]+=1
   if i%50==0:print(i,c,a.now(),flush=True)
 print('done',c,a.now())
if __name__=='__main__':
 import sys
 if sys.argv[1]=='plan':plan()
 else:get()
