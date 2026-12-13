"""Apply the pre-access sky-neighbor exclusion to the fixed test list.
The scores, selection, clocks, controls, and thresholds are unchanged.
"""
from overlap import *
import sys
M=Path('prospective/access.json')
def blocked():
 a=read('prospective/overlap.csv')+read('prospective/other_coverage.csv')
 return {(int(v['tic']),int(v['sector']))for v in a}
def freeze():
 assert not Path('heldout').exists() and not M.exists()
 q={p:digest(p)for p in ['prospective/freeze.json','prospective/overlap.csv','prospective/other_coverage.csv','overlap.py','sky_check.py','acquire_tests.py']}
 assert q['prospective/freeze.json']=='27f61aba23d42ebf2ef01f971558b73d68b6c795d3f4e8301b114ff4117e9fc1'
 data=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=q,exclude=sorted(blocked()),reason='Keep all original hypotheses and scores. Skip retrieval only for prospective visits within five TESS pixels or 105 arcsec of another campaign sightline with possible prior use. This is conservative for an adjacent resolved star. A skipped visit supplies no recovery.')
 M.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
 print(data['utc'],data['exclude'],digest(M),flush=True)
def verify():
 q=json.loads(M.read_bytes())
 for p,h in q['files'].items():assert digest(p)==h,p
 skip=blocked();assert skip==set(map(tuple,q['exclude']))
 return skip
def get():
 import test_batch as t
 skip=verify()
 trial,test,d,stars,visits=t.readlock()
 assert skip<=d['targets']
 d['targets']-=skip
 t.BASE.mkdir(exist_ok=True)
 keys=sorted(d['targets'],key=lambda k:(visits[k]['method']=='cutout',k))
 print('signed tests',d['sha256'],'access',digest(M),'excluded',sorted(skip),'eligible visits',len(keys),t.now(),flush=True)
 with t.ThreadPoolExecutor(2)as pool:
  for k,v in zip(keys,pool.map(lambda k:t.one(k,d,stars,visits),keys)):
   print(*k,json.dumps(v),t.now(),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='freeze':freeze()
 elif sys.argv[1]=='get':get()
 else:print(verify())
