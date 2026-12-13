"""Prospective holdout for the second survey. Refuse a changed manifest or forecast."""
from common import *
import csv,ast,math
import deep_inventory as roster, deep_sky, deep_rank, lock_batch as lb, test_batch as test, score_declared as scorer
D=Path('deeper');Q=D/'prospective';H=D/'heldout'
def setup():
 lb.BASE=Q;lb.LOCK=Q/'freeze.json'
 test.BASE=H;scorer.BASE=H
def build():
 roster.verify()
 h,g=lb.schedule();sky=json.loads((Q/'sky.json').read_bytes())
 assert not sky['excluded']
 tc=set(map(tuple,sky['visits']))
 assert tc<=set(g)
 clocks=[];epochs=[]
 for x in lb.records(D/'screen.csv'):
  if x['usable']!='True':continue
  a=int(x['tic']);assert a not in deep_sky.CONTROL and a!=230741378
  kind='dip' if float(x['sign'])>0 else 'bright'
  p,e,d,dep=(float(x[k])for k in ['p','epoch','hours','depthgp'])
  cov=lb.moments(x)
  cid=f"{kind}_{a}_{x['idx']}"
  clocks.append(dict(clock=cid,tic=a,host=x['host'],type=kind,mode='native',prior_warning=x['known'],p=p,t0_bjd=e+2457000.,hours=d,depth_ppm=float(x['sign'])*dep,depth_sigma_ppm=float(x['sgp']),v00=cov[0,0],v01=cov[0,1],v11=cov[1,1],radius=float(x['rr']),flux=float(x['flux']),disc_z=float(x['zc']),disc_sap_z=float(x['sap_z']),drop=float(x['leave']),discovery_events=int(x['nvis'])))
  for sec,n,method,t in ast.literal_eval(x['tests']):
   assert (a,sec)in tc and method==g[a,sec]['method'] and abs(t-(e+n*p))<1e-6
   epochs.append(dict(clock=cid,tic=a,sector=sec,method=method,cycle=n,BJD_TDB=t+2457000.,timing_sigma_d=np.sqrt(np.array([1,n])@cov@np.array([1,n]))))
 time={int(r['sector']):(float(r['start']),float(r['end'])) for r in lb.records('timetable.csv')}
 for a,sec in sorted(deep_sky.CONTROL.items()):
  star=h[a];o=next(r for r in lb.records('catalog.csv')if int(r['tic'])==a and r['source']=='planet'and r['name']==star['name'])
  p,e,d=(float(o[k])for k in ['p','e','width'])
  cid=f'control_{a}';dep=1e6*(float(star['rp'])/(109.08*float(star['rad'])))**2
  clocks.append(dict(clock=cid,tic=a,host=star['name'],type='control',mode='catalog',p=p,t0_bjd=e+2457000.,hours=d,depth_ppm=dep,radius=float(star['rp']),discovery_events=0))
  lo,hi=time[sec]
  for n in range(math.ceil((lo-d/48.-e)/p),math.floor((hi+d/48.-e)/p)+1):
   epochs.append(dict(clock=cid,tic=a,sector=sec,method=g[a,sec]['method'],cycle=n,BJD_TDB=2457000.+e+n*p))
 a=pd.DataFrame(clocks);b=pd.DataFrame(epochs)
 assert set(a.clock)==set(b.clock) and set(zip(b.tic,b.sector))==tc
 return a,b
def freeze():
 setup();assert not H.exists() and not lb.LOCK.exists()
 a,b=build()
 a.to_csv(Q/'clocks.csv',index=False);b.to_csv(Q/'tests.csv',index=False)
 files=['unusable_epochs.csv','catalog.csv','target_list.csv','split.csv','split.sha256.json','reference_periods.csv','prior_access.csv','timetable.csv','triage.py','native.py','search.py','lock_batch.py','test_batch.py','cuts.py','acquire.py','fallback.py','score_declared.py','prospective/protocol.md','deep_inventory.py','deep_kernel.py','deep_scan.py','deep_sky.py','deep_lock.py','deep_rank.py','deeper/selection.sha256.json','deeper/source_index.csv','deeper/screen.csv','deeper/prospective/clocks.csv','deeper/prospective/tests.csv','deeper/prospective/sky.json','deeper/prospective/protocol.md']
 named={k:lb.sig(k)for k in files}
 visits=b.drop_duplicates(['tic','sector']).groupby('method').size().to_dict()
 doc=dict(utc=now(),files=named,astro_math_sha256=lb.astro_hash(),counts=a.groupby('type').size().to_dict(),visits=visits,excluded=sorted(lb.EXCLUDED))
 lb.LOCK.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')
 assert lb.verify()==doc
 assert len(test.readlock()[2]['targets'])==8
 print(doc['utc'],doc['counts'],visits,len(files),lb.sig(lb.LOCK))
if __name__=='__main__':
 setup()
 if sys.argv[1]=='freeze':freeze()
 elif sys.argv[1]=='verify':print(lb.verify()['utc'],lb.sig(lb.LOCK))
 elif sys.argv[1]=='get':test.get()
 elif sys.argv[1]=='score':scorer.run()
