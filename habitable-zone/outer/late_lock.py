"""Prospective holdout for bright-host survey. Refuse a changed manifest or forecast."""
from common import np,pd,sys,Path,json,now
import csv,ast,math
import late_roster as roster, late_rank as listing, lock_batch as lb, test_batch as test, score_declared as scorer
D=Path('late');Q=D/'prospective';H=D/'heldout'
def setup():
 lb.BASE=Q;lb.LOCK=Q/'freeze.json'
 test.BASE=H;scorer.BASE=H
def build():
 roster.check()
 h,g=lb.schedule()
 tc=set(listing.controls.items())
 stars={int(x['tic'])for x in lb.records(D/'stars.csv')}
 for x in lb.records(D/'screen.csv'):
  if x['usable']=='True':
   for v in ast.literal_eval(x['tests']):tc.add((int(x['tic']),v[0]))
 assert {t for t,s in tc}<=stars
 assert tc<=set(g)
 clocks=[];epochs=[]
 for x in lb.records(D/'screen.csv'):
  if x['usable']!='True':continue
  a=int(x['tic']);assert a in stars
  kind='dip' if float(x['sign'])>0 else 'bright'
  p,e,d,dep=(float(x[k])for k in ['p','epoch','hours','depthgp'])
  cov=lb.moments(x)
  cid=f"{kind}_{a}_{x['order']}"
  clocks.append(dict(clock=cid,tic=a,host=x['host'],type=kind,mode='native',prior_warning=x['known'],p=p,t0_bjd=e+2457000.,hours=d,depth_ppm=float(x['sign'])*dep,depth_sigma_ppm=float(x['sgp']),v00=cov[0,0],v01=cov[0,1],v11=cov[1,1],radius=float(x['rr']),flux=float(x['flux']),disc_z=float(x['zc']),disc_sap_z=float(x['sap_z']),drop=float(x['leave']),discovery_events=int(x['nvis'])))
  for sec,n,method,t in ast.literal_eval(x['tests']):
   assert (a,sec)in tc and method==g[a,sec]['method'] and abs(t-(e+n*p))<1e-6
   epochs.append(dict(clock=cid,tic=a,sector=sec,method=method,cycle=n,BJD_TDB=t+2457000.,timing_sigma_d=np.sqrt(np.array([1,n])@cov@np.array([1,n]))))
 time={int(r['sector']):(float(r['start']),float(r['end'])) for r in lb.records('timetable.csv')}
 for a,sec in sorted(listing.controls.items()):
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
 for source,sha in roster.check()['catalog_sha256'].items():assert lb.sig(source)==sha,source
 a,b=build();assert len(a)>len(listing.controls)
 assert set(a.loc[a.type!='control','tic'])==set(pd.read_csv(D/'records.csv').tic)
 assert set(a.loc[a.type!='control','clock'])==set(pd.read_csv(D/'alias_diagnostic.csv').clock)
 a.to_csv(Q/'clocks.csv',index=False);b.to_csv(Q/'tests.csv',index=False)
 complete=[]
 for c in a.itertuples(index=False):
  for n in range(math.ceil((2451180.-c.t0_bjd)/c.p),1+math.floor((2462503.-c.t0_bjd)/c.p)):
   sig=math.sqrt(c.v00+2*n*c.v01+n*n*c.v11)if c.type!='control'else np.nan
   complete.append(dict(clock=c.clock,cycle=n,BJD_TDB=c.t0_bjd+n*c.p,timing_sigma_d=sig))
 pd.DataFrame(complete).to_csv(Q/'all_epochs.csv',index=False)
 import late_forecast
 aliases,alt_epochs=late_forecast.alternatives(a)
 aliases.to_csv(Q/'alias_clocks.csv',index=False)
 alt_epochs.to_csv(Q/'alias_epochs.csv',index=False)
 files=['unusable_epochs.csv','catalog.csv','target_list.csv','split.csv','split.sha256.json','reference_periods.csv','prior_access.csv','timetable.csv','triage.py','native.py','search.py','lock_batch.py','test_batch.py','cuts.py','acquire.py','fallback.py','score_declared.py','prospective/protocol.md','deep_rank.py','deep_kernel.py','deep_scan.py','transit_kernel.cpp','late_roster.py','late_kernel.py','late_scan.py','late_rank.py','late_lock.py','late/roster.json','late/stars.csv','late/downloads.csv','late/summary.json','late/summary.csv','late/screen.csv','late/prospective/clocks.csv','late/prospective/tests.csv','late/prospective/protocol.md','speculoos/protocol.md','spec_test.py','late_records.py','late/records.csv','late/public_matches.json','late_public.py','late/prospective/all_epochs.csv','late_alias.py','late/alias_diagnostic.csv','late_forecast.py','late/prospective/alias_clocks.csv','late/prospective/alias_epochs.csv','late_controls.py','deep_control.py','late_power.py','late_execute.py']
 named={k:lb.sig(k)for k in files}
 visits=b.drop_duplicates(['tic','sector']).groupby('method').size().to_dict()
 doc=dict(utc=now(),files=named,astro_math_sha256=lb.astro_hash(),counts=a.groupby('type').size().to_dict(),visits=visits,excluded=sorted(lb.EXCLUDED))
 lb.LOCK.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')
 assert lb.verify()==doc
 assert len(test.readlock()[2]['targets'])==sum(visits.values())
 print(doc['utc'],doc['counts'],visits,len(files),lb.sig(lb.LOCK))
if __name__=='__main__':
 setup()
 if sys.argv[1]=='freeze':freeze()
 elif sys.argv[1]=='verify':print(lb.verify()['utc'],lb.sig(lb.LOCK))
 elif sys.argv[1]=='get':test.get()
 elif sys.argv[1]=='score':scorer.run()
