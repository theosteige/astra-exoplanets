"""Long-period native-cadence search, separating held-out epochs from the discovery series."""
import math,time,sys,json
from pathlib import Path
from types import SimpleNamespace
from collections import Counter
import numpy as np
import deep_scan as ds,late_kernel as ker,triage,deep_rank
from late_roster import LATE,check,read,utc,digest
from common import flux_at
ds.D2=LATE
def trial_grid(seq,h):
 lo=max(10.,h.p_in);hi=min(h.p_out,220.)
 if hi<=lo or len(seq)<2:return []
 q={s:ds.trend(val,h.tau*np.cbrt(np.sqrt(lo*hi)))for s,val in seq.items()}
 return ker.dense(q,lo,hi,h.tau,(3.05/(109.08*h.rad))**2*1.e6)
def periods(r,h):
 if r['n']>2:
  yield dict(r,cycle_count=int(round((r['last']-r['first'])/r['p'])),pair_grid=False);return
 e,p=r['epoch'],r['p']
 e0=e+round((r['first']-e)/p)*p;dist=round((r['last']-r['first'])/p)*p
 lo=max(10.,h.p_in);hi=min(h.p_out,220.)
 for k in range(max(1,math.ceil(dist/hi)),math.floor(dist/lo)+1):
  px=dist/k
  if not .42<=r['hours']/24./(h.tau*px**(1./3.))<=1.35:continue
  yield dict(r,p=px,epoch=e0,cycle_count=k,pair_grid=True)
def initial(r):
 pair=r['n']==2
 return (r['ns2']>=2 and r['n2']>=(2 if pair else 3) and r['z']>=(5.55 if pair else 5.15)and r['drop']>=(3.15 if pair else 3.4)
   and r['qsum']/r['n']>=.73 and r['chi']<5.0 and r['worst']>=(-1.5 if not pair else 3.15))
def eligible(r):
 n=r['nvis'];pair=n==2
 return (n>=2 and r['zc']>=(5.85 if pair else 5.50)and r['leave']>=(3.35 if pair else 3.70)
   and r['sap_z']>=4.5 and r['sap_leave']>=2.75 and r['sap_dl']>0 and r['cover']>=.7 and r['side']>=.15 and r['ntwo']>=(2 if pair else 3)
   and r['zmin']>=(3.35 if pair else -1.5) and r['ns2gp']>=2 and .25<r['rr']<=2.60 and r['ntest']>0 and not r['tied'])
def score(tic,h,seq,peaks,visits,refs):
 cap=Counter();counts=Counter();candidates=[];seen=set()
 for ix,r in enumerate(peaks):
  if not initial(r):continue
  pair=r['n']==2;key=(r['sign'],pair)
  if cap[key]>=(9 if pair else 15):continue
  cap[key]+=1;counts['seeds']+=1
  for row in periods(r,h):
   if not h.p_in<=row['p']<=min(220.,h.p_out):continue
   k=(row['sign'],round(row['p'],6),round(row['epoch'],5),row['hours'])
   if k in seen:continue
   seen.add(k);counts['clock_grid']+=1;z=SimpleNamespace(**row)
   forecast=triage.forecast(z,visits)
   if not forecast and r['z']<7.5:continue
   counts['fit']+=1;g=triage.assess(seq,z)
   if not g or g['zc']<4.85 or g['leave']<2.95 or g['ns2gp']<2:continue
   dist=109.08*h.rad*math.sqrt(g['depthgp']*1.e-6)
   if dist>3.05:continue
   x=dict(tic=tic,idx=ix,host=h.name,rad=h.rad,teff=h.teff,mass=h.mass,tmag=h.tmag,**row,**g)
   note,prior=deep_rank.match(x,refs)
   x.update(known=note,tied=prior,rr=dist,flux=flux_at(row['p'],h.rad,h.mass,h.teff),tests=forecast,ntest=len(forecast))
   candidates.append(x)
 if not candidates:return [],dict(counts)
 sap=ds.correct(tic,ds.rawseq(tic,True));out=[]
 for x in candidates:
  a=triage.assess(sap,SimpleNamespace(**x))
  if not a:continue
  x.update(sap_z=a['zc'],sap_dl=a['dln_fixed'],sap_leave=a['leave'],sap_depth=a['depthgp'],sap_details=a['details'])
  x['usable']=bool(eligible(x));out.append(x)
 return out,dict(counts)
def evaluate(tic,h,visits,refs):
 seq=ds.rawseq(tic);peaks=trial_grid(seq,h)
 trials,ct=score(tic,h,seq,peaks,visits,refs)
 return dict(tic=tic,sectors=sorted(seq),utc=utc(),peaks=peaks,counts=ct,screen=trials)
def main():
 m=check();ref=deep_rank.references()
 valid={(int(x['tic']),int(x['sector']))for x in read('prior_access.csv')if not x['history']}
 stars=read(LATE/'stars.csv');survey=LATE/'survey';survey.mkdir(exist_ok=True)
 need=[LATE/'native'/x['tic']/f"{int(x['sector']):03d}.npz"for x in read(LATE/'downloads.csv')]
 assert all(f.is_file()for f in need)
 assert all(json.loads(f.with_suffix('.json').read_bytes())['utc']>m['utc']for f in need)
 plan=triage.plan();hosts=ds.info()[0];start=time.monotonic()
 for i,r in enumerate(stars):
  tic=int(r['tic']);f=survey/f'{tic}.json'
  if f.exists():continue
  assert ref[tic]
  z=evaluate(tic,hosts[tic],[q for q in plan[tic]if(tic,q.sector)in valid],ref[tic])
  f.write_text(json.dumps(z))
  keep=[q for q in z['screen']if q['usable']]
  if keep or i%4==0:print(i,tic,r['name'],'sectors',len(z['sectors']),'peaks',len(z['peaks']),'fits',z['counts'].get('fit',0),'screen',len(z['screen']),'usable',len(keep),'elapsed',round(time.monotonic()-start,1),flush=True)
 print('done',utc(),round(time.monotonic()-start,1))
if __name__=='__main__':main()
