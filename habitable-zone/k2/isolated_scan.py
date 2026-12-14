"""Sign-paired search for individual transits in assigned K2 training visits."""
from pathlib import Path
from types import SimpleNamespace as NS
from collections import Counter
import csv,json,time,math,sys
from scipy.signal import find_peaks
import numpy as np
from acquire import A,D,sha,LOCK,sample
from search import STEP,CAD,mad,templates,raw,history,phase
from rank_k2 import stellar,priors,bounds
from joint import win,diagnostics
from optics_plan import pin,csv_bytes
from latek_fetch import curves,roster,SPLIT
BASE=Path('findings/isolated')
def veto():
 m={211705744,211756629,211904757,211840179,211693763,211716629,211971189,212609826,212563850,212563954,247458708}
 for file in ['findings/identifier_hits.csv','findings/latek/identifier_hits.csv','design/optics/sample.csv','design/optics/analog.csv']:
  m.update(int(q['epic'])for q in csv.DictReader(open(file)))
 for q in csv.DictReader(open('findings/pairs.csv')):
  if float(q['sep_arcsec'])<30. or q['first_reserved_second_training']or q['second_reserved_first_training']:
   m.update(int(q[k])for k in ('first_epic','second_epic'))
 return m
def choices():
 previous=veto()
 pri=stellar()
 for stage,stars in [('primary',sample()),('latek',roster())]:
  for e,r in stars.items():
   if not r.control:
    if e in previous or not r.test or r.known=='True':continue
    if stage=='primary':
     p=priors(r,pri.get(e));R,M,L,T=p['radius'],p['m'],p['L'],p['teff']
     if p['flags']or not .08<R<.78 or not .08<M<.86 or not 2500.<T<4950. or L<=0:continue
    else:R,M,L,T=r.r,r.mass,r.lum,r.t
   else:R,M,L,T=r.r,r.mass,r.lum,r.t
   assert not (set(r.train)&set(r.test)) and e!=247458708 and 17 not in r.train
   ps=[365.256*(L/s)**.75/M**.5 for s in bounds(T)]
   # Seek isolated transits with at least one plausible period in the
   # optimistic zone, including a margin for grazing or eccentric geometry.
   lo=max(32.,ps[0]);hi=min(360.,ps[-1])
   if not r.control and (hi<30. or lo>190. or hi<.65*lo):continue
   dep=1.e6/(109.076*R)**2
   dur=1.815*R*(max(lo,ps[1])/M)**(1./3.)
   expect=dep*np.sqrt(dur/.49)/np.hypot(75.,105.*10**(.243*(r.mag-12.)))
   if not r.control and expect<.75:continue
   yield NS(epic=e,tid=r.tid,stage=stage,train=r.train,test=r.test,control=r.control,r=R,mass=M,t=T,lum=L,
    kp=r.mag,prv=ps[0],prg=ps[1],pmg=ps[2],pem=ps[3],dur_h=dur,depth1=dep,expected=expect)
def data(v):
 if v.stage=='primary':return raw(sample()[v.epic])
 return curves(v.epic)
def one(v,c,t,y):
 if len(t)<600:return []
 t=np.ascontiguousarray(t,dtype=float);y=np.ascontiguousarray(y-np.median(y),dtype=float)
 q=np.diff(t)<1.48*CAD
 if q.sum()<200:return []
 sigma=max(8.,mad(np.diff(y)[q])*.70710678118)
 if not v.control and (2.8**2*v.depth1*np.sqrt(v.dur_h/.49)/sigma<3.7):return []
 # Each local filter fits its own baseline. Symmetric winsorization is used
 # only in generating peaks. Final amplitude tests use the original stream.
 yc=np.ascontiguousarray(np.clip(y,-max(11*sigma,6.*mad(y)),max(11*sigma,6.*mad(y))))
 ref=t[0];n=1+int((t[-1]-ref)/STEP);peaks=[]
 for d in np.unique(np.clip(v.dur_h*np.array([.52,.70,.88,1.08,1.30])/24.,.074,.46)):
  h=templates((t,yc,sigma,[]),c,ref,n,d)
  if h is None:continue
  _,_,z,w,cov,scatter=h
  radius=np.sqrt(abs(z)/np.maximum(w,1.e-10)/v.depth1)
  ok=(w>0)&(cov>.67)&(scatter<2.2)&(radius>.30)&(radius<(5.5 if v.control else 3.05))
  for sign in (1,-1):
   ids=find_peaks(np.where(ok,sign*z,-1.e4),distance=int(.26/STEP),height=(3.8 if v.control else 5.05))[0]
   for j in ids[np.argsort(-sign*z[ids])[:6]]:
    peaks.append((float(sign*z[j]),sign,ref+j*STEP,d,cov[j],radius[j],scatter[j]))
 result=[];used={1:[],-1:[]}
 for quick,sign,tc,d,cov,radius,scatter in sorted(peaks,reverse=True):
  if len(used[sign])>=5 or any(abs(val-tc)<.28 for val in used[sign]):continue
  used[sign].append(tc)
  fits=[]
  for degree,bound in [(1,4.),(2,2.85),(2,4.)]:
   u=win(t,y,sigma,tc,d,degree,bound)
   if not u:continue
   u.camp=c;u.j=0
   k=diagnostics(u,tc,1.,d,.13,sign)
   if not k or k['n']<4:continue
   fits.append(k)
  if len(fits)<2:continue
  med=lambda tag:float(np.median([a[tag]for a in fits]))
  z=med('z');depth=med('depth');r=math.sqrt(max(0.,depth/v.depth1))
  lo=min(a['z']for a in fits);bright=max(0.,np.max(sign*y[abs(t-tc)<max(.33,1.8*d)],initial=0.)/sigma)
  score=.24*quick+.5*z+.26*lo-2.*max(0.,math.sqrt(med('chi'))-1.12)
  score-=max(0.,bright-4.)*.65+max(0.,med('peakshare')-.28)*8.+max(0.,med('rejected')-1.)*.32
  result.append(dict(epic=v.epic,campaign=c,source=v.stage,control=v.control,sign=sign,tc=tc,duration_d=d,
    quick_z=quick,scatter=scatter,coverage=cov,score=score,z=z,zlow=lo,rp=r,depth=depth,sigma=sigma,maxshare=med('peakshare'),chi=med('chi'),
    adjacent=bright,rejected=med('rejected'),period_min=max(t[-1]-tc,tc-t[0]),prv=v.prv,pem=v.pem))
 return result
def survey():
 start=time.monotonic();cases=list(choices())
 assigns=[dict(vars(a),train=' '.join(map(str,a.train)),test=' '.join(map(str,a.test)))for a in cases]
 pin(BASE/'sample.csv',csv_bytes(assigns))
 inputs={};total=Counter()
 for file in [D/'inputs.csv',D/'latek/inputs.csv']:
  for row in csv.DictReader(file.open()):inputs[int(row['epic']),int(row.get('code',row.get('camp')))]=row['sha256']
 rows=[];audit=[]
 print('Planned',len(cases),Counter(a.stage for a in cases),sum(bool(a.control)for a in cases),flush=True)
 for j,v in enumerate(cases):
  for c,t,y,q in data(v):
   if q['sha256']!=inputs[v.epic,c]or c in v.test or c not in v.train:raise ValueError((v.epic,c))
   a=one(v,c,t,y);rows+=a
   total.update([u['sign']for u in a])
   audit.append(dict(epic=v.epic,campaign=c,n=len(t),count=len(a),sha256=q['sha256']))
  if j%150==0:
   print(j,len(audit),len(rows),dict(total),round(time.monotonic()-start,1),flush=True)
   if rows:Path('tmp/isolated_now.csv').write_bytes(csv_bytes(rows))
 pin(BASE/'audit.csv',csv_bytes(audit));pin(BASE/'peaks.csv',csv_bytes(rows))
 print('Complete',len(audit),len(rows),dict(total),round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':survey()
